#!/usr/bin/env python3
"""CellGemma representation audit. No model is loaded by prepare/plan/analyze.

Model inference requires an explicit `run` command. The first run downloads about
16 GB of weights. Official prompt and decoder architecture adapted from Google
DeepMind's Apache-2.0 CellGemma example; see NOTICE.md and PROTOCOL.md.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import os
import platform
import random
import re
import statistics
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

MODEL_ID = "google/cellgemma-e4b"
MODEL_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"
CONTROLS_SHA256 = "3b8508d709bff931693c7b917a8bee043f42a37cd3e4fe1d0d99ded6516dd935"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "outputs"
CORE_CONDITIONS = ["reference_aromatic", "kekule", "random_1", "random_2"]
SEEDS = [101, 202, 303]
DOSES = {"atorvastatin": 1.0, "panobinostat": 0.5}
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds"
    " transcriptionally to the perturbation under the stated experimental"
    " conditions. You are given the dataset-wide average prediction in 'Mean"
    " Global prediction:' and you need to predict the residual from that mean"
    " to the true final expression."
)
PANELS = {
    "cholesterol_context_only": ["HMGCR", "HMGCS1", "LDLR", "PCSK9", "SREBF2"],
    "stress_context_only": ["ATF4", "DDIT3", "HSPA5", "HMOX1"],
    "community_comparison_only": ["CALR", "HSP90AA1", "HSP90B1", "SMAD3"],
}


def now():
    return datetime.now(timezone.utc).isoformat()


def digest_bytes(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, obj):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(p)


def object_digest(obj):
    return digest_bytes(json.dumps(obj, sort_keys=True, allow_nan=False).encode())


def write_csv(path, rows):
    rows = list(rows)
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        p.write_text("", encoding="utf-8")
        return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def environment():
    from importlib.metadata import PackageNotFoundError, version
    versions = {}
    for package in ("numpy", "rdkit", "torch", "transformers", "accelerate", "safetensors", "huggingface_hub", "matplotlib"):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    return {"python": sys.version, "platform": platform.platform(), "packages": versions}


def make_prompt(smiles, dose, genes, control, baseline):
    def ranks(v):
        order = np.argsort(v)[::-1]
        return [genes[i] for i in order if v[i] > 0][:1000]
    source = " ".join(ranks(control))
    average = " ".join(ranks(baseline))
    body = (f"{PREAMBLE}\n\nDrug name: Compound_X\nDrug SMILES: {smiles}\n"
            f"Concentration: {dose} uM\n\nSource: {source}\n\n"
            f"Mean Global prediction: {average}\nTarget: ")
    return f"<bos><|turn>user\n{body}<turn|>\n<|turn>model\n"


def prepare(out, controls_file=None, profiles_file=None):
    """Freeze small inputs, chemistry and official priors. Does not load weights."""
    from chemistry import build_manifest
    from huggingface_hub import hf_hub_download

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "experiment.json").exists():
        verify_frozen_inputs(out)
        print("Existing frozen experiment verified. Use a new output directory to change inputs.")
        return
    candidate_path = ROOT / "data" / "tahoe_identity_candidates.json"
    candidates = read_json(candidate_path) if candidate_path.exists() else None
    chemistry = build_manifest(out / "chemistry", tahoe_smiles=candidates)
    write_json(out / "chemistry_manifest.json", chemistry)
    if profiles_file:
        selected = read_json(profiles_file)
        if selected.get("schema_version") != "cellgemma-controls-v1":
            raise ValueError("Custom profiles must follow data/custom_controls_schema.json.")
        if selected.get("dataset") != "tahoe" or not selected.get("provenance"):
            raise ValueError("Custom profiles require Tahoe assay and full provenance.")
        if selected.get("normalization", {}).get("target_depth") != 1543:
            raise ValueError("Tahoe profiles must document target_depth=1543.")
    else:
        path = Path(controls_file) if controls_file else Path(hf_hub_download(
            MODEL_ID, "controls_sample.json", revision=MODEL_REVISION))
        blob = path.read_bytes()
        if digest_bytes(blob) != CONTROLS_SHA256:
            raise ValueError("Bundled controls file does not match the pinned official checksum.")
        controls = json.loads(blob)["tahoe"]
        if controls["cell_line"] != "A549" or controls["cell_line_id"] != "CVCL_0023":
            raise ValueError("Unexpected bundled control metadata; inspect before running.")
        selected = {
            "schema_version": "cellgemma-controls-v1", "dataset": "tahoe",
            "cell_line": controls["cell_line"], "cell_line_id": controls["cell_line_id"],
            "genes": controls["genes"],
            "profiles": [{"source_index": i, **controls["cells"][i]} for i in [0, 1, 2]],
            "normalization": {"transform": "natural_log1p", "target_depth": 1543},
            "provenance": {"url": f"https://huggingface.co/{MODEL_ID}/blob/{MODEL_REVISION}/controls_sample.json",
                           "sha256": digest_bytes(blob), "selection": "indices 0,1,2 fixed before inference"},
        }
    genes = [g.upper() for g in selected["genes"]]
    if len(genes) != len(set(genes)):
        raise ValueError("Duplicate gene labels after uppercasing.")
    mean_path = hf_hub_download(MODEL_ID, "decoders/tahoe/mean_delta_global.json", revision=MODEL_REVISION)
    config_path = hf_hub_download(MODEL_ID, "decoders/tahoe/config.json", revision=MODEL_REVISION)
    means = {k.upper(): float(v) for k, v in read_json(mean_path).items()}
    if set(genes) != set(means):
        raise ValueError("Control gene vocabulary must exactly match the frozen Tahoe prior. Do not zero-fill silently.")
    if len(selected["profiles"]) < 3:
        raise ValueError("Supply at least three prespecified source profiles.")
    checks = []
    for i, p in enumerate(selected["profiles"]):
        x = np.asarray(p["expression"], dtype=np.float64)
        if x.shape != (len(genes),) or not np.isfinite(x).all() or (x < 0).any():
            raise ValueError(f"Invalid expression array at profile {i}.")
        depth = float(np.expm1(x).sum())
        if abs(depth - 1543) > 0.1:
            raise ValueError(f"Profile {i}: normalized library depth {depth}, expected 1543; do not normalize twice.")
        checks.append({"profile_index": i, "cell_id": p["cell_id"], "sum_expm1": depth})
    selected["genes"] = genes
    write_json(out / "controls.json", selected)
    write_json(out / "mean_delta_global.json", means)
    write_json(out / "decoder_config.json", read_json(config_path))
    # This tests the proposed application-boundary remedy without additional inference.
    norm_checks = []
    x = np.asarray(selected["profiles"][0]["expression"], dtype=np.float32)
    b = np.maximum(0.0, x + np.asarray([means[g] for g in genes], dtype=np.float32))
    for drug in DOSES:
        conditions = condition_map(chemistry, drug)
        ref_prompt = make_prompt(conditions["reference_aromatic"]["smiles"], DOSES[drug], genes, x, b)
        for cid, item in conditions.items():
            if item.get("eligible", True):
                normalized_prompt = make_prompt(item["normalized_smiles"], DOSES[drug], genes, x, b)
                identical = normalized_prompt == ref_prompt
                if not identical:
                    raise ValueError("Input normalization did not produce identical prompts.")
                norm_checks.append({"drug": drug, "condition": cid, "identical_prompt_after_normalization": identical,
                                    "prompt_sha256": digest_bytes(normalized_prompt.encode())})
    write_json(out / "normalization_checks.json", norm_checks)
    exp = {
        "schema_version": "cellgemma-smiles-audit-v1", "created_utc": now(),
        "status": "PREPARED_NO_INFERENCE", "model_id": MODEL_ID, "model_revision": MODEL_REVISION,
        "decoder": "tahoe", "cell_line": selected["cell_line"],
        "drug_name_field": "Compound_X", "doses_um": DOSES,
        "core_conditions": CORE_CONDITIONS, "seeds": SEEDS,
        "generation": {"max_new_tokens": 12200, "do_sample": True, "temperature": 0.7,
                       "top_k": 64, "top_p": 0.95},
        "precision": "bfloat16", "attention": "sdpa", "batch_size": 1,
        "profile_checks": checks, "environment_prepare": environment(),
        "fixed_panels": PANELS,
        "interpretation": "Computational representation audit. No measured treatment data. No clinical or hepatic validation.",
    }
    exp["frozen_inputs_sha256"] = {
        name: digest_bytes((out / name).read_bytes()) for name in
        ["chemistry_manifest.json", "controls.json", "mean_delta_global.json", "decoder_config.json"]
    }
    write_json(out / "experiment.json", exp)
    write_json(out / "protocol_lock.json", {
        "experiment_sha256": digest_bytes((out / "experiment.json").read_bytes()),
        "code_sha256": {name: digest_bytes(Path(__file__).with_name(name).read_bytes())
                        for name in ["run_audit.py", "chemistry.py"]},
    })
    write_json(out / "input_qc.json", {"passed": True, "profiles": checks, "genes": len(genes)})
    print(f"Prepared {len(genes)} genes, {len(checks)} {selected['cell_line']} source profiles; no inference.")


def verify_frozen_inputs(out):
    out = Path(out)
    exp = read_json(out / "experiment.json")
    lock = read_json(out / "protocol_lock.json")
    if digest_bytes((out / "experiment.json").read_bytes()) != lock["experiment_sha256"]:
        raise ValueError("Frozen experiment configuration changed; start a new output directory.")
    for name, expected in lock["code_sha256"].items():
        if digest_bytes(Path(__file__).with_name(name).read_bytes()) != expected:
            raise ValueError(f"Protocol code changed: {name}. Start a new output directory.")
    if (exp["doses_um"] != DOSES or exp["seeds"] != SEEDS or exp["core_conditions"] != CORE_CONDITIONS
            or exp["model_revision"] != MODEL_REVISION or exp["fixed_panels"] != PANELS):
        raise ValueError("Protocol constants do not match frozen configuration.")
    for name, expected in exp["frozen_inputs_sha256"].items():
        if digest_bytes((out / name).read_bytes()) != expected:
            raise ValueError(f"Frozen input changed: {name}. Start a new experiment directory.")
    return exp


def condition_map(chemistry, drug):
    block = chemistry["drugs"][drug]
    return {c["condition_id"]: c for c in block["conditions"]}


def plan_jobs(stage, include_pubchem=False):
    if stage=="statin":
        rows=[j for j in plan_jobs("confirm") if j["drug"]=="atorvastatin" and not j["replay"]]
        assert len(rows)==36 and rows[0]["condition"]=="reference_aromatic" and rows[0]["seed"]==101
        return [rows[0],dict(rows[0],replay=True),*rows[1:]]
    # Three pilot calls: reference/replay for panobinostat, then atorvastatin.
    pilot = [
        {"drug": "panobinostat", "profile": 0, "condition": "reference_aromatic", "seed": 101, "replay": False},
        {"drug": "panobinostat", "profile": 0, "condition": "reference_aromatic", "seed": 101, "replay": True},
        {"drug": "atorvastatin", "profile": 0, "condition": "reference_aromatic", "seed": 101, "replay": False},
    ]
    if stage == "pilot":
        return pilot
    profiles = [0] if stage == "screen" else [0, 1, 2]
    conditions = CORE_CONDITIONS + (["pubchem_source"] if include_pubchem else [])
    full = [{"drug": d, "profile": p, "condition": c, "seed": s, "replay": False}
            for d, p, c, s in itertools.product(["panobinostat", "atorvastatin"], profiles, conditions, SEEDS)]
    random.Random(20261207).shuffle(full)
    pilot_keys = {object_digest(j) for j in pilot}
    return pilot + [j for j in full if object_digest(j) not in pilot_keys]


def job_id(j):
    return f"{j['drug']}__p{j['profile']}__{j['condition']}__s{j['seed']}" + ("__replay" if j["replay"] else "")


def get_exact_replay_qc(out):
    """Derive replay QC from durable run records, including after interruption."""
    out = Path(out)
    original_job, replay_job = plan_jobs("pilot")[:2]
    replay_path = out / "runs" / (job_id(replay_job) + ".json")
    if replay_path.exists():
        original_path = out / "runs" / (job_id(original_job) + ".json")
        if not original_path.exists():
            raise ValueError("Exact replay record exists without its original run.")
        original, replay = read_json(original_path), read_json(replay_path)
        return {"original": job_id(original_job), "replay": job_id(replay_job),
                "identical_prompt": original["prompt_sha256"] == replay["prompt_sha256"],
                "identical_generated_tokens": original["generated_token_ids"] == replay["generated_token_ids"],
                "derived_from_saved_run_records": True,
                "interpretation": "Technical repeatability only. It is not a biological replicate."}
    summary_path = out / "exact_replay.json"
    return read_json(summary_path) if summary_path.exists() else None


def verify_existing_results(out, block_invalid=True):
    out = Path(out)
    protocol_sha = digest_bytes((out / "protocol_lock.json").read_bytes())
    for saved_path in (out / "runs").glob("*.json"):
        saved = read_json(saved_path)
        if saved.get("protocol_sha256") != protocol_sha:
            raise ValueError("A saved run belongs to a different protocol/input version.")
        if block_invalid and not saved.get("primary_eligible", False):
            raise RuntimeError(f"Unresolved QC failure in {saved_path.name}. Keep the raw record; investigate and use a new versioned directory.")
    replay = get_exact_replay_qc(out)
    if replay is not None:
        if block_invalid and (not replay["identical_prompt"] or not replay["identical_generated_tokens"]):
            raise RuntimeError("Exact replay failed; investigate repeatability before resuming the batch.")
    return protocol_sha


def show_plan(out, stage, include_pubchem=False):
    out = Path(out)
    exp = verify_frozen_inputs(out)
    verify_existing_results(out, block_invalid=False)
    jobs = plan_jobs(stage, include_pubchem)
    done = [j for j in jobs if (Path(out) / "runs" / (job_id(j) + ".json")).exists()]
    times = [read_json(Path(out) / "runs" / (job_id(j) + ".json")).get("generation_seconds") for j in done]
    times = [v for v in times if v is not None]
    remaining = len(jobs) - len(done)
    report = {"stage": stage, "planned_calls_including_replay": len(jobs), "saved_calls": len(done),
              "remaining_calls": remaining, "cell_line": exp["cell_line"], "precision": "BF16",
              "runtime_estimate_minutes": None if not times else round(statistics.median(times) * remaining / 60, 1),
              "runtime_basis": "Measured median generation time only; loading, downloads and future length variation excluded.",
              "jobs": jobs}
    write_json(Path(out) / f"plan_{stage}.json", report)
    print(json.dumps({k: v for k, v in report.items() if k != "jobs"}, indent=2))
    return report


def parse_response(text, gene_set):
    pieces = text.split()
    up = [t[1:].upper() for t in pieces if t.startswith("+") and t[1:].upper() in gene_set]
    down = [t[1:].upper() for t in pieces if t.startswith("-") and t[1:].upper() in gene_set]
    signed_gene_pattern = re.compile(r"^[+-][A-Za-z0-9][A-Za-z0-9_.-]*$")
    invalid = [t for t in pieces if not signed_gene_pattern.fullmatch(t)]
    outside = [t for t in pieces if signed_gene_pattern.fullmatch(t) and t[1:].upper() not in gene_set]
    flags = {"malformed_count": len(invalid), "malformed_examples": invalid[:20],
             "outside_dataset_count": len(outside), "outside_dataset_examples": outside[:20],
             "up_count": len(up), "down_count": len(down), "empty_residual_list": not up and not down,
             "repeated_same_sign_count": len(up) - len(set(up)) + len(down) - len(set(down)),
             "conflicting_genes": sorted(set(up) & set(down))}
    return up, down, flags


def make_decoder(torch, config):
    # The architecture/forward equations are identical to the official example.
    class ExpressionDecoder(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.input_dim = config["input_dim"]
            self.max_exp_arg = 88.0
            self.bn0 = torch.nn.BatchNorm1d(self.input_dim + 1)
            layers, dim = [self.bn0], self.input_dim + 1
            for h in config["hidden_dims"]:
                layers.extend([torch.nn.Linear(dim, h), torch.nn.ReLU()])
                dim = h
            self.mlp = torch.nn.Sequential(*layers, torch.nn.Linear(dim, 1))

        def forward(self, features, control_expression):
            eps, ctrl = 1e-6, control_expression.view(-1, 1)
            x = self.mlp(torch.cat([features, ctrl], dim=1))
            ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
            arg = (x / ctrl_safe).clamp(max=self.max_exp_arg)
            neg = ctrl_safe * (torch.exp(arg) - 1.0)
            return torch.where(x > 0, x, neg) + eps
    return ExpressionDecoder()


def reconstruct(torch, decoder, up, down, genes, control, baseline):
    index = {g: i for i, g in enumerate(genes)}
    features, values, indices = [], [], []
    for is_up, group in [(1.0, up), (0.0, down)]:
        for rank, gene in enumerate(group):
            idx = index[gene]
            features.append([is_up, float(rank), float(len(up)), float(len(down))] + [0.0] * 7 + [1.0])
            values.append(baseline[idx])
            indices.append(idx)
    residual = np.zeros_like(baseline)
    if indices:
        with torch.no_grad():
            delta = decoder(torch.tensor(features, dtype=torch.float32), torch.tensor(values, dtype=torch.float32))
        vals = delta.detach().cpu().numpy().reshape(-1)
        # Official assignment keeps the last rank on repeated indices. Make it explicit.
        for idx, val in zip(indices, vals):
            residual[idx] = val
    predicted = baseline + residual
    return predicted, predicted - control, residual


def run(out, stage, budget_minutes=180, max_runs=None, include_pubchem=False):
    out = Path(out)
    exp = verify_frozen_inputs(out)
    protocol_sha = verify_existing_results(out, block_invalid=stage!="statin")
    jobs = plan_jobs(stage, include_pubchem)
    pending = [j for j in jobs if not (out / "runs" / (job_id(j) + ".json")).exists()]
    if not pending:
        print("Requested stage already saved; no inference repeated.")
        return
    if max_runs is not None:
        pending = pending[:max_runs]
    # GPU allocation happens only here, after all chemistry and input QC.
    import torch
    import safetensors.torch
    from huggingface_hub import hf_hub_download
    from transformers import AutoConfig, AutoModelForCausalLM, AutoTokenizer, set_seed

    if not torch.cuda.is_available():
        raise RuntimeError("No CUDA GPU. Use a Colab L4/A100 runtime or a suitable workstation.")
    if torch.cuda.get_device_capability(0)[0] < 8:
        raise RuntimeError("Native BF16 is required for this protocol; do not silently substitute FP16 or 4-bit.")
    gpu_gb = torch.cuda.get_device_properties(0).total_memory / 1024**3
    if gpu_gb < 22:
        raise RuntimeError(f"GPU has {gpu_gb:.1f} GiB. This BF16 protocol needs a 24-GB-class GPU; no automatic quantization.")
    cfg = AutoConfig.from_pretrained(MODEL_ID, revision=MODEL_REVISION)
    if cfg.model_type != "gemma4_text":
        raise RuntimeError("Unexpected model architecture.")
    controls = read_json(out / "controls.json")
    genes = controls["genes"]
    means = read_json(out / "mean_delta_global.json")
    mean_vec = np.asarray([means[g] for g in genes], dtype=np.float32)
    chemistry = read_json(out / "chemistry_manifest.json")
    decoder = make_decoder(torch, read_json(out / "decoder_config.json"))
    weights = hf_hub_download(MODEL_ID, "decoders/tahoe/model.safetensors", revision=MODEL_REVISION)
    decoder.load_state_dict(safetensors.torch.load_file(weights))
    decoder.eval()
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID, revision=MODEL_REVISION)
    model = AutoModelForCausalLM.from_pretrained(MODEL_ID, revision=MODEL_REVISION,
                dtype=torch.bfloat16, device_map={"": 0}, attn_implementation=exp["attention"]).eval()
    # Deterministic settings are best effort; exact replay measures residual nondeterminism.
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    if eot_id is None or eot_id == tokenizer.unk_token_id:
        raise RuntimeError("The tokenizer lacks the expected end-of-turn token.")
    eos_values = tokenizer.eos_token_id if isinstance(tokenizer.eos_token_id, list) else [tokenizer.eos_token_id]
    eos_ids = list(dict.fromkeys([v for v in eos_values + [eot_id] if v is not None]))
    run_env = {**environment(), "gpu": torch.cuda.get_device_name(0), "gpu_memory_gib": gpu_gb,
               "cuda": torch.version.cuda, "decoder_weights_sha256": digest_bytes(Path(weights).read_bytes()),
               "effective_model_generation_config": model.generation_config.to_dict(), "overrides": exp["generation"],
               "eos_token_ids": eos_ids, "created_utc": now(), "runner_sha256": digest_bytes(Path(__file__).read_bytes())}
    runtime_signature = {"packages": run_env["packages"], "gpu": run_env["gpu"],
                         "cuda": run_env["cuda"], "decoder_weights_sha256": run_env["decoder_weights_sha256"],
                         "effective_model_generation_config": run_env["effective_model_generation_config"],
                         "overrides": run_env["overrides"], "eos_token_ids": eos_ids}
    runtime_lock_path = out / "runtime_lock.json"
    if runtime_lock_path.exists() and read_json(runtime_lock_path) != runtime_signature:
        raise RuntimeError("Runtime/software changed since earlier results. Start a new output directory to avoid mixing environments.")
    if not runtime_lock_path.exists():
        write_json(runtime_lock_path, runtime_signature)
    (out / "sessions").mkdir(exist_ok=True)
    session_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    write_json(out / "sessions" / f"{session_id}.json", run_env)
    begin = time.monotonic()
    n_done = 0
    for job in pending:
        elapsed = (time.monotonic() - begin) / 60
        if elapsed >= budget_minutes:
            print(f"Stopped before next call at the {budget_minutes}-minute budget; outputs preserved.")
            break
        jid = job_id(job)
        condition = condition_map(chemistry, job["drug"])[job["condition"]]
        if condition.get("eligible") is False:
            raise ValueError(f"Ineligible chemical identity: {job['condition']}")
        profile = controls["profiles"][job["profile"]]
        control = np.asarray(profile["expression"], dtype=np.float32)
        baseline = np.maximum(0.0, control + mean_vec)
        smiles = condition["smiles"]
        prompt = make_prompt(smiles, DOSES[job["drug"]], genes, control, baseline)
        import gzip
        with gzip.open(Path(__file__).parents[1]/"data/frozen_prompts.gz","rt") as file:
            frozen=next(x for x in json.load(file) if (x["compound"],x["profile"],x["representation"])==(job["drug"],job["profile"],job["condition"]))
        prompt=frozen["prompt"]
        prompt_path = out / "prompts" / f"{jid}.txt"
        prompt_path.parent.mkdir(exist_ok=True)
        prompt_path.write_text(prompt, encoding="utf-8")
        inputs = tokenizer(prompt, return_tensors="pt", add_special_tokens=False, truncation=False).to(model.device)
        input_count = inputs["input_ids"].shape[1]
        context = min(16384, int(getattr(cfg, "max_position_embeddings", 16384)))
        if input_count + exp["generation"]["max_new_tokens"] > context:
            raise ValueError("Prompt + generation cap exceed supported context; do not truncate the cell profile.")
        assert inputs["input_ids"][0].tolist()==frozen["input_ids"]
        from trace_stop import StopObserver
        observer=StopObserver(out/jid,input_count,eos_ids)
        set_seed(job["seed"])
        torch.cuda.reset_peak_memory_stats()
        start = time.monotonic()
        with torch.inference_mode():
            output = model.generate(**inputs, **exp["generation"], pad_token_id=tokenizer.pad_token_id,
                                    eos_token_id=eos_ids, logits_processor=[observer])
        torch.cuda.synchronize()
        duration = time.monotonic() - start
        generated = output[0, input_count:].detach().cpu().tolist()
        text = tokenizer.decode(generated, skip_special_tokens=True).strip()
        complete = bool(generated and generated[-1] in eos_ids)
        up, down, qc = parse_response(text, set(genes))
        row = {**job, "run_id": jid, "session_id": session_id, "created_utc": now(),
               "protocol_sha256": protocol_sha,
               "cell_id": profile["cell_id"], "cell_line": controls["cell_line"],
               "model_revision": MODEL_REVISION, "precision": "bfloat16", "smiles": smiles,
               "chemical_identity": condition.get("identity"), "dose_um": DOSES[job["drug"]],
               "prompt_sha256": digest_bytes(prompt.encode()), "input_tokens": input_count,
               "input_token_ids": inputs["input_ids"][0].detach().cpu().tolist(),
               "generation": exp["generation"], "generated_token_count": len(generated),
               "generated_token_ids": generated, "last_token_id": generated[-1] if generated else None,
               "completed_with_eos": complete,
               "hit_token_cap_without_eos": not complete and len(generated) >= exp["generation"]["max_new_tokens"],
               "generation_seconds": duration, "peak_memory_allocated_gib": torch.cuda.max_memory_allocated()/1024**3,
               "response_text": text, "up": up, "down": down, "qc": qc,
               "primary_eligible": complete and not qc["conflicting_genes"] and not qc["malformed_count"] and not qc["outside_dataset_count"]}
        # Preserve evidence even if reconstruction raises or yields nonfinite values.
        raw_record = {**row, "primary_eligible": False, "reconstruction_status": "not_completed"}
        write_json(out / "runs" / f"{jid}.json", raw_record)
        if complete:
            predicted, change, residual = reconstruct(torch, decoder, up, down, genes, control, baseline)
            numeric_ok = np.isfinite(predicted).all() and np.isfinite(residual).all() and float(predicted.min()) >= -1e-5
            if not numeric_ok:
                row["primary_eligible"] = False
                row["qc"]["invalid_numeric_reconstruction"] = True
            # A labeled sensitivity analysis keeps first same-sign occurrence.
            up_unique, down_unique = list(dict.fromkeys(up)), list(dict.fromkeys(down))
            _, change_unique, residual_unique = reconstruct(torch, decoder, up_unique, down_unique, genes, control, baseline)
            if not np.isfinite(change_unique).all() or not np.isfinite(residual_unique).all():
                row["primary_eligible"] = False
                row["qc"]["invalid_dedup_sensitivity_reconstruction"] = True
            vector_path = out / "vectors" / f"{jid}.npz"
            vector_path.parent.mkdir(exist_ok=True)
            np.savez_compressed(vector_path, control=control, baseline=baseline, predicted=predicted,
                                change=change, residual=residual, change_dedup=change_unique, residual_dedup=residual_unique)
            row["vectors_sha256"] = digest_bytes(vector_path.read_bytes())
            if numeric_ok:
                row["rms_residual"] = float(np.sqrt(np.mean(residual.astype(np.float64)**2)))
                row["rms_mean_shift"] = float(np.sqrt(np.mean((baseline-control).astype(np.float64)**2)))
            row["reconstruction_status"] = "completed" if numeric_ok else "invalid_numeric_values"
        write_json(out / "runs" / f"{jid}.json", row)
        n_done += 1
        print(f"{jid}: {len(generated)} tokens, {duration/60:.1f} min, EOS={complete}, primary_eligible={row['primary_eligible']}", flush=True)
        if job["replay"]:
            original = {**job, "replay": False}
            first = read_json(out / "runs" / (job_id(original)+".json"))
            write_json(out / "exact_replay.json", {"original": first["run_id"], "replay": jid,
                       "identical_prompt": first["prompt_sha256"] == row["prompt_sha256"],
                       "identical_generated_tokens": first["generated_token_ids"] == generated,
                       "interpretation": "Technical repeatability only. It is not a biological replicate."})
            if first["prompt_sha256"] != row["prompt_sha256"] or first["generated_token_ids"] != generated:
                print("QC stop: exact same-seed replay differed. Investigate software/runtime repeatability before further calls.")
                if stage!="statin":
                    break
        if not complete or not row["primary_eligible"]:
            print("Retained QC failure",jid,flush=True)
            if stage!="statin":
                break
    write_json(out / f"execution_{stage}_{session_id}.json", {"finished_utc": now(), "calls_this_session": n_done,
               "stage": stage, "inference_minutes": (time.monotonic()-begin)/60,
               "budget_note": "Budget checked between calls; one in-progress call may overrun."})
    show_plan(out, stage, include_pubchem)


def rmse(a, b):
    return float(np.sqrt(np.mean((np.asarray(a, dtype=np.float64)-np.asarray(b, dtype=np.float64))**2)))


def cosine(a, b):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    denom = np.linalg.norm(a)*np.linalg.norm(b)
    return None if denom < 1e-12 else float(np.dot(a, b)/denom)


def corr(a, b):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    return None if np.std(a) < 1e-12 or np.std(b) < 1e-12 else float(np.corrcoef(a, b)[0, 1])


def top_signed(v, genes, k=100):
    indices = [i for i in np.argsort(np.abs(v))[::-1] if abs(float(v[i])) > 1e-8][:k]
    return {("+" if v[i] > 0 else "-") + genes[i] for i in indices}


def jaccard(a, b):
    return None if not a and not b else len(a & b)/len(a | b)


def analyze(out):
    out = Path(out)
    exp = verify_frozen_inputs(out)
    controls = read_json(out / "controls.json")
    genes = controls["genes"]
    records = [read_json(p) for p in sorted((out / "runs").glob("*.json"))] if (out / "runs").exists() else []
    protocol_sha = digest_bytes((out / "protocol_lock.json").read_bytes())
    for r in records:
        if r.get("protocol_sha256") != protocol_sha:
            raise ValueError("Result protocol identity does not match frozen analysis inputs.")
    qc_rows = [{k: r.get(k) for k in ["run_id", "drug", "profile", "condition", "seed", "replay", "generated_token_count",
               "completed_with_eos", "primary_eligible", "generation_seconds", "rms_residual"]} for r in records]
    write_csv(out / "analysis" / "run_qc.csv", qc_rows)
    valid = [r for r in records if r["primary_eligible"] and not r["replay"]]
    vectors = {}
    for r in valid:
        p = out / "vectors" / (r["run_id"] + ".npz")
        if digest_bytes(p.read_bytes()) != r["vectors_sha256"]:
            raise ValueError("Result vector checksum mismatch.")
        with np.load(p) as data:
            vectors[r["run_id"]] = {k: data[k] for k in data.files}
    rows, comparisons, baselines, panels = [], [], [], []
    for drug, profile in sorted({(r["drug"], r["profile"]) for r in valid}):
        group = [r for r in valid if r["drug"] == drug and r["profile"] == profile]
        refs = {r["seed"]: r for r in group if r["condition"] == "reference_aromatic"}
        if set(refs) != set(SEEDS):
            continue  # never calculate a repeatability ratio from a partial seed set
        noise, noise_dedup = [], []
        for a, b in itertools.combinations(refs.values(), 2):
            va, vb = vectors[a["run_id"]], vectors[b["run_id"]]
            d = rmse(va["residual"], vb["residual"])
            noise.append(d)
            noise_dedup.append(rmse(va["residual_dedup"], vb["residual_dedup"]))
            baselines.append({"drug": drug, "profile": profile, "seed_a": a["seed"], "seed_b": b["seed"], "residual_rmse": d})
        noise_median = float(np.median(noise))
        ref_strength = float(np.median([r["rms_residual"] for r in refs.values()]))
        for condition in sorted({r["condition"] for r in group} - {"reference_aromatic"}):
            variants = {r["seed"]: r for r in group if r["condition"] == condition}
            if set(variants) != set(SEEDS):
                continue
            distances, dedup_distances, overlaps, strengths = [], [], [], []
            for seed in SEEDS:
                ref, var = refs[seed], variants[seed]
                a, b = vectors[ref["run_id"]], vectors[var["run_id"]]
                d = rmse(a["residual"], b["residual"])
                dd = rmse(a["residual_dedup"], b["residual_dedup"])
                ja = jaccard(top_signed(a["residual"], genes), top_signed(b["residual"], genes))
                distances.append(d); dedup_distances.append(dd); overlaps.append(ja); strengths.append(var["rms_residual"])
                comparisons.append({"drug": drug, "profile": profile, "condition": condition, "seed": seed,
                    "residual_rmse": d, "residual_rmse_dedup_sensitivity": dd, "residual_cosine": cosine(a["residual"], b["residual"]),
                    "total_change_pearson_secondary": corr(a["change"], b["change"]), "signed_top100_jaccard": ja,
                    "ref_rms_residual": ref["rms_residual"], "variant_rms_residual": var["rms_residual"]})
            median_cross = float(np.median(distances))
            ratio = None if noise_median <= 1e-8 else median_cross/noise_median
            dedup_noise = float(np.median(noise_dedup))
            dedup_ratio = None if dedup_noise <= 1e-8 else float(np.median(dedup_distances))/dedup_noise
            rows.append({"drug": drug, "profile": profile, "condition": condition, "seeds": len(SEEDS),
                "median_cross_representation_rmse": median_cross, "median_same_prompt_rmse": noise_median,
                "distance_ratio": ratio, "dedup_distance_ratio_sensitivity": dedup_ratio,
                "zero_repeat_variation_with_nonzero_cross_distance": noise_median <= 1e-8 and median_cross > 1e-8,
                "ratio_gt2_exploratory_flag": ratio is not None and ratio > 2,
                "median_signed_top100_jaccard": None if any(v is None for v in overlaps) else float(np.median(overlaps)),
                "median_reference_rms_residual": ref_strength, "median_variant_rms_residual": float(np.median(strengths)),
                "reference_strength_to_noise": None if noise_median <= 1e-8 else ref_strength/noise_median,
                "inference": "descriptive technical comparison; not a p-value or biological validation"})
        for r in group:
            v = vectors[r["run_id"]]
            idx = {g: i for i, g in enumerate(genes)}
            for panel, selected in PANELS.items():
                for gene in selected:
                    if gene in idx:
                        i = idx[gene]
                        panels.append({"drug": drug, "profile": profile, "condition": r["condition"], "seed": r["seed"],
                                       "panel": panel, "gene": gene, "predicted_change_log1p": float(v["change"][i]),
                                       "residual_log1p": float(v["residual"][i])})
    write_csv(out / "analysis" / "comparisons.csv", comparisons)
    write_csv(out / "analysis" / "repeatability.csv", baselines)
    write_csv(out / "analysis" / "summary.csv", rows)
    write_csv(out / "analysis" / "gene_panels.csv", panels)
    summary = {"created_utc": now(), "status": "NO_INFERENCE" if not records else "DESCRIPTIVE_RESULTS",
               "n_saved_calls": len(records), "n_primary_eligible_calls": sum(bool(r["primary_eligible"]) for r in records),
               "n_excluded_calls": sum(not bool(r["primary_eligible"]) for r in records), "cell_line": exp["cell_line"],
               "model_revision": MODEL_REVISION, "full_output_required": True, "comparisons": rows,
               "exact_replay_qc": get_exact_replay_qc(out),
               "limitations": ["No measured drug-response truth in this audit.", "Technical seeds are not biological replicates.",
                               "Three seeds per condition support a pilot, not calibrated statistical inference.",
                               "A flag above 2 is a prespecified engineering screen, not proof of failure or memorization.",
                               "No inferred obesity efficacy, target engagement or whole-body response."]}
    write_json(out / "analysis" / "results_summary.json", summary)
    if comparisons:
        make_plots(out, comparisons, baselines, panels)
    create_result_skeleton(out, summary)
    print(json.dumps({k: v for k, v in summary.items() if k not in ["comparisons", "limitations"]}, indent=2))


def make_plots(out, comparisons, baselines, panels):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    drugs = list(dict.fromkeys(r["drug"] for r in comparisons))
    fig, axes = plt.subplots(len(drugs), 1, figsize=(7.5, 4.3*len(drugs)), squeeze=False)
    for ax, drug in zip(axes.ravel(), drugs):
        conditions = [c for c in CORE_CONDITIONS[1:] + ["pubchem_source"] if any(r["drug"] == drug and r["condition"] == c for r in comparisons)]
        labels = ["Same input\nother seeds"] + [c.replace("_", "\n") for c in conditions]
        groups = [[r for r in baselines if r["drug"] == drug]] + [[r for r in comparisons if r["drug"] == drug and r["condition"] == c] for c in conditions]
        markers, colors = ["o", "s", "^"], ["#176c8e", "#333333", "#b36b00"]
        for x, items in enumerate(groups):
            if items:
                values = [r["residual_rmse"] for r in items]
                jitter = np.linspace(-0.12, 0.12, len(items))
                for pos, item in zip(jitter, items):
                    profile = int(item["profile"])
                    ax.scatter(x+pos, item["residual_rmse"], color=colors[profile % 3], marker=markers[profile % 3], s=30)
                ax.hlines(np.median(values), x-0.18, x+0.18, color="#b33a32", linewidth=2)
        ax.set_xticks(range(len(labels)), labels, fontsize=9)
        ax.set_title(drug.capitalize())
        ax.set_ylabel("Residual RMSE (normalized log1p units)")
        ax.set_ylim(bottom=0)
        ax.spines[["right", "top"]].set_visible(False)
        from matplotlib.lines import Line2D
        profiles = sorted({r["profile"] for r in comparisons if r["drug"] == drug})
        ax.legend(handles=[Line2D([0], [0], color=colors[p % 3], marker=markers[p % 3], linestyle="", label=f"Profile {p}") for p in profiles], frameon=False, fontsize=8)
    fig.suptitle("Equivalent SMILES versus ordinary repeat variation", fontsize=16)
    fig.text(.5, .012, "Points are technical comparisons; red lines are medians. Source profiles and seeds are not independent biological replicates.", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, .06, 1, .94))
    fig.savefig(out / "analysis" / "representation_repeatability.png", dpi=200)
    fig.savefig(out / "analysis" / "representation_repeatability.pdf")
    plt.close(fig)


def create_result_skeleton(out, summary):
    p = out / "analysis" / "RESULTS_TO_REVIEW.md"
    lines = ["# Results to review before drafting a post", "", f"Status: {summary['status']}", "",
             f"Saved calls: {summary['n_saved_calls']}; eligible: {summary['n_primary_eligible_calls']}; excluded: {summary['n_excluded_calls']}.", "",
             "This file reports computational output only. Do not call it measured activity, efficacy, toxicity or mechanistic proof.", "",
             "Read summary.csv and the complete source-specific contrasts. Avoid selecting only the largest ratio. A two-compound result cannot establish performance across all drugs.", "",
             "Before public conclusions, complete the additional prespecified profiles, examine the exact replay, review all exclusions, and inspect duplicated-token sensitivity.", "",
             "The post/article templates in PUBLICATION_DRAFTS.md intentionally contain placeholders. Fill them only from the saved analysis after review."]
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text("\n".join(lines)+"\n", encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    sub = p.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("--controls-file", type=Path)
    prep.add_argument("--profiles-file", type=Path)
    for command in ["plan", "run"]:
        c = sub.add_parser(command)
        c.add_argument("--stage", choices=["pilot", "screen", "confirm"], default="pilot")
        c.add_argument("--include-pubchem", action="store_true")
        if command == "run":
            c.add_argument("--budget-minutes", type=float, default=180)
            c.add_argument("--max-runs", type=int)
    sub.add_parser("analyze")
    args = p.parse_args()
    if args.command == "prepare":
        prepare(args.out, args.controls_file, args.profiles_file)
    elif args.command == "plan":
        show_plan(args.out, args.stage, args.include_pubchem)
    elif args.command == "run":
        run(args.out, args.stage, args.budget_minutes, args.max_runs, args.include_pubchem)
    else:
        analyze(args.out)


if __name__ == "__main__":
    main()
