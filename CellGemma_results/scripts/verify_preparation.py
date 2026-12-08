"""Verify the frozen inputs against the pinned official workflow without generating predictions."""
from __future__ import annotations

import ast
import gzip
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import safetensors.torch
import torch
from torch import nn
from transformers import AutoConfig, AutoTokenizer

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "package/scripts"))
import run_audit as p


def original_workflow():
    """Load only the inspected, checksum-verified pure CPU definitions from Google's notebook."""
    path = ROOT / "sources/official/cellgemma-inference.ipynb"
    expected = p.read_json(ROOT / "package/data/official_source_audit.json")["source_files"]["official_notebook.ipynb"]["sha256"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected
    names = {"ExpressionDecoder", "parse_output_sentence", "reconstruct_expression", "build_source_sentence",
             "build_prompt", "drug_perturbation_text", "load_control_cell"}
    constants = {"_MEAN_GLOBAL_TASK_ONE_HOT", "PROMPT_INSTRUCTION"}
    selected = []
    for cell in p.read_json(path)["cells"]:
        if cell["cell_type"] != "code":
            continue
        for node in ast.parse("".join(cell["source"])).body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in names:
                selected.append(node)
            elif isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) and node.targets[0].id in constants:
                selected.append(node)
    scope = dict(np=np, nn=nn, torch=torch)
    exec(compile(ast.Module(body=selected, type_ignores=[]), str(path), "exec"), scope)
    return scope


def main():
    start = time.perf_counter()
    out = ROOT / "outputs"
    exp = p.verify_frozen_inputs(out)
    qc = ROOT / "qc"
    snapshot = ROOT / "sources/hub/models--google--cellgemma-e4b/snapshots" / p.MODEL_REVISION
    tok = AutoTokenizer.from_pretrained(snapshot, local_files_only=True)
    cfg = AutoConfig.from_pretrained(snapshot, local_files_only=True)
    orig = original_workflow()
    orig["controls_data"] = p.read_json(snapshot / "controls_sample.json")
    control = p.read_json(out / "controls.json")
    mean = p.read_json(out / "mean_delta_global.json")
    chemistry = p.read_json(out / "chemistry_manifest.json")
    params = p.read_json(out / "decoder_config.json")
    decoder = p.make_decoder(torch, params).eval()
    equivalent = orig["ExpressionDecoder"](**params).eval()
    weights = safetensors.torch.load_file(snapshot / "decoders/tahoe/model.safetensors")
    for model in (decoder, equivalent):
        model.load_state_dict(weights, strict=True)
        assert all(param.dtype == torch.float32 for param in model.parameters())
    gene_index = {g: i for i, g in enumerate(control["genes"])}
    assert all(g in gene_index for group in p.PANELS.values() for g in group)
    rows, payloads, arrays = [], [], {}
    stops = [tok.eos_token_id, tok.convert_tokens_to_ids("<turn|>")]
    assert len(set(stops)) == 2 and tok.unk_token_id not in stops
    for i, cell in enumerate(control["profiles"]):
        genes, x, baseline = orig["load_control_cell"]("tahoe", i, mean)
        assert np.array_equal(x, np.asarray(cell["expression"], dtype=np.float32)) and genes == control["genes"]
        np.testing.assert_array_equal(baseline, np.maximum(0, x + np.array([mean[g] for g in genes], dtype=np.float32)))
        arrays[f"control_{i}"] = x
        arrays[f"baseline_{i}"] = baseline
        for drug in p.DOSES:
            items = p.condition_map(chemistry, drug)
            ref = p.make_prompt(items["reference_aromatic"]["smiles"], p.DOSES[drug], genes, x, baseline)
            ref_ids = tok(ref, add_special_tokens=False)["input_ids"]
            for name in p.CORE_CONDITIONS:
                variant = items[name]
                args = (p.DOSES[drug], genes, x, baseline)
                raw, normal = (p.make_prompt(variant[k], *args) for k in ("smiles", "normalized_smiles"))
                reference_impl = orig["build_prompt"](orig["drug_perturbation_text"]("Compound_X", variant["smiles"],p.DOSES[drug]),
                                                       genes, x, baseline)
                assert raw == "<bos><|turn>user\n" + reference_impl + "<turn|>\n<|turn>model\n"
                raw_ids = tok(raw, add_special_tokens=False)["input_ids"]
                norm_ids = tok(normal, add_special_tokens=False)["input_ids"]
                assert normal == ref and norm_ids == ref_ids
                assert raw_ids[0] == tok.bos_token_id and len(raw_ids) + exp["generation"]["max_new_tokens"] <= 16384
                rows.append(dict(compound=drug, representation=name, profile=i, cell_id=cell["cell_id"],
                                 input_tokens=len(raw_ids), input_bytes=len(raw.encode()), normalized_tokens=len(norm_ids),
                                 sha256=p.digest_bytes(raw.encode()), canonical_prompt_sha256=p.digest_bytes(normal.encode()),
                                 raw_ids_sha256=p.object_digest(raw_ids), normalized_ids_sha256=p.object_digest(norm_ids),
                                 official_prompt_match=True, normalized_prompt_and_ids_equal=True))
                payloads.append(dict(compound=drug, profile=i, representation=name, prompt=raw, input_ids=raw_ids))
        # Handwritten software fixtures, including same-sign duplicates. Never used as study predictions.
        for text in ("", "+HMGCR -LDLR", "+LDLR +HMGCR -ATF4 +LDLR", "+FAKEOOV -HSPA5 -HMOX1"):
            up, down, _ = p.parse_response(text, gene_index)
            pred, delta, _ = p.reconstruct(torch, decoder, up, down, genes, x, baseline)
            official_pred, official_delta = orig["reconstruct_expression"](text, genes, x, baseline, equivalent)
            np.testing.assert_array_equal(pred, official_pred)
            np.testing.assert_array_equal(delta, official_delta)
    p.write_csv(qc / "prompt_verification.csv", rows)
    with gzip.open(qc / "prepared_prompts.json.gz", "wt", encoding="utf-8") as file:
        json.dump(payloads, file, separators=(",", ":"))
    np.savez_compressed(qc / "source_and_baseline.npz", genes=np.array(control["genes"]), **arrays)
    environment = p.environment()
    smi = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,memory.free,driver_version", "--format=csv"],
                         capture_output=True, text=True, check=True).stdout.strip() if platform.system()=="Windows" and shutil.which("nvidia-smi") else None
    p.write_json(qc / "cpu_preflight.json", dict(
        frozen_experiment_sha256=p.digest_bytes((out/"experiment.json").read_bytes()),
        status="passed", official_reconstruction_fixtures=12, synthetic_outputs_in_study=0,
        recognized_model_type=cfg.model_type, tokenizer_class=type(tok).__name__, stop_ids=stops,
        primary_prompts=len(rows), unique_raw_prompts=len({r["sha256"] for r in rows}),
        unique_canonicalized_prompts=len({r["canonical_prompt_sha256"] for r in rows}), token_range=[min(r["input_tokens"] for r in rows),max(r["input_tokens"] for r in rows)],
        normalized_prompt_and_ids_equal=all(r["normalized_prompt_and_ids_equal"] for r in rows),
        cell_contexts=[r["cell_id"] for r in control["profiles"]], decoder_genes=len(gene_index),
        local_environment=environment, local_gpu_inventory=smi, local_torch_cuda=torch.version.cuda,
        preflight_wall_seconds=round(time.perf_counter()-start,3), completed_utc=p.now()))
    print((qc / "cpu_preflight.json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
