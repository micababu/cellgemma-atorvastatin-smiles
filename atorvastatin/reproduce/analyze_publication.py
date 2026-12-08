#!/usr/bin/env python3
"""Reproduce publication facts from the immutable v3 checkpoint, on a CPU.

Required: Python 3.10+ and NumPy. RDKit is optional; --require-chemistry makes
fresh graph/stereochemistry verification mandatory. No model is downloaded or
executed. Saved decoder vectors are hash-checked and their algebra verified;
this is not a new decoder reconstruction or a new biological experiment.

The vocabulary-filtered sensitivity is POST HOC. It drops only the strict
out-of-dataset-vocabulary exclusion and retains completion, malformed-token,
direction-conflict and numeric requirements. It is not full official QC.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import re
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EXPECTED_ARCHIVE_SHA256 = "a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01"
CONDITIONS = ("reference_aromatic", "kekule", "random_1", "random_2")
LABELS = ("Canonical aromatic", "Fixed-traversal Kekulé", "Aromatic traversal 1", "Aromatic traversal 2")
SEEDS = (101, 202, 303)
POLICIES = ("strict", "vocabulary_filtered_posthoc")
ZERO = 1e-8


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rms(values):
    return float(np.sqrt(np.mean(np.asarray(values, dtype=np.float64) ** 2)))


def average_ranks(values):
    """One-based average ranks, equivalent to scipy.stats.rankdata(method='average')."""
    values = np.asarray(values)
    order = np.argsort(values, kind="stable")
    ordered = values[order]
    starts = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1]
    ends = np.r_[starts[1:], len(values)]
    result = np.empty(len(values), dtype=np.float64)
    for start, end in zip(starts, ends):
        result[order[start:end]] = (start + 1 + end) / 2
    return result


def pearson(a, b):
    if np.std(a) < 1e-12 or np.std(b) < 1e-12:
        return None
    return float(np.corrcoef(a, b)[0, 1])


def measures(a, b, genes):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    denominator = np.linalg.norm(a) * np.linalg.norm(b)
    result = dict(rms_difference=rms(a - b), mean_absolute_difference=float(np.mean(abs(a - b))),
                  pearson=pearson(a, b), spearman=pearson(average_ranks(a), average_ranks(b)),
                  cosine=float(np.dot(a, b) / denominator) if denominator >= 1e-12 else None,
                  rms_a=rms(a), rms_b=rms(b))
    for k in (25, 50, 100):
        def signed_top(values):
            indices = np.lexsort((genes, -abs(values)))
            indices = [i for i in indices if abs(values[i]) > ZERO][:k]
            return {("+" if values[i] > 0 else "-") + str(genes[i]) for i in indices}
        x, y = signed_top(a), signed_top(b)
        intersection = len(x & y)
        result.update({f"top{k}_signed_intersection": intersection,
                       f"top{k}_a_size": len(x), f"top{k}_b_size": len(y),
                       f"top{k}_fraction_of_smaller": intersection / min(len(x), len(y)) if x and y else None,
                       f"top{k}_jaccard": intersection / len(x | y) if x | y else None})
    return result


def parse_response(text, gene_set):
    pieces = text.split()
    up = [t[1:].upper() for t in pieces if t.startswith("+") and t[1:].upper() in gene_set]
    down = [t[1:].upper() for t in pieces if t.startswith("-") and t[1:].upper() in gene_set]
    pattern = re.compile(r"^[+-][A-Za-z0-9][A-Za-z0-9_.-]*$")
    invalid = [t for t in pieces if not pattern.fullmatch(t)]
    outside = [t for t in pieces if pattern.fullmatch(t) and t[1:].upper() not in gene_set]
    flags = dict(malformed_count=len(invalid), malformed_examples=invalid[:20],
                 outside_dataset_count=len(outside), outside_dataset_examples=outside[:20],
                 up_count=len(up), down_count=len(down), empty_residual_list=not up and not down,
                 repeated_same_sign_count=len(up) - len(set(up)) + len(down) - len(set(down)),
                 conflicting_genes=sorted(set(up) & set(down)))
    return up, down, flags


def exclusion_reasons(record, flags, numeric_ok, vocabulary_filtered=False):
    """Sensitivity changes exactly one criterion: vocabulary membership."""
    reasons = []
    if not record["completed_with_eos"]:
        reasons.append("token_cap" if record["hit_token_cap_without_eos"] else "no_end")
    if flags["conflicting_genes"]:
        reasons.append("direction_conflict")
    if flags["malformed_count"]:
        reasons.append("malformed_token")
    if flags["outside_dataset_count"] and not vocabulary_filtered:
        reasons.append("outside_dataset_vocabulary")
    if record.get("reconstruction_status") != "completed" or not numeric_ok:
        reasons.append("no_valid_numeric_reconstruction")
    return reasons


def job_id(profile, condition, seed, replay=False):
    return f"atorvastatin__p{profile}__{condition}__s{seed}" + ("__replay" if replay else "")


def verify_chemistry(conditions, require_rdkit):
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
    except ImportError:
        require(not require_rdkit, "RDKit is required for --require-chemistry")
        return {"fresh_rdkit_verification": False, "rdkit_version": None,
                "scope": "Archived identity fields checked for equality; fresh molecular parsing not run."}
    identities = []
    molecules = []
    for condition in conditions:
        mol = Chem.MolFromSmiles(condition["smiles"])
        require(mol is not None, "Unparseable archived SMILES")
        molecules.append(mol)
        identity = dict(canonical_isomeric_smiles=Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
                        inchikey=Chem.MolToInchiKey(mol), formula=rdMolDescriptors.CalcMolFormula(mol),
                        formal_charge=Chem.GetFormalCharge(mol), fragment_count=len(Chem.GetMolFrags(mol)),
                        atom_count=mol.GetNumAtoms(), bond_count=mol.GetNumBonds())
        require(identity == condition["identity"], "Fresh molecular identity differs from archive")
        identities.append(identity)
    require(all(x == identities[0] for x in identities), "SMILES are not exactly stereochemically equivalent")
    def indexed_connectivity(mol):
        return ([(a.GetAtomicNum(), a.GetFormalCharge(), str(a.GetChiralTag())) for a in mol.GetAtoms()],
                sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                        str(b.GetBondType())) for b in mol.GetBonds()))
    require(indexed_connectivity(molecules[0]) == indexed_connectivity(molecules[1]),
            "Canonical/Kekulé atom order or indexed molecular graph differs")
    return {"fresh_rdkit_verification": True, "rdkit_version": rdkit.__version__,
            "identity": identities[0], "all_four_equivalent_including_stereochemistry": True,
            "canonical_kekule_indexed_connectivity_equal": True,
            "scope": "Parsing and canonical isomeric serialization only; no desalting or neutralization."}


def write_csv(path, rows):
    if not rows:
        raise ValueError(f"Refusing an unexplained empty output: {path}")
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict)) else v
                             for k, v in row.items()})


def compare_deposited(rows, path, key_columns, metrics, stored_float32=False):
    with path.open(newline="", encoding="utf-8") as handle:
        deposited = list(csv.DictReader(handle))
    key = lambda row: tuple(str(row[k]) for k in key_columns)
    generated = {key(row): row for row in rows}
    require(len(generated) == len(rows) == len(deposited), f"Row count mismatch: {path.name}")
    require(set(generated) == {key(row) for row in deposited}, f"Row identity mismatch: {path.name}")
    maximum_error = 0.0
    for original in deposited:
        current = generated[key(original)]
        for metric in metrics:
            a, b = current[metric], original[metric]
            if a is None:
                require(b == "", f"Unexpected value in {path.name}:{metric}")
            elif isinstance(a, bool):
                require(str(a) == b, f"Boolean mismatch in {path.name}:{metric}")
            else:
                require(b != "", f"Missing value in {path.name}:{metric}")
                error = abs(float(a) - float(b))
                # markers.csv used NumPy float32's shortest round-trip decimal;
                # compare at its stored precision rather than treating decimal
                # serialization noise as a changed experimental observation.
                equal = (np.float32(a) == np.float32(b)) if stored_float32 else np.isclose(float(a), float(b), atol=1e-12, rtol=1e-10)
                require(equal,
                        f"Numeric source mismatch in {path.name}:{metric}: {a} versus {b}")
                maximum_error = max(maximum_error, error)
    return {"file": str(path.relative_to(ROOT)), "sha256": sha(path.read_bytes()),
            "rows": len(deposited), "maximum_absolute_difference": maximum_error,
            "comparison_precision": "exact float32 round trip" if stored_float32 else "float64 atol=1e-12 rtol=1e-10"}


def analyze(archive, destination, require_rdkit=False):
    archive = Path(archive)
    digest = sha(archive.read_bytes())
    require(digest == EXPECTED_ARCHIVE_SHA256, "Archive differs from the frozen publication source")
    vectors, raw, run_rows, prompts, sessions = {}, {}, [], {}, {}
    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None, "ZIP integrity failure")
        read = lambda name: json.loads(z.read(name))
        exp, lock = read("outputs/experiment.json"), read("outputs/protocol_lock.json")
        require(sha(z.read("outputs/experiment.json")) == lock["experiment_sha256"], "Experiment hash mismatch")
        for prefix, mapping in (("outputs/", exp["frozen_inputs_sha256"]), ("scripts/", lock["code_sha256"])):
            for name, checksum in mapping.items():
                require(sha(z.read(prefix + name)) == checksum, f"Frozen file mismatch: {name}")
        require(z.read("scripts/run_audit.py").decode().rstrip().splitlines() ==
                (ROOT / "run_audit_v3.py").read_text().rstrip().splitlines(), "Frozen runner changed")
        controls = read("outputs/controls.json")
        genes = np.asarray(controls["genes"])
        gene_set = set(genes)
        require(len(genes) == len(gene_set) == 19720, "Gene list differs from the frozen source")
        mean = read("outputs/mean_delta_global.json")
        delta = np.asarray([mean[g] for g in genes], dtype=np.float32)
        chemistry = read("outputs/chemistry_manifest.json")["drugs"]["atorvastatin"]
        by_condition = {x["condition_id"]: x for x in chemistry["conditions"]}
        forms = [by_condition[c] for c in CONDITIONS]
        require(len({x["smiles"] for x in forms}) == 4, "Expected four distinct molecular strings")
        for form in forms:
            require(form["identity"] == chemistry["reference_identity"], "Archived identity mismatch")
            require(sha(form["smiles"].encode()) == form["smiles_sha256"], "SMILES checksum mismatch")
        chemistry_facts = verify_chemistry(forms, require_rdkit)
        plan = read("outputs/atorvastatin_plan.json")
        expected = {(p, c, s) for p, c, s in itertools.product(range(3), CONDITIONS, SEEDS)}
        require(len(plan) == 37 and {(j["profile"], j["condition"], j["seed"]) for j in plan if not j["replay"]} == expected,
                "Not the complete frozen 36-run primary plan")
        require(sum(j["replay"] for j in plan) == 1, "Expected exactly one technical replay")
        old_inputs = ROOT.parent / "CellGemma_results/cloud/outputs"
        for name in ("controls.json", "mean_delta_global.json", "decoder_config.json"):
            require(read("outputs/" + name) == json.loads((old_inputs / name).read_bytes()),
                    f"Deposited original inputs differ: {name}")
        with gzip.open(ROOT.parent / "CellGemma_results/cloud/cloud_prompt_verification.json.gz", "rt") as handle:
            pinned = {(r["profile"], r["representation"]): r for r in json.load(handle) if r["compound"] == "atorvastatin"}
        for job in plan:
            jid = job_id(job["profile"], job["condition"], job["seed"], job["replay"])
            record = read("outputs/runs/" + jid + ".json")
            raw[jid] = record
            require(record["run_id"] == jid and all(record[k] == value for k, value in job.items()), "Run identity mismatch")
            require(record["model_revision"] == exp["model_revision"] and record["precision"] == "bfloat16", "Model/precision mismatch")
            require(record["cell_line"] == "A549" and record["dose_um"] == 1.0, "Cell line/dose mismatch")
            require(record["cell_id"] == controls["profiles"][job["profile"]]["cell_id"], "Cell profile mismatch")
            require(record["generation"] == exp["generation"], "Generation settings differ")
            require(record["smiles"] == by_condition[job["condition"]]["smiles"], "Actual run used different SMILES")
            require(record["chemical_identity"] == chemistry["reference_identity"], "Actual run identity field differs")
            require(record["protocol_sha256"] == sha(z.read("outputs/protocol_lock.json")), "Run protocol mismatch")
            session = read("outputs/sessions/" + record["session_id"] + ".json")
            sessions[record["session_id"]] = session
            require(session["gpu"] == "NVIDIA L4" and set(session["eos_token_ids"]) == {1, 106}, "Hardware/EOS differs")
            require(session["runner_sha256"] == lock["code_sha256"]["run_audit.py"], "Session runner differs")
            ids = record["generated_token_ids"]
            require(len(ids) == record["generated_token_count"], "Generated token count mismatch")
            require((ids[-1] in session["eos_token_ids"]) == record["completed_with_eos"], "Completion flag mismatch")
            prompt = z.read("outputs/prompts/" + jid + ".txt").decode()
            prompts[jid] = prompt
            require(sha(prompt.encode()) == record["prompt_sha256"], "Prompt checksum mismatch")
            original = pinned[(job["profile"], job["condition"])]
            require(original["prompt"] == prompt and original["input_ids"] == record["input_token_ids"], "Pinned prompt/token IDs mismatch")
            up, down, flags = parse_response(record["response_text"], gene_set)
            require(up == record["up"] and down == record["down"] and
                    all(record["qc"][k] == value for k, value in flags.items()), "Independent raw parsing disagrees")
            vector_path = "outputs/vectors/" + jid + ".npz"
            numeric_ok = False
            algebra_error = None
            if vector_path in z.namelist():
                blob = z.read(vector_path)
                require(sha(blob) == record["vectors_sha256"], "Saved vector checksum mismatch")
                with np.load(io.BytesIO(blob), allow_pickle=False) as arrays:
                    w = {k: arrays[k] for k in arrays.files}
                require(set(w) == {"control", "baseline", "predicted", "change", "residual", "change_dedup", "residual_dedup"}, "Unexpected saved vector fields")
                numeric_ok = all(a.shape == genes.shape and np.isfinite(a).all() for a in w.values())
                numeric_ok = bool(numeric_ok and np.min(w["predicted"]) >= -1e-5 and
                                  not any(record["qc"].get(k) for k in ("invalid_numeric_reconstruction", "invalid_dedup_sensitivity_reconstruction")))
                require(numeric_ok, "Nonfinite/invalid saved vector; stop instead of silently reclassifying")
                control = np.asarray(controls["profiles"][job["profile"]]["expression"], dtype=np.float32)
                require(np.array_equal(w["control"], control), "Saved control differs")
                require(np.array_equal(w["baseline"], np.maximum(0, control + delta)), "Saved baseline differs")
                comparisons = [(w["change"], w["predicted"].astype(np.float64) - control),
                               (w["residual"], w["predicted"].astype(np.float64) - w["baseline"]),
                               (w["change_dedup"], w["residual_dedup"].astype(np.float64) + w["baseline"] - control)]
                algebra_error = max(float(np.max(abs(a - b))) for a, b in comparisons)
                require(algebra_error < 2e-6, "Saved reconstruction algebra fails")
                vectors[jid] = w
            else:
                require(not record["completed_with_eos"], "Completed record missing saved decoder vectors")
            strict = exclusion_reasons(record, flags, numeric_ok)
            sensitivity = exclusion_reasons(record, flags, numeric_ok, vocabulary_filtered=True)
            require((not strict) == record["primary_eligible"], "Recomputed strict QC differs from deposited decision")
            row = dict(run_id=jid, profile=job["profile"], condition=job["condition"],
                       letter="ABCD"[CONDITIONS.index(job["condition"])], seed=job["seed"], replay=job["replay"],
                       cell_id=record["cell_id"], session_id=record["session_id"], created_utc=record["created_utc"],
                       generated_tokens=len(ids), completed_with_eos=record["completed_with_eos"],
                       hit_token_cap=record["hit_token_cap_without_eos"],
                       malformed_count=flags["malformed_count"], outside_dataset_count=flags["outside_dataset_count"],
                       outside_dataset_examples=flags["outside_dataset_examples"],
                       conflict_count=len(flags["conflicting_genes"]), conflicting_genes=flags["conflicting_genes"],
                       repeated_same_sign_count=flags["repeated_same_sign_count"],
                       numeric_reconstruction_valid=numeric_ok, saved_vector_algebra_max_abs_error=algebra_error,
                       strict_eligible=not strict, strict_exclusion_reasons=strict,
                       vocabulary_filtered_posthoc_eligible=not sensitivity,
                       vocabulary_filtered_posthoc_exclusion_reasons=sensitivity,
                       generation_seconds=record["generation_seconds"],
                       generation_minutes=record["generation_seconds"] / 60,
                       peak_memory_gib=record["peak_memory_allocated_gib"])
            run_rows.append(row)
    require(len(raw) == 37, "Duplicate or missing runs")
    primary = [r for r in run_rows if not r["replay"]]
    original_id = job_id(0, "reference_aromatic", 101)
    replay_id = original_id + "__replay"
    replay_ok = (prompts[original_id] == prompts[replay_id] and
                 raw[original_id]["generated_token_ids"] == raw[replay_id]["generated_token_ids"] and
                 all(np.array_equal(vectors[original_id][k], vectors[replay_id][k]) for k in vectors[original_id]))
    require(replay_ok, "Exact technical replay no longer matches")
    prior_archive = ROOT.parent / "followup/CellGemma_v2_pilot.zip"
    with zipfile.ZipFile(prior_archive) as z:
        prior_run = json.loads(z.read("outputs/runs/" + original_id + ".json"))
    prior_match = prior_run["generated_token_ids"] == raw[original_id]["generated_token_ids"]
    normalized_hashes = {}
    for p in range(3):
        normalized = []
        for c in CONDITIONS:
            jid = job_id(p, c, 101)
            source = by_condition[c]["smiles"]
            needle = "Drug SMILES: " + source + "\n"
            require(prompts[jid].count(needle) == 1, "SMILES field not unique in actual prompt")
            normalized.append(prompts[jid].replace(needle, "Drug SMILES: " + forms[0]["smiles"] + "\n"))
        require(len(set(normalized)) == 1 and normalized[0] == prompts[job_id(p, CONDITIONS[0], 101)],
                "Canonicalization would not produce identical per-profile prompts")
        normalized_hashes[str(p)] = sha(normalized[0].encode())
    qc, runtime, all_pairs, all_ratios, all_markers, correlations, gene_panels = {}, {}, [], [], [], {}, {}
    for policy in POLICIES:
        accepted = {r["run_id"] for r in primary if r[policy + "_eligible"]}
        eligible_rows = [r for r in primary if r["run_id"] in accepted]
        rejected_rows = [r for r in primary if r["run_id"] not in accepted]
        condition_rows = []
        for letter, condition, label in zip("ABCD", CONDITIONS, LABELS):
            group = [r for r in primary if r["condition"] == condition]
            condition_rows.append(dict(letter=letter, condition=condition, label=label, planned=len(group),
                                       eligible=sum(r["run_id"] in accepted for r in group),
                                       completed=sum(r["completed_with_eos"] for r in group),
                                       token_cap=sum(r["hit_token_cap"] for r in group),
                                       direction_conflict=sum(r["conflict_count"] > 0 for r in group),
                                       outside_dataset_vocabulary=sum(r["outside_dataset_count"] > 0 for r in group),
                                       malformed_tokens=sum(r["malformed_count"] > 0 for r in group),
                                       median_tokens=float(np.median([r["generated_tokens"] for r in group]))))
        qc[policy] = dict(primary_eligible=len(accepted), primary_total=len(primary), conditions=condition_rows,
                          eligible_run_ids=sorted(accepted), excluded_run_ids=sorted(r["run_id"] for r in rejected_rows))
        total_seconds = sum(r["generation_seconds"] for r in primary)
        eligible_seconds = sum(r["generation_seconds"] for r in eligible_rows)
        excluded_seconds = sum(r["generation_seconds"] for r in rejected_rows)
        runtime[policy] = dict(primary_total_seconds=total_seconds, primary_total_minutes=total_seconds / 60,
                               eligible_seconds=eligible_seconds, eligible_minutes=eligible_seconds / 60,
                               excluded_seconds=excluded_seconds, excluded_minutes=excluded_seconds / 60,
                               excluded_fraction=excluded_seconds / total_seconds,
                               excluded_percent=100 * excluded_seconds / total_seconds,
                               eligible_runs=len(accepted), excluded_runs=len(rejected_rows))
        pairs, ratios = [], []
        for profile in range(3):
            for vector in ("residual", "change", "residual_dedup", "change_dedup"):
                noise = []
                for condition in CONDITIONS:
                    same_input = condition == CONDITIONS[0]
                    values, strengths = [], []
                    combinations = itertools.combinations(SEEDS, 2) if same_input else zip(SEEDS, SEEDS)
                    for a, b in combinations:
                        left, right = job_id(profile, CONDITIONS[0], a), job_id(profile, condition, b)
                        if left not in accepted or right not in accepted:
                            continue
                        metrics = measures(vectors[left][vector], vectors[right][vector], genes)
                        pairs.append(dict(policy=policy, pair_kind="within_input" if same_input else "cross_smiles",
                                          profile=profile, condition=condition, seed_a=a, seed_b=b,
                                          run_a=left, run_b=right, vector=vector, **metrics))
                        values.append(metrics["rms_difference"])
                        strengths.append([rms(vectors[k][vector]) / rms(vectors[k]["baseline"] - vectors[k]["control"])
                                          for k in (left, right)])
                    if same_input:
                        noise = values
                        continue
                    noise_median = float(np.median(noise)) if len(noise) == 3 else None
                    alternative_median = float(np.median(values)) if len(values) == 3 else None
                    estimable = bool(replay_ok and noise_median is not None and noise_median > ZERO and alternative_median is not None)
                    ratio = alternative_median / noise_median if estimable else None
                    ratios.append(dict(policy=policy, profile=profile, condition=condition, vector=vector,
                                       canonical_pairs=len(noise), matched_pairs=len(values),
                                       canonical_median_rmsd=noise_median, alternative_median_rmsd=alternative_median,
                                       ratio=ratio, flag_gt2=ratio > 2 if estimable else None,
                                       both_weak=bool(max(np.median(strengths, axis=0)) <= .1) if estimable and vector.startswith("residual") else None))
        all_pairs.extend(pairs)
        all_ratios.extend(ratios)
        correlations[policy] = {}
        for pair_kind in ("within_input", "cross_smiles"):
            group = [r for r in pairs if r["pair_kind"] == pair_kind and r["vector"] in ("change", "residual")]
            result = {"n_pairs": len(group) // 2, "vectors": {}}
            for vector in ("change", "residual"):
                rows = [r for r in group if r["vector"] == vector]
                result["vectors"][vector] = {metric: {"median": float(np.median(values)) if values else None,
                                                      "values": values}
                                            for metric in ("pearson", "spearman", "cosine", "top100_jaccard")
                                            for values in [[r[metric] for r in rows if r[metric] is not None]]}
            correlations[policy][pair_kind] = result
        gene_panels[policy] = []
        for panel in ("cholesterol_context_only", "stress_context_only"):
            for gene in exp["fixed_panels"][panel]:
                index = int(np.flatnonzero(genes == gene)[0])
                values = []
                for r in eligible_rows:
                    w = vectors[r["run_id"]]
                    marker = dict(policy=policy, run_id=r["run_id"], profile=r["profile"], condition=r["condition"],
                                  seed=r["seed"], panel=panel, gene=gene, total_change=float(w["change"][index]),
                                  residual=float(w["residual"][index]), baseline_shift=float(w["baseline"][index] - w["control"][index]))
                    all_markers.append(marker)
                    values.append(marker)
                residuals = [x["residual"] for x in values]
                gene_panels[policy].append(dict(panel=panel, gene=gene, n_runs=len(values),
                                               nonzero_residual_runs=sum(abs(x) > ZERO for x in residuals),
                                               residual_min=min(residuals), residual_max=max(residuals),
                                               residual_median=float(np.median(residuals)),
                                               total_change_median=float(np.median([x["total_change"] for x in values]))))
    strict_pairs = [r for r in all_pairs if r["policy"] == "strict"]
    strict_ratios = [r for r in all_ratios if r["policy"] == "strict"]
    comparisons = [compare_deposited(strict_pairs, ROOT / "analysis/pairs.csv",
                                    ("profile", "condition", "seed_a", "seed_b", "vector"),
                                    ("rms_difference", "mean_absolute_difference", "pearson", "spearman", "cosine", "rms_a", "rms_b", "top100_jaccard")),
                   compare_deposited(strict_ratios, ROOT / "analysis/ratios.csv", ("profile", "condition", "vector"),
                                    ("canonical_pairs", "matched_pairs", "canonical_median_rmsd", "alternative_median_rmsd", "ratio", "flag_gt2", "both_weak")),
                   compare_deposited([r for r in all_markers if r["policy"] == "strict"], ROOT / "analysis/markers.csv",
                                    ("run_id", "gene"), ("total_change", "residual"), stored_float32=True)]
    expected_counts = {"strict": [7, 0, 7, 8], "vocabulary_filtered_posthoc": [7, 1, 7, 8]}
    for policy, counts in expected_counts.items():
        require([r["eligible"] for r in qc[policy]["conditions"]] == counts, "Publication counts differ: stop for review")
    gained = sorted(set(qc[POLICIES[1]]["eligible_run_ids"]) - set(qc[POLICIES[0]]["eligible_run_ids"]))
    require(gained == [job_id(1, "kekule", 101)], "Unexpected vocabulary-sensitivity gain")
    total_including_replay = sum(r["generation_seconds"] for r in run_rows)
    facts = {
        "schema_version": "cellgemma-publication-facts-v1",
        "provenance": {"archive": str(archive.relative_to(ROOT.parent)) if archive.is_relative_to(ROOT.parent) else str(archive),
                       "archive_sha256": digest, "protocol_lock_sha256": raw[original_id]["protocol_sha256"],
                       "frozen_runner_sha256": lock["code_sha256"]["run_audit.py"],
                       "model_id": exp["model_id"], "model_revision": exp["model_revision"],
                       "decoder_weights_sha256": sorted({s["decoder_weights_sha256"] for s in sessions.values()}),
                       "deposited_numeric_comparisons": comparisons,
                       "scope": "Independent raw-response QC and saved-vector reanalysis. No new inference, tokenizer decoding, or official decoder reconstruction."},
        "design": {"compound": "atorvastatin", "dose_um": 1.0, "drug_name_field": "Compound_X",
                   "cell_line": "A549", "decoder": "tahoe", "profiles": exp["profile_checks"],
                   "genes": len(genes), "seeds": list(SEEDS), "precision": "bfloat16", "gpu": "NVIDIA L4",
                   "generation": exp["generation"], "biological_treatment_validation": False,
                   "replicate_interpretation": "Three source cell profiles and three generation seeds; not independent treatment replicates."},
        "run_counts": {"primary_planned": 36, "primary_saved": 36, "technical_replays": 1, "total_saved": 37,
                       "strict_primary_eligible": len(qc["strict"]["eligible_run_ids"]),
                       "vocabulary_filtered_posthoc_primary_eligible": len(qc[POLICIES[1]]["eligible_run_ids"])},
        "representations": [dict(letter=l, condition=c, label=label, smiles=form["smiles"],
                                  smiles_sha256=form["smiles_sha256"], identity=form["identity"])
                            for l, c, label, form in zip("ABCD", CONDITIONS, LABELS, forms)],
        "chemistry": chemistry_facts,
        "qc": qc,
        "qc_definitions": {"strict": "Completed EOS; no malformed tokens, outside-dataset tokens or contradictory gene directions; completed finite numeric reconstruction including stored dedup sensitivity. Same-sign repeats allowed.",
                           "vocabulary_filtered_posthoc": "Post hoc vocabulary-only sensitivity: allow/drop outside-dataset gene symbols; retain strict completion, malformed-token, contradiction and numeric rules. This is not full official pipeline QC.",
                           "sensitivity_gained_run_ids": gained,
                           "sensitivity_ignored_tokens": raw[gained[0]]["qc"]["outside_dataset_examples"],
                           "reason_counts_overlap": True},
        "replay": {"original": original_id, "replay": replay_id, "identical_prompt": True,
                   "identical_generated_token_ids": True, "identical_all_seven_saved_vectors": True,
                   "generated_tokens": raw[original_id]["generated_token_count"],
                   "same_as_previous_v2_canonical_token_ids": prior_match,
                   "interpretation": "One technical replay verifies local repeatability, not robustness across seeds or biological validity."},
        "ratios": {policy: {"planned_contrasts": 9,
                            "estimable": sum(r["ratio"] is not None for r in all_ratios if r["policy"] == policy and r["vector"] == "residual"),
                            "contrasts": [r for r in all_ratios if r["policy"] == policy and r["vector"] == "residual"]}
                   for policy in POLICIES},
        "ratio_definition": "Median residual RMSD over three matched-seed alternative/reference pairs divided by median residual RMSD over all three canonical between-seed pairs, within one profile. Requires every pair, denominator >1e-8 and successful exact replay. Descriptive threshold >2, not a significance test.",
        "duplicate_token_sensitivity": {
            "strict_primary_runs_with_same_sign_repeats": sum(r["strict_eligible"] and r["repeated_same_sign_count"] > 0 for r in primary),
            "primary_decode_rule": "Frozen decoder retains the last assigned rank for a same-sign repeated gene.",
            "sensitivity_decode_rule": "Frozen saved sensitivity vectors retain first occurrences within each sign before decoding.",
            "strict_estimable_residual_dedup_contrasts": [r for r in all_ratios if r["policy"] == "strict" and r["vector"] == "residual_dedup" and r["ratio"] is not None],
            "interpretation": "Preserved planned duplicate-handling sensitivity, separate from the new post hoc vocabulary-filtering sensitivity."},
        "correlations": correlations,
        "correlation_interpretation": "Within-input means canonical representation at different seeds. Cross-SMILES means canonical versus alternative at matched seed/profile. Pairwise rows reuse runs and are not independent replicates. Descriptive post hoc summaries among eligible runs only.",
        "runtime": {**runtime, "technical_replay_seconds": raw[replay_id]["generation_seconds"],
                    "total_including_replay_seconds": total_including_replay,
                    "total_including_replay_minutes": total_including_replay / 60,
                    "maximum_peak_memory_gib": max(r["peak_memory_gib"] for r in run_rows),
                    "definition": "Sum of recorded generation durations, not total session wall time or billed GPU time. Primary allocation excludes the technical replay."},
        "gene_panel": gene_panels,
        "gene_panel_interpretation": "Residual zero means no decoded perturbation-specific correction beyond the dataset mean baseline; it does not mean absent expression or absent biological drug activity. No treated experimental reference was measured.",
        "normalization": {"four_strings_normalize_to_same_canonical_smiles": chemistry_facts.get("all_four_equivalent_including_stereochemistry"),
                          "identical_actual_prompts_after_normalization_for_all_three_profiles": True,
                          "normalized_prompt_sha256_by_profile": normalized_hashes,
                          "new_normalized_inference_executed": False,
                          "scope": "Input equality demonstration only; no measured improvement in biological accuracy."},
        "runs": run_rows,
        "analysis_environment": {"numpy": np.__version__, "rdkit": chemistry_facts.get("rdkit_version"),
                                 "rank_method": "One-based average ranks, implemented with NumPy"}
    }
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "publication_facts.json").write_text(json.dumps(facts, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    write_csv(destination / "publication_run_qc.csv", run_rows)
    write_csv(destination / "publication_pairs.csv", all_pairs)
    write_csv(destination / "publication_ratios.csv", all_ratios)
    write_csv(destination / "publication_gene_panel.csv", all_markers)
    write_csv(destination / "publication_gene_summary.csv", [dict(policy=p, **r) for p in POLICIES for r in gene_panels[p]])
    write_csv(destination / "publication_qc_summary.csv", [dict(policy=p, **r) for p in POLICIES for r in qc[p]["conditions"]])
    write_csv(destination / "publication_runtime.csv", [dict(policy=p, **runtime[p]) for p in POLICIES])
    print(json.dumps({"archive_sha256": digest, "primary_counts": facts["run_counts"],
                      "strict_eligible_by_condition": expected_counts["strict"],
                      "vocabulary_filtered_posthoc_by_condition": expected_counts[POLICIES[1]],
                      "ratios": [r["ratio"] for r in facts["ratios"]["strict"]["contrasts"] if r["ratio"] is not None],
                      "strict_excluded_generation_percent": runtime["strict"]["excluded_percent"],
                      "fresh_chemistry_verified": chemistry_facts["fresh_rdkit_verification"]}, indent=2))
    return facts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ROOT / "Atorvastatin_v3_37.zip")
    parser.add_argument("--output", type=Path, default=ROOT / "analysis")
    parser.add_argument("--require-chemistry", action="store_true", help="Require fresh RDKit graph and stereochemistry verification")
    args = parser.parse_args()
    analyze(args.archive, args.output, args.require_chemistry)
