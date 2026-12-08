"""Reanalyse saved predictions offline, retaining partial coverage and independent QC."""
from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata
from record_checks import compare_input, scheduled_records

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "package/scripts"))
import run_audit as p


def reviewed_runner(out):
    """Use the cloud's exact frozen script bytes, including notebook newline conventions."""
    out = Path(out).resolve()
    expected = p.read_json(out / "protocol_lock.json")["code_sha256"]
    reviewed = ROOT / "package/scripts"
    if all(p.digest_bytes((reviewed / name).read_bytes()) == sha for name, sha in expected.items()):
        return p
    scripts = out.parent / "scripts"
    if set(expected) != {"chemistry.py", "run_audit.py"}:
        raise ValueError("Unexpected frozen code manifest.")
    for name, sha in expected.items():
        actual = (scripts / name).read_bytes()
        original = (reviewed / name).read_bytes()
        if p.digest_bytes(actual) != sha or actual.replace(b"\r\n", b"\n").rstrip(b"\n") != original.replace(b"\r\n", b"\n").rstrip(b"\n"):
            raise ValueError(f"{name} differs from either the locked or the reviewed source.")
    spec = importlib.util.spec_from_file_location("frozen_cellgemma_run_audit", scripts / "run_audit.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_table(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def overlaps(x, y, genes, k):
    # Fixed order for tied magnitudes: gene symbol ascending. Exclude numerical zeros.
    def top(vec):
        order = np.lexsort((genes, -abs(vec)))
        return {("+" if vec[i] > 0 else "-") + genes[i] for i in order[abs(vec[order]) > 1e-8][:k]}
    a, b = top(x), top(y)
    return {f"top{k}_signed_intersection": len(a & b), f"top{k}_a_size": len(a), f"top{k}_b_size": len(b),
            f"top{k}_fraction_of_smaller": len(a & b)/min(len(a),len(b)) if a and b else None,
            f"top{k}_jaccard": p.jaccard(a,b)}


def measures(x, y, genes):
    x, y = x.astype("float64"), y.astype("float64")
    values = dict(rms_difference=p.rmse(x,y), mean_absolute_difference=float(np.mean(abs(x-y))),
                  pearson=p.corr(x,y), spearman=p.corr(rankdata(x),rankdata(y)), cosine=p.cosine(x,y),
                  rms_a=float(np.sqrt(np.mean(x*x))), rms_b=float(np.sqrt(np.mean(y*y))))
    for k in (25,50,100):
        values.update(overlaps(x,y,genes,k))
    return values


def analyze(out):
    out = Path(out)
    p = reviewed_runner(out)
    p.verify_frozen_inputs(out)
    p.verify_existing_results(out,block_invalid=False)
    dest = out / "analysis"
    dest.mkdir(exist_ok=True)
    controls = p.read_json(out/"controls.json")
    genes = np.array(controls["genes"])
    with gzip.open(ROOT / "qc/prepared_prompts.json.gz", "rt", encoding="utf-8") as file:
        local_prompts = {(x["compound"], x["profile"], x["representation"]): x for x in json.load(file)}
    with np.load(ROOT / "qc/source_and_baseline.npz", allow_pickle=False) as archive:
        local_inputs = {k:archive[k] for k in archive.files}
    np.testing.assert_array_equal(genes, local_inputs["genes"])
    means = p.read_json(out/"mean_delta_global.json")
    prior = np.array([means[g] for g in genes], dtype=np.float32)
    for i,profile in enumerate(controls["profiles"]):
        x = np.asarray(profile["expression"],dtype=np.float32)
        np.testing.assert_array_equal(x,local_inputs[f"control_{i}"])
        np.testing.assert_array_equal(np.maximum(0.,x+prior),local_inputs[f"baseline_{i}"])
    chem = p.read_json(out/"chemistry_manifest.json")
    plan = p.plan_jobs("confirm")
    paths = scheduled_records(out,p)
    tokenizer = None
    if paths:
        from transformers import AutoTokenizer
        snapshot = ROOT / "sources/hub/models--google--cellgemma-e4b/snapshots" / p.MODEL_REVISION
        tokenizer = AutoTokenizer.from_pretrained(snapshot, local_files_only=True)
    input_checks = []
    records, vectors, coverage, markers = {}, {}, [], []
    panel_idx = {g:int(np.flatnonzero(genes==g)[0]) for panel in p.PANELS.values() for g in panel if g in genes}
    for job in plan:
        rid = p.job_id(job)
        row = dict(run_id=rid, **job, status="not_run", eligible=False, stop_reason="", seconds=None,
                   peak_gib=None, response_rms=None, mean_shift_rms=None, source="", raw_record="",tokens=None,
                   last_token_id=None, up_count=None, down_count=None, same_sign_repeats=None, conflicting_genes="")
        if rid in paths:
            folder,path,actual_job,origin = paths[rid]
            r = p.read_json(path)
            session = p.read_json(folder/"sessions"/(r["session_id"]+".json"))
            conditions = p.condition_map(chem,r["drug"])
            assert all(actual_job[k] == r[k] for k in actual_job)
            assert r["model_revision"] == p.MODEL_REVISION and r["precision"] == "bfloat16"
            assert r["cell_id"] == controls["profiles"][job["profile"]]["cell_id"]
            assert r["smiles"] == conditions[r["condition"]]["smiles"]
            assert r["chemical_identity"] == conditions[r["condition"]]["identity"]
            assert r["generated_token_count"] == len(r["generated_token_ids"])
            assert r["input_tokens"] == len(r["input_token_ids"])
            prompt = (folder/"prompts"/(r["run_id"]+".txt")).read_text(encoding="utf-8")
            assert p.digest_bytes(prompt.encode()) == r["prompt_sha256"]
            verified = local_prompts[(job["drug"], job["profile"], job["condition"])]
            input_checks.append(dict(run_id=rid,**compare_input(verified,prompt,r,genes,local_inputs,tokenizer)))
            assert tokenizer.decode(r["generated_token_ids"], skip_special_tokens=True).strip() == r["response_text"]
            eos = bool(r["generated_token_ids"] and r["generated_token_ids"][-1] in session["eos_token_ids"])
            assert eos == r["completed_with_eos"]
            reason = f"terminal_id_{r['last_token_id']}" if eos else ("token_cap" if r["hit_token_cap_without_eos"] else "other_incomplete")
            row.update(status="complete" if r["primary_eligible"] else "failed_qc", eligible=r["primary_eligible"],
                       stop_reason=reason, seconds=r["generation_seconds"], peak_gib=r["peak_memory_allocated_gib"],
                       response_rms=r.get("rms_residual"), mean_shift_rms=r.get("rms_mean_shift"),source=origin,
                       raw_record=path.relative_to(out.parent).as_posix(),tokens=r["generated_token_count"],last_token_id=r["last_token_id"],
                       up_count=len(r["up"]),down_count=len(r["down"]),same_sign_repeats=r["qc"]["repeated_same_sign_count"],
                       conflicting_genes="|".join(r["qc"]["conflicting_genes"]))
            records[rid] = r
            if r["primary_eligible"]:
                f = folder/"vectors"/(r["run_id"]+".npz")
                assert eos and p.digest_bytes(f.read_bytes()) == r["vectors_sha256"]
                with np.load(f, allow_pickle=False) as z:
                    v = {k:z[k] for k in z.files}
                assert all(a.shape == genes.shape and np.isfinite(a).all() for a in v.values())
                for key in ("control", "baseline"):
                    np.testing.assert_array_equal(v[key], local_inputs[f"{key}_{job['profile']}"])
                np.testing.assert_array_equal(v["predicted"],v["baseline"]+v["residual"])
                np.testing.assert_array_equal(v["change"],v["predicted"]-v["control"])
                vectors[rid] = v
                if r["drug"] == "atorvastatin" and not r["replay"]:
                    for panel, names in list(p.PANELS.items())[:2]:
                        for g in names:
                            i = panel_idx[g]
                            markers.append(dict(run_id=rid,profile=r["profile"],representation=r["condition"],seed=r["seed"],gene=g,
                                                panel=panel,control=v["control"][i],baseline=v["baseline"][i],predicted=v["predicted"][i],
                                                total_change=v["change"][i],residual=v["residual"][i]))
        coverage.append(row)
    write_table(dest/"coverage.csv",list(coverage[0]),coverage)
    if input_checks:
        write_table(dest/"cloud_input_verification.csv",list(input_checks[0]),input_checks)
    write_table(dest/"atorvastatin_markers.csv",["run_id","profile","representation","seed","gene","panel","control","baseline",
                "predicted","total_change","residual"],markers)
    a,b = (p.job_id(j) for j in p.plan_jobs("pilot")[:2])
    replay = None
    replay_pass = False
    if a in records and b in records:
        left, right = records[a], records[b]
        replay = dict(identical_prompt=left["prompt_sha256"]==right["prompt_sha256"],
                      identical_inputs=left["input_token_ids"]==right["input_token_ids"],
                      identical_generated_tokens=left["generated_token_ids"]==right["generated_token_ids"],
                      original_complete=left["completed_with_eos"],replay_complete=right["completed_with_eos"],
                      original_tokens=left["generated_token_count"], replay_tokens=right["generated_token_count"])
        replay_pass = bool(a in vectors and b in vectors and replay["identical_prompt"] and replay["identical_generated_tokens"]
                           and records[a]["input_token_ids"] == records[b]["input_token_ids"]
                           and all(np.array_equal(vectors[a][k],vectors[b][k]) for k in vectors[a]))
        replay["complete_expression_replay_verified"] = replay_pass if a in vectors and b in vectors else None
        p.write_json(dest/"technical_replay.json",replay)
    pairs, ratios = [], []
    keys = ["drug","profile","condition","comparison","seed_a","seed_b","run_a","run_b","vector"]
    value_fields = ["rms_difference","mean_absolute_difference","pearson","spearman","cosine","rms_a","rms_b"]
    for k in (25,50,100):
        value_fields += [f"top{k}_{name}" for name in ("signed_intersection","a_size","b_size","fraction_of_smaller","jaccard")]
    for drug,profile in itertools.product(p.DOSES,range(3)):
        by_condition = {c:{s:p.job_id(dict(drug=drug,profile=profile,condition=c,seed=s,replay=False)) for s in p.SEEDS}
                        for c in p.CORE_CONDITIONS}
        refs=by_condition["reference_aromatic"]
        for cond in p.CORE_CONDITIONS:
            within = cond == "reference_aromatic"
            seed_pairs = itertools.combinations(p.SEEDS,2) if within else zip(p.SEEDS,p.SEEDS)
            for sa,sb in seed_pairs:
                a,b=refs[sa],by_condition[cond][sb]
                if a not in vectors or b not in vectors:
                    continue
                for label in ("residual","change","residual_dedup","change_dedup"):
                    pairs.append(dict(drug=drug,profile=profile,condition=cond,comparison="canonical_repeat" if within else "matched_seed",
                                      seed_a=sa,seed_b=sb,run_a=a,run_b=b,vector=label,**measures(vectors[a][label],vectors[b][label],genes)))
        for cond,kind in itertools.product(p.CORE_CONDITIONS[1:],("residual","residual_dedup")):
            relevant=[r for r in pairs if r["drug"]==drug and r["profile"]==profile and r["vector"]==kind]
            ref=[r for r in relevant if r["condition"]=="reference_aromatic"]
            alt=[r for r in relevant if r["condition"]==cond]
            ready=len(ref)==3 and len(alt)==3 and replay_pass
            noise=float(np.median([r["rms_difference"] for r in ref])) if len(ref)==3 else None
            cross=float(np.median([r["rms_difference"] for r in alt])) if len(alt)==3 else None
            ratio=cross/noise if ready and noise>1e-8 else None
            relative_strength=[]
            if ready:
                for key in ("run_a","run_b"):
                    strengths=[]
                    for pair in alt:
                        v=vectors[pair[key]]
                        baseline_shift=float(np.sqrt(np.mean((v["baseline"].astype("float64")-v["control"])**2)))
                        if baseline_shift>1e-8:
                            strengths.append(float(np.sqrt(np.mean(v[kind].astype("float64")**2)))/baseline_shift)
                    relative_strength.append(float(np.median(strengths)) if len(strengths)==3 else None)
            else:
                relative_strength=[None,None]
            ratios.append(dict(drug=drug,profile=profile,condition=cond,vector=kind,reference_pairs=len(ref),matched_pairs=len(alt),
                               replay_pass=replay_pass,median_sampling_rmse=noise,median_representation_rmse=cross,distance_ratio=ratio,
                               exploratory_flag_gt2=ratio>2 if ratio is not None else None,
                               reference_residual_to_mean_shift=relative_strength[0],alternative_residual_to_mean_shift=relative_strength[1],
                               both_below_tenth_of_mean_shift=(max(relative_strength)<=0.1) if None not in relative_strength else None,
                               qc="incomplete_or_replay_pending" if not ready else "undefined_denominator" if ratio is None else "evaluable"))
    write_table(dest/"paired_metrics.csv",keys+value_fields,pairs)
    write_table(dest/"residual_ratios.csv",list(ratios[0]),ratios)
    stats=dict(planned=len(plan),saved=len(records),eligible=len(vectors),exact_replay_verified=replay["complete_expression_replay_verified"] if replay else None,
               technical_replay_tokens_identical=replay["identical_generated_tokens"] if replay else None,
               complete_primary_contrasts=sum(r["qc"]=="evaluable" and r["vector"]=="residual" for r in ratios),
               generation_seconds=sum(r["generation_seconds"] for r in records.values()) if records else None)
    p.write_json(dest/"coverage_summary.json",stats)
    print(json.dumps(stats))
    return stats


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outputs",nargs="?",type=Path,default=ROOT/"outputs")
    analyze(parser.parse_args().outputs)
