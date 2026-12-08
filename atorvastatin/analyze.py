"""Verify and reanalyze a v3 Colab checkpoint offline. Unrun slots remain explicit."""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import safetensors.torch
from transformers import AutoTokenizer

here=Path(__file__).resolve().parent
old=here.parent/"CellGemma_results"
sys.path.insert(0,str(old/"scripts"))
from paired_analysis import measures,write_table
from verify_preparation import original_workflow
from run_audit import CORE_CONDITIONS,SEEDS,PANELS,job_id,parse_response

def sha(b):
    return hashlib.sha256(b).hexdigest()

def rmagnitude(x):
    return float(np.sqrt(np.mean(np.asarray(x,dtype="float64")**2)))

def analyze(archive,dest):
    dest.mkdir(parents=True,exist_ok=True)
    evidence={}
    v={}
    qc=[]
    panel=[]
    duplicates=[]
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        read=lambda name:json.loads(z.read(name))
        exp=read("outputs/experiment.json")
        lock=read("outputs/protocol_lock.json")
        assert sha(z.read("outputs/experiment.json"))==lock["experiment_sha256"]
        for folder,files in [("outputs/",exp["frozen_inputs_sha256"]),("scripts/",lock["code_sha256"])]:
            for name,digest in files.items():
                assert sha(z.read(folder+name))==digest
        original_inputs = old / "cloud/outputs"
        for name in ("controls.json", "mean_delta_global.json", "decoder_config.json"):
            assert read("outputs/" + name) == json.loads((original_inputs/name).read_bytes())
        assert (here/"run_audit_v3.py").read_text(encoding="utf-8").rstrip().splitlines()==z.read("scripts/run_audit.py").decode().rstrip().splitlines()
        with gzip.open(old/"cloud/cloud_prompt_verification.json.gz") as f:
            pinned={(r["profile"],r["representation"]):r for r in json.load(f) if r["compound"]=="atorvastatin"}
        controls=read("outputs/controls.json")
        genes=np.asarray(controls["genes"])
        prior=read("outputs/mean_delta_global.json")
        delta=np.array([prior[g] for g in genes],dtype=np.float32)
        repo=old/"sources/hub/models--google--cellgemma-e4b/snapshots"/exp["model_revision"]
        tok=AutoTokenizer.from_pretrained(repo,local_files_only=True)
        google=original_workflow()
        decoder=google["ExpressionDecoder"](**read("outputs/decoder_config.json")).eval()
        weights=repo/"decoders/tahoe/model.safetensors"
        weight_digest=sha(weights.read_bytes())
        decoder.load_state_dict(safetensors.torch.load_file(weights))
        jobs=read("outputs/atorvastatin_plan.json")
        chem=read("outputs/chemistry_manifest.json")["drugs"]["atorvastatin"]
        conditions={r["condition_id"]:r for r in chem["conditions"]}
        original_chemistry = json.loads((original_inputs/"chemistry_manifest.json").read_bytes())["drugs"]["atorvastatin"]
        original_forms = {r["condition_id"]: r for r in original_chemistry["conditions"]}
        assert chem["reference_identity"] == original_chemistry["reference_identity"]
        for name in CORE_CONDITIONS:
            assert conditions[name]["smiles"] == original_forms[name]["smiles"]
        assert len(jobs)==len({job_id(j) for j in jobs})==37
        expected={(p,c,s) for p,c,s in itertools.product(range(3),CORE_CONDITIONS,SEEDS)}
        assert expected=={(j["profile"],j["condition"],j["seed"]) for j in jobs if not j["replay"]}
        assert all(j["drug"]=="atorvastatin" for j in jobs)
        tech=[j for j in jobs if j["replay"]]
        assert len(tech)==1 and (tech[0]["profile"],tech[0]["condition"],tech[0]["seed"])==(0,"reference_aromatic",101)
        for j in jobs:
            jid=job_id(j)
            fname="outputs/runs/"+jid+".json"
            row=dict(run_id=jid,**j,saved=False,eligible=False,terminal_id=None,tokens=None,reason="unrun",conflicts="",seconds=None,peak_gib=None,vector_max_error=None,response_rms=None,baseline_shift_rms=None)
            qc.append(row)
            if fname not in z.namelist():
                continue
            r=read(fname)
            session=read("outputs/sessions/"+r["session_id"]+".json")
            assert session["gpu"]=="NVIDIA L4" and r["precision"]=="bfloat16" and r["model_revision"]==exp["model_revision"]
            assert session["decoder_weights_sha256"]==weight_digest and set(session["eos_token_ids"])=={1,106}
            assert r["protocol_sha256"]==sha(z.read("outputs/protocol_lock.json"))
            assert r["generation"]==dict(max_new_tokens=12200,do_sample=True,temperature=.7,top_k=64,top_p=.95)
            assert all(r[k]==j[k] for k in j) and r["dose_um"]==1.0 and r["smiles"]==conditions[j["condition"]]["smiles"]
            assert r["cell_id"] == controls["profiles"][j["profile"]]["cell_id"]
            assert r["chemical_identity"] == conditions[j["condition"]]["identity"]
            ref=pinned[(j["profile"],j["condition"])]
            assert r["input_token_ids"]==ref["input_ids"] and z.read("outputs/prompts/"+jid+".txt").decode()==ref["prompt"]
            assert sha(ref["prompt"].encode())==r["prompt_sha256"]
            ids=r["generated_token_ids"]
            assert len(ids)==r["generated_token_count"] and tok.decode(ids,skip_special_tokens=True).strip()==r["response_text"]
            assert (ids[-1] in session["eos_token_ids"])==r["completed_with_eos"]
            up,down,flags=parse_response(r["response_text"],set(genes))
            assert up==r["up"] and down==r["down"] and all(r["qc"][k]==x for k,x in flags.items())
            evidence[jid]=r
            row.update(saved=True,eligible=r["primary_eligible"],tokens=len(ids),terminal_id=ids[-1],conflicts="|".join(flags["conflicting_genes"]),seconds=r["generation_seconds"],peak_gib=r["peak_memory_allocated_gib"])
            reasons=[]
            if not r["completed_with_eos"]: reasons.append("token_cap" if r["hit_token_cap_without_eos"] else "no_end")
            if flags["conflicting_genes"]: reasons.append("direction_conflict")
            if flags["malformed_count"] or flags["outside_dataset_count"]: reasons.append("token_parse")
            if any(r["qc"].get(k) for k in ("invalid_numeric_reconstruction","invalid_dedup_sensitivity_reconstruction")): reasons.append("numeric")
            assert row["eligible"]==bool(not reasons and r["reconstruction_status"]=="completed")
            row["reason"]="|".join(reasons) or "pass"
            vectorfile="outputs/vectors/"+jid+".npz"
            if not r["completed_with_eos"]: assert vectorfile not in z.namelist()
            if not row["eligible"]: continue
            blob=z.read(vectorfile)
            assert sha(blob)==r["vectors_sha256"]
            with np.load(io.BytesIO(blob),allow_pickle=False) as data:
                w={k:data[k] for k in data.files}
            control=np.asarray(controls["profiles"][j["profile"]]["expression"],dtype=np.float32)
            np.testing.assert_array_equal(w["control"],control)
            np.testing.assert_array_equal(w["baseline"],np.maximum(0,control+delta))
            predicted,change=google["reconstruct_expression"](r["response_text"],genes.tolist(),control,w["baseline"],decoder)
            dedup=" ".join(["+"+g for g in dict.fromkeys(up)]+["-"+g for g in dict.fromkeys(down)])
            dedup_pred,dedup_change=google["reconstruct_expression"](dedup,genes.tolist(),control,w["baseline"],decoder)
            err=0.
            for a,b in [(w["predicted"],predicted),(w["change"],change),(w["residual"],predicted.astype("float64")-w["baseline"]),
                        (w["change_dedup"],dedup_change),(w["residual_dedup"],dedup_pred.astype("float64")-w["baseline"])]:
                np.testing.assert_allclose(a,b,rtol=1e-5,atol=2e-6)
                err=max(err,float(np.max(abs(a-b))))
            assert all(a.shape==genes.shape and np.isfinite(a).all() for a in w.values())
            v[jid]=w
            row.update(vector_max_error=err,response_rms=rmagnitude(w["residual"]),baseline_shift_rms=rmagnitude(w["baseline"]-control))
            for kind in ("change","residual"):
                duplicates.append(dict(run_id=jid,vector=kind,duplicates=flags["repeated_same_sign_count"],**measures(w[kind],w[kind+"_dedup"],genes)))
            if not j["replay"]:
                for category,names in list(PANELS.items())[:2]:
                    for gene in names:
                        i=int(np.flatnonzero(genes==gene)[0])
                        panel.append(dict(run_id=jid,profile=j["profile"],condition=j["condition"],seed=j["seed"],panel=category,gene=gene,total_change=w["change"][i],residual=w["residual"][i]))
    write_table(dest/"coverage.csv",list(qc[0]),qc)
    write_table(dest/"markers.csv",list(panel[0]) if panel else ["run_id","profile","condition","seed","panel","gene","total_change","residual"],panel)
    if duplicates: write_table(dest/"duplicate_handling.csv",list(duplicates[0]),duplicates)
    original=job_id({**tech[0],"replay":False})
    replay=job_id(tech[0])
    replay_ok=original in v and replay in v and evidence[original]["generated_token_ids"]==evidence[replay]["generated_token_ids"] and all(np.array_equal(v[original][k],v[replay][k]) for k in v[original])
    pairs=[]
    ratios=[]
    for profile in range(3):
        for kind in ("residual","change","residual_dedup","change_dedup"):
            noise=[]
            for condition in CORE_CONDITIONS:
                within=condition=="reference_aromatic"
                matched=[]
                strengths=[]
                for a,b in (itertools.combinations(SEEDS,2) if within else zip(SEEDS,SEEDS)):
                    left=f"atorvastatin__p{profile}__reference_aromatic__s{a}"
                    right=f"atorvastatin__p{profile}__{condition}__s{b}"
                    if left not in v or right not in v: continue
                    metrics=measures(v[left][kind],v[right][kind],genes)
                    pairs.append(dict(profile=profile,condition=condition,seed_a=a,seed_b=b,run_a=left,run_b=right,vector=kind,**metrics))
                    matched.append(metrics["rms_difference"])
                    strengths.append([rmagnitude(v[key][kind])/rmagnitude(v[key]["baseline"]-v[key]["control"]) for key in (left,right)])
                if within:
                    noise=matched
                    continue
                med_noise=float(np.median(noise)) if len(noise)==3 else None
                med_alt=float(np.median(matched)) if len(matched)==3 else None
                valid=bool(replay_ok and med_noise is not None and med_noise>1e-8 and med_alt is not None)
                ratio=med_alt/med_noise if valid else None
                ratios.append(dict(profile=profile,condition=condition,vector=kind,canonical_pairs=len(noise),matched_pairs=len(matched),canonical_median_rmsd=med_noise,alternative_median_rmsd=med_alt,ratio=ratio,flag_gt2=ratio>2 if valid else None,both_weak=bool(max(np.median(strengths,axis=0))<=.1) if valid and kind.startswith("residual") else None))
    if pairs: write_table(dest/"pairs.csv",list(pairs[0]),pairs)
    matrix = []
    for profile in range(3):
        primary = [r for r in qc if r["profile"] == profile and r["eligible"] and not r["replay"]]
        for left, right in itertools.combinations_with_replacement(primary, 2):
            x = v[left["run_id"]]["residual"].astype(np.float64)
            y = v[right["run_id"]]["residual"].astype(np.float64)
            matrix.append(dict(profile=profile, run_a=left["run_id"], run_b=right["run_id"],
                               residual_rmsd=rmagnitude(x-y)))
    write_table(dest/"residual_matrix.csv", ["profile","run_a","run_b","residual_rmsd"], matrix)
    write_table(dest/"ratios.csv",list(ratios[0]),ratios)
    with zipfile.ZipFile(here.parent/"followup/CellGemma_v2_pilot.zip") as previous:
        prior_run=json.loads(previous.read("outputs/runs/"+original+".json"))
    summary=dict(saved=len(evidence),primary_saved=sum(r["saved"] and not r["replay"] for r in qc),primary_eligible=sum(r["eligible"] and not r["replay"] for r in qc),replay_pass=bool(replay_ok),previous_canonical_token_match=evidence[original]["generated_token_ids"]==prior_run["generated_token_ids"] if original in evidence else None,estimable=sum(r["vector"]=="residual" and r["ratio"] is not None for r in ratios),seconds=sum(r["generation_seconds"] for r in evidence.values()),max_peak_gib=max((r["peak_memory_allocated_gib"] for r in evidence.values()),default=None),archive_sha256=sha(archive.read_bytes()))
    (dest/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(summary)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("archive",type=Path)
    parser.add_argument("dest",type=Path)
    args=parser.parse_args()
    analyze(args.archive,args.dest)
