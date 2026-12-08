"""Verify pilot slot provenance, input ordering, and raw token sequences."""
from pathlib import Path

import numpy as np


def scheduled_records(out, p):
    """Keep independently acquired pilot controls traceable to their untouched raw files."""
    plan = p.plan_jobs("confirm")
    by_id = {p.job_id(j):j for j in plan}
    found = {}
    for path in (out / "runs").glob("*.json"):
        if path.stem not in by_id:
            raise ValueError(f"Unscheduled prediction {path.stem}.")
        found[path.stem] = (out, path, by_id[path.stem], "original")
    first, replay, statin = p.plan_jobs("pilot")
    for name, slot, acquisition in (("replay",replay,first),("atorvastatin",statin,statin)):
        folder = out.parent / "diagnostics_v1" / name
        if not (folder / "diagnostic_scope.json").is_file():
            continue
        receipt = p.read_json(folder / "diagnostic_scope.json")
        assert receipt["planned_slot"] == slot and receipt["acquisition_job"] == acquisition
        assert receipt["source_reference"] == p.job_id(first) and receipt["version"] == 1
        assert receipt["diagnostic_script_sha256"] == p.digest_bytes((out.parent / "pilot_diagnostic_v1.py").read_bytes())
        assert receipt["runner_sha256"] == p.read_json(out/"protocol_lock.json")["code_sha256"]["run_audit.py"]
        for key in ("experiment.json","protocol_lock.json","runtime_lock.json","controls.json","chemistry_manifest.json",
                    "mean_delta_global.json","decoder_config.json"):
            assert (out/key).read_bytes() == (folder/key).read_bytes(), key
        p.verify_frozen_inputs(folder)
        p.verify_existing_results(folder, block_invalid=False)
        raw = folder / "runs" / (p.job_id(acquisition)+".json")
        if raw.is_file():
            assert p.job_id(slot) not in found
            found[p.job_id(slot)] = (folder,raw,acquisition,"isolated_pilot_"+name)
    return found


def compare_input(local, cloud_text, record, genes, inputs, tokenizer):
    """Both top lists must have the official rank values. Detect alternative order within exact ties."""
    cloud_ids = tokenizer(cloud_text, add_special_tokens=False)["input_ids"]
    assert cloud_ids == record["input_token_ids"]
    left = local["prompt"].splitlines()
    right = cloud_text.splitlines()
    assert len(left) == len(right)
    lookup = {name:i for i,name in enumerate(genes)}
    info = {"local_prompt_equal":local["prompt"] == cloud_text,
            "local_token_ids_equal":local["input_ids"] == cloud_ids,
            "cloud_saved_ids_equal_to_retokenization":True}
    lists = {"Source: ": "control", "Mean Global prediction: ": "baseline"}
    for a,b in zip(left,right):
        prefix = next((name for name in lists if a.startswith(name)), None)
        if prefix is None:
            assert a == b, "Non-ranking component of the official prompt changed."
            continue
        assert b.startswith(prefix)
        key = lists[prefix]
        x,y = a[len(prefix):].split(), b[len(prefix):].split()
        values = inputs[f"{key}_{record['profile']}"]
        expected = np.sort(values[values>0])[::-1][:1000]
        assert len(set(x)) == len(x) == len(y) == len(set(y)) == len(expected)
        for names in (x,y):
            np.testing.assert_array_equal(values[[lookup[g] for g in names]], expected)
        cutoff = float(expected[-1])
        assert all(float(values[lookup[g]]) == cutoff for g in set(x).symmetric_difference(y))
        info.update({key+"_different_rank_positions":sum(i!=j for i,j in zip(x,y)),
                     key+"_overlap_of_1000":len(set(x) & set(y)),key+"_cutoff":cutoff,
                     key+"_genes_at_cutoff":int(np.count_nonzero(values==cutoff))})
    assert "control_cutoff" in info and "baseline_cutoff" in info
    return info
