"""Recompute the community summaries and molecular identity checks from the stored records."""
from __future__ import annotations

import csv
import hashlib
import json
import statistics
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "package/scripts"))
import chemistry
import run_audit as protocol


def signed(r):
    return {"+" + g for g in r["top_residual_up"]} | {"-" + g for g in r["top_residual_down"]}


def read(name):
    return json.loads((ROOT / "sources/community/results" / name).read_bytes())


def evidence():
    a = read("exp7a_name_vs_smiles_results.json")
    b = read("exp7b_k562_4bit_vs_bf16_results.json")
    e = read("exp8_sar_smiles_results.json")
    bf = read("exp6b_crispr_hdac_results.json")
    result = {}
    for label, rows in (("7A", a["runs"]), ("7B", b["runs_4bit"]), ("8", e["runs"])):
        result[label] = {"n": len(rows), "tokens": dict(Counter(r["tokens_generated"] for r in rows)),
                         "saved_stop_reasons": sum(any(k in r for k in ("stop_reason", "completed_with_eos", "last_token_id",
                                                                         "generated_token_ids")) for r in rows)}
    comps = []
    for label, data in (("7A", a), ("8", e)):
        for cond, summary in data["summary"].items():
            subset = [r for r in data["runs"] if r["cond_id"] == cond]
            avg = round(statistics.mean(r["composite_score"] for r in subset), 5)
            assert avg == summary["composite_mean"]
            comps.append({"community_experiment": label, "condition": cond, "profiles": len(subset),
                          "mean_weighted_marker_score": avg,
                          "sd_weighted_marker_score": round(statistics.stdev(r["composite_score"] for r in subset), 5)})
    protocol.write_csv(ROOT / "sources/community_recomputed_scores.csv", comps)
    inherited = {(r["cell_idx"], r["cond_id"]): r for r in a["runs"]}
    lookup = {(r["cell_idx"], r["cond_id"]): r for r in e["runs"]}
    pairs = []
    for cell in e["cells"]:
        ref = lookup[cell, "pano_smiles_only"]
        alt = lookup[cell, "noncanonical_same"]
        eth = lookup[cell, "null_ood"]
        for row in (ref, eth):
            assert all(row[k] == v for k, v in inherited[cell, row["cond_id"]].items())
        assert chemistry.molecular_identity(ref["smiles"]) == chemistry.molecular_identity(alt["smiles"])
        jac = len(signed(ref) & signed(alt)) / len(signed(ref) | signed(alt))
        assert round(jac, 4) == alt["jaccard_vs_canonical_pano"]
        pairs.append({"community_profile": cell, "canonical_score": ref["composite_score"], "reordered_score": alt["composite_score"],
                      "ethanol_score": eth["composite_score"], "canonical_reordered_signed_list_jaccard": jac,
                      "ethanol_reordered_same_ranked_lists": (eth["top_residual_up"], eth["top_residual_down"]) ==
                                                           (alt["top_residual_up"], alt["top_residual_down"]),
                      "ethanol_reordered_jaccard": len(signed(eth) & signed(alt)) / len(signed(eth) | signed(alt))})
    protocol.write_csv(ROOT / "sources/community_exp8_paired.csv", pairs)
    result["8"].update(imported_records=6, new_records=12, full_graphs_match=True,
                       mean_jaccard_vs_canonical=statistics.mean(r["canonical_reordered_signed_list_jaccard"] for r in pairs),
                       identical_ranked_lists_vs_ethanol=sum(r["ethanol_reordered_same_ranked_lists"] for r in pairs))
    idx = {(r["cond_id"], r["cell_idx"]): r for r in bf["runs"]}
    cells = [(r, idx[r["cond_id"], r["cell_idx"]]) for r in b["runs_4bit"]]
    points = []
    for condition in b["summary_4bit"]:
        for gene in b["summary_4bit"][condition]["gene_means"]:
            group = [(x["tracked_genes"][gene], y["tracked_genes"][gene]) for x, y in cells if x["cond_id"] == condition]
            points.append([round(statistics.mean(col), 4) for col in zip(*group)])
    xx, yy = np.array(points).T
    result["7B"].update(n_marker_condition_means=len(xx), pearson=round(float(np.corrcoef(xx, yy)[0, 1]), 4),
                        mae=round(float(np.mean(abs(xx-yy))), 5),
                        mean_signed_list_jaccard=round(statistics.mean(round(len(signed(x)&signed(y)) / len(signed(x)|signed(y)), 4)
                                                                       for x, y in cells), 4))
    for key, name in (("pearson", "pearson_r"), ("mae", "mae"), ("mean_signed_list_jaccard", "mean_top25_jaccard")):
        assert result["7B"][key] == b["parity_metrics"][name]
    protocol.write_json(ROOT / "sources/community_verification.json", result)
    return result


def identity():
    local = protocol.read_json(ROOT / "outputs/chemistry_manifest.json")
    previous = protocol.read_json(ROOT / "package/data/preparation_checks/manifest.json")
    rows = []
    for drug, block in local["drugs"].items():
        pub = protocol.read_json(ROOT / f"sources/pubchem/{drug}.json")["PropertyTable"]["Properties"][0]
        assert pub["CID"] == block["source"]["pubchem_cid"]
        assert pub["SMILES"] == block["source"]["smiles"]
        ref = chemistry.parse_molecule(pub["SMILES"])
        for c in block["conditions"]:
            if c["condition_id"] not in protocol.CORE_CONDITIONS:
                continue
            mol = chemistry.parse_molecule(c["smiles"])
            same_graph = (mol.HasSubstructMatch(ref, useChirality=True) and ref.HasSubstructMatch(mol, useChirality=True))
            stereo = [str(x.descriptor) for x in Chem.FindPotentialStereo(mol)]
            Chem.AssignStereochemistry(mol, force=True, cleanIt=True)
            centers = sorted(label for _, label in Chem.FindMolChiralCenters(mol, includeUnassigned=True))
            bond_stereo = sorted(str(b.GetStereo()) for b in mol.GetBonds() if b.GetStereo() != Chem.BondStereo.STEREONONE)
            item = c["identity"]
            prev = next(v for v in previous["drugs"][drug]["conditions"] if v["condition_id"] == c["condition_id"])
            assert prev["smiles"] == c["smiles"]
            assert same_graph and all(c["identity_checks"].values()) and c["eligible"] and c["normalizes_to_reference"]
            assert item["inchikey"] == pub["InChIKey"] and item["formula"] == pub["MolecularFormula"] and item["formal_charge"] == pub["Charge"]
            assert (centers, bond_stereo) == ((["R", "R"], []) if drug == "atorvastatin" else ([], ["STEREOE"]))
            rows.append(dict(compound=drug, pubchem_cid=pub["CID"], representation=c["condition_id"], smiles=c["smiles"], **item,
                             atom_CIP="/".join(centers), double_bond_stereo="/".join(bond_stereo), specified_stereoelements=len(stereo),
                             exact_graph_and_stereo=same_graph, normalized_to_reference=c["normalizes_to_reference"],
                             fixed_kekule_traversal=c.get("atom_traversal_preserved"), matches_supplied_string=True))
    protocol.write_csv(ROOT / "qc/chemical_identity.csv", rows)
    assert len(rows) == 8
    return rows


if __name__ == "__main__":
    print(json.dumps(evidence(), indent=2))
    print(f"{len(identity())} frozen core structures passed identity and stereochemistry checks.")
