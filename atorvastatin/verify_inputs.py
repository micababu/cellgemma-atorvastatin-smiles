"""Verify the frozen atorvastatin inputs and quantify changes in input tokens."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
from rdkit import Chem
from transformers import AutoTokenizer

root=Path(__file__).resolve().parent
old=root.parent/"CellGemma_results"
out=old/"cloud/outputs"
exp=json.loads((out/"experiment.json").read_bytes())
chem=json.loads((out/"chemistry_manifest.json").read_bytes())["drugs"]["atorvastatin"]
frozen=[r for r in json.load(gzip.open(old/"cloud/cloud_prompt_verification.json.gz")) if r["compound"]=="atorvastatin"]
source=old/"sources/hub/models--google--cellgemma-e4b/snapshots"/exp["model_revision"]
tokenizer=AutoTokenizer.from_pretrained(source,local_files_only=True)
smiles={c["condition_id"]:c["smiles"] for c in chem["conditions"]}
canon=smiles["reference_aromatic"]
rows=[]
for profile in range(3):
    p=[r for r in frozen if r["profile"]==profile]
    ref=next(r for r in p if r["representation"]=="reference_aromatic")
    for r in p:
        cond=r["representation"]
        structure=Chem.MolFromSmiles(smiles[cond])
        assert Chem.MolToSmiles(structure,canonical=True,isomericSmiles=True)==canon
        assert r["prompt"].count(smiles[cond])==1
        assert r["prompt"].replace(smiles[cond],canon)==ref["prompt"]
        ids=tokenizer(r["prompt"],add_special_tokens=False)["input_ids"]
        assert ids==r["input_ids"]
        rows.append(dict(profile=profile,representation=cond,input_tokens=len(ids),difference_from_canonical_tokens=len(ids)-len(ref["input_ids"]),
                         atom_count=structure.GetNumAtoms(),full_inchikey=Chem.MolToInchiKey(structure),
                         canonicalized_prompt_sha256=hashlib.sha256(ref["prompt"].encode()).hexdigest(),
                         prompt_sha256=hashlib.sha256(r["prompt"].encode()).hexdigest()))
assert len(rows)==len({r["prompt_sha256"] for r in rows})==12
assert len({r["canonicalized_prompt_sha256"] for r in rows})==3 and len({r["full_inchikey"] for r in rows})==1
with (root/"input_verification.csv").open("w",newline="",encoding="utf-8") as file:
    w=csv.DictWriter(file,fieldnames=rows[0])
    w.writeheader()
    w.writerows(rows)
print("Verified 12 frozen prompts, 3 after canonicalization; token counts",min(r["input_tokens"] for r in rows),max(r["input_tokens"] for r in rows))
