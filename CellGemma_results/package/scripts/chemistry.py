#!/usr/bin/env python3
"""Prepare chemically equivalent, auditable CellGemma SMILES conditions.

This module does not download data, load a model or standardize chemical forms.
It requires RDKit with InChI support. Every admitted representation must retain
the exact parent graph, stereochemistry, charge, formula and component count.

Example:
    python scripts/chemistry.py --output-dir data/chemistry_manifest

Optional Tahoe JSON: {"atorvastatin": {"smiles": "...", "source_url": "...",
"dataset_revision": "..."}}. A plain SMILES string is also accepted per drug.
Mismatches are recorded as excluded, never silently repaired.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

from rdkit import Chem, rdBase
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[1]
SOURCE_PATH = ROOT / "data" / "compound_sources.json"
DEFAULT_SEED = 20261207
IDENTITY_FIELDS = (
    "canonical_isomeric_smiles", "inchikey", "formula", "formal_charge",
    "fragment_count", "atom_count", "bond_count",
)
SMILES_TOKEN = re.compile(
    r"\[[^\]]+\]|Br|Cl|se|as|%\(\d+\)|%\d{2}|[A-Za-z*]|\d|[-=#$:/\\().]"
)
ATOM_TOKEN = re.compile(r"^(?:\[[^\]]+\]|Br|Cl|se|as|[A-Za-z*])$")
RING_TOKEN = re.compile(r"^(?:\d|%\d{2}|%\(\d+\))$")


def load_sources() -> dict[str, Any]:
    return json.loads(SOURCE_PATH.read_text(encoding="utf-8"))


def parse_molecule(smiles: str) -> Chem.Mol:
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a nonempty string")
    # Do not let RDKit accept a trailing molecule name as part of this input.
    params = Chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None:
        raise ValueError("RDKit could not parse the complete SMILES string")
    if any(atom.GetAtomMapNum() for atom in mol.GetAtoms()):
        raise ValueError("Atom-mapped inputs are outside this representation audit")
    if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        raise ValueError("Query/wildcard atoms are outside this representation audit")
    return mol


def molecular_identity(smiles: str) -> dict[str, Any]:
    mol = parse_molecule(smiles)
    key = Chem.MolToInchiKey(mol)
    if not key:
        raise ValueError("RDKit InChI support did not produce an InChIKey")
    return {
        "canonical_isomeric_smiles": Chem.MolToSmiles(
            mol, canonical=True, isomericSmiles=True, kekuleSmiles=False
        ),
        "inchikey": key,
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "formal_charge": Chem.GetFormalCharge(mol),
        "fragment_count": len(Chem.GetMolFrags(mol)),
        "atom_count": mol.GetNumAtoms(),
        "bond_count": mol.GetNumBonds(),
    }


def compare_identity(candidate: Mapping[str, Any], reference: Mapping[str, Any]) -> dict[str, bool]:
    return {field: candidate[field] == reference[field] for field in IDENTITY_FIELDS}


def fixed_traversal_kekule(reference_aromatic: str) -> tuple[str, dict[str, Any]]:
    """Change aromatic notation while preserving the original atom traversal.

    RDKit's usual kekuleSmiles writer can change its traversal even when
    canonical=False. We instead take its Kekule bond assignment and insert it
    into the existing, valid canonical SMILES traversal. The result is parsed
    afresh and checked both by full identity and indexed atom/bond topology.
    This deliberately narrow serializer rejects unsupported SMILES syntax.
    """
    original = parse_molecule(reference_aromatic)
    kek = Chem.Mol(original)
    Chem.Kekulize(kek, clearAromaticFlags=True)
    tokens = SMILES_TOKEN.findall(reference_aromatic)
    if "".join(tokens) != reference_aromatic:
        raise ValueError("Unsupported syntax in the fixed-traversal serializer")
    out: list[str] = []
    branch_stack: list[int] = []
    rings: dict[str, tuple[int, int, str]] = {}
    current: int | None = None
    pending = ""
    next_atom = 0

    def aromatic_bond_symbol(a: int, b: int, explicit: str) -> str:
        bond = original.GetBondBetweenAtoms(a, b)
        if bond is None:
            raise ValueError("The SMILES traversal refers to a missing bond")
        if not bond.GetIsAromatic():
            return explicit
        kbond = kek.GetBondBetweenAtoms(a, b)
        if kbond.GetBondType() == Chem.BondType.DOUBLE:
            return "="
        if kbond.GetBondType() == Chem.BondType.SINGLE:
            return "-" if explicit else ""
        raise ValueError("Unexpected Kekule bond type")

    for token in tokens:
        if ATOM_TOKEN.fullmatch(token):
            idx = next_atom
            next_atom += 1
            if current is not None:
                out.append(aromatic_bond_symbol(current, idx, pending))
            elif pending:
                raise ValueError("Unexpected bond before a component's first atom")
            atom_token = token
            if original.GetAtomWithIdx(idx).GetIsAromatic():
                if token.startswith("["):
                    atom_token = re.sub(
                        r"^(\[\d*)(se|as|[bcnops])",
                        lambda match: match.group(1) + match.group(2).capitalize(),
                        token,
                    )
                else:
                    atom_token = token.capitalize()
            out.append(atom_token)
            pending = ""
            current = idx
        elif token == "(":
            if current is None or pending:
                raise ValueError("Unexpected branch in fixed-traversal serializer")
            branch_stack.append(current)
            out.append(token)
        elif token == ")":
            if not branch_stack or pending:
                raise ValueError("Unbalanced branch in fixed-traversal serializer")
            current = branch_stack.pop()
            out.append(token)
        elif token == ".":
            if pending:
                raise ValueError("Unexpected bond at a component boundary")
            current = None
            out.append(token)
        elif RING_TOKEN.fullmatch(token):
            if current is None:
                raise ValueError("Ring label without an atom")
            if token not in rings:
                rings[token] = (current, len(out), pending)
                out.append(pending + token)
            else:
                first, output_index, first_bond = rings.pop(token)
                bond = original.GetBondBetweenAtoms(first, current)
                if bond is None:
                    raise ValueError("Ring label refers to a missing bond")
                if bond.GetIsAromatic():
                    # State the assigned bond only at the closing ring label.
                    out[output_index] = token
                    out.append(aromatic_bond_symbol(first, current, pending or first_bond) + token)
                else:
                    out.append(pending + token)
            pending = ""
        else:
            if pending:
                raise ValueError("Repeated bond syntax is unsupported")
            pending = token

    if rings or branch_stack or pending or next_atom != original.GetNumAtoms():
        raise ValueError("Incomplete fixed-traversal serialization")
    result = "".join(out)
    reconstructed = parse_molecule(result)
    identity_checks = compare_identity(molecular_identity(result), molecular_identity(reference_aromatic))
    if not all(identity_checks.values()):
        raise AssertionError(f"Kekule conversion changed identity: {identity_checks}")
    indexed_atoms_match = all(
        (a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge())
        == (b.GetAtomicNum(), b.GetIsotope(), b.GetFormalCharge())
        for a, b in zip(original.GetAtoms(), reconstructed.GetAtoms())
    )
    def indexed_bonds(mol: Chem.Mol) -> set[tuple[int, int, str]]:
        return {
            (min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
             max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
            for b in mol.GetBonds()
        }
    topology_matches = indexed_bonds(original) == indexed_bonds(reconstructed)
    if not indexed_atoms_match or not topology_matches:
        raise AssertionError("Kekule atom traversal/indexed connectivity changed")
    return result, {
        "method": "RDKit Kekule bond assignment inserted into unchanged canonical atom/ring traversal",
        "atom_traversal_preserved": indexed_atoms_match,
        "indexed_connectivity_preserved": topology_matches,
    }


def _condition(
    condition_id: str, smiles: str, reference: Mapping[str, Any], **metadata: Any
) -> dict[str, Any]:
    identity = molecular_identity(smiles)
    checks = compare_identity(identity, reference)
    eligible = all(checks.values())
    return {
        "condition_id": condition_id,
        "smiles": smiles,
        "smiles_sha256": hashlib.sha256(smiles.encode()).hexdigest(),
        "identity": identity,
        "identity_checks": checks,
        "eligible": eligible,
        "normalized_smiles": identity["canonical_isomeric_smiles"],
        "normalizes_to_reference": identity["canonical_isomeric_smiles"] == reference["canonical_isomeric_smiles"],
        "normalization": "RDKit parse + canonical aromatic isomeric serialization only; no chemical standardization",
        **metadata,
    }


def build_manifest(
    output_dir: str | Path,
    drugs: Sequence[str] = ("atorvastatin", "panobinostat"),
    *,
    random_seed: int = DEFAULT_SEED,
    include_pubchem: bool = True,
    tahoe_smiles: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Build and write manifest.json, conditions.csv and excluded_conditions.csv.

    The returned manifest contains per-drug `conditions` and `excluded_conditions`.
    Duplicate strings remain visible with `duplicate_of` for run deduplication.
    Tahoe records with different chemical identity are placed ONLY in exclusions.
    """
    if random_seed <= 0 or random_seed > 2**32 - 1:
        raise ValueError("Use a positive 32-bit random seed for reproducibility")
    source_document = load_sources()
    fixtures = source_document["compounds"]
    unknown = set(drugs) - fixtures.keys()
    if unknown:
        raise ValueError(f"Unknown compounds: {sorted(unknown)}")
    if len(set(drugs)) != len(drugs):
        raise ValueError("Do not repeat a compound in drugs")
    manifest: dict[str, Any] = {
        "schema_version": "1.0",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "rdkit_version": rdBase.rdkitVersion,
        "random_seed": random_seed,
        "source_fixture_sha256": hashlib.sha256(SOURCE_PATH.read_bytes()).hexdigest(),
        "identity_policy": "Exact parent chemical entity including stereochemistry; salts/protonation/tautomers are not silently standardized",
        "drugs": {},
    }
    for drug in drugs:
        source = fixtures[drug]
        reference = molecular_identity(source["smiles"])
        for key in ("inchikey", "formula", "formal_charge", "fragment_count"):
            if reference[key] != source[key]:
                raise AssertionError(f"Source fixture failed {key} check for {drug}")
        canonical = reference["canonical_isomeric_smiles"]
        kekule, kek_metadata = fixed_traversal_kekule(canonical)
        conditions = [
            _condition("reference_aromatic", canonical, reference,
                       representation="RDKit canonical aromatic isomeric SMILES"),
            _condition("kekule", kekule, reference,
                       representation="Fixed-traversal Kekule SMILES", **kek_metadata),
        ]
        # Generate the complete candidate pool before inference; select the first
        # two distinct valid alternatives, never by their later model response.
        randomized = Chem.MolToRandomSmilesVect(
            parse_molecule(canonical), 128, randomSeed=random_seed,
            isomericSmiles=True, kekuleSmiles=False,
        )
        chosen: list[str] = []
        for smiles in randomized:
            if smiles != canonical and smiles not in chosen:
                chosen.append(smiles)
            if len(chosen) == 2:
                break
        if len(chosen) != 2:
            raise RuntimeError(f"Could not generate two distinct randomized strings for {drug}")
        for i, smiles in enumerate(chosen, start=1):
            conditions.append(_condition(
                f"random_{i}", smiles, reference,
                representation="Seeded randomized aromatic isomeric SMILES",
                random_seed=random_seed,
                selection_rule="First two distinct non-reference strings from a 128-string pool generated before inference",
            ))
        if include_pubchem:
            conditions.append(_condition(
                "pubchem_source", source["smiles"], reference,
                representation="Exact PubChem source format; both ordering and aromatic notation may differ",
                source_url=source["source_url"], source_date=source["verified_on"],
            ))
        excluded: list[dict[str, Any]] = []
        if tahoe_smiles and drug in tahoe_smiles:
            supplied = tahoe_smiles[drug]
            if isinstance(supplied, str):
                supplied = {"smiles": supplied}
            candidate_smiles = supplied.get("smiles", supplied.get("canonical_smiles"))
            metadata = {
                "representation": "Exact supplied Tahoe source string; do not assume released-model training membership",
                "source_metadata": {key: value for key, value in supplied.items() if key not in ("smiles", "canonical_smiles")},
            }
            try:
                candidate = _condition("tahoe_source", candidate_smiles, reference, **metadata)
            except (ValueError, RuntimeError) as exc:
                candidate = {"condition_id": "tahoe_source", "smiles": candidate_smiles,
                             "eligible": False, "exclusion_reason": str(exc), **metadata}
            if candidate["eligible"]:
                conditions.append(candidate)
            else:
                candidate["exclusion_reason"] = candidate.get("exclusion_reason") or (
                    "Chemical identity mismatch: " + ", ".join(
                        field for field, equal in candidate["identity_checks"].items() if not equal
                    )
                )
                excluded.append(candidate)
        first_by_text: dict[str, str] = {}
        for condition in conditions:
            if not condition["eligible"] or not condition["normalizes_to_reference"]:
                raise AssertionError(f"Generated condition failed identity: {drug}/{condition['condition_id']}")
            condition["duplicate_of"] = first_by_text.get(condition["smiles"])
            first_by_text.setdefault(condition["smiles"], condition["condition_id"])
        manifest["drugs"][drug] = {
            "source": source,
            "reference_identity": reference,
            "conditions": conditions,
            "excluded_conditions": excluded,
            "unique_input_strings": len(first_by_text),
        }
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    fields = ["drug", "condition_id", "eligible", "smiles", "normalized_smiles", "normalizes_to_reference",
              "inchikey", "formula", "formal_charge", "fragment_count", "duplicate_of", "exclusion_reason"]
    for key, filename in (("conditions", "conditions.csv"), ("excluded_conditions", "excluded_conditions.csv")):
        with (destination / filename).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for drug, entry in manifest["drugs"].items():
                for condition in entry[key]:
                    identity = condition.get("identity", {})
                    row = {field: condition.get(field, identity.get(field, "")) for field in fields}
                    row["drug"] = drug
                    writer.writerow(row)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "data" / "chemistry_manifest")
    parser.add_argument("--drugs", nargs="+", default=["atorvastatin", "panobinostat"])
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--no-pubchem", action="store_true", help="Omit the exact PubChem string as a test condition")
    parser.add_argument("--tahoe-json", type=Path, help="Optional mapping from compound names to exact Tahoe records/SMILES")
    args = parser.parse_args()
    tahoe = json.loads(args.tahoe_json.read_text(encoding="utf-8")) if args.tahoe_json else None
    manifest = build_manifest(args.output_dir, args.drugs, random_seed=args.seed,
                              include_pubchem=not args.no_pubchem, tahoe_smiles=tahoe)
    print(json.dumps({
        "output_dir": str(args.output_dir.resolve()), "rdkit_version": manifest["rdkit_version"],
        "compounds": {drug: {"eligible_conditions": len(value["conditions"]),
                              "unique_strings": value["unique_input_strings"],
                              "excluded_conditions": len(value["excluded_conditions"])}
                      for drug, value in manifest["drugs"].items()},
    }, indent=2))


if __name__ == "__main__":
    main()
