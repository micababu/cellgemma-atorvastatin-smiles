"""Render the verified atorvastatin inputs and the frozen comparison design."""
import json
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "CellGemma_results/scripts"))
import importlib.util

source = root.parent / "CellGemma_results/scripts/design_figures.py"
spec = importlib.util.spec_from_file_location("pilot_figures_design", source)
draw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(draw)
draw.FIG = root / "figures"
text, line = draw.text, draw.line
manifest = json.loads((root.parent / "CellGemma_results/cloud/outputs/chemistry_manifest.json").read_bytes())
drug = manifest["drugs"]["atorvastatin"]
identity = drug["reference_identity"]
variants = {v["condition_id"]: v for v in drug["conditions"]}
forms = [("A", "Canonical aromatic", "reference_aromatic"), ("B", "Kekulé, same traversal", "kekule"),
         ("C", "Randomized traversal 1", "random_1"), ("D", "Randomized traversal 2", "random_2")]
figure = [
    text(55, 55, "FIGURE 1     CHEMICAL IDENTITY", 17, draw.TEAL, True),
    text(55, 116, "Four ways to write atorvastatin free acid", 46, bold=True),
    line(55, 148, 1225, 148), draw.molecule(identity["canonical_isomeric_smiles"], 52, 164, 660, 240),
    text(740, 227, identity["formula"], 34, bold=True),
    text(740, 271, f'{identity["atom_count"]} atoms   ·   {identity["bond_count"]} bonds', 23),
    text(740, 309, f'Formal charge {identity["formal_charge"]}   ·   {identity["fragment_count"]} fragment', 21),
    text(740, 349, identity["inchikey"], 19, mono=True),
]
for i, (letter, label, name) in enumerate(forms):
    y = 425 + i * 91
    figure += [line(55, y, 1225, y), text(55, y+34, letter, 26, draw.TEAL, True),
               text(111, y+32, label, 22, bold=True), text(111, y+67, variants[name]["smiles"], 19, mono=True)]
figure += [line(55, 790, 1225, 790), text(55, 835, "All four share the same molecular graph, stereochemistry and full InChIKey.", 21, draw.MUTED)]
draw.export("figure_1_identity", figure, 1280, 865)

jobs = json.loads((root / "planned_slots.json").read_bytes())
primary = [j for j in jobs if not j["replay"]]
replay, = [j for j in jobs if j["replay"]]
assert len(primary) == 36 and replay["seed"] == 101 and replay["profile"] == 0
figure = [
    text(55, 54, "FIGURE 2     EXPERIMENTAL DESIGN", 17, draw.TEAL, True),
    text(55, 117, "How much does the SMILES string change the prediction?", 39, bold=True),
    text(55, 168, "Atorvastatin free acid, 1.0 µM   ·   Four equivalent strings   ·   Three A549 input profiles", 22, draw.MUTED),
    line(55, 203, 1225, 203), text(55, 264, "Sampling variation", 31, bold=True),
    text(666, 264, "Representation variation", 31, bold=True),
    text(55, 307, "Use canonical SMILES for both predictions.", 21),
    text(666, 307, "Pair each alternative with the canonical string.", 21),
    text(55, 369, "101 vs 202    /    101 vs 303    /    202 vs 303", 17, mono=True),
    text(666, 369, "101 vs 101    /    202 vs 202    /    303 vs 303", 17, mono=True),
    line(624, 239, 624, 397), line(55, 418, 1225, 418),
    text(55, 475, "Primary metric", 27, draw.TEAL, True),
    text(330, 475, "RMS difference across 19,720 residual gene-expression values.", 22),
    text(330, 518, "Compare the median matched-seed distance with the median canonical distance.", 20),
    text(330, 559, "Compute a separate ratio for each alternative and each profile.", 20),
    line(55, 599, 1225, 599), text(55, 655, "Technical replay", 27, draw.TEAL, True),
    text(330, 655, "Repeat the canonical input from profile 0 with seed 101.", 22),
    text(330, 698, "Check the generated tokens and reconstructed vectors for exact agreement.", 20),
    line(55, 743, 1225, 743), text(55, 796, "36 primary predictions and one replay", 30, bold=True),
    text(55, 839, "Every call uses Compound_X, the Tahoe decoder, fixed sampling settings and native BF16 on L4.", 21, draw.MUTED),
]
draw.export("figure_2_design", figure, 1280, 880)
