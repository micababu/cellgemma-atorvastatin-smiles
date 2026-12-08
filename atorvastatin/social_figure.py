"""Export an editable 4:5 visual from the verified final QC and ratio tables."""
import csv
import importlib.util
import json
from pathlib import Path

root = Path(__file__).resolve().parent
source = root.parent / "CellGemma_results/scripts/design_figures.py"
spec = importlib.util.spec_from_file_location("pilot_drawing", source)
draw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(draw)
draw.FIG = root / "figures"
text, line = draw.text, draw.line
stats = json.loads((root / "analysis/summary.json").read_bytes())
with (root / "analysis/qc_by_representation.csv").open(newline="", encoding="utf-8") as file:
    qc = list(csv.DictReader(file))
with (root / "analysis/ratios.csv").open(newline="", encoding="utf-8") as file:
    ratios = [float(r["ratio"]) for r in csv.DictReader(file) if r["vector"] == "residual" and r["ratio"]]
figure = [
    text(64, 82, "CELLGEMMA    /    ATORVASTATIN FREE ACID", 23, draw.TEAL, True),
    text(61, 190, "One molecule.", 80, bold=True),
    text(61, 282, "Four SMILES strings.", 80, bold=True),
    text(64, 353, "How often did the prediction pass expression QC?", 35),
    line(64, 401, 1016, 401),
    text(64, 464, "Eligible predictions", 36, bold=True),
    text(64, 514, "Three sampling seeds × three A549 input profiles per string", 26, draw.MUTED),
]
for i, row in enumerate(qc):
    eligible, saved, planned = (int(row[k]) for k in ("eligible", "saved", "planned"))
    assert 0 <= eligible <= saved <= planned == 9
    y = 588 + 85*i
    figure += [text(65, y+8, row["representation"], 28), text(906, y+9, f"{eligible} / {planned}", 30, bold=True)]
    for j in range(planned):
        color = draw.TEAL if j < eligible else ("#A8B6B2" if j < saved else "white")
        figure.append(f'<rect x="{339+56*j}" y="{y-20}" width="46" height="31" fill="{color}" stroke="#a8b6b2"/>')
figure += [
    text(65, 906, "Green squares passed expression QC. Grey squares failed.", 22, draw.MUTED),
    line(64, 954, 1016, 954), text(64, 1020, "Expression variation", 38, bold=True),
    text(64, 1080, f"{len(ratios)} of 9 prespecified comparisons had complete data.", 30),
]
if ratios:
    figure.append(text(64, 1131, f"Representation-to-sampling ratio: {min(ratios):.2f}–{max(ratios):.2f}.", 29))
figure += [
    line(64, 1184, 1016, 1184), text(64, 1237, f"Acquired {stats['primary_saved']}/36 primary calls. Exact replay " + ("passed." if stats["replay_pass"] else "did not pass."), 26, bold=True),
    text(64, 1289, "Computational study in A549 lung cancer cells, 1.0 µM, native BF16.", 23, draw.MUTED),
]
draw.export("linkedin_visual", figure, 1080, 1350, png_width=1080)
