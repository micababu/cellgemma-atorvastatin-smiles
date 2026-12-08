"""Editable vector figures for verified chemistry and the prespecified study design."""
from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from xml.sax.saxutils import escape

import fitz
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
INK, MUTED, TEAL, RULE = "#172624", "#485957", "#116A60", "#CAD5D2"


def text(x, y, value, size=21, color=INK, bold=False, mono=False):
    family = "Courier New" if mono else "Arial"
    weight = "bold" if bold else "normal"
    return (f'<text x="{x}" y="{y}" font-family="{family}" font-size="{size}" '
            f'font-weight="{weight}" fill="{color}">{escape(str(value))}</text>')


def line(x1, y1, x2, y2, color=RULE, width=1.5):
    return f'<path d="M{x1} {y1} L{x2} {y2}" stroke="{color}" stroke-width="{width}" fill="none"/>'


def molecule(smiles, x, y, w, h):
    mol = Chem.MolFromSmiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DSVG(w, h)
    drawer.drawOptions().useBWAtomPalette()
    drawer.drawOptions().padding = 0.045
    drawer.drawOptions().bondLineWidth = 2.4
    drawer.drawOptions().clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    rd_svg = drawer.GetDrawingText()
    return f'<g transform="translate({x} {y})">' + rd_svg.split(">", 2)[-1].split("</svg>")[0] + "</g>"


def export(name, body, w, h, png_width=3200):
    FIG.mkdir(exist_ok=True)
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">'
           f'<rect width="{w}" height="{h}" fill="white"/>' + "".join(body) + "</svg>")
    ET.fromstring(svg)
    (FIG / (name+".svg")).write_text(svg, encoding="utf-8")
    with fitz.open(stream=svg.encode(), filetype="svg") as vector:
        pdf = vector.convert_to_pdf()
    (FIG / (name+".pdf")).write_bytes(pdf)
    with fitz.open(stream=pdf, filetype="pdf") as doc:
        page = doc[0]
        assert page.get_drawings() and len(page.get_text()) > 120
        scale = png_width / page.rect.width
        page.get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False).save(FIG / (name+".png"))


def design_figures():
    m = json.loads((ROOT / "outputs/chemistry_manifest.json").read_bytes())["drugs"]["panobinostat"]
    variants = {x["condition_id"]: x for x in m["conditions"]}
    a = [text(56,53,"FIGURE 1     CHEMICAL IDENTITY",17,TEAL,True),
         text(54,116,"One molecule, four SMILES strings",49,bold=True),
         text(56,159,"Panobinostat  ·  Neutral parent, specified E isomer",24,MUTED),
         line(56,186,1184,186), molecule(variants["reference_aromatic"]["smiles"],52,204,630,175),
         text(737,253,"C21H23N3O2",36,bold=True), text(738,290,"26 atoms  ·  28 bonds  ·  1 fragment",21),
         text(738,324,"PubChem CID 6918837",20,MUTED),text(738,352,m["reference_identity"]["inchikey"],18,MUTED,mono=True)]
    labels = [("A", "Canonical aromatic", "reference_aromatic"), ("B", "Kekulé, same traversal", "kekule"),
              ("C", "Randomized traversal 1", "random_1"), ("D", "Randomized traversal 2", "random_2")]
    for i, (letter, label, name) in enumerate(labels):
        y = 400+i*85
        a.extend([line(56,y,1184,y), text(57,y+34,letter,27,TEAL,True), text(106,y+31,label,20,bold=True),
                  text(106,y+62,variants[name]["smiles"],21,mono=True)])
    a.extend([line(56,740,1184,740),text(56,781,"All four pass graph, stereochemistry, charge, formula and full InChIKey checks.",21,MUTED)])
    export("figure_1_molecular_identity",a,1240,817)

    b = [text(55,53,"FIGURE 2     EXPERIMENTAL DESIGN",17,TEAL,True),
         text(54,117,"What changes when only the string changes?",45,bold=True),
         text(56,158,"Residual RMS difference is measured separately for each drug and A549 profile.",23,MUTED),
         line(56,187,1184,187), text(56,236,"Canonical sampling variation",29,bold=True),
         text(646,236,"Representation sensitivity",29,bold=True),
         text(56,275,"Hold the canonical string fixed.",22),text(646,275,"Hold the seed fixed.",22),
         text(56,318,"Canonical, seed 101    ↔    Canonical, seed 202",18,mono=True),
         text(56,353,"Canonical, seed 101    ↔    Canonical, seed 303",18,mono=True),
         text(56,388,"Canonical, seed 202    ↔    Canonical, seed 303",18,mono=True),
         text(646,318,"Canonical    ↔    Alternative, seed 101",18,mono=True),
         text(646,353,"Canonical    ↔    Alternative, seed 202",18,mono=True),
         text(646,388,"Canonical    ↔    Alternative, seed 303",18,mono=True),
         line(606,215,606,411), line(56,428,1184,428),
         text(56,484,"Distance ratio",34,TEAL,True),
         text(340,480,"Median matched-seed RMS difference / median canonical RMS difference",22,bold=True),
         text(340,517,"Compute separately for Kekulé and both reordered strings. A ratio above 2 flags follow-up.",18,MUTED),
         line(56,556,1184,556), text(56,600,"Design totals",24,bold=True),
         text(56,668,"3",52,TEAL,True), text(108,646,"Pilot calls",22,bold=True),
         text(108,674,"includes the exact replay",18,MUTED),
         text(446,668,"25",52,TEAL,True),text(524,646,"Screen calls",22,bold=True),
         text(524,674,"one source profile, cumulative",18,MUTED),
         text(835,668,"73",52,TEAL,True),text(912,646,"Confirmation calls",22,bold=True),
         text(912,674,"three profiles, cumulative",18,MUTED),
         line(56,715,1184,715),text(56,752,"Fixed within each comparison",19,bold=True),
         text(56,785,"Dose, drug-name field, source profile, prompt template, model, decoder and generation settings.",21,MUTED),
         text(56,819,"Exact replay uses canonical panobinostat, profile 0 and seed 101 twice.",19,MUTED)]
    export("figure_2_experimental_design",b,1240,854)


if __name__ == "__main__":
    design_figures()
