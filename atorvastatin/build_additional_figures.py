"""Build the chemical/design illustrations and detailed experiment plots.

The two hand-laid-out SVG illustrations are the editable vector masters.
Their molecular strings are checked against the recorded experiment facts before
export. Quantitative charts are rebuilt directly from the deposited strict-QC
tables. No model weights, new inference or GPU are required.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parent
INK, MUTED, TEAL, GRID = "#172624", "#465d57", "#126a60", "#d9e1de"
CONDITIONS = ("reference_aromatic", "kekule", "random_1", "random_2")
SEEDS = (101, 202, 303)


def rows(name):
    with (ROOT / "analysis" / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def save(fig, target, name, tight=True):
    for extension in ("svg", "pdf", "png"):
        metadata = {"Date": None} if extension == "svg" else (
            {"CreationDate": None, "ModDate": None} if extension == "pdf" else None)
        fig.savefig(target / f"{name}.{extension}", dpi=320, facecolor="white",
                    bbox_inches="tight" if tight else None, metadata=metadata)
    plt.close(fig)


def illustration_masters(target, facts):
    source = ROOT / "figures"
    identity = (source / "figure_1_identity.svg").read_text(encoding="utf-8")
    text = "\n".join(node.text or "" for node in ET.fromstring(identity).iter()
                     if node.tag.rsplit("}", 1)[-1] == "text")
    for representation in facts["representations"]:
        if representation["smiles"] not in text:
            raise ValueError("The identity illustration differs from the recorded molecular input.")
    if facts["chemistry"]["identity"]["inchikey"] not in text or "41 heavy atoms" not in text:
        raise ValueError("The molecular identity illustration is inconsistent with experiment facts.")
    assert facts["run_counts"]["primary_saved"] == 36
    assert facts["run_counts"]["technical_replays"] == 1
    assert facts["design"]["genes"] == 19720
    for name in ("figure_1_identity", "figure_2_design"):
        svg = (source / f"{name}.svg").read_bytes()
        if target.resolve() != source.resolve():
            (target / f"{name}.svg").write_bytes(svg)
        with fitz.open(stream=svg, filetype="svg") as document:
            pdf = document.convert_to_pdf()
        (target / f"{name}.pdf").write_bytes(pdf)
        with fitz.open(stream=pdf, filetype="pdf") as document:
            page = document[0]
            scale = 3200 / page.rect.width
            page.get_pixmap(matrix=fitz.Matrix(scale, scale), alpha=False).save(target / f"{name}.png")


def distances(target):
    pairs = [row for row in rows("pairs.csv") if row["vector"] == "residual"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4), layout="constrained", sharey=True)
    for profile, ax in enumerate(axes):
        for i, condition in enumerate(CONDITIONS):
            values = np.array([float(row["rms_difference"]) for row in pairs
                               if int(row["profile"]) == profile and row["condition"] == condition])
            if len(values):
                ax.scatter(i + np.linspace(-.11, .11, len(values)), values,
                           color="#116a60" if i else "#566663", s=27)
                if len(values) == 3:
                    ax.hlines(np.median(values), i - .21, i + .21, color="#15221f")
        ax.set(title=f"A549 profile {profile}", xticks=range(4),
               xticklabels=["Canonical\nseed pairs", "Kekulé", "Traversal\n1", "Traversal\n2"],
               xlim=(-.5, 3.5))
    axes[0].set_ylim(0, 1.08 * max(float(row["rms_difference"]) for row in pairs))
    axes[0].set_ylabel("Residual RMS difference (log1p)")
    fig.suptitle("Canonical sampling and matched-seed SMILES comparisons", weight="bold")
    save(fig, target, "distances")


def residual_matrix(target):
    matrix = rows("residual_matrix.csv")
    fig, axes = plt.subplots(1, 3, figsize=(12.7, 5), layout="constrained")
    colors = LinearSegmentedColormap.from_list("residual", ["#f3f8f6", "#8ac6b9", "#176d64", "#073a36"])
    colors.set_bad("#c3c3c3")
    maximum = max(float(row["residual_rmsd"]) for row in matrix)
    ticks = [f"{letter} {seed}" for letter in "ABCD" for seed in SEEDS]
    for profile, ax in enumerate(axes):
        run_order = [f"atorvastatin__p{profile}__{kind}__s{seed}" for kind in CONDITIONS for seed in SEEDS]
        lookup = {name: index for index, name in enumerate(run_order)}
        grid = np.full((12, 12), np.nan)
        for row in matrix:
            if int(row["profile"]) == profile:
                a, b = lookup[row["run_a"]], lookup[row["run_b"]]
                grid[a, b] = grid[b, a] = float(row["residual_rmsd"])
        plotted = ax.imshow(grid, cmap=colors, vmin=0, vmax=maximum, interpolation="none")
        ax.set(title=f"A549 profile {profile}", xticks=range(12), yticks=range(12))
        ax.set_xticklabels(ticks, rotation=90, fontsize=7)
        ax.set_yticklabels(ticks, fontsize=7)
    fig.colorbar(plotted, ax=axes, shrink=.78, label="Residual RMS difference (log1p)")
    fig.suptitle("Pairwise distances across eligible atorvastatin predictions", weight="bold")
    fig.supxlabel("A  Canonical     B  Kekulé     C  Traversal 1     D  Traversal 2     •     Grey  unavailable", fontsize=10)
    save(fig, target, "residual_matrix")


def marker_panel(target, facts):
    markers = rows("markers.csv")
    genes = ["HMGCR", "LDLR", "PCSK9", "HMGCS1", "SREBF2", "ATF4", "DDIT3", "HSPA5", "HMOX1"]
    checks = {row["gene"]: row for row in facts["gene_panel"]["strict"]}
    fig = plt.figure(figsize=(7.5, 5), facecolor="white")
    fig.text(.055, .96, "What did the decoder add for each gene?", va="top",
             fontsize=17.5, weight="bold", color=INK)
    ax = fig.add_axes([.19, .14, .60, .66])
    ax.tick_params(length=0, pad=5, colors=MUTED, labelsize=10.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.legend([Line2D([], [], marker="D", mec=INK, mfc="white", ls="none", ms=6),
                Line2D([], [], color=TEAL, marker="o", ms=4, lw=2.2)],
               ["Median total change", "Residual range"], loc="upper left", bbox_to_anchor=(.05, .86),
               ncol=2, frameon=False, borderaxespad=0, handlelength=1.15, handletextpad=.45,
               columnspacing=1.1, labelspacing=.5, fontsize=10.5, labelcolor=INK)
    ax.set(yticks=range(9), yticklabels=genes, ylim=(8.58, -.58), xlim=(-.10, .10))
    ticks = [-.1, -.05, 0, .05, .1]
    ax.set_xticks(ticks, [f"{x:.2f}".replace("-", "−") if x else "0" for x in ticks])
    ax.axvline(0, color=MUTED, lw=1)
    ax.axhline(4.5, color=GRID, lw=1.25)
    for y, gene in enumerate(genes):
        group = [row for row in markers if row["gene"] == gene]
        residual = np.array([float(row["residual"]) for row in group])
        change = np.array([float(row["total_change"]) for row in group])
        count = int(np.count_nonzero(residual))
        expected = checks[gene]
        assert len(group) == expected["n_runs"] == 22
        assert count == expected["nonzero_residual_runs"]
        assert np.isclose(residual.min(), expected["residual_min"], atol=1e-8)
        assert np.isclose(residual.max(), expected["residual_max"], atol=1e-8)
        assert np.isclose(np.median(change), expected["total_change_median"], atol=1e-8)
        ax.plot([residual.min(), residual.max()], [y, y], color=TEAL, lw=2.5, solid_capstyle="round")
        ax.scatter([residual.min(), residual.max()], [y, y], s=25, color=TEAL, zorder=3)
        ax.scatter(np.median(change), y-.15, marker="D", s=27, facecolor="white", edgecolor=INK, zorder=4)
        ax.text(1.09, y, f"{count} / {len(group)}", transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=9.7, color=INK)
    ax.text(1.09, 1.025, "Nonzero\nresidual", transform=ax.transAxes,
            va="bottom", ha="left", fontsize=9.1, color=MUTED)
    ax.set_xlabel("Predicted change (normalized log1p)", color=INK)
    save(fig, target, "marker_panel", tight=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    facts = json.loads((ROOT / "analysis/publication_facts.json").read_text(encoding="utf-8"))
    illustration_masters(args.output, facts)
    with matplotlib.rc_context({"axes.spines.top": False, "axes.spines.right": False,
                                "font.family": "DejaVu Sans", "svg.fonttype": "none", "pdf.fonttype": 42}):
        distances(args.output)
        residual_matrix(args.output)
        marker_panel(args.output, facts)
    print(f"Five experiment figures written to {args.output}")


if __name__ == "__main__":
    main()
