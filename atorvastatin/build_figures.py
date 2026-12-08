#!/usr/bin/env python3
"""Rebuild quantitative study figures from checked raw-record analysis.

Run: python atorvastatin/build_figures.py
No inference or social-media assets are generated.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import textwrap
import zipfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

INK = "#172925"
GREEN = "#006756"
GREY = "#c8d6cf"
PALE = "#eef3ef"
AMBER = "#b67a23"
AMBER_PALE = "#f2e7d4"
MUTED = "#4e625a"
WHITE = "#ffffff"
ORDER = ["reference_aromatic", "kekule", "random_1", "random_2"]
LABELS = {"reference_aromatic": "Canonical", "kekule": "Kekulé", "random_1": "Traversal 1", "random_2": "Traversal 2"}
SEEDS = [101, 202, 303]
AUTHOR = "Michał Babula / MOSAIC"
CONTEXT = "Atorvastatin 1 µM · A549 · native BF16"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def truth(value):
    return value is True or str(value).lower() == "true"


def read_data(root: Path, facts_path: Path):
    facts = json.loads(facts_path.read_text(encoding="utf-8"))
    coverage = read_csv(root / "analysis" / "coverage.csv")
    calls = [r for r in coverage if not truth(r["replay"])]
    if len(calls) != 36:
        raise ValueError("This publication is scoped to the complete 36-call primary atorvastatin audit.")
    for r in calls:
        r["eligible"] = truth(r["eligible"])
        r["profile"] = int(r["profile"])
        r["seed"] = int(r["seed"])
        r["seconds"] = float(r["seconds"])
    strict = [sum(r["eligible"] for r in calls if r["condition"] == c) for c in ORDER]
    if strict != [7, 0, 7, 8]:
        raise ValueError("Strict QC totals changed; review the narrative before regenerating publication assets.")
    # Post hoc count is independently recomputed in publication_facts.json.
    # Require explicit confirmation there; do not infer it from strict-QC tables.
    policies = facts["qc"]
    strict_facts = {row["condition"]: row for row in policies["strict"]["conditions"]}
    filtered_facts = {row["condition"]: row for row in policies["vocabulary_filtered_posthoc"]["conditions"]}
    if strict != [strict_facts[c]["eligible"] for c in ORDER]:
        raise ValueError("Strict counts disagree with the independent publication audit.")
    sensitivity = [filtered_facts[c]["eligible"] for c in ORDER]
    if sensitivity != [7, 1, 7, 8] or any(filtered_facts[c]["planned"] != 9 for c in ORDER):
        raise ValueError("Sensitivity counts changed; review the narrative before regenerating.")
    verified_runs = {r["run_id"]: r for r in facts["runs"] if not r["replay"]}
    for r in calls:
        if r["eligible"] != verified_runs[r["run_id"]]["strict_eligible"]:
            raise ValueError("Run-level QC disagrees with the independent audit: " + r["run_id"])
    pairs = read_csv(root / "analysis" / "pairs.csv")
    grouped = {"within": {}, "cross": {}}
    for r in pairs:
        if r["vector"] not in {"change", "residual"}:
            continue
        kind = "within" if r["condition"] == "reference_aromatic" else "cross"
        key = (r["profile"], r["condition"], r["run_a"], r["run_b"])
        grouped[kind].setdefault(key, {})[r["vector"]] = float(r["pearson"])
    correlations = {k: list(v.values()) for k, v in grouped.items()}
    if [len(correlations[k]) for k in ["within", "cross"]] != [6, 11]:
        raise ValueError("Unexpected correlation comparison counts.")
    for group, fact_group in [("within", "within_input"), ("cross", "cross_smiles")]:
        for vector in ["change", "residual"]:
            observed = sorted(r[vector] for r in correlations[group])
            verified = sorted(facts["correlations"]["strict"][fact_group]["vectors"][vector]["pearson"]["values"])
            if not np.allclose(observed, verified, atol=1e-10, rtol=1e-10):
                raise ValueError(f"Correlation data disagree with the independent audit: {group}/{vector}")
    ratio_rows = [r for r in read_csv(root / "analysis" / "ratios.csv") if r["vector"] == "residual"]
    ratios = {(int(r["profile"]), r["condition"]): (float(r["ratio"]) if r["ratio"] else None) for r in ratio_rows}
    if sum(v is not None for v in ratios.values()) != 2:
        raise ValueError("Primary estimability changed; review the story.")
    for r in facts["ratios"]["strict"]["contrasts"]:
        actual = ratios[int(r["profile"]), r["condition"]]
        expected = r["ratio"]
        if (actual is None) != (expected is None) or (actual is not None and not math.isclose(actual, expected, abs_tol=1e-10, rel_tol=1e-10)):
            raise ValueError("A primary ratio disagrees with the independent audit.")
    passing = sum(r["seconds"] for r in calls if r["eligible"]) / 60
    failed = sum(r["seconds"] for r in calls if not r["eligible"]) / 60
    for actual, key in [(passing, "eligible_minutes"), (failed, "excluded_minutes")]:
        if not math.isclose(actual, facts["runtime"]["strict"][key], abs_tol=1e-8, rel_tol=1e-10):
            raise ValueError("Runtime totals disagree with the independent audit.")
    chemistry = None
    with zipfile.ZipFile(root / "Atorvastatin_v3_37.zip") as archive:
        chemistry = json.loads(archive.read("outputs/chemistry_manifest.json"))["drugs"]["atorvastatin"]
    conditions = {r["condition_id"]: r for r in chemistry["conditions"]}
    for c in ORDER:
        if not conditions[c]["eligible"] or not all(conditions[c]["identity_checks"].values()):
            raise ValueError("Molecular identity check failed.")
    return {"facts": facts, "calls": calls, "strict": strict, "sensitivity": sensitivity,
            "correlations": correlations, "ratios": ratios, "pass_minutes": passing,
            "fail_minutes": failed, "fail_fraction": failed / (passing + failed), "chemistry": conditions}


def setup_matplotlib():
    font_dir = Path("/usr/share/fonts/opentype/urw-base35")
    for name in ["NimbusSans-Regular.otf", "NimbusSans-Bold.otf"]:
        path = font_dir / name
        if path.exists():
            font_manager.fontManager.addfont(path)
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Nimbus Sans", "DejaVu Sans"],
                         "font.size": 12, "text.color": INK, "axes.labelcolor": INK,
                         "axes.edgecolor": GREY, "xtick.color": MUTED, "ytick.color": MUTED,
                         "svg.fonttype": "none", "pdf.fonttype": 42,
                         "svg.hashsalt": "mosaic-cellgemma-atorvastatin-publication-v1"})


def figure_base(number, title, subtitle, height=6.9):
    fig = plt.figure(figsize=(10.5, height), facecolor=WHITE)
    fig.text(.055, .953, f"CELLGEMMA / ATORVASTATIN     FIGURE {number:02d}", color=GREEN, fontsize=11, weight="bold", va="top")
    fig.text(.055, .891, title, fontsize=25, weight="bold", va="top")
    fig.text(.055, .821, textwrap.fill(subtitle, 112), fontsize=12.4, color=MUTED, va="top", linespacing=1.35)
    fig.add_artist(plt.Line2D([.055, .945], [.105, .105], transform=fig.transFigure, color=GREY, linewidth=.8))
    fig.text(.055, .056, AUTHOR, fontsize=10, color=GREEN, va="center")
    fig.text(.945, .056, CONTEXT, fontsize=10, color=MUTED, ha="right", va="center")
    return fig


def save_fig(fig, out, stem):
    fig.savefig(out / f"{stem}.png", dpi=220, facecolor=WHITE)
    fig.savefig(out / f"{stem}.svg", facecolor=WHITE, metadata={"Date": None})
    fig.savefig(out / f"{stem}.pdf", facecolor=WHITE, metadata={"CreationDate": None, "ModDate": None, "Author": "Michał Babula", "Title": stem})
    plt.close(fig)


def plot_yield(data, out):
    fig = figure_base(3, "Equivalent structures, unequal QC yield", "Eligible primary calls out of nine per representation. The second column changes one filtering rule.")
    fig.text(.365, .733, "Strict QC", fontsize=14, weight="bold")
    fig.text(.672, .733, "Vocabulary filtering", fontsize=14, weight="bold")
    fig.text(.672, .701, "Post hoc sensitivity analysis", fontsize=10.5, color=AMBER)
    w, h, gap = .021, .036, .005
    for row, condition in enumerate(ORDER):
        y = .620 - row * .108
        fig.text(.055, y+.018, LABELS[condition], fontsize=15, va="center")
        for x, count in [(.365, data["strict"][row]), (.672, data["sensitivity"][row])]:
            for i in range(9):
                fig.add_artist(Rectangle((x+i*(w+gap), y), w, h, transform=fig.transFigure,
                                         facecolor=GREEN if i < count else GREY, edgecolor="none"))
            fig.text(x+.245, y+.018, f"{count}/9", fontsize=15, weight="bold", va="center")
    fig.text(.055, .174, "Filtering only out-of-vocabulary tokens changes Kekulé eligibility from 0/9 to 1/9.\nCompletion, within-vocabulary contradictions and numerical checks remain in force.", fontsize=11.2, color=MUTED, linespacing=1.35)
    save_fig(fig, out, "01_qc_yield")


def plot_matrix(data, out):
    fig = figure_base(4, "All 36 primary calls remain visible", "Green = eligible. Amber = failed strict QC. Letters identify overlapping reasons; the exact replay is excluded.", height=7.1)
    ax = fig.add_axes([.22, .305, .72, .35])
    lookup = {(r["profile"], r["seed"], r["condition"]): r for r in data["calls"]}
    for row, condition in enumerate(ORDER):
        for profile in range(3):
            for j, seed in enumerate(SEEDS):
                col = profile*3 + j
                r = lookup[profile, seed, condition]
                ax.add_patch(Rectangle((col+.06, row+.06), .88, .88,
                                      facecolor=GREEN if r["eligible"] else AMBER_PALE,
                                      edgecolor=WHITE, linewidth=1.1))
                glyph = "PASS" if r["eligible"] else "·".join(g for key, g in [("token_cap", "T"), ("direction_conflict", "C"), ("token_parse", "V")] if key in r["reason"])
                ax.text(col+.5, row+.5, glyph, ha="center", va="center", fontsize=11.5, weight="bold", color=WHITE if r["eligible"] else "#835717")
    for x in [3, 6]:
        ax.axvline(x, color=WHITE, linewidth=5)
    ax.set(xlim=(0, 9), ylim=(4, 0), yticks=np.arange(4)+.5,
           yticklabels=[LABELS[c] for c in ORDER], xticks=np.arange(9)+.5,
           xticklabels=SEEDS*3)
    ax.tick_params(length=0, pad=10, labelsize=12)
    for spine in ax.spines.values(): spine.set_visible(False)
    for p in range(3):
        ax.text((p*3+1.5)/9, 1.16, f"A549 profile {p}", transform=ax.transAxes, ha="center", fontsize=13, weight="bold")
    fig.text(.055, .18, "Columns show sampling seeds 101, 202 and 303 within each source profile.\nT  Token cap before a valid terminal token     C  Opposite signs assigned to the same gene\nV  Token outside the evaluated gene vocabulary under strict QC", fontsize=10.6, color=MUTED, linespacing=1.45)
    save_fig(fig, out, "02_run_qc_matrix")


def plot_ratios(data, out):
    fig = figure_base(5, "Two expression comparisons could be estimated", "Complete three-seed data were required for each source-profile × alternative-SMILES contrast.")
    ax = fig.add_axes([.23, .322, .69, .326])
    alternatives = ORDER[1:]
    for p in range(3):
        for j, condition in enumerate(alternatives):
            value = data["ratios"][p, condition]
            ax.add_patch(Rectangle((j+.025, p+.045), .95, .91, facecolor=PALE if value is not None else "#f3f5f3", edgecolor=WHITE, linewidth=2))
            if value is not None:
                ax.text(j+.5, p+.51, f"{value:.2f}×", ha="center", va="center", fontsize=25, color=GREEN, weight="bold")
            else:
                ax.text(j+.5, p+.5, "Not estimable", ha="center", va="center", fontsize=12, color=MUTED)
    ax.set(xlim=(0, 3), ylim=(3, 0), yticks=np.arange(3)+.5,
           yticklabels=[f"A549 profile {p}" for p in range(3)],
           xticks=np.arange(3)+.5, xticklabels=[LABELS[c] for c in alternatives])
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=12)
    for spine in ax.spines.values(): spine.set_visible(False)
    fig.text(.055, .232, "2 / 9", fontsize=29, weight="bold", color=GREEN)
    fig.text(.245, .246, "Representation-to-sampling ratio = cross-SMILES median residual RMSE\n÷ within-reference median residual RMSE across different seeds.", fontsize=11.4, color=MUTED, va="center", linespacing=1.35)
    fig.text(.055, .146, "Both estimable ratios were below the prespecified 2× exploratory flag. Seven missing contrasts prevent a general invariance claim.", fontsize=10.5, color=MUTED)
    save_fig(fig, out, "03_estimable_ratios")


def plot_runtime(data, out):
    fig = figure_base(8, "Most generation time produced failed-QC output", "Time across the 36 primary calls. Model loading, downloads and the exact replay are excluded.")
    ax = fig.add_axes([.22, .250, .69, .395])
    passing, failed = [], []
    for c in ORDER:
        passing.append(sum(r["seconds"] for r in data["calls"] if r["condition"] == c and r["eligible"]) / 60)
        failed.append(sum(r["seconds"] for r in data["calls"] if r["condition"] == c and not r["eligible"]) / 60)
    ax.barh(range(4), passing, color=GREEN, height=.54)
    ax.barh(range(4), failed, left=passing, color=AMBER, height=.54)
    for i, total in enumerate(np.array(passing)+np.array(failed)):
        ax.text(total+1.8, i, f"{total:.1f}", va="center", fontsize=11, color=INK)
    ax.set(yticks=range(4), yticklabels=[LABELS[c] for c in ORDER],
           xlim=(0, 145), xticks=[0, 30, 60, 90, 120], ylim=(3.6, -.65))
    ax.set_xlabel("Generation time (minutes)", labelpad=8)
    ax.grid(axis="x", color=GREY, linewidth=.5, alpha=.5)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=8)
    for spine in ax.spines.values(): spine.set_visible(False)
    fig.text(.055, .719, f"{100*data['fail_fraction']:.1f}%", fontsize=27, color=AMBER, weight="bold")
    fig.text(.235, .731, f"{data['fail_minutes']:.1f} min failed QC", fontsize=12.5, color=AMBER)
    fig.text(.565, .731, f"{data['pass_minutes']:.1f} min eligible", fontsize=12.5, color=GREEN)
    fig.text(.055, .155, "Failure is an output-quality classification under the predefined audit rules; it is not a measure of drug activity.", fontsize=11, color=MUTED)
    save_fig(fig, out, "04_runtime_allocation")


def plot_correlations(data, out):
    fig = figure_base(9, "Agreement depends on the shared baseline", "Each line connects the same pair of predictions before and after mean-shift baseline subtraction.", height=7.4)
    specs = [("within", .10, "Within-input comparisons", "Canonical SMILES · different seeds"),
             ("cross", .56, "Cross-SMILES comparisons", "Equivalent SMILES · matched seeds")]
    for kind, x, title, subtitle in specs:
        rows = data["correlations"][kind]
        ax = fig.add_axes([x, .237, .34, .411])
        for row in rows:
            ax.plot([0, 1], [row["change"], row["residual"]], color=GREY, linewidth=1.1, marker="o", markersize=4, alpha=.9)
        med = [statistics.median(r[k] for r in rows) for k in ["change", "residual"]]
        ax.plot([0, 1], med, color=GREEN, linewidth=3, marker="o", markersize=9, zorder=5)
        for pos, value in enumerate(med):
            ax.annotate(f"{value:.2f}", (pos, value), xytext=(0, 12), textcoords="offset points", ha="center", color=GREEN, fontsize=14, weight="bold")
        ax.set(xlim=(-.28, 1.28), ylim=(0, 1.0), yticks=[0, .25, .5, .75, 1],
               xticks=[0, 1], xticklabels=["Total change", "Residual only"])
        ax.grid(axis="y", color=GREY, linewidth=.6, alpha=.6)
        ax.tick_params(length=0, pad=8)
        for spine in ax.spines.values(): spine.set_visible(False)
        if kind == "within": ax.set_ylabel("Pearson correlation", labelpad=10)
        fig.text(x+.17, .724, title, ha="center", fontsize=15, weight="bold")
        fig.text(x+.17, .688, subtitle+f" · {len(rows)} pairs", ha="center", fontsize=10.7, color=MUTED)
    fig.text(.055, .159, "Green lines are group medians; grey lines are individual strict-QC pairs. Pairs share runs and are not independent biological replicates.", fontsize=10.5, color=MUTED)
    save_fig(fig, out, "05_baseline_correlations")



def main():
    root = Path(__file__).resolve().parent
    out = root / "figures" / "study"
    out.mkdir(parents=True, exist_ok=True)
    facts = root / "analysis" / "publication_facts.json"
    data = read_data(root, facts)
    setup_matplotlib()
    for fn in (plot_yield, plot_matrix, plot_ratios, plot_runtime, plot_correlations):
        fn(data, out)
    print("Built five study figures from checked evidence.")

if __name__ == "__main__":
    main()
