#!/usr/bin/env python3
"""Rebuild the publication figures and 1080 x 1350 social animation.

Reads the archived analysis tables and independently checked publication facts.
Does not modify raw runs, analysis tables, or the report. PNG, SVG and PDF figures
share one source. GIF and MP4 are built from the same timed storyboard.

Example:
    python atorvastatin/publication/build_visuals.py
    python atorvastatin/publication/build_visuals.py --skip-animation
    python atorvastatin/publication/build_visuals.py --media-only

Dependencies: numpy, matplotlib, Pillow; ffmpeg for MP4. No inference is performed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import tempfile
import textwrap
import zipfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from PIL import Image, ImageDraw, ImageFont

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
    fig = figure_base(1, "Equivalent structures, unequal QC yield", "Eligible primary calls out of nine per representation. The second column changes one filtering rule.")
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
    fig = figure_base(2, "All 36 primary calls remain visible", "Green = eligible. Amber = failed strict QC. Letters identify overlapping reasons; the exact replay is excluded.", height=7.1)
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
    fig = figure_base(3, "Two expression comparisons could be estimated", "Complete three-seed data were required for each source-profile × alternative-SMILES contrast.")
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
    fig = figure_base(4, "Most generation time produced failed-QC output", "Time across the 36 primary calls. Model loading, downloads and the exact replay are excluded.")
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
    fig = figure_base(5, "Agreement depends on the shared baseline", "Each line connects the same pair of predictions before and after mean-shift baseline subtraction.", height=7.4)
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


class Slide:
    """A 2× antialiased social canvas with deterministic typesetting."""
    W, H, SCALE = 1080, 1350, 2

    def __init__(self, number, kicker, scene_count=6):
        self.img = Image.new("RGB", (self.W*self.SCALE, self.H*self.SCALE), WHITE)
        self.draw = ImageDraw.Draw(self.img)
        self.text(64, 58, "MOSAIC", 30, bold=True, color=GREEN)
        self.text(64, 110, kicker, 24, bold=True, color=GREEN)
        for i in range(scene_count):
            self.rect(820+i*30, 68, 20, 20, GREEN if i == number-1 else GREY)
        self.line(64, 1218, 1016, 1218, GREY, 2)
        self.text(64, 1242, AUTHOR, 24, bold=True, color=GREEN)
        self.text(64, 1285, "Atorvastatin · A549 · computational audit", 22, color=MUTED)

    def font(self, size, bold=False, mono=False):
        if mono:
            path = Path("/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf")
        else:
            path = Path("/usr/share/fonts/opentype/urw-base35") / ("NimbusSans-Bold.otf" if bold else "NimbusSans-Regular.otf")
            if not path.exists():
                path = Path("/usr/share/fonts/truetype/dejavu") / ("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")
        return ImageFont.truetype(str(path), round(size*self.SCALE))

    def text(self, x, y, text, size, bold=False, color=INK, mono=False, max_width=None, spacing=1.12):
        font = self.font(size, bold, mono)
        lines = []
        for original in str(text).split("\n"):
            if not max_width:
                lines.append(original)
                continue
            words = original.split()
            line = ""
            for word in words:
                candidate = (line+" "+word).strip()
                if self.draw.textlength(candidate, font=font) > max_width*self.SCALE and line:
                    lines.append(line); line = word
                else:
                    line = candidate
            lines.append(line)
        for i, line in enumerate(lines):
            self.draw.text((round(x*self.SCALE), round((y+i*size*spacing)*self.SCALE)), line, font=font, fill=color)
        return y + len(lines)*size*spacing

    def rect(self, x, y, w, h, color, outline=None, width=1):
        self.draw.rectangle([round(x*self.SCALE), round(y*self.SCALE), round((x+w)*self.SCALE), round((y+h)*self.SCALE)], fill=color, outline=outline, width=width*self.SCALE)

    def line(self, x1, y1, x2, y2, color, width=1):
        self.draw.line([round(x1*self.SCALE), round(y1*self.SCALE), round(x2*self.SCALE), round(y2*self.SCALE)], fill=color, width=width*self.SCALE)

    def squares(self, x, y, count, total=9, size=47, gap=9, fail=GREY):
        for i in range(total):
            self.rect(x+i*(size+gap), y, size, size, GREEN if i < count else fail)

    def finish(self):
        return self.img.resize((self.W, self.H), Image.Resampling.LANCZOS)


def slide_identity(data):
    s = Slide(1, "CELLGEMMA / THE TEST")
    s.text(64, 188, "Same molecule.\nFour SMILES strings.", 79, bold=True, spacing=1.07)
    s.text(64, 394, "Atorvastatin free acid · 1 µM", 35, color=MUTED)
    for i, condition in enumerate(ORDER):
        y = 492 + i*125
        s.rect(64, y, 60, 60, GREEN)
        s.text(82, y+10, "ABCD"[i], 35, bold=True, color=WHITE)
        s.text(150, y-1, LABELS[condition], 35, bold=True)
        smiles = data["chemistry"][condition]["smiles"]
        snippet = smiles[:54] + "…" if len(smiles) > 54 else smiles
        s.text(150, y+50, snippet, 21, mono=True, color=MUTED)
    s.line(64, 1019, 1016, 1019, GREY, 2)
    s.text(64, 1050, "3 source profiles × 3 seeds × 4 strings", 33, bold=True)
    s.text(64, 1100, "36 primary calls + 1 exact replay", 31, color=MUTED)
    s.text(64, 1150, "Same encoded identity. Drug-name field: Compound_X.", 26, color=MUTED)
    return s.finish()


def slide_yield(data):
    s = Slide(2, "OUTPUT QUALITY / STRICT RULES")
    s.text(64, 188, "Equivalent SMILES.\nDifferent QC yields.", 79, bold=True, spacing=1.07)
    s.text(64, 394, "Eligible predictions out of nine per string", 34, color=MUTED)
    for i, condition in enumerate(ORDER):
        y = 521+i*135
        s.text(64, y+2, LABELS[condition], 33)
        s.squares(323, y, data["strict"][i], size=48, gap=10)
        s.text(884, y-4, f"{data['strict'][i]} / 9", 39, bold=True)
    s.rect(64, 1090, 952, 86, AMBER_PALE)
    s.text(86, 1108, "Kekulé produced text; none met strict expression QC.", 28, bold=True, color="#80581d")
    s.text(64, 1031, "Green: eligible. Grey: failed strict QC.", 26, color=MUTED)
    return s.finish()


def slide_sensitivity(data):
    s = Slide(3, "QC SENSITIVITY / POST HOC")
    s.text(64, 188, "One QC rule changes\none result.", 79, bold=True, spacing=1.07)
    s.text(64, 394, "Kekulé representation", 34, color=MUTED)
    s.text(64, 496, "0/9", 158, bold=True, color=AMBER)
    s.text(635, 496, "1/9", 158, bold=True, color=GREEN)
    s.text(64, 677, "Strict QC", 33, bold=True)
    s.text(635, 677, "Vocabulary filtered", 33, bold=True)
    s.line(404, 597, 574, 597, GREY, 5)
    s.line(550, 574, 574, 597, GREY, 5)
    s.line(550, 620, 574, 597, GREY, 5)
    s.rect(64, 778, 952, 278, PALE)
    s.text(88, 801, "Vocabulary-filtering rule", 30, bold=True, color=GREEN)
    s.text(88, 851, "Ignore tokens outside the evaluated gene vocabulary.", 33, max_width=890)
    s.text(88, 947, "Keep completion, contradiction and numeric rules.", 33, max_width=890)
    s.text(64, 1100, "Sensitivity analysis only.\nThe strict results remain the primary analysis.", 30, color=MUTED, spacing=1.2)
    return s.finish()


def slide_ratios(data):
    s = Slide(4, "EXPRESSION COMPARISONS / COMPLETE DATA")
    s.text(64, 188, "Only 2 of 9\ncomparisons were complete.", 72, bold=True, spacing=1.1)
    s.text(64, 394, "Representation-to-sampling ratio", 34, color=MUTED)
    x0, width, rowh = 265, 242, 144
    for j, c in enumerate(ORDER[1:]):
        s.text(x0+j*(width+6)+15, 510, LABELS[c], 29, bold=True)
    for p in range(3):
        y = 572+p*(rowh+9)
        s.text(64, y+51, f"Profile {p}", 31)
        for j, c in enumerate(ORDER[1:]):
            value = data["ratios"][p,c]
            x = x0+j*(width+6)
            s.rect(x, y, width, rowh, PALE if value is not None else "#f3f5f3")
            if value is not None:
                s.text(x+38, y+32, f"{value:.2f}×", 57, bold=True, color=GREEN)
            else:
                s.text(x+27, y+40, "Not\nestimable", 29, color=MUTED, spacing=1.1)
    s.text(64, 1064, "Both ratios were below the 2× exploratory flag.", 31, bold=True, color=GREEN)
    s.text(64, 1121, "Seven missing contrasts prevent a general conclusion\nabout equivalent-SMILES expression consistency.", 28, color=MUTED, spacing=1.2)
    return s.finish()


def slide_runtime(data):
    s = Slide(5, "COMPUTE / 36 PRIMARY CALLS")
    s.text(64, 195, f"{100*data['fail_fraction']:.1f}%", 167, bold=True, color=AMBER)
    s.text(64, 408, "of generation time went\nto failed-QC runs.", 67, bold=True, spacing=1.1)
    y = 680
    total = data["pass_minutes"]+data["fail_minutes"]
    widthpass = 952*data["pass_minutes"]/total
    s.rect(64, y, widthpass, 128, GREEN)
    s.rect(64+widthpass, y, 952-widthpass, 128, AMBER)
    s.text(64, 856, f"{data['pass_minutes']:.1f} min", 50, bold=True, color=GREEN)
    s.text(64, 918, "Eligible", 31, color=MUTED)
    s.text(600, 856, f"{data['fail_minutes']:.1f} min", 50, bold=True, color=AMBER)
    s.text(600, 918, "Failed strict QC", 31, color=MUTED)
    s.line(64, 1000, 1016, 1000, GREY, 2)
    s.text(64, 1035, f"{total:.1f} minutes of generation in total", 36, bold=True)
    s.text(64, 1105, "Excludes loading, downloads and the exact replay.\nThese are output-quality outcomes, not drug effects.", 28, color=MUTED, spacing=1.2)
    return s.finish()


def slide_conclusion(data):
    s = Slide(6, "WHAT THIS AUDIT SUPPORTS")
    s.text(64, 188, "Check the output\nbefore the pathway chart.", 77, bold=True, spacing=1.1)
    items = [
        ("01", "Same molecule. Different QC yield.", "The result depends on the recorded output rules."),
        ("02", "Most expression contrasts were incomplete.", "Two estimable ratios cannot establish broad invariance."),
        ("03", "Keep the conclusion bounded.", "One drug, A549 profiles, one model configuration."),
    ]
    for i, (num, title, sub) in enumerate(items):
        y = 495+i*188
        s.rect(64, y, 55, 55, GREEN)
        s.text(72, y+13, num, 27, bold=True, color=WHITE)
        s.text(147, y-3, title, 36, bold=True, max_width=862)
        s.text(147, y+84, sub, 28, color=MUTED, max_width=845)
    s.rect(64, 1100, 952, 80, PALE)
    s.text(86, 1120, "No claim about clinical efficacy or memorization.", 29, bold=True, color=GREEN)
    return s.finish()


def build_poster(data):
    s = Slide(2, "CELLGEMMA / ATORVASTATIN AUDIT", scene_count=0)
    s.text(64, 184, "Same molecule.\nUnequal QC yield.", 84, bold=True, spacing=1.08)
    s.text(64, 395, "Four equivalent SMILES · 36 primary calls", 33, color=MUTED)
    for i, c in enumerate(ORDER):
        y = 511+i*116
        s.text(64, y+5, LABELS[c], 32)
        s.squares(323, y, data["strict"][i], size=48, gap=10)
        s.text(884, y-3, f"{data['strict'][i]}/9", 40, bold=True)
    s.text(64, 988, "2/9 expression contrasts had complete data.", 35, bold=True, color=GREEN)
    complete = [value for key, value in sorted(data["ratios"].items()) if value is not None]
    s.text(64, 1045, f"Estimable ratios: {complete[0]:.2f}× and {complete[1]:.2f}× sampling variation.", 29, color=MUTED)
    s.text(64, 1105, "Kekulé: 0/9 under strict QC; 1/9 after post hoc\nvocabulary filtering. This is a technical audit.", 29, color=MUTED, spacing=1.2)
    return s.finish()


def animation(data, publication, fig_out, skip_mp4=False, use_saved_scenes=False):
    storyboard = fig_out / "storyboard"
    if use_saved_scenes:
        # A media-only rebuild preserves every reviewed scene, poster and report
        # figure byte. Scientific content is read from the existing source PNGs.
        scenes = [Image.open(storyboard / f"scene_{i:02d}.png").convert("RGB") for i in range(1, 7)]
    else:
        factories = [slide_identity, slide_yield, slide_sensitivity, slide_ratios, slide_runtime, slide_conclusion]
        scenes = [factory(data) for factory in factories]
        storyboard.mkdir(parents=True, exist_ok=True)
        for i, img in enumerate(scenes, 1): img.save(storyboard / f"scene_{i:02d}.png")
        build_poster(data).save(publication / "poster.png")
    if any(img.size != (1080, 1350) for img in scenes):
        raise ValueError("Every reviewed storyboard source must be 1080 x 1350 pixels.")
    # Hard cuts keep files compact while every scene remains readable for at
    # least eight seconds. Holds are exact multiples of the MP4's 0.2 s frames.
    durations = [8000, 9000, 9000, 10400, 9000, 9000]
    palette_sample = Image.new("RGB", (1080*3, 1350*2), WHITE)
    for i, img in enumerate(scenes): palette_sample.paste(img, ((i % 3)*1080, (i//3)*1350))
    palette = palette_sample.quantize(colors=128, method=Image.Quantize.MEDIANCUT)
    quantized = [img.quantize(palette=palette, dither=Image.Dither.NONE) for img in scenes]
    gif_path = publication / "CellGemma_LinkedIn.gif"
    quantized[0].save(gif_path, save_all=True, append_images=quantized[1:],
                      duration=durations, loop=0, disposal=2, optimize=True)
    if gif_path.stat().st_size > 500*1024:
        raise ValueError("GIF exceeds the publication media budget of 500 KiB.")
    mp4_meta = None
    if not skip_mp4:
        ffmpeg = shutil.which("ffmpeg")
        if not ffmpeg: raise RuntimeError("ffmpeg is required for MP4; use --skip-mp4 if only GIF is desired")
        with tempfile.TemporaryDirectory(prefix="cellgemma-publication-") as temp:
            temp = Path(temp)
            lines = ["ffconcat version 1.0"]
            for i, (frame, duration) in enumerate(zip(scenes, durations)):
                filename = f"frame_{i:03d}.png"
                frame.save(temp / filename)
                lines.extend([f"file {filename}", f"duration {duration/1000:.3f}"])
            lines.append(f"file frame_{len(scenes)-1:03d}.png")
            (temp / "timeline.txt").write_text("\n".join(lines)+"\n")
            subprocess.run([ffmpeg, "-hide_banner", "-loglevel", "error", "-y", "-f", "concat", "-safe", "0",
                            "-i", str(temp / "timeline.txt"), "-vf", "fps=5,format=yuv420p", "-t", f"{sum(durations)/1000:.3f}",
                            "-c:v", "libx264", "-preset", "slow", "-tune", "stillimage", "-crf", "27", "-movflags", "+faststart", "-an",
                            str(publication / "CellGemma_LinkedIn.mp4")], check=True)
        mp4_path = publication / "CellGemma_LinkedIn.mp4"
        if mp4_path.stat().st_size > 500*1024:
            raise ValueError("MP4 exceeds the publication media budget of 500 KiB.")
        mp4_meta = {"width": 1080, "height": 1350, "codec": "H.264", "pixel_format": "yuv420p",
                    "frames_per_second": 5, "crf": 27, "bytes": mp4_path.stat().st_size, "sha256": sha(mp4_path)}
    # A contact sheet supports content and typography review without playback.
    if not use_saved_scenes:
        sheet = Image.new("RGB", (1080, 900), WHITE)
        for i, img in enumerate(scenes): sheet.paste(img.resize((360, 450), Image.Resampling.LANCZOS), ((i % 3)*360, (i//3)*450))
        sheet.save(fig_out / "storyboard_contact_sheet.png")
    return {"width": 1080, "height": 1350, "duration_seconds": sum(durations)/1000,
            "scene_hold_seconds": [x/1000 for x in durations], "scenes": len(scenes), "transitions": "hard cuts",
            "gif": {"width": 1080, "height": 1350, "frames": 6, "palette_colors": 128,
                    "bytes": gif_path.stat().st_size, "sha256": sha(gif_path)}, "mp4": mp4_meta}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_root = Path(__file__).resolve().parents[1]
    parser.add_argument("--study-root", type=Path, default=default_root)
    parser.add_argument("--facts", type=Path)
    parser.add_argument("--figure-dir", type=Path)
    parser.add_argument("--skip-animation", action="store_true")
    parser.add_argument("--skip-mp4", action="store_true")
    parser.add_argument("--media-only", action="store_true", help="Encode the existing six source PNGs without rewriting figures, storyboard or poster.")
    args = parser.parse_args()
    if args.media_only and args.skip_animation:
        parser.error("--media-only and --skip-animation cannot be combined")
    root = args.study_root.resolve()
    publication = root / "publication"
    fig_out = args.figure_dir or root / "figures" / "publication"
    facts_path = args.facts or root / "analysis" / "publication_facts.json"
    if not facts_path.exists(): raise FileNotFoundError("Run the independent publication audit first: " + str(facts_path))
    publication.mkdir(parents=True, exist_ok=True)
    fig_out.mkdir(parents=True, exist_ok=True)
    data = read_data(root, facts_path)
    if not args.media_only:
        setup_matplotlib()
        for fn in [plot_yield, plot_matrix, plot_ratios, plot_runtime, plot_correlations]: fn(data, fig_out)
    timing = None
    if not args.skip_animation:
        timing = animation(data, publication, fig_out, args.skip_mp4, use_saved_scenes=args.media_only)
    manifest = {
        "generator": "build_visuals.py", "generator_sha256": sha(__file__),
        "inputs": {str(p.relative_to(root)): sha(p) for p in [facts_path, root/"analysis"/"coverage.csv", root/"analysis"/"ratios.csv", root/"analysis"/"pairs.csv", root/"Atorvastatin_v3_37.zip"]},
        "strict_eligible": dict(zip(ORDER, data["strict"])),
        "vocabulary_filtering_posthoc_eligible": dict(zip(ORDER, data["sensitivity"])),
        "primary_calls": len(data["calls"]), "runtime_failed_fraction": data["fail_fraction"],
        "animation": timing,
        "scope": "Atorvastatin 1uM, A549 source profiles, native BF16. Descriptive computational audit; no measured treatment response.",
    }
    (publication / "visuals_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(json.dumps({"figures": str(fig_out), "publication": str(publication), "animation": timing}, indent=2))


if __name__ == "__main__":
    main()
