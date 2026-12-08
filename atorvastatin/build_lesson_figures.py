#!/usr/bin/env python3
"""Rebuild the two learning-focused figures from the deposited experiment facts.

Run from the repository root:
    python atorvastatin/build_lesson_figures.py

No model download or new inference is required. SVG, PNG and PDF versions use
exactly the same data and layout. The generation-efficiency denominator includes
all 36 primary attempts; the separate technical replay is excluded.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
INK = "#172925"
GREEN = "#006756"
AMBER = "#9a651d"
MUTED = "#52665e"
LINE = "#c8d6cf"
PALE = "#eef3ef"
WHITE = "#ffffff"


def configure_fonts() -> None:
    for name in ("NimbusSans-Regular.otf", "NimbusSans-Bold.otf"):
        path = Path("/usr/share/fonts/opentype/urw-base35") / name
        if path.is_file():
            font_manager.fontManager.addfont(path)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Nimbus Sans", "DejaVu Sans"],
        "font.size": 12,
        "text.color": INK,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "svg.hashsalt": "cellgemma-atorvastatin-lessons-v1",
    })


def write_figure(fig, destination: Path, stem: str, title: str) -> None:
    metadata = {"Author": "Michał Babula", "Title": title,
                "CreationDate": None, "ModDate": None}
    fig.savefig(destination / f"{stem}.png", dpi=220, facecolor=WHITE)
    fig.savefig(destination / f"{stem}.svg", facecolor=WHITE,
                metadata={"Date": None, "Creator": "Michał Babula"})
    fig.savefig(destination / f"{stem}.pdf", facecolor=WHITE, metadata=metadata)
    plt.close(fig)


def validate_facts(facts: dict) -> dict:
    counts = facts["run_counts"]
    runtime = facts["runtime"]["strict"]
    total = int(counts["primary_saved"])
    passed = int(counts["strict_primary_eligible"])
    excluded = total - passed
    if total != 36 or passed != 22:
        raise ValueError("The experiment counts changed; review figure wording.")
    if runtime["eligible_runs"] != passed or runtime["excluded_runs"] != excluded:
        raise ValueError("Run counts and runtime allocation disagree.")
    minutes = float(runtime["primary_total_minutes"])
    passed_minutes = float(runtime["eligible_minutes"])
    excluded_minutes = float(runtime["excluded_minutes"])
    if not math.isclose(minutes, passed_minutes + excluded_minutes, abs_tol=1e-8):
        raise ValueError("Generation-time components do not sum to the total.")
    if not math.isclose(excluded_minutes / minutes, runtime["excluded_fraction"], abs_tol=1e-10):
        raise ValueError("Excluded generation-time fraction is inconsistent.")
    gene = next(row for row in facts["gene_panel"]["strict"] if row["gene"] == "HMGCR")
    if gene["n_runs"] != passed or gene["nonzero_residual_runs"] != 0:
        raise ValueError("The HMGCR example no longer describes every eligible output.")
    if any(float(gene[k]) != 0.0 for k in ("residual_min", "residual_max", "residual_median")):
        raise ValueError("Expected a zero HMGCR residual in the strict-QC outputs.")
    return {
        "primary_attempts": total,
        "strict_passes": passed,
        "strict_exclusions": excluded,
        "primary_generation_minutes": minutes,
        "passing_generation_minutes": passed_minutes,
        "excluded_generation_minutes": excluded_minutes,
        "strict_pass_percent": 100 * passed / total,
        "excluded_generation_percent": 100 * excluded_minutes / minutes,
        "all_attempt_generation_minutes_per_strict_pass": minutes / passed,
        "HMGCR_median_total_change": float(gene["total_change_median"]),
        "HMGCR_residual": 0.0,
        "HMGCR_strict_output_count": passed,
    }


def compute_efficiency(values: dict, out: Path) -> None:
    fig = plt.figure(figsize=(10.5, 5.2), facecolor=WHITE)
    fig.text(.055, .95, "Passing outputs and the time they use", fontsize=20,
             weight="bold", va="top")
    fig.text(.055, .875, "The same strict quality checks, two different denominators.",
             fontsize=12.4, color=MUTED, va="top")
    for x, color, label in ((.055, GREEN, "Passed strict QC"), (.305, AMBER, "Excluded by strict QC")):
        fig.add_artist(Rectangle((x, .795), .018, .027, transform=fig.transFigure,
                                 facecolor=color, edgecolor="none"))
        fig.text(x + .027, .8085, label, fontsize=11.5, va="center", color=MUTED)

    total = values["primary_attempts"]
    passed = values["strict_passes"]
    total_minutes = values["primary_generation_minutes"]
    passed_minutes = values["passing_generation_minutes"]
    row_specs = [
        (.596, f"Primary attempts  |  {total} total", passed / total,
         f"{passed} outputs", f"{values['strict_exclusions']} outputs"),
        (.355, f"Recorded generation time  |  {total_minutes:.1f} minutes total",
         passed_minutes / total_minutes, f"{passed_minutes:.1f} min",
         f"{values['excluded_generation_minutes']:.1f} min"),
    ]
    for y, label, fraction, passing_label, excluded_label in row_specs:
        x, width, height = .055, .89, .087
        fig.text(x, y + .127, label, fontsize=13.2, weight="bold", va="center")
        for start, span, color, percentage, absolute in (
            (x, width * fraction, GREEN, 100 * fraction, passing_label),
            (x + width * fraction, width * (1 - fraction), AMBER,
             100 * (1 - fraction), excluded_label),
        ):
            fig.add_artist(Rectangle((start, y), span, height, transform=fig.transFigure,
                                     facecolor=color, edgecolor=WHITE, linewidth=1))
            fig.text(start + span / 2, y + height / 2, f"{percentage:.1f}%",
                     fontsize=17, weight="bold", color=WHITE, ha="center", va="center")
            fig.text(start + span / 2, y - .025, absolute, fontsize=11.8,
                     color=MUTED, ha="center", va="top")

    fig.add_artist(Rectangle((.055, .122), .89, .137, transform=fig.transFigure,
                             facecolor=PALE, edgecolor=LINE, linewidth=.7))
    metric = values["all_attempt_generation_minutes_per_strict_pass"]
    fig.text(.08, .191, f"{metric:.2f}", fontsize=30, color=GREEN, weight="bold", va="center")
    fig.text(.255, .216, "generation minutes per usable output", fontsize=14.5,
             weight="bold", va="center")
    fig.text(.255, .165, f"{total_minutes:.2f} min across all {total} attempts ÷ {passed} passing outputs",
             fontsize=12, color=MUTED, va="center")
    fig.text(.055, .057, "Usable = passed this experiment's strict QC; biological accuracy was not assessed.",
             fontsize=10.4, color=MUTED, va="center")
    fig.text(.055, .022, "Generation time excludes the technical replay, setup, downloads, reconstruction and analysis.",
             fontsize=10.1, color=MUTED, va="center")
    write_figure(fig, out, "compute_efficiency", "Strict-QC yield and generation-time allocation")


def baseline_components(values: dict, out: Path) -> None:
    fig = plt.figure(figsize=(10.5, 3.45), facecolor=WHITE)
    fig.text(.055, .94, "HMGCR: where the predicted change comes from", fontsize=19,
             weight="bold", va="top")
    fig.text(.055, .835, "Total predicted change = baseline contribution + model residual", fontsize=12.5,
             color=MUTED, va="top")
    value = f"{values['HMGCR_median_total_change']:+.5f}"
    cards = [
        (.055, "BASELINE CONTRIBUTION", value, "Shared assay mean-shift baseline", PALE, GREEN),
        (.365, "MODEL RESIDUAL", "0", "Additional decoded contribution", WHITE, INK),
        (.675, "TOTAL CHANGE", value, "Relative to source expression", PALE, GREEN),
    ]
    for x, label, number, detail, fill, number_color in cards:
        fig.add_artist(Rectangle((x, .365), .27, .35, transform=fig.transFigure,
                                 facecolor=fill, edgecolor=LINE, linewidth=.8))
        fig.text(x + .135, .651, label, fontsize=10.2, color=MUTED, weight="bold", ha="center")
        fig.text(x + .135, .534, number, fontsize=27, color=number_color, weight="bold", ha="center")
        fig.text(x + .135, .417, detail, fontsize=10.1, color=MUTED, ha="center")
    fig.text(.345, .543, "+", fontsize=24, color=MUTED, ha="center")
    fig.text(.655, .543, "=", fontsize=24, color=MUTED, ha="center")
    fig.text(.055, .265, f"Zero residual in all {values['HMGCR_strict_output_count']} outputs that passed strict QC.",
             fontsize=12.5, weight="bold", va="center")
    fig.text(.055, .166, "The total shown is the median; values are natural-log1p normalized-expression differences.",
             fontsize=10.6, color=MUTED, va="center")
    fig.text(.055, .075, "A zero residual does not establish that the drug has no biological effect.",
             fontsize=10.6, color=MUTED, va="center")
    write_figure(fig, out, "baseline_components", "HMGCR predicted change: baseline and residual")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--facts", type=Path, default=HERE / "analysis" / "publication_facts.json")
    parser.add_argument("--output", type=Path, default=HERE / "figures" / "lessons")
    args = parser.parse_args()
    facts = json.loads(args.facts.read_text(encoding="utf-8"))
    values = validate_facts(facts)
    args.output.mkdir(parents=True, exist_ok=True)
    configure_fonts()
    compute_efficiency(values, args.output)
    baseline_components(values, args.output)
    manifest = {
        "source": "atorvastatin/analysis/publication_facts.json",
        "source_sha256": hashlib.sha256(args.facts.read_bytes()).hexdigest(),
        "metrics": values,
        "interpretation": {
            "usable": "Output passing this experiment's strict QC, not validated biological accuracy.",
            "time": "Recorded primary generation time only; technical replay excluded.",
            "HMGCR": "Median total change; every eligible output has zero residual.",
        },
    }
    (args.output / "figure_data.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(args.output), "metrics": values}, indent=2))


if __name__ == "__main__":
    main()
