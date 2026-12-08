"""Publish the offline atorvastatin report from the actual v3 tables."""
import json
from pathlib import Path
from scientific_report import PUBLISHED_CHECKPOINT_SHA256, write_report

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from markdown_it import MarkdownIt
from html import escape

root=Path(__file__).resolve().parent
publication = root/"publication"
for name in ("article",):
    source = (publication/(name+".md")).read_text(encoding="utf-8")
    title = source.splitlines()[0].lstrip("# ")
    page = '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
    page += '<title>'+escape(title)+'</title><style>body{font:18px/1.58 system-ui,sans-serif;max-width:760px;margin:3rem auto;padding:0 1.2rem;color:#172624}h1{font-size:2.6rem;line-height:1.12}h2{font-size:1.32rem;margin-top:1.8rem}a{color:#116a60}</style><main>'
    (publication/(name+".html")).write_text(page+MarkdownIt().enable("table").render(source)+'</main></html>',encoding="utf-8")
data=root/"analysis"
s=json.loads((data/"summary.json").read_bytes())
qc=pd.read_csv(data/"coverage.csv")
ratios=pd.read_csv(data/"ratios.csv")
ratios=ratios[ratios.vector=="residual"].copy()
labels={"reference_aromatic":"Canonical","kekule":"Kekulé","random_1":"Traversal 1","random_2":"Traversal 2"}
ratios["condition_label"]=ratios.condition.map(labels)
core=qc[~qc.replay]
qc_forms = []
for condition, label in labels.items():
    rows = core[core.condition == condition]
    saved = rows[rows.saved]
    qc_forms.append(dict(representation=label, planned=len(rows), saved=len(saved),
                         terminal=int(saved.terminal_id.isin([1, 106]).sum()),
                         token_cap=int(saved.reason.str.contains("token_cap").sum()),
                         direction_conflict=int(saved.reason.str.contains("direction_conflict").sum()),
                         eligible=int(saved.eligible.sum()), median_tokens=saved.tokens.median()))
qc_forms = pd.DataFrame(qc_forms)
qc_forms.to_csv(data/"qc_by_representation.csv", index=False)
markers=pd.read_csv(data/"markers.csv")
figdir=root/"figures"
figdir.mkdir(exist_ok=True)
plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.family":"DejaVu Sans","svg.fonttype":"none","pdf.fonttype":42})
def save(fig,name):
    for ext in ("svg","pdf","png"):
        fig.savefig(figdir/(name+"."+ext),dpi=300,bbox_inches="tight",facecolor="white")
    plt.close(fig)

fig,axes=plt.subplots(1,3,figsize=(10,3.8),sharey=True,layout="constrained")
for p,ax in enumerate(axes):
    eligible=core[core.profile==p].pivot(index="condition",columns="seed",values="eligible").reindex(labels)
    if not eligible.empty:
        for i,c in enumerate(eligible.index):
            for k,seed in enumerate(eligible.columns):
                row=core[(core.profile==p)&(core.condition==c)&(core.seed==seed)].iloc[0]
                state="Pass" if row.eligible else ("QC fail" if row.saved else "Unrun")
                ax.text(k,i,state,ha="center",va="center",fontsize=9,color="#106056" if row.eligible else "#784233")
    ax.set(title=f"A549 profile {p}",xticks=range(3),xticklabels=[101,202,303],xlim=(-.5,2.5),ylim=(3.5,-.5),yticks=range(4),yticklabels=list(labels.values()),xlabel="Sampling seed")
fig.suptitle("Atorvastatin expression eligibility",weight="bold")
save(fig,"coverage")
if (data/"pairs.csv").exists():
    pairs=pd.read_csv(data/"pairs.csv")
    pairs=pairs[pairs.vector=="residual"]
    fig,axes=plt.subplots(1,3,figsize=(11,4),layout="constrained",sharey=True)
    for p,ax in enumerate(axes):
        for i,c in enumerate(labels):
            vals=pairs[(pairs.profile==p)&(pairs.condition==c)].rms_difference.to_numpy()
            if len(vals):
                ax.scatter(i+np.linspace(-.11,.11,len(vals)),vals,color="#116a60" if i else "#566663",s=27)
                if len(vals)==3: ax.hlines(np.median(vals),i-.21,i+.21,color="#15221f")
        ax.set(title=f"A549 profile {p}",xticks=range(4),xticklabels=["Canonical\nseed pairs","Kekulé","Traversal\n1","Traversal\n2"],xlim=(-.5,3.5))
    axes[0].set_ylim(0, 1.08 * pairs.rms_difference.max() if pairs.rms_difference.max() > 0 else 1)
    axes[0].set_ylabel("Residual RMS difference (log1p)")
    fig.suptitle("Canonical sampling and matched-seed SMILES comparisons",weight="bold")
    save(fig,"distances")

matrix = pd.read_csv(data/"residual_matrix.csv")
if len(matrix):
    fig, axes = plt.subplots(1, 3, figsize=(12.7, 5), layout="constrained")
    colors = LinearSegmentedColormap.from_list("residual", ["#f3f8f6", "#8ac6b9", "#176d64", "#073a36"])
    colors.set_bad("#c3c3c3")
    maximum = matrix.residual_rmsd.max()
    ticks = [f"{letter} {seed}" for letter in "ABCD" for seed in (101, 202, 303)]
    for profile, ax in enumerate(axes):
        run_order = [f"atorvastatin__p{profile}__{kind}__s{seed}" for kind in labels for seed in (101,202,303)]
        grid = pd.DataFrame(np.nan, index=run_order, columns=run_order)
        for row in matrix[matrix.profile==profile].itertuples():
            grid.loc[row.run_a,row.run_b] = grid.loc[row.run_b,row.run_a] = row.residual_rmsd
        image = ax.imshow(grid, cmap=colors, vmin=0, vmax=maximum if maximum>0 else 1, interpolation="none")
        ax.set(title=f"A549 profile {profile}", xticks=range(12), yticks=range(12))
        ax.set_xticklabels(ticks, rotation=90, fontsize=7)
        ax.set_yticklabels(ticks, fontsize=7)
    bar = fig.colorbar(image, ax=axes, shrink=.78, label="Residual RMS difference (log1p)")
    if maximum == 0:
        bar.set_ticks([0])
    fig.suptitle("Pairwise distances across eligible atorvastatin predictions", weight="bold")
    fig.supxlabel("A  Canonical     B  Kekulé     C  Traversal 1     D  Traversal 2     •     Grey  unavailable", fontsize=10)
    save(fig, "residual_matrix")

if s["archive_sha256"] == PUBLISHED_CHECKPOINT_SHA256:
    from report_figures import build as build_report_figures
    build_report_figures(root)
    write_report(root)
else:
    # Keep the checkpoint summary available for all other acquisitions.
    def fmt(x,precision=4):
        return "—" if pd.isna(x) else f"{x:.{precision}g}"
    valid=ratios.dropna(subset=["ratio"])
    flags=int((valid.ratio>2).sum())
    lines=["# Atorvastatin and equivalent SMILES","",
           f"CellGemma generated {s['primary_saved']} of 36 planned atorvastatin calls on an NVIDIA L4. {s['primary_eligible']} passed expression QC. The separate identical-seed replay {'passed' if s['replay_pass'] else 'did not pass all checks'}. {len(valid)} of nine representation-to-sampling ratios were estimable.","",
           "## Results",""]
    if s["primary_saved"] == 36:
        counts = dict(zip(qc_forms.representation, qc_forms.eligible))
        lines += [f"The canonical aromatic string yielded {counts['Canonical']}/9 eligible predictions. The same atom traversal written in Kekulé notation yielded {counts['Kekulé']}/9. The two reordered aromatic strings yielded {counts['Traversal 1']}/9 and {counts['Traversal 2']}/9. "
                  "The difference in output eligibility is directly observed. A missing expression comparison has no numerical effect-size estimate.", ""]
    if len(valid):
        lines.append(f"The estimable ratios ranged from {fmt(valid.ratio.min())} to {fmt(valid.ratio.max())}. {flags} of {len(valid)} exceeded the exploratory engineering threshold of 2. Each ratio compares a specific representation with canonical SMILES in one profile. Only available, complete three-seed contrasts contribute.")
    else:
        lines.append("The eligible predictions did not supply the complete contrasts required to estimate a representation-to-sampling ratio.")
    lines+=["","| A549 profile | Representation | Canonical pairs | Matched pairs | Canonical median RMSD | Alternative median RMSD | Ratio | Both responses weak |","|---|---|---:|---:|---:|---:|---:|---|"]
    for r in ratios.itertuples():
        weak="—" if pd.isna(r.both_weak) else ("Yes" if r.both_weak else "No")
        lines.append(f"| {r.profile} | {r.condition_label} | {r.canonical_pairs}/3 | {r.matched_pairs}/3 | {fmt(r.canonical_median_rmsd)} | {fmt(r.alternative_median_rmsd)} | {fmt(r.ratio)} | {weak} |")
    lines+=["","## Completion and expression quality by SMILES", "",
            "| Representation | Acquired | Terminal token | Hit ceiling | Gene in both directions | Eligible | Median generated tokens |",
            "|---|---:|---:|---:|---:|---:|---:|"]
    for r in qc_forms.itertuples():
        lines.append(f"| {r.representation} | {r.saved}/{r.planned} | {r.terminal} | {r.token_cap} | {r.direction_conflict} | {r.eligible} | {fmt(r.median_tokens, 5)} |")
    lines += ["", "A call can reach the ceiling and contain a direction conflict. Eligibility requires a documented end, a valid gene list and finite reconstruction. Each primary call contributes once to the denominator for its representation.", "",
              "![Eligibility for each scheduled condition and seed](figures/coverage.svg)", ""]
    if (figdir/"distances.svg").exists(): lines+=["![Observed residual distances by profile](figures/distances.svg)","Points are individual eligible pairs. A line marks the median only when all three pairs are available.",""]
    if len(matrix): lines+=["![Residual-expression distances for all condition and seed pairs in each profile](figures/residual_matrix.svg)","Each square compares two complete residual vectors from the same A549 profile. All panels share one scale. Grey squares indicate missing or ineligible predictions. The technical replay is excluded.",""]
    if (data/"pairs.csv").exists():
        measured = pd.read_csv(data/"pairs.csv")
        residual = measured[measured.vector=="residual"]
        total = measured[measured.vector=="change"]
        dedup = pd.read_csv(data/"ratios.csv")
        dedup = dedup[(dedup.vector=="residual_dedup") & dedup.ratio.notna()]
        lines += ["## Total change, residuals and duplicate handling", "",
                  f"Across {len(residual)} eligible canonical-seed or matched-seed pairs, median Pearson correlation was {fmt(total.pearson.median())} for total change and {fmt(residual.pearson.median())} after baseline subtraction. Median signed top-50 Jaccard overlap was {fmt(total.top50_jaccard.median())} and {fmt(residual.top50_jaccard.median())}, respectively. Absolute pairwise RMS differences within a profile are unaffected by subtracting the same baseline, up to rounding.", ""]
        for r in dedup.itertuples():
            lines += [f"- Profile {r.profile}, {labels[r.condition]} had a residual ratio of {fmt(r.ratio)} after keeping only the first occurrence of each gene within a direction."]
        lines.append("")
    lines+=["## Pharmacological context","","The table summarizes all eligible primary predictions. Values are predicted residual changes beyond the shared Tahoe mean shift, in normalized log1p units. An A549 lung cancer cell input cannot establish hepatic pharmacology or clinical effects.","",
            "| Gene | Eligible calls | Nonzero residual | Minimum | Median | Maximum |","|---|---:|---:|---:|---:|---:|"]
    for g,sub in markers.groupby("gene",sort=False):
        x=sub.residual
        lines.append(f"| {g} | {len(x)} | {(x!=0).sum()} | {fmt(x.min())} | {fmt(x.median())} | {fmt(x.max())} |")
    lines+=["","## Scope and reproducibility","",
            "This is a post-pilot, single-compound study of 1.0 µM atorvastatin free acid. All inputs use Compound_X, the original cloud prompts, the pinned CellGemma/Tahoe revisions, native BF16, seeds 101/202/303 and a 12,200-token ceiling. Four equivalent SMILES were tested separately in each of three A549 profiles. The prior panobinostat study is separate. All completed acquisitions remain in the archive, including failures. A failed member or a near-zero sampling denominator makes its prespecified ratio unavailable.","",
            f"Total generation time including replay was {s['seconds']/60:.2f} minutes and peak allocated GPU memory was {s['max_peak_gib']:.2f} GiB. Canonical atorvastatin at profile 0 and seed 101 {'matched' if s['previous_canonical_token_match'] else 'did not match'} the previous L4 canonical control token for token. An independent application of the official decoder checked the eligible full expression vectors. Seeds and source profiles are computational controls. Canonicalization normalizes the textual input. This experiment assesses sensitivity to raw equivalent SMILES before normalization.","",
            ""]
    lines += [
        "## Inputs and comparison design", "",
        "![Verified structure and SMILES for atorvastatin free acid](figures/figure_1_identity.svg)", "",
        "![Within-profile comparison of sampling and representation differences](figures/figure_2_design.svg)", "",
        "The Tahoe decoder reconstructs predicted expression from generated signed genes and a baseline. "
        "Total change subtracts the source cell's expression from the reconstructed expression. "
        "Residual change instead subtracts the expected baseline after the global mean shift. "
        "The primary comparison uses the residual. Each cell profile contributes its own sampling denominator.", "",
        "A ratio above 2 flags a comparison for engineering follow-up. For both sides of each complete contrast, "
        "we also compare residual RMS magnitude with the RMS baseline shift. When both median relative magnitudes "
        "are at most 0.10, the responses are weak even if their ratio is large.", "",
        "## Sources", "",
        "[CellGemma model card](https://gemma.ai/models/cellgemma/model-card/) · "
        "[Official inference and expression reconstruction](https://gemma.ai/models/cellgemma/inference/) · "
        "[CellGemma weights and decoder](https://huggingface.co/google/cellgemma-e4b) · "
        "[Tahoe-100M dataset](https://huggingface.co/datasets/tahoebio/Tahoe-100M) · "
        "[Atorvastatin free acid, PubChem CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823)", "",
        "## Reanalysis files", "",
    ]
    resources = {
        "Protocol amendment": "PROTOCOL.md",
        "Run-level QC": "analysis/coverage.csv",
        "QC by representation": "analysis/qc_by_representation.csv",
        "Primary and sensitivity ratios": "analysis/ratios.csv",
        "Nine-gene panel": "analysis/markers.csv",
        "All measured pairwise metrics": "analysis/pairs.csv",
        "Residual expression distance matrices": "analysis/residual_matrix.csv",
        "Duplicate-handling sensitivity": "analysis/duplicate_handling.csv",
        "Executed notebook": "Atorvastatin_v3.saved.ipynb",
        "Raw inference records and expression vectors (ZIP)": "Atorvastatin_v3_37.zip",
        "Scientific article": "publication/article.html",
        "Three LinkedIn drafts and selection": "publication/linkedin_posts.html",
        "Selected LinkedIn post": "publication/linkedin_selected.md",
        "LinkedIn visual (1080 × 1350)": "figures/linkedin_visual.png",
        "Source audit and pinned revisions": "../CellGemma_results/sources/SOURCE_AUDIT.md",
        "Separate panobinostat diagnostic report": "../followup/RESULTS.html",
    }
    lines.append(" · ".join(f"[{label}]({path})" for label, path in resources.items() if (root/path).is_file()))
    body="\n".join(lines)+"\n"
    (root/"RESULTS.md").write_text(body,encoding="utf-8")
    style="body{font:17px/1.53 Arial,sans-serif;max-width:1000px;margin:3rem auto;padding:0 1.2rem;color:#172624}h1{font-size:clamp(2rem,4vw,3.6rem)}h2{border-top:1px solid #cad5d2;padding-top:1rem}table{border-collapse:collapse;font-size:.88em;width:100%}td,th{border-bottom:1px solid #cad5d2;padding:.4rem}img{width:100%}a{color:#116a60}"
    (root/"RESULTS.html").write_text('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Atorvastatin SMILES study</title><style>'+style+'</style><main>'+MarkdownIt().enable("table").render(body)+'</main></html>',encoding="utf-8")
