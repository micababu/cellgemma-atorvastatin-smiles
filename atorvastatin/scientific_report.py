"""Build the full offline report from the archived atorvastatin study."""
import base64
import hashlib
import json
from html import escape
from pathlib import Path
from string import Template
from xml.etree import ElementTree

import pandas as pd
from markdown_it import MarkdownIt
import report_polish as polish


PUBLISHED_CHECKPOINT_SHA256 = "a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01"
FORMS = {
    "reference_aromatic": ("A", "Canonical aromatic", "Canonical"),
    "kekule": ("B", "Kekulé, same atom order", "Kekulé"),
    "random_1": ("C", "Aromatic traversal 1", "Traversal 1"),
    "random_2": ("D", "Aromatic traversal 2", "Traversal 2"),
}
SECTIONS = {
    "Research questions": ("questions", "Questions"),
    "Methods": ("methods", "Methods"),
    "Results": ("results", "Results"),
    "What did the model add for atorvastatin?": ("genes", "Gene panel"),
    "How to use the findings in practice": ("practice", "Practical use"),
    "Interpretation and limitations": ("limits", "Limits"),
    "Conclusion": ("conclusion", "Conclusion"),
    "Data, methods and references": ("evidence", "Data & sources"),
}
REFERENCES = [
    ("model", "Google DeepMind. CellGemma model card", "https://gemma.ai/models/cellgemma/model-card/"),
    ("guide", "Google. Predict cellular perturbations with CellGemma", "https://gemma.ai/models/cellgemma/inference/"),
    ("pubchem", "PubChem. Atorvastatin, CID 60823", "https://pubchem.ncbi.nlm.nih.gov/compound/60823"),
    ("weights", "Google. CellGemma E4B model, bundled A549 controls and Tahoe decoder at the study revision",
     "https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76"),
    ("tahoe", "Tahoe Therapeutics. Tahoe-100M dataset and chemical perturbation metadata",
     "https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"),
    ("notebook", "Google. Official CellGemma inference notebook at the audited revision",
     "https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb"),
    ("reactome", "Reactome. Regulation of cholesterol biosynthesis by SREBP (SREBF), R-HSA-1655829",
     "https://reactome.org/content/detail/R-HSA-1655829"),
    ("target", "DailyMed. Lipitor prescribing information, section 12.1, mechanism of action",
     "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=a60cc18b-0631-4cf0-b021-9f52224ece65"),
    ("community", "Pham TN. Community experiments 7 and 8, scripts and deposited records at the audited revision",
     "https://github.com/tinhnhatpham/cellgemma-8gb-immunotherapy/tree/ac4b60606280315c5996c4a641777cf1b75c8c52"),
]
FIGURES = {
    "identity_figure": ("figure_1_identity", "Atorvastatin free acid structure and four equivalent SMILES strings",
        "Figure 1. Chemical identity", "All four strings have the same stereochemistry and full InChIKey. The exact strings are also available as selectable text below."),
    "design_figure": ("figure_2_design", "Matched-seed comparisons and the canonical different-seed control",
        "Figure 2. Controlled comparisons", "Each SMILES comparison uses the same source cell. Repeating the canonical input with different seeds establishes a separate reference distance for each profile."),
    "distances_figure": ("distances", "Residual expression distances for canonical seed pairs and same-seed alternatives in A549 profiles 0, 1 and 2",
        "Figure 5. Representation and sampling distances", "Each point represents one eligible pair. Horizontal marks show the median when all three distances are available. An empty column means that no pair qualified. All panels use the same vertical scale."),
    "matrix_figure": ("residual_matrix", "All within-profile residual expression distances. Ineligible pairs occupy grey squares",
        "Figure 6. Agreement between individual runs", "Each square compares two primary predictions from the same A549 profile. Darker teal indicates a larger distance. Grey identifies unavailable comparisons. The three panels share a scale."),
    "run_figure": ("coverage", "Pass or fail for each representation and seed, separately in each of the three cell profiles",
        "Figure 7. Quality control for all 36 primary predictions", "Each cell is one run. All nine Kekulé runs failed. In profile 2 only one of three canonical runs qualified, leaving no estimate of ordinary between-seed variation."),
    "outcomes_figure": ("generation_outcomes", "Usable counts were 7, 0, 7 and 8 out of nine runs for spellings A, B, C and D, respectively",
        "Figure 3. Outcome of all 36 primary calls", "Each bar accounts for nine runs. Four Kekulé runs reached a stop token but produced an invalid gene list. The other five reached the token ceiling."),
    "ratio_figure": ("sampling_ratio", "The two estimable ratios are 1.26 for profile 0, traversal 1 and 1.04 for profile 1, traversal 2",
        "Figure 4. Representation distance relative to sampling distance", "At 1×, the spelling difference equals the usual distance between canonical repeats. The 2× line marks the exploratory review threshold. The two dots represent the complete comparisons. Seven others lacked sufficient data."),
    "agreement_figure": ("baseline_agreement", "All 17 pairs fall below the equality line. Residual Pearson correlation was lower than total-change correlation in each pair",
        "Figure 8. Reading correlation before and after baseline subtraction", "Each point evaluates the same pair of predictions two ways. A point below the diagonal has lower correlation after subtracting the shared baseline. This held for all 17 eligible pairs. Some pairs share a run."),
    "markers_figure": ("marker_panel", "The five cholesterol genes have zero residual throughout. ATF4 and HSPA5 have nonzero residuals in seven and five of 22 calls, respectively",
        "Figure 9. Total and residual change across the nine predefined genes", "The diamond shows median total change. The teal segment spans the smallest and largest residual in 22 eligible calls. A teal point at zero means all 22 residuals were zero. The range describes the observed predictions."),
    "time_figure": ("generation_time", "Generation time split between usable and failed predictions. The nine Kekulé calls used 114.5 minutes in total",
        "Figure 10. Generation time by output quality", "The bars sum model generation time for the 36 primary calls on the L4. Failed runs used about 161 of 201 minutes. The exact replay and setup time are excluded."),
}
FIGURE_DATA = {"generation_outcomes":"coverage", "sampling_ratio":"ratios", "baseline_agreement":"pairs",
               "marker_panel":"markers", "generation_time":"coverage", "coverage":"coverage",
               "distances":"pairs", "residual_matrix":"residual_matrix"}
DOWNLOADS = [
    ("Complete raw checkpoint, including all 37 run records and stored vectors", "Atorvastatin_v3_37.zip"),
    ("Executed Colab notebook", "Atorvastatin_v3.saved.ipynb"),
    ("Amended atorvastatin protocol", "PROTOCOL.md"),
    ("Molecular identity and prompt verification", "input_verification.csv"),
    ("Run-level eligibility, timing and reasons for failure", "analysis/coverage.csv"),
    ("Quality checks by representation", "analysis/qc_by_representation.csv"),
    ("Primary ratios and duplicate-handling sensitivities", "analysis/ratios.csv"),
    ("Pairwise distances, correlations and signed gene overlaps", "analysis/pairs.csv"),
    ("Within-profile residual distance matrices", "analysis/residual_matrix.csv"),
    ("All nine predefined genes in every eligible primary call", "analysis/markers.csv"),
    ("Run-level sensitivity to duplicate gene tokens", "analysis/duplicate_handling.csv"),
    ("Source audit and pinned revisions", "../CellGemma_results/sources/SOURCE_AUDIT.md"),
    ("Separate panobinostat pilot report", "../followup/RESULTS.md"),
    ("Short scientific article", "publication/article.html"),
    ("LinkedIn visual, 1080 × 1350", "figures/linkedin_visual.png"),
]
MIME = {".csv": "text/csv", ".html": "text/html", ".ipynb": "application/x-ipynb+json",
        ".md": "text/markdown", ".png": "image/png", ".svg": "image/svg+xml", ".zip": "application/zip"}


def table(caption, headings, rows):
    head = "".join(f'<th scope="col">{escape(h)}</th>' for h in headings)
    body = []
    for label, *values in rows:
        cells = "".join(f"<td>{escape(str(v))}</td>" for v in values)
        body.append(f'<tr><th scope="row">{escape(str(label))}</th>{cells}</tr>')
    return (f'<div class="table-scroll" role="region" aria-label="{escape(caption)}" tabindex="0">\n'
            f'<table><caption>{escape(caption)}</caption><thead><tr>{head}</tr></thead>\n'
            '<tbody>\n' + "\n".join(body) + '</tbody></table>\n</div>')


def figure(file, alt, label, caption, lang):
    svg = f"figures/{'pl/' if lang == 'pl' else ''}{file}.svg"
    links = [f"[{'Pobierz SVG' if lang == 'pl' else 'Download SVG'}]({svg})"]
    if file in FIGURE_DATA:
        links.append(f"[{'Dane wykresu' if lang == 'pl' else 'Source data'} (CSV)](analysis/{FIGURE_DATA[file]}.csv)")
    return (f'<figure>\n\n![{alt}]({svg})\n\n<figcaption>\n\n**{label}.** {caption}\n\n'
            '<span class="figure-tools">' + " · ".join(links) + '</span>\n\n</figcaption>\n</figure>')


def signed(x):
    return f"{x:+.5f}".replace("-", "−") if x else "0"


def report_values(root, lang="en"):
    tr = polish.display if lang == "pl" else str

    def localized_table(caption, headings, rows):
        return table(tr(caption), [tr(h) for h in headings], [[tr(cell) for cell in row] for row in rows])

    analysis = root / "analysis"
    outputs = root / "cloud/outputs"
    summary = json.loads((analysis / "summary.json").read_bytes())
    experiment = json.loads((outputs / "experiment.json").read_bytes())
    lock = json.loads((outputs / "runtime_lock.json").read_bytes())
    sessions = [json.loads(p.read_bytes()) for p in sorted((outputs / "sessions").glob("*.json"))]
    with (root / "Atorvastatin_v3_37.zip").open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest != summary["archive_sha256"] or digest != PUBLISHED_CHECKPOINT_SHA256:
        raise ValueError("The final report and analysis must reference the archived 37-call study checkpoint.")

    calls = pd.read_csv(analysis / "coverage.csv")
    core = calls.loc[~calls.replay]
    eligible = core.loc[core.eligible]
    forms = pd.read_csv(analysis / "qc_by_representation.csv").set_index("representation")
    ratios = pd.read_csv(analysis / "ratios.csv")
    primary = ratios.loc[ratios.vector == "residual"]
    effects = primary.dropna(subset=["ratio"]).set_index(["profile", "condition"])
    dedup = ratios.loc[ratios.vector == "residual_dedup"].set_index(["profile", "condition"])
    c, d = (0, "random_1"), (1, "random_2")
    if (len(core) != 36 or len(eligible) != 22 or set(effects.index) != {c, d}
            or not summary["replay_pass"] or not summary["previous_canonical_token_match"]):
        raise ValueError("This interpretation applies to the completed atorvastatin v3 study.")
    inputs = pd.read_csv(root / "input_verification.csv")
    chemistry = json.loads((outputs / "chemistry_manifest.json").read_bytes())["drugs"]["atorvastatin"]
    strings = {v["condition_id"]: v["smiles"] for v in chemistry["conditions"]}
    markers = pd.read_csv(analysis / "markers.csv")
    panel = markers.groupby("gene", sort=False)
    pairs = pd.read_csv(analysis / "pairs.csv")
    totals = pairs.loc[pairs.vector == "change"]
    residuals = pairs.loc[pairs.vector == "residual"]
    assert set(zip(totals.run_a, totals.run_b)) == set(zip(residuals.run_a, residuals.run_b))
    seconds = core.seconds.sum()
    failed_seconds = core.loc[~core.eligible, "seconds"].sum()
    flags = core.reason.str.contains("token_cap")
    env = lock["packages"]
    genes = json.loads((outputs / "controls.json").read_bytes())["genes"]
    chem_id = chemistry["reference_identity"]["inchikey"]
    values = dict(
        canonical_pass=int(forms.loc["Canonical", "eligible"]), kekule_pass=int(forms.loc["Kekulé", "eligible"]),
        per_form=int(forms.loc["Canonical", "saved"]), n_primary=len(core), n_all=len(calls),
        n_pass=len(eligible), n_failed=len(core) - len(eligible),
        aromatic_pass=int(forms.drop("Kekulé").eligible.sum()), aromatic_runs=int(forms.drop("Kekulé").saved.sum()),
        n_capped=int(flags.sum()), ended_failed=int((core.terminal_id.isin([1, 106]) & ~core.eligible).sum()),
        n_estimable=len(effects), n_genes=f"{len(genes):,}", n_pairs=len(residuals),
        ratio_c=f"{effects.loc[c, 'ratio']:.2f}", ratio_d=f"{effects.loc[d, 'ratio']:.2f}",
        extra_c=f"{100 * (effects.loc[c, 'ratio'] - 1):.0f}",
        example_alt=f"{effects.loc[c, 'alternative_median_rmsd']:.5f}",
        example_sampling=f"{effects.loc[c, 'canonical_median_rmsd']:.5f}",
        dedup_c=f"{dedup.loc[c, 'ratio']:.2f}", dedup_d=f"{dedup.loc[d, 'ratio']:.2f}",
        pearson_total=f"{totals.pearson.median():.3f}", pearson_residual=f"{residuals.pearson.median():.3f}",
        replay_tokens=f"{int(calls.loc[calls.replay, 'tokens'].item()):,}",
        token_min=f"{int(inputs.input_tokens.min()):,}", token_max=f"{int(inputs.input_tokens.max()):,}",
        raw_prompts=inputs.prompt_sha256.nunique(), canonical_prompts=inputs.canonicalized_prompt_sha256.nunique(),
        canonical_failed=int(forms.loc["Canonical", "saved"] - forms.loc["Canonical", "eligible"]),
        hmgcr_change=f"{panel.get_group('HMGCR').total_change.median():.5f}",
        atf4_count=int(panel.get_group("ATF4").residual.ne(0).sum()),
        hspa5_count=int(panel.get_group("HSPA5").residual.ne(0).sum()),
        failed_minutes=f"{failed_seconds / 60:.0f}", primary_minutes=f"{seconds / 60:.0f}",
        failed_share=f"{100 * failed_seconds / seconds:.0f}",
        max_error=f"{eligible.vector_max_error.max():.2g}".replace("e-07", " × 10⁻⁷"),
        model_revision=experiment["model_revision"], decoder_digest=lock["decoder_weights_sha256"],
        archive_digest=digest,
    )
    if lang == "pl":
        values = {k: (tr(v) if k not in ("model_revision","decoder_digest","archive_digest") else v) for k,v in values.items()}
    for key, (file, *english) in FIGURES.items():
        values[key] = figure(file, *(polish.FIGURE_TEXT[key] if lang == "pl" else english), lang)
    values["smiles_list"] = "\n\n".join(f"**{letter} · {tr(name)}**\n\n`{strings[key]}`"
        for key, (letter, name, _) in FORMS.items()) + f"\n\n{'Pełny InChIKey' if lang == 'pl' else 'Full InChIKey'} · `{chem_id}`"
    quality_rows = []
    for key, (letter, name, short) in FORMS.items():
        row = forms.loc[short]
        minutes = core.loc[core.condition == key, "seconds"].sum() / 60
        quality_rows.append([f"{letter} · {name}", f"{row.eligible:.0f} / {row.saved:.0f}",
                             int(row.terminal), int(row.token_cap), int(row.direction_conflict), f"{minutes:.1f}"])
    values["quality_table"] = localized_table("Quality checks and generation time for nine runs per spelling",
        ["SMILES representation", "Usable", "Reached end", "Hit ceiling", "Gene in both directions", "Minutes"], quality_rows)
    values["effect_table"] = localized_table("Complete expression comparisons, in normalized log1p units",
        ["Cell and alternative", "Median canonical seed RMSD", "Median matched SMILES RMSD", "Ratio"],
        [[f"A549 {p} · {FORMS[k][2]}", f"{row.canonical_median_rmsd:.5f}",
          f"{row.alternative_median_rmsd:.5f}", f"{row.ratio:.2f}×"] for (p, k), row in effects.iterrows()])
    values["coverage_table"] = localized_table("Availability of every prespecified expression comparison",
        ["A549 profile", "Alternative", "Canonical seed pairs", "Matched SMILES pairs", "Ratio"],
        [[r.profile, FORMS[r.condition][2], f"{r.canonical_pairs} / 3", f"{r.matched_pairs} / 3",
          "Unavailable" if pd.isna(r.ratio) else f"{r.ratio:.2f}×"] for r in primary.itertuples()])
    measures = [("Pearson correlation", "pearson"), ("Spearman rank correlation", "spearman"),
                ("Cosine similarity", "cosine"), ("Signed top-25 Jaccard overlap", "top25_jaccard"),
                ("Signed top-50 Jaccard overlap", "top50_jaccard"), ("Signed top-100 Jaccard overlap", "top100_jaccard"),
                ("Mean absolute difference (log1p)", "mean_absolute_difference")]
    values["agreement_table"] = localized_table(f"Median agreement across {len(residuals)} eligible pairs",
        ["Measure", "Total change", "Residual change"],
        [[label, f"{totals[col].median():.4f}", f"{residuals[col].median():.4f}"] for label, col in measures])
    values["gene_table"] = localized_table("Predefined gene panel across eligible primary predictions",
        ["Gene", "Median total change", "Median residual", "Residual range", "Nonzero residual"],
        [[gene, signed(g.total_change.median()), signed(g.residual.median()),
          signed(g.residual.min()) + " to " + signed(g.residual.max()), f"{g.residual.ne(0).sum()} / {len(g)}"]
         for gene, g in panel])
    hardware = f"{lock['gpu']}, {min(s['gpu_memory_gib'] for s in sessions):.2f} GiB visible"
    values["runtime_table"] = localized_table("Recorded environment and verification", ["Item", "Recorded value"], [
        ["GPU and memory", hardware], ["Peak allocated GPU memory", f"{summary['max_peak_gib']:.2f} GiB"],
        ["CUDA / PyTorch", f"{lock['cuda']} / {env['torch']}"], ["Transformers", env["transformers"]],
        ["Transformers revision", "1fe189c0a71497891ec86fcd2a3d16d6756e0cb4"], ["RDKit in Colab", env["rdkit"]],
        ["Model / decoder precision", "Native BF16 on GPU / float32 on CPU"],
        ["Total generation time including replay", f"{summary['seconds'] / 60:.2f} minutes"],
        ["Median residual magnitude across eligible runs", f"{eligible.response_rms.median():.5f} RMS (log1p)"],
        ["Median baseline-shift magnitude across the same runs", f"{eligible.baseline_shift_rms.median():.5f} RMS (log1p)"],
        *[[f"A549 profile {p['profile_index']}", p["cell_id"]] for p in experiment["profile_checks"]],
    ])
    values["references"] = '<ol class="sources">\n' + "\n".join(
        f'<li id="ref-{key}"><a href="{escape(url)}">{escape(polish.REFERENCE_NAMES[key] if lang == "pl" else name)}</a>.</li>'
        for key, name, url in REFERENCES) + "\n</ol>"
    entries = []
    for label, path in DOWNLOADS:
        file = root / path
        size = file.stat().st_size
        size_label = f"{size / 1048576:.1f} MiB" if size >= 1048576 else f"{max(1, round(size / 1024))} KiB"
        if lang == "pl":
            size_label = size_label.replace(".", ",")
        entries.append(f"- [{tr(label)}]({path}) · {file.suffix[1:].upper()} · {size_label}")
    values["downloads"] = "\n".join(entries)
    return values


def write_language(root, lang):
    root = Path(root)
    pl = lang == "pl"
    suffix = ".pl" if pl else ""
    sections_config = polish.SECTIONS if pl else SECTIONS
    source = Template((root / f"scientific_report{suffix}.md.in").read_text(encoding="utf-8"))
    body = source.substitute(report_values(root, lang))
    title_part, rest = body.split("\n\n", 1)
    md_nav = "[English](RESULTS.md) · [Polski](RESULTS.pl.md)"
    (root / f"RESULTS{suffix}.md").write_text(f"{title_part}\n\n{md_nav}\n\n{rest}",encoding="utf-8")
    md = MarkdownIt("commonmark", {"html": True}).enable("table")
    downloadable = {path for _, path in DOWNLOADS}

    def uri(file):
        return "data:" + MIME[file.suffix] + ";base64," + base64.b64encode(file.read_bytes()).decode("ascii")

    def image(tokens, i, options, env):
        token = tokens[i]
        file = root / token.attrGet("src")
        # Preserve the aspect ratio before lazy loading to keep navigation and scrolling stable.
        _, _, width, height = ElementTree.parse(file).getroot().attrib["viewBox"].split()
        img = (f'<img src="{uri(file)}" alt="{escape(token.content, quote=True)}" '
               f'width="{round(float(width))}" height="{round(float(height))}" loading="lazy" decoding="async">')
        small = root / "figures/mobile" / file.relative_to(root/"figures")
        if small.is_file():
            _, _, narrow_width, narrow_height = ElementTree.parse(small).getroot().attrib["viewBox"].split()
            return (f'<picture><source media="(max-width: 600px)" srcset="{uri(small)}" '
                    f'width="{round(float(narrow_width))}" height="{round(float(narrow_height))}">{img}</picture>')
        return img

    def link(tokens, i, options, env):
        token = tokens[i]
        destination = token.attrGet("href")
        if destination in downloadable or (destination.startswith("figures/") and destination.endswith(".svg")):
            file = root / destination
            token.attrSet("download", "panobinostat_pilot.md" if destination == "../followup/RESULTS.md" else file.name)
            token.attrSet("href", uri(file))
        return md.renderer.renderToken(tokens, i, options, env)

    def heading(tokens, i, options, env):
        token = tokens[i]
        if token.tag == "h2":
            token.attrSet("id", sections_config[tokens[i + 1].content][0])
        return md.renderer.renderToken(tokens, i, options, env)

    def table_open(tokens, i, options, env):
        label = "Porównania kontrolne" if pl else "Experimental controls"
        caption = "Co pozwala ocenić każde porównanie?" if pl else "What each comparison can tell us"
        return f'<div class="table-scroll" role="region" aria-label="{label}" tabindex="0"><table><caption>{caption}</caption>\n'

    md.renderer.rules.update(image=image, link_open=link, heading_open=heading, table_open=table_open,
                             table_close=lambda *args: '</table></div>\n')
    title, deck, abstract, sections = body.split("\n\n", 3)
    title = title.removeprefix("# ")
    nav = "".join(f'<a href="#{key}">{escape(label)}</a>' for key, label in sections_config.values())
    languages = "".join(f'<a href="{file}" hreflang="{code}" lang="{code}"' +
                        (' aria-current="page"' if code == lang else '') + f'>{label}</a>'
                        for code,file,label in (("en","RESULTS.html","English"),("pl","RESULTS.pl.html","Polski")))
    style = (root / "report.css").read_text(encoding="utf-8")
    html = f"""<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="description" content="{escape(deck)}">
<title>{escape(title)}</title><style>{style}</style></head>
<body><a class="skip" href="#results">{'Przejdź do wyników' if pl else 'Skip to results'}</a><main id="top">
<header class="hero"><div class="byline"><span>{'Farmakologia obliczeniowa' if pl else 'Computational pharmacology'}</span><div class="edition"><time datetime="2026-12-08">{'8 grudnia 2026' if pl else '8 December 2026'}</time><div class="languages" role="navigation" aria-label="{'Język raportu' if pl else 'Report language'}">{languages}</div></div></div>
<h1>{escape(title)}</h1><p class="deck">{escape(deck)}</p>
<div class="abstract"><h2>{'Streszczenie' if pl else 'Study summary'}</h2>{md.render(abstract)}</div></header>
<nav aria-label="{'Spis treści' if pl else 'Report contents'}">{nav}</nav><article aria-label="{'Raport naukowy' if pl else 'Scientific report'}">
{md.render(sections)}</article>
<footer><span>CellGemma · {'Atorwastatyna w postaci wolnego kwasu' if pl else 'Atorvastatin free acid'} · A549</span><a href="#top">{'Na początek' if pl else 'Back to top'} ↑</a></footer>
</main></body></html>"""
    (root / f"RESULTS{suffix}.html").write_text(html, encoding="utf-8")


def write_report(root):
    for lang in ("en", "pl"):
        write_language(root, lang)


if __name__ == "__main__":
    write_report(Path(__file__).resolve().parent)
