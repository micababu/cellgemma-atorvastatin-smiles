# Methods and reproducibility

**Michał Babula**  
Independent exploratory computational experiment · 8 December 2026

The [illustrated report](../atorvastatin/CellGemma_Experiment.pdf) presents three practical lessons: preparing molecular inputs consistently, measuring computation per usable output, and separating the shared baseline from the model's additional prediction. This page provides the settings, definitions and reproduction commands behind those lessons.

The experiment asks whether four chemically equivalent descriptions of atorvastatin differ in output eligibility and predicted expression after accounting for stochastic generation. It contains 36 primary calls and one technical replay, without matched measurements of atorvastatin response. “Usable” means passing the declared strict QC rules; it does not mean biologically validated.

## Design and experiment scope

The primary schedule was fixed in the [atorvastatin protocol](../atorvastatin/PROTOCOL.md) before these 36 calls were acquired. It followed a separate two-compound pilot. Canonical panobinostat reached the pilot's 8,192-token ceiling; a diagnostic continuation reproduced the prefix and reached 12,200 tokens without a normal end. The primary experiment therefore concerns atorvastatin alone, using the recorded 12,200-token ceiling. Earlier pilot outputs are retained separately and are absent from primary denominators. This is a post-pilot exploratory experiment, not a fully preregistered two-compound validation.

All four strings describe neutral atorvastatin free acid, PubChem CID 60823, at 1.0 µM. RDKit checked the connected graph, formula, charge, stereochemistry and full InChIKey `XUKUURHRXDUEBC-KAYWLYCHSA-N`. The RDKit graph contains 41 non-hydrogen atoms, 44 bonds between those atoms, one fragment and two specified R stereocentres. The representations were:

| Code | Molecular text |
|---|---|
| A | Canonical aromatic SMILES produced by the recorded RDKit version |
| B | One equivalent Kekulé string with the same atom traversal as A |
| C | One alternative aromatic atom traversal |
| D | A second alternative aromatic atom traversal |

The precise strings are in the [chemical manifest in the raw archive](../atorvastatin/Atorvastatin_v3_37.zip) and the [input verification](../atorvastatin/input_verification.csv). The result for B concerns that particular string. It is not an estimate of performance for the class of Kekulé SMILES.

Each call used the literal drug name `Compound_X`, a fixed prompt template and concentration. This removes variation in the explicit drug-name field; it does not prevent recognition of the molecular structure. Four strings × three profiles × three seeds produced 36 primary calls. A separate exact replay repeated A, profile 0, seed 101. [Frozen call schedule](../atorvastatin/planned_slots.json)

## Input normalization check

RDKit canonicalization converted all four accepted strings to the same isomeric aromatic SMILES, preserving the checked molecular identity. Substituting that normalized string into the otherwise unchanged prompt produced identical tokenized prompts within each of the three source profiles. There are still three distinct profile-specific prompts.

This was an input-equality check. **No new normalized-inference run was performed**, so it does not measure a gain in completion, QC yield, runtime or biological accuracy. The canonical string in the primary experiment passed strict QC in seven of nine calls. Keep the submitted string, normalized string, chemical form, stereochemistry and software version together when applying a similar preparation workflow. [Normalization record](../atorvastatin/analysis/publication_facts.json)

## Cells, model and prompt

Three bundled A549 control expression profiles were used with the Tahoe chemical-perturbation decoder. They are computational starting states, not three independent treated biological replicates.

| Profile | Bundled identifier |
|---|---|
| 0 | `95_006_105-lib_1873` |
| 1 | `96_177_108-lib_1873` |
| 2 | `96_165_083-lib_1882` |

The official prompt contains the perturbation metadata, a rank-ordered source gene sentence and a rank-ordered baseline-expression gene sentence, each with up to 1,000 positive-expression genes. The experiment uses the supplied control vectors and official prompt construction; no new cells or pseudobulks were created. The shared ordered vocabulary contains 19,720 genes. [Official inference guide](https://gemma.ai/models/cellgemma/inference/) · [Audited notebook](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb)

Model, tokenizer, controls and Tahoe decoder revision:

`6212145e0131d3744171739ea5232afc6aaa7c76`

[Inspect the pinned model repository](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76).

## Generation environment

| Setting | Recorded value |
|---|---|
| GPU | NVIDIA L4, approximately 22.03 GiB visible |
| Model precision | Native BF16 on GPU |
| Expression decoder | Float32 on CPU |
| Seeds | 101, 202, 303 |
| Sampling | Temperature 0.7; top-k 64; top-p 0.95 |
| Maximum new tokens | 12,200 |
| Accepted terminal token IDs | 1 or 106 |
| CUDA / PyTorch | 13.0 / 2.14.1+cu130 |
| Transformers | 5.27.0.dev0 |
| Transformers commit | `1fe189c0a71497891ec86fcd2a3d16d6756e0cb4` |
| RDKit during acquisition | 2026.9.3 |
| Peak allocated GPU memory | 15.06 GiB |

The recorded token ceiling exceeds the 8,192-token setting shown in the official example. It was chosen after the pilot and fixed before the primary acquisition. All calls were saved, including incomplete outputs and other failures. The same-seed replay matched all 1,745 generated tokens and stored expression arrays. This establishes repeatability for that single technical control in the recorded environment.

## Expression reconstruction and units

Let `x` be the supplied source vector and `m` the Tahoe mean shift. The baseline is `b = max(0, x + m)`, coordinate by coordinate. CellGemma's signed gene list describes residuals relative to that baseline. The official decoder uses direction, rank within the relevant list, list lengths, task features and baseline expression to produce residual vector `r`. Predicted expression is `y = b + r`.

Total change is `y − x`; residual change is `y − b`. These are differences on a natural-log1p normalized-expression scale. The notebook calls the total vector “LFC”; it is not a log2 fold change. A gene omitted from both lists has zero residual and retains its baseline value. List lengths enter decoding, so truncating a generation can change reconstructed magnitudes.

For comparisons within the same source profile, subtracting a common baseline does not change RMSD. Baseline subtraction does matter for interpreting individual genes, vector magnitudes and correlations.

## Strict eligibility and the post-hoc sensitivity

The original experiment's strict rules require a recorded terminal token, valid signed gene tokens in the decoder vocabulary, no gene assigned both directions and finite numerical reconstruction. Capped outputs are not reconstructed for primary comparisons. Diagnostic arrays for other ineligible runs do not make those runs eligible.

The strict yield was A/B/C/D = 7/0/7/8 of nine calls, or 22/36 overall. Failure reasons overlap and must not be added as independent categories.

A separate, explicitly **post-hoc sensitivity analysis** discards signed tokens outside the decoder vocabulary, following that component of Google's parsing code. It retains the experiment's completion, malformed-token, contradictory-direction and numerical checks. It is not the full official notebook pipeline and should not be called “official QC.”

This sensitivity admits one additional output: profile 1, B, seed 101. Its excluded vocabulary entries are `+CIMAP1B` and `+CIST1`. The sensitivity yield is 7/1/7/8, or 23/36. It does not provide a complete three-seed B contrast. Strict and sensitivity results are reported separately; the original strict results are preserved.

## Primary distance and completeness rule

For each profile and alternative representation, calculate three same-seed RMS distances between its residual vector and A. The numerator is their median. The denominator is the median of the three between-seed RMS distances among the canonical A runs. RMSD uses all 19,720 coordinates in the same fixed order.

A primary ratio requires all three matched pairs, all three reference pairs, a passing replay and a denominator greater than `1e-8`. A ratio greater than 2 was an exploratory engineering flag, not a statistical significance threshold. The protocol also records a weak-response flag when both sides have median residual-to-baseline-shift RMS ratios at or below 0.10.

Only two of nine profile-by-alternative contrasts satisfy the strict completeness rule. They are profile 0/C, ratio 1.255, and profile 1/D, ratio 1.040. Seven contrasts remain unavailable. Incomplete cases must not be assigned zero or counted as evidence of invariance.

Pairwise distances share runs. Seeds, profiles and the 19,720 gene coordinates do not create independent biological replicates. No population confidence interval or hypothesis-test p-value is claimed. If using the deposited correlation summary, its 17 pairs comprise six within-canonical different-seed pairs and eleven cross-SMILES matched-seed pairs; they are not seventeen independent representation comparisons.

## Computational efficiency

The primary denominator includes **all 36 attempts**, including the 14 outputs excluded by strict QC. The separate technical replay is excluded. Recorded generation durations were:

| Quantity | Value |
|---|---:|
| Total primary generation | 12,046.05641967 s / 200.7676069945 min |
| Generation for the 22 passing outputs | 2,387.010087001 s / 39.7835014500 min |
| Generation for the 14 excluded outputs | 9,659.046332669 s / 160.9841055445 min |
| Strict QC pass proportion | 22/36 = 61.1111% |
| Excluded share of primary generation time | 80.1843% |
| Separate replay duration | 158.156864758 s / 2.6359477460 min |

The report's practical efficiency metric is:

`generation minutes per usable output = generation minutes across all primary attempts / primary outputs passing strict QC`

Here, `200.7676069945 / 22 = 9.1258003179`, reported as **9.13 generation minutes per usable output**. This is a descriptive ratio for this experiment and these QC rules. It differs from the mean duration of a successful generation, `39.7835014500 / 22 = 1.8083409750` minutes, which omits excluded attempts.

These are summed model-generation timers, not total session wall time or billed GPU time. Setup, downloads, reconstruction and analysis are outside the measurement. Under the post-hoc vocabulary-filtering policy, 23 primary outputs pass and excluded outputs account for 79.8205% of primary generation time. [Runtime records](../atorvastatin/analysis/publication_runtime.csv) · [Full numerical facts](../atorvastatin/analysis/publication_facts.json)

## Reanalyse the saved records without a GPU

The lightweight route recalculates eligibility, timing, paired distances and the experiment summaries from the saved records and vectors. It does not download model or decoder assets. From the repository root:

```sh
python -m pip install numpy==2.3.5
python atorvastatin/reproduce/analyze_publication.py --output recomputed/study
```

The [executed reproduction notebook](../atorvastatin/reproduce/Reproduce_Study.ipynb) provides the CPU workflow. RDKit is optional for repeating chemical identity checks; install the recorded version (`python -m pip install rdkit==2026.9.3`) and pass `--require-chemistry` to require those checks. The output path above keeps recomputed evidence separate from deposited facts. Focused software checks can be run with `python -m unittest discover -s atorvastatin/reproduce -p 'test_*.py'`.

For a separate reconstruction of the saved text through the pinned decoder, create and activate a Python environment and run:

```sh
python -m pip install -r requirements-analysis.txt
python prepare_reanalysis.py
python atorvastatin/verify_inputs.py
python atorvastatin/analyze.py atorvastatin/Atorvastatin_v3_37.zip recomputed/decoder
```

This second route verifies the raw archive checksum, restores records and obtains the pinned tokenizer, configuration and small Tahoe decoder assets. It does not download the full language model. To use an existing local snapshot, pass `--snapshot PATH_TO_SNAPSHOT` to the preparation script. To extract records with the Python standard library alone, run `python prepare_reanalysis.py --only-extract`.

[Saved-record analysis](../atorvastatin/reproduce/analyze_publication.py) produces the experiment's quantitative evidence. [Data guide](../data/README.md)

## Rebuild the experiment report and figures

The [illustrated experiment PDF](../atorvastatin/CellGemma_Experiment.pdf) and [HTML report](../atorvastatin/RESULTS.html) use the same English Markdown source and saved quantitative evidence. The report leads with the three lessons and their visual evidence, with detailed diagnostics in supporting results. It retains the atorvastatin molecular structure and four SMILES strings, experimental design, output quality, expression distances, gene panel and generation time. Rebuild the figures and HTML from the repository root:

```sh
python -m pip install -r requirements-study.txt
python atorvastatin/build_additional_figures.py
python atorvastatin/build_figures.py
python atorvastatin/build_lesson_figures.py
python atorvastatin/build_report.py
```

PDF generation is optional. Install WeasyPrint (`python -m pip install weasyprint==70.0`), then run `python atorvastatin/build_report.py --pdf`. Playwright with its Chromium browser is also supported through `--pdf-backend chromium`. The [document renderer](../atorvastatin/build_report.py) does not require GPU inference.

## Repeat model inference

The [Colab notebook](https://colab.research.google.com/github/micababu/cellgemma-atorvastatin-smiles/blob/main/atorvastatin/Atorvastatin_v3.ipynb) contains the acquisition workflow. New inference requires model access, downloads and a suitable GPU. The [executed notebook](../atorvastatin/Atorvastatin_v3.saved.ipynb) records the acquired experiment.

## Provenance

- Raw archive SHA-256: `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`.
- Tahoe decoder weights SHA-256: `69715e94f9bb6b8f730ead78c64cd1236086784f7f8572ce6aa0fa6e0f6754a0`.
- [Source audit and pinned references](../CellGemma_results/sources/SOURCE_AUDIT.md).
- [Original pilot protocol](../CellGemma_results/package/PROTOCOL.md) and [separate pilot diagnostic](../followup/RESULTS.md).
- [Atorvastatin protocol](../atorvastatin/PROTOCOL.md), [raw checkpoint](../atorvastatin/Atorvastatin_v3_37.zip), [repository citation](../CITATION.cff).

The experiment evaluates a computational workflow. It does not establish drug-response accuracy, liver or obesity biology, target engagement or clinical effectiveness.
