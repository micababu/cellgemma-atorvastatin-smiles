# Same molecule, different SMILES

## A CellGemma experiment

**Michał Babula**  
An exploratory computational experiment · 8 December 2026

[Experiment PDF](CellGemma_Experiment.pdf) · [Data and code](../README.md) · [Full methods](../methods/README.md)

## Three things I learned

I used atorvastatin to explore a practical question: **when four valid text representations describe the same molecule, how consistently does CellGemma produce outputs I can analyse?**

SMILES is a way of writing a molecular structure as text. Different valid strings can describe exactly the same molecule. I checked four such strings with RDKit, held the drug-name field at `Compound_X`, and made **36 prediction attempts** across three A549 cell profiles and three sampling seeds.

### 1. Molecular input preparation matters

The four representations produced **7/9, 0/9, 7/9 and 8/9** outputs that passed my strict quality checks. RDKit canonicalization converted all four into the same molecular input, removing one source of variation before inference.

### 2. Computational efficiency deserves its own metric

**61.1% of outputs passed strict QC, but 80.2% of generation time belonged to outputs that were excluded.** Including every attempt, the experiment used **9.13 generation minutes per usable output**.

### 3. Understanding the model helps interpret its predictions

CellGemma combines an expression baseline with an additional predicted component. Looking at both separately made it clearer what the output contained. For HMGCR, the small positive total change came entirely from the baseline.

> In this report, **usable** means passing this experiment's strict quality checks. It does not mean that a prediction has been validated biologically.

This was an exploratory experiment with one molecule and three supplied A549 lung cancer cell profiles. I did not compare the predictions with measured atorvastatin responses. The lessons concern the recorded computational workflow.

## One molecule, four valid inputs

All four strings encoded **neutral atorvastatin free acid**, including the same stereochemistry. RDKit checked the parsed molecular structures, charge, fragments and full InChIKey. The exact strings are shown below and preserved in the [input verification table](input_verification.csv). [4,5]

![Atorvastatin molecular structure and the four exact chemically equivalent SMILES strings](figures/figure_1_identity.svg)

**Figure 1. The chemistry stayed constant.** A is canonical aromatic SMILES. B uses explicit Kekulé bonds while retaining A's atom traversal. C and D use two other aromatic traversals. All four passed the recorded molecular-identity checks. A change from `@` to `@@` in a reordered string does not necessarily change absolute stereochemistry; identity was checked from the parsed structures.

| What I varied | What I held fixed |
|---|---|
| Four exact SMILES strings: A, B, C and D | Atorvastatin free acid, 1.0 µM, drug name `Compound_X` |
| Three supplied A549 starting profiles | Tahoe chemical-perturbation decoder and prompt template |
| Three sampling seeds: 101, 202, 303 | Native BF16 inference on an NVIDIA L4 |

**4 strings × 3 profiles × 3 seeds = 36 primary calls.** One additional same-input, same-seed replay was recorded separately. Within each matched comparison, only the molecular string changed. The profiles are computational starting states; they are not independent treated biological replicates.

## 1. Molecular input preparation matters

Equivalent chemistry did not guarantee equally usable output. The canonical aromatic string passed strict QC in **7 of 9 attempts**. The two other aromatic traversals passed **7/9 and 8/9**. The one tested Kekulé string passed **0/9**.

![Outputs passing strict quality checks and the post-hoc vocabulary-filtering check](figures/study/01_qc_yield.svg)

**Figure 2. Output quality depended on the submitted string and the declared checks.** Each row contains nine attempts. A post-hoc check discarded gene tokens outside the decoder vocabulary while keeping the other checks; this admitted one additional Kekulé output, changing 0/9 to 1/9. It is not a complete official QC policy.

My strict checks required the generation to finish normally, use valid signed gene tokens in the decoder vocabulary, avoid assigning both signs to the same gene, and yield finite reconstructed values. All attempts remained in the record.

For B, **5/9 calls reached the 12,200-token cap** and **8/9 assigned both signs to at least one gene**. These categories overlap. This finding applies to the specific Kekulé string tested here.

### What I would do next time

Keep the submitted string, verify its chemical identity, and record a canonical representation and the RDKit version before running the model. In this experiment, canonicalization made all four strings produce **identical tokenized prompts within each cell profile**.

> This verifies input consistency. No new normalized-inference run was performed to measure improved reliability or saved time. The canonical input itself passed 7/9 attempts.

## 2. Computational efficiency deserves its own metric

Counting successful outputs told only part of the story. **22 of 36 predictions passed strict QC: 61.1%.** The 14 excluded outputs accounted for **161.0 of 200.8 minutes of recorded generation time: 80.2%**.

![Output yield and allocation of generation time, with all-attempt generation minutes per usable output](figures/lessons/compute_efficiency.svg)

**Figure 3. Output yield and time efficiency describe different things.** Green marks passing outputs; amber marks excluded outputs. The two bars use different denominators: 36 primary attempts and 200.8 generation minutes. Every primary attempt contributes to the time-per-usable-output metric.

### A metric I would keep in the workflow

**Generation minutes per usable output = generation time across all primary attempts ÷ outputs passing strict QC.** Here, **200.77 ÷ 22 = 9.13 minutes**.

This is different from the mean duration of a passing call alone, which was **1.81 minutes**. Ignoring excluded attempts would miss most of the time used in this experiment.

For larger screening projects, I would report completion rate, QC yield and computation per usable prediction together. If costs matter, I would also measure the full session separately.

> These are recorded model-generation timers. They exclude loading, downloads, reconstruction, analysis and the separate replay. They are not billed GPU-session time or a measured estimate of savings from canonicalization.

## 3. Understanding the model helps interpret its predictions

CellGemma predicts an additional gene-expression component relative to a shared assay mean-shift baseline. Its decoder combines that component with the baseline to reconstruct a response. Looking at both makes the prediction easier to interpret. [1–3]

![HMGCR total predicted change separated into baseline contribution and additional residual](figures/lessons/baseline_components.svg)

**Figure 4. HMGCR provides a concrete example.** In all 22 outputs passing strict QC, its residual contribution was zero. Its total predicted change of approximately +0.00489 came from the baseline. Values are differences on a natural-log1p normalized-expression scale, not log2 fold changes.

![Total predicted change and residual contribution in the cholesterol and stress gene panel](figures/marker_panel.svg)

**Figure 5. The same distinction across the predefined gene panel.** Diamonds show median total change; green segments show the observed residual range. Counts give the number of the 22 eligible outputs with a nonzero residual. The five cholesterol-panel genes had zero residual throughout; ATF4 and HSPA5 had nonzero residuals in 7/22 and 5/22 outputs.

**What I would inspect next time:** total predicted change and the additional residual before interpreting a gene-level result. A zero residual describes the decoded prediction; it does not demonstrate that atorvastatin has no biological effect.

## What I take forward

The experiment gave me three practical habits to carry into the next workflow:

1. **Prepare and record molecular inputs.** Check chemical identity, preserve the original string and store the normalized version with its software version.
2. **Count every attempt.** Keep generation status, QC outcome and generation time alongside each prediction. Measure computation per output that passes the declared checks.
3. **Inspect the prediction's components.** Read the baseline contribution and model residual separately, then use measured responses when assessing biological accuracy.

### What this experiment can tell me

The clearest observation is that these four equivalent inputs produced different QC yields in the recorded setup. Only **two of nine planned expression comparisons** had the complete data required by the protocol. Their differences were of the same order as ordinary sampling variation; seven comparisons remained unresolved.

The scope is **one molecule, one concentration, four fixed strings, three A549 profiles and one generation environment**. The findings cannot establish performance for all Kekulé strings or other compounds. Training exposure to atorvastatin is unresolved. Using `Compound_X` kept the name field constant; it did not make the molecule unknown to the model.

There was no validation against measured treated-cell responses. These results therefore do not establish biological accuracy or clinical benefit. More compounds, more equivalent encodings and matched biological measurements would answer different, broader questions.

> What I particularly appreciate about openly available models like CellGemma is the opportunity to investigate these questions directly, understand their behaviour and develop better research workflows around them.

### Explore the evidence

The [repository](../README.md) contains every primary attempt, including excluded outputs, exact inputs, timings, stored vectors and CPU-only reanalysis. The following pages retain the detailed design, quality checks and expression figures for readers who want to inspect them.

[Raw data and file guide](../data/README.md) · [Full methods](../methods/README.md) · [Reproduction notebook](reproduce/Reproduce_Study.ipynb) · [Quantitative facts](analysis/publication_facts.json)

## Supporting results: design and quality checks

The matched design separates changes in molecular text from variation introduced by sampling. The same-input replay reproduced all **1,745 generated tokens** and the saved expression vectors in the recorded environment.

![Matched-seed comparisons and the canonical different-seed reference](figures/figure_2_design.svg)

**Figure 6. How the comparisons were organised.** Alternative strings were paired with A using the same profile and seed. Different-seed A calls supplied the sampling reference. The exact replay is excluded from all 36-call primary denominators.

![All 36 primary attempts with their strict quality-control outcomes](figures/study/02_run_qc_matrix.svg)

**Figure 7. Every attempted call remains visible.** T denotes the token cap, C a gene assigned opposite signs, and V an out-of-vocabulary token under strict QC. Failure categories can overlap. Missing expression comparisons arose from excluded outputs, not unperformed calls.

## Supporting results: expression consistency

The comparison asks whether changing the SMILES string moves the residual-expression vector more than changing the sampling seed for the canonical input. A complete contrast needs three matched-seed pairs and all three canonical between-seed pairs within the same profile.

![Complete representation-to-sampling ratios and unavailable contrasts](figures/study/03_estimable_ratios.svg)

**Figure 8. Two of nine contrasts had complete data.** The exact ratios were 1.255 for profile 0/C and 1.040 for profile 1/D. Both were below the prespecified 2× exploratory engineering flag. The flag is not a statistical significance threshold, and the missing contrasts are not evidence of equivalent predictions.

![Individual residual expression distances for canonical and matched-seed pairs](figures/distances.svg)

**Figure 9. The individual distances behind the comparison.** Points show pairs passing strict QC. Horizontal marks appear where all three required distances are available. The profiles share a vertical scale; an empty column means no eligible pair, not zero distance.

Only two contrasts could be estimated under either QC policy. They involve different alternatives in different profiles, so they cannot establish general SMILES invariance.

## Supporting results: all pairwise distances

The matrix view shows both available information and gaps. Each panel compares outputs from the same A549 starting profile, using the same 19,720 gene coordinates.

![Pairwise residual-expression distances with unavailable comparisons in grey](figures/residual_matrix.svg)

**Figure 10. Unavailable comparisons stay visible.** Darker green indicates a larger root mean squared difference between residual vectors. Grey marks unavailable comparisons under strict QC. Pairs share runs and are descriptive; they are not independent biological replicates.

### Reading the two complete contrasts

| Contrast | Canonical sampling median distance | Alternative-to-canonical median distance | Ratio |
|---|---:|---:|---:|
| Profile 0 · C versus A | 0.011454 | 0.014375 | 1.255 |
| Profile 1 · D versus A | 0.016607 | 0.017268 | 1.040 |

Distances are RMS differences on the normalized log1p-expression scale. The ratio divides the alternative-to-canonical median distance by the canonical sampling median distance. For a common source profile, subtracting the shared baseline does not change this distance.

The vocabulary-filtering check admits only one additional B output, so no complete B contrast becomes available. A separate reconstruction sensitivity removing same-direction gene repeats gives ratios of approximately 1.37 and 1.16 for the same two contrasts. These do not resolve the seven missing comparisons.

## Supporting results: time and baseline contributions

![Generation time by input string, split between passing and excluded outputs](figures/study/04_runtime_allocation.svg)

**Figure 11. Where generation time went.** B accounted for 114.5 minutes of the 200.8-minute primary total. Under strict QC, excluded outputs across all conditions accounted for 161.0 minutes; the post-hoc vocabulary-filtering policy gave an excluded share of 79.8%.

![Total-change and residual correlations for two separate comparison groups](figures/study/05_baseline_correlations.svg)

**Figure 12. Agreement depends on which component is compared.** For 11 eligible cross-SMILES matched-seed pairs, median Pearson correlation was 0.67 for total change and 0.41 for residuals. The separate six canonical different-seed pairs gave 0.80 and 0.67. These are post-hoc descriptive agreement summaries, not measures of biological accuracy; pairs reuse runs.

## Methods, data and sources

### The recorded setup

| Item | Recorded value |
|---|---|
| Molecule and dose | Atorvastatin free acid, 1.0 µM; name field `Compound_X` |
| Source cells and decoder | Three bundled A549 control profiles; Tahoe decoder |
| Primary schedule | Four strings × three profiles × three seeds = 36 calls |
| Generation | Native BF16 on NVIDIA L4; temperature 0.7; top-k 64; top-p 0.95 |
| Output ceiling | 12,200 new tokens; all attempts retained |
| Reconstruction | Float32 on CPU; 19,720 ordered gene coordinates |

The primary schedule was fixed in the [atorvastatin protocol](PROTOCOL.md) after a separate pilot. The higher token ceiling was chosen before these 36 calls. Vocabulary filtering and the correlation summaries are post hoc.

For source expression `x` and Tahoe mean shift `m`, the baseline is `b = max(0, x + m)`. The decoder supplies residual `r`, giving predicted expression `y = b + r`. Total change is `y − x`; residual change is `y − b`. Genes omitted from the signed lists retain zero residual. The full [methods](../methods/README.md) document QC, units, versions, comparisons and both reanalysis routes.

### Reproduce the results

The [raw archive](Atorvastatin_v3_37.zip) contains the primary records and replay. The [data guide](../data/README.md), [CPU notebook](reproduce/Reproduce_Study.ipynb) and [analysis script](reproduce/analyze_publication.py) explain how to reproduce the summaries from saved outputs without new model inference. All figure sources and the report renderer are in the repository.

Model, tokenizer and decoder revision: `6212145e0131d3744171739ea5232afc6aaa7c76`.  
Raw archive SHA-256: `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`.

### Sources

1. Google DeepMind. [CellGemma model card](https://gemma.ai/models/cellgemma/model-card/).
2. Google. [Predict cellular perturbations with CellGemma](https://gemma.ai/models/cellgemma/inference/).
3. Google. [Official inference notebook, pinned revision 13cc94d](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb). Reference for parsing, baseline and reconstruction.
4. PubChem. [Atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823).
5. RDKit. [Molecular file and SMILES functions](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html).
6. Google. [CellGemma model, controls and Tahoe decoder at the recorded revision](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76).
