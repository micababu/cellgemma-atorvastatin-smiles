# SMILES representation and output eligibility in CellGemma

## An exploratory atorvastatin study

**Michał Babula · MOSAIC**  
Independent exploratory computational study · 8 December 2026

[Study PDF](CellGemma_Study.pdf) · [Data and methods](../methods/README.md)

## Abstract

Four chemically equivalent SMILES strings for atorvastatin free acid were submitted to CellGemma under the constant name `Compound_X`, at 1 µM, using three bundled A549 control profiles and three sampling seeds. All 36 planned calls and one technical replay were acquired. Under the study's original strict quality checks, eligible outputs numbered **7/9, 0/9, 7/9 and 8/9** for canonical aromatic SMILES, one equivalent Kekulé string and two alternative aromatic traversals, respectively. A post-hoc sensitivity that discarded out-of-vocabulary gene tokens while retaining the other checks changed these counts to **7/9, 1/9, 7/9 and 8/9**.

Only two of nine planned expression contrasts had complete data. Their residual-expression distances were 1.255 and 1.040 times the corresponding canonical sampling distances; seven contrasts remained unresolved. Excluded calls accounted for 80.2% of primary generation time under strict QC. The clearest finding is representation-dependent output eligibility in this recorded setup. The study does not establish a general failure of Kekulé notation, the model's internal chemical reasoning or the biological accuracy of its predictions.

## 1. Question and experimental scope

SMILES represents a molecular structure as text. Equivalent strings can differ in atom traversal or aromatic-bond notation. A model that accepts SMILES may therefore respond differently to text describing the same molecular graph. CellGemma accepts perturbation metadata and a source-cell gene sentence, then generates a ranked list of signed genes for numerical reconstruction. This study tests the complete inference-and-reconstruction workflow. [1–3]

Two outcomes must be kept separate. **Eligibility** asks whether an attempted call yields an output that satisfies declared analysis rules. **Expression consistency** asks how far eligible predictions move when the string changes, relative to repeated sampling of the same input. A failed call is not a predicted absence of drug response.

This was a post-pilot single-compound study. A separate panobinostat pilot reached its original 8,192-token ceiling; a diagnostic run reproduced the prefix and reached 12,200 tokens without a normal end. The [atorvastatin protocol](PROTOCOL.md) specified the 36-call schedule and higher ceiling before the primary acquisition. The pilot records are preserved separately and do not enter these denominators.

## 2. Chemical identity and paired design

The molecule was **neutral atorvastatin free acid**, PubChem CID 60823, not its calcium salt. RDKit verified agreement in graph, formula, charge, fragments, stereochemistry and full InChIKey `XUKUURHRXDUEBC-KAYWLYCHSA-N`. All strings encoded a single connected graph with 41 non-hydrogen atoms, 44 bonds between those atoms and the same two specified stereocentres. The exact strings and verification records are available in the raw archive and [input verification table](input_verification.csv). [4,5]

![Atorvastatin molecular structure and the four complete equivalent SMILES strings](figures/figure_1_identity.svg)

**Figure 1. Four ways to write the same atorvastatin free-acid molecule.** The molecular drawing, formula, full InChIKey and all four exact strings are shown together. A uses canonical aromatic notation; B keeps A's traversal while writing explicit aromatic-ring bonds; C and D use alternative aromatic atom traversals. The checked molecular graph and absolute stereochemistry are identical.

A changed `@` or `@@` symbol in a reordered SMILES does not by itself mean that the molecule's absolute stereochemistry changed: the written chirality is relative to the order in which neighboring atoms are listed. Identity was checked from the parsed structures. [5]

| Code | Representation | Planned primary calls |
|---|---|---:|
| A | Canonical aromatic SMILES from the recorded RDKit version | 9 |
| B | One equivalent Kekulé string, retaining A's atom traversal | 9 |
| C | Alternative aromatic atom traversal 1 | 9 |
| D | Alternative aromatic atom traversal 2 | 9 |

Every prompt used `Compound_X`, 1.0 µM and the same template. Only the molecular string changed within a matched comparison. This removes variation in the explicit drug name; it does not prevent the model from recognizing a structure.

The four strings were crossed with three supplied A549 profiles and seeds 101, 202 and 303: **4 × 3 × 3 = 36 primary calls**. The source profiles came directly from the model's bundled Tahoe controls. A549 is a lung cancer cell line; these inputs do not provide a liver model or an obesity experiment. The three profiles are starting computational states, not independent treated biological replicates. The Tahoe chemical-perturbation decoder was used throughout. [6]

A separate replay repeated A, profile 0, seed 101 with identical input. Different-seed A calls measured sampling variation within each profile. Alternative strings were compared with A at matching seeds and profiles. Model, tokenizer and decoder were pinned to revision `6212145e0131d3744171739ea5232afc6aaa7c76`.

Inference used native BF16 on an NVIDIA L4, temperature 0.7, top-k 64, top-p 0.95 and a maximum of 12,200 new tokens. Reconstruction used float32 on CPU. Exact environment versions, cell identifiers, prompts and hashes are documented in [methods](../methods/README.md) and the [executed notebook](Atorvastatin_v3.saved.ipynb).

![Matched-seed representation comparisons and different-seed canonical controls](figures/figure_2_design.svg)

**Figure 2. Separate representation differences from ordinary generation variability.** The comparison fixes the source profile and pairs each alternative with the canonical string at the same seed. Different-seed canonical pairs provide the sampling reference. The exact replay is a separate technical check, excluded from the 36 primary calls.

## 3. Reconstruction and quality checks

CellGemma's signed gene list describes residual changes relative to an assay-wide mean-shift baseline. Let `x` denote source expression and `m` the Tahoe mean shift. The baseline is `b = max(0, x + m)`, coordinate by coordinate. The decoder reconstructs residual `r`, giving predicted expression `y = b + r`. [2,3]

We report **total change**, `y − x`, and **residual change**, `y − b`, across 19,720 genes. Values are differences on a natural-log1p normalized-expression scale, not log2 fold changes. Genes omitted from the signed lists retain zero residual. They can still show nonzero total change through the baseline. Rank and list lengths enter the decoder, so a shortened generation can alter reconstructed magnitudes. [2,3]

The study's **strict eligibility** required a recorded terminal token, valid signed gene tokens in the decoder vocabulary, no gene assigned both directions and finite numerical reconstruction. Capped outputs were excluded from primary reconstruction. Every failed attempt remained in the archive and acquisition count.

The official notebook filters signed tokens against the decoder vocabulary. We therefore also performed a **post-hoc vocabulary-filtering sensitivity**: discard out-of-vocabulary gene tokens but retain the study's completion, malformed-token, contradictory-direction and numerical checks. This follows one component of the official parser; it is not a full official QC policy or a replacement for the strict analysis. [3]

## 4. Representation-dependent output eligibility

| Representation | Original strict eligibility | Post-hoc vocabulary filtering |
|---|---:|---:|
| A · Canonical aromatic | 7/9 | 7/9 |
| B · One Kekulé string | 0/9 | 1/9 |
| C · Aromatic traversal 1 | 7/9 | 7/9 |
| D · Aromatic traversal 2 | 8/9 | 8/9 |
| **Total** | **22/36** | **23/36** |

![Eligible outputs under strict QC and the vocabulary-filtering sensitivity](figures/study/01_qc_yield.svg)

**Figure 3. Output eligibility depends on the submitted string and the declared checks.** Each representation has nine attempts. The sensitivity retains completion, direction and numerical checks while filtering out-of-vocabulary gene tokens.

The additional eligible output was **B, profile 1, seed 101**. It terminated normally and contained the out-of-vocabulary tokens `+CIMAP1B` and `+CIST1`. Filtering those two entries admitted that output. It did not supply the other two seeds required for a complete B expression contrast.

Seven primary calls reached the token ceiling: one A, five B and one D. Contradictory gene directions occurred in two A, eight B, two C and one D outputs. These failure categories overlap. Their counts cannot be added to estimate the number excluded.

![Run-level quality checks for the 36 primary calls](figures/study/02_run_qc_matrix.svg)

**Figure 4. All planned primary calls are retained in the analysis record.** The matrix shows representation, source profile and seed. Missing expression comparisons arise from ineligible outputs, not unperformed calls.

The observed B result concerns **one exact equivalent Kekulé string**, with one traversal, one compound and this prompt. It does not estimate a failure rate for all Kekulé encodings. Nor does an eligibility difference identify whether the model relies on memorized strings, learned structural features or another internal mechanism.

## 5. Expression consistency: two complete contrasts

The primary distance was root mean squared difference (RMSD) across residual coordinates. For each profile and alternative representation, the numerator was the median of three same-seed distances from A. The denominator was the median of the three between-seed distances among the A outputs.

A ratio required all three matched pairs, all three reference pairs, a passing replay and a denominator above `1e-8`. A ratio greater than 2 was a prespecified exploratory engineering flag, not a significance threshold. For two runs sharing a source profile, subtracting their common baseline does not change RMSD; using residuals helps interpret which part of the predicted response is additional to that baseline.

| Complete contrast | Canonical sampling median RMSD | Representation median RMSD | Ratio |
|---|---:|---:|---:|
| Profile 0 · C versus A | 0.011454 | 0.014375 | **1.255** |
| Profile 1 · D versus A | 0.016607 | 0.017268 | **1.040** |

![Two estimable expression ratios and seven unavailable contrasts](figures/study/03_estimable_ratios.svg)

**Figure 5. Only two of nine profile-by-alternative contrasts have complete triplets.** Both ratios are below the engineering flag of 2. The remaining seven are unavailable, not zero and not evidence of equivalent predictions.

In the two complete contrasts, representation distances were of the same order as the observed canonical sampling distances. Each involves a different alternative in a different profile. Neither establishes consistency of one alternative across all profiles.

The vocabulary-filtering sensitivity still leaves only these two contrasts complete. No complete B contrast is available under either policy. Selective output failure therefore limits any conclusion about expression invariance. Removing same-direction gene repeats in a separate reconstruction sensitivity gives ratios of approximately 1.37 and 1.16; these remain below the engineering flag.

The exact replay reproduced **all 1,745 generated tokens and stored expression arrays**. This demonstrates reproducibility of one same-input, same-seed call on the recorded setup. It does not remove between-seed variation or establish determinism across other hardware and software.

![Residual expression distances for available canonical and alternative-SMILES pairs in all three A549 profiles](figures/distances.svg)

**Figure 6. Individual expression distances behind the ratio estimates.** Each point is one pair passing strict eligibility. Canonical columns compare different seeds; alternative columns compare matched seeds. The three profiles use the same vertical scale. Horizontal marks show the median where all three required distances are available; an empty column means no eligible pair, not zero distance.

![Pairwise residual-expression distances with unavailable comparisons shown in grey](figures/residual_matrix.svg)

**Figure 7. Within-profile distance matrices retain the unavailable comparisons.** Each square compares two primary predictions from the same source profile. Darker green means a larger residual RMS difference. Grey means the comparison is unavailable under strict QC. Pairs share runs and are descriptive, not independent biological replicates.

## 6. Generation time and the cost of excluded outputs

Primary generation took **200.77 minutes**. The 22 strictly eligible calls accounted for 39.78 minutes; the 14 excluded calls accounted for **160.98 minutes, or 80.2%** of that total. The exact replay added 2.64 minutes and is excluded from these primary denominators. These timers cover generation only, excluding downloads, setup and analysis.

![Primary generation time allocated to eligible and excluded outputs](figures/study/04_runtime_allocation.svg)

**Figure 8. Most recorded primary generation time belonged to outputs excluded by strict QC.** This is a measurement of this run and these eligibility rules, not a general estimate of CellGemma's efficiency. Under the vocabulary-filtering sensitivity, the excluded share is 79.8%.

A prediction system's practical coverage is therefore not described by its successful outputs alone. Here, complete acquisition still produced incomplete expression comparisons. Keeping termination status and eligibility alongside prediction vectors makes that loss of coverage visible.

## 7. Baselines and biological interpretation

A shared baseline can raise agreement between total-change vectors. The deposited analysis contains two distinct pair groups: **eleven cross-SMILES matched-seed pairs** and **six within-canonical different-seed pairs**. Their descriptive correlations must not be pooled and presented as seventeen independent representation comparisons.

| Pair group | Number of pairs | Median Pearson, total change | Median Pearson, residual |
|---|---:|---:|---:|
| Cross-SMILES, matched seed | 11 | 0.6650 | 0.4064 |
| Canonical input, different seeds | 6 | 0.8038 | 0.6669 |

![Total-change and residual correlations shown separately for cross-SMILES and canonical-seed pairs](figures/study/05_baseline_correlations.svg)

**Figure 9. Baseline subtraction changes the interpretation of agreement.** Pair groups are shown separately. These are post-hoc descriptive summaries; pairs reuse runs and are not independent biological observations.

The five predefined cholesterol-panel genes—**HMGCR, HMGCS1, LDLR, PCSK9 and SREBF2**—had zero residual in all 22 strictly eligible primary outputs. This also holds for all 23 outputs under vocabulary filtering. HMGCR's approximately +0.00489 total change came entirely from the baseline. A zero residual means the decoded output added no signal for that transcript beyond the baseline; it does not show that atorvastatin lacks biological activity.

![Total predicted change and decoded residual ranges in the predefined cholesterol and stress gene panel](figures/marker_panel.svg)

**Figure 10. Total change and residual contribution in the predefined gene panel.** Diamonds show median total change; green segments show the observed residual range over the 22 strictly eligible primary outputs. The five cholesterol-panel genes have zero residual in every eligible run. ATF4 and HSPA5 have nonzero residuals in 7/22 and 5/22 runs, respectively. A zero residual is a property of the decoded prediction, not a measurement of biological inactivity.

No atorvastatin-treated A549 measurements were used for validation. The experiment cannot determine whether these predicted directions or magnitudes are correct, whether the target enzyme was inhibited, or whether the output represents a hepatic, metabolic or clinical effect. Expression consistency and biological accuracy are separate questions.

## 8. What canonicalization establishes

RDKit normalization made the four representations yield **the same tokenized prompt within each source profile**, leaving three distinct profile-specific prompts. This is a verified input property: equivalent accepted structures can be routed to the same molecular text while preserving the checked stereochemistry and chemical form.

It is not a test of predictive accuracy. Nor does it guarantee successful generation: A itself failed strict eligibility twice. A production convention should preserve submitted and normalized structures, full stereochemistry, chemical form and software version, then evaluate the resulting workflow against the intended measured endpoint.

## 9. Limitations and conclusion

This study covers one compound, one concentration, four fixed strings, three supplied A549 profiles and one recorded generation environment. Training exposure to atorvastatin is unresolved. The constant name removes a name-field difference but does not make the molecule unknown to the model. The primary design followed a pilot, and vocabulary filtering is explicitly post hoc.

Seeds and source profiles are computational controls. Gene coordinates are not independent replicates. Pairwise distances share outputs. Consequently, the study does not support a population failure rate, a statistical claim of equivalence or a general account of the model's chemical reasoning.

The principal observation is **representation-dependent eligibility under transparent, specified rules**. The original strict yield was 7/0/7/8; the vocabulary-filtering sensitivity was 7/1/7/8. Two complete expression contrasts were comparable in scale to sampling variation. Seven remained unresolved. Reporting both output coverage and conditional expression comparisons preserves that distinction.

A broader assessment would require more compounds and equivalent encodings, a fixed preprocessing and QC policy, and matched treated-cell measurements in the biological system of interest. Those data are needed before converting consistency findings into claims about drug screening accuracy.

## Data and reproduction

All primary attempts, replay records, exact prompts, token IDs, termination records, timings and stored arrays are public. The [raw archive](Atorvastatin_v3_37.zip) has SHA-256 `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`.

See the [data guide](../data/README.md), [full methods](../methods/README.md), [independent publication analysis](reproduce/analyze_publication.py), [quantitative facts](analysis/publication_facts.json) and [report renderer](build_report.py). The lightweight reanalysis uses saved vectors without model downloads. A separate reconstruction route uses the saved text and small pinned decoder assets. Neither requires new GPU inference. The author is Michał Babula, MOSAIC. This report is an independent exploratory computational study.

## References

1. Google DeepMind. [CellGemma model card](https://gemma.ai/models/cellgemma/model-card/).
2. Google. [Predict cellular perturbations with CellGemma](https://gemma.ai/models/cellgemma/inference/).
3. Google. [Official inference notebook, pinned revision 13cc94d](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb). The parser, baseline and reconstruction code are the methodological reference.
4. PubChem. [Atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823).
5. RDKit. [Molecular file and SMILES functions](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html).
6. Google. [CellGemma model, controls and Tahoe decoder at the study revision](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76).
