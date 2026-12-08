# Same molecule, different output eligibility: an atorvastatin test of CellGemma

**Michał Babula · MOSAIC**  
Independent exploratory computational study · 8 December 2026

[Full report](../RESULTS.md) · [Article PDF](CellGemma_Article.pdf) · [Polski](article.pl.md)

A small experiment with CellGemma produced a result that matters before any biological interpretation: chemically equivalent descriptions of the same drug differed in how often their outputs qualified for analysis.

Four SMILES strings described atorvastatin free acid with the same molecular graph and stereochemistry. Each was submitted under the generic name `Compound_X`, at 1 µM, using three supplied A549 cell profiles and three sampling seeds. All 36 planned calls were executed and saved, alongside one exact technical replay.

Under the study's original strict quality checks, the four strings produced **7/9, 0/9, 7/9 and 8/9 eligible outputs**. Filtering out-of-vocabulary gene tokens in a separate post-hoc analysis changed the counts to **7/9, 1/9, 7/9 and 8/9**.

The result concerns output eligibility in this setup. It does not show that the model cannot understand chemistry or that a whole notation system fails.

## Why change the spelling of a molecule?

SMILES encodes a chemical structure as text. It can start at different atoms, traverse the graph in different orders or express aromatic bonds differently while describing the same compound. RDKit verified that the four strings shared the same full InChIKey, chemical form and specified stereochemistry. [1]

A was the canonical aromatic representation from the recorded software version. B used one equivalent Kekulé representation, keeping A's atom traversal but writing bonds explicitly. C and D used two alternative aromatic traversals. The drug-name field, concentration, prompt template and cell profile were held constant within each matched comparison.

This separates a text-input question from a biological one. Atorvastatin supplied a concrete molecular structure; the study did not test its efficacy, target engagement or effects in people.

## The checking policy is part of the result

CellGemma generates a ranked list of signed genes. A separate decoder reconstructs expression values. The study's strict rules required normal termination, valid signed genes in the decoder vocabulary, no contradictory directions and finite numerical reconstruction. Every failed attempt remained in the denominator. [2,3]

![Eligible outputs for the four representations under two specified checking policies](../figures/publication/01_qc_yield.svg)

**Output eligibility across nine attempts per representation.** The post-hoc sensitivity filters out-of-vocabulary gene tokens while retaining the other study checks. It is not a full official QC policy.

The official notebook discards genes outside the decoder vocabulary. Applying that parsing step while retaining the study's remaining checks admitted one additional B output, after removing `+CIMAP1B` and `+CIST1`. Its inclusion changes the literal “none passed” result to “one passed.” The broader observed difference remains, but the checking policy must travel with the number. [3]

B is one particular equivalent string. Nine attempts with that string cannot establish that all Kekulé encodings perform poorly.

## Only two expression contrasts were complete

Eligibility and expression consistency are different endpoints. To assess consistency, the study compared an alternative string with A at matching seeds, then divided the median expression distance by the median distance between A outputs generated with different seeds.

That calculation required three matched pairs and all three canonical seed pairs within a source profile. Only two of nine planned contrasts had complete data. Their ratios were **1.255 and 1.040**. The representation differences were therefore of the same order as the observed sampling variation in those two cases.

The remaining seven contrasts are unresolved. They cannot be treated as zero differences or evidence of invariance. The vocabulary-filtering sensitivity does not make any additional full contrast available.

The exact replay reproduced all 1,745 generated tokens and stored expression arrays. This supports repeatability of one same-input, same-seed call in the recorded environment, while leaving ordinary sampling variation visible.

## Coverage has a time cost

The 36 primary calls took 200.77 minutes of generation time. Outputs excluded by strict QC accounted for 160.98 minutes—**80.2% of the total**. The replay, downloads, setup and analysis are outside that denominator.

This is not a universal efficiency estimate. It shows why an evaluation should retain failed attempts and their timings. A set of plausible successful outputs does not describe the coverage or compute demand of the whole workflow.

## A shared baseline is not a drug-specific finding

CellGemma's gene list represents residual changes relative to a baseline that already incorporates the assay's mean shift. The reconstructed total change combines that baseline with the residual. These are differences on a normalized log1p expression scale, not log2 fold changes. [2,3]

All five predefined cholesterol-panel genes had zero residual across the 22 strictly eligible outputs and the 23 outputs admitted by vocabulary filtering. HMGCR's approximately +0.00489 total change came entirely from the baseline. This is a statement about the decoded predictions. It does not measure enzyme inhibition or the biological response to atorvastatin.

The experiment used A549 lung cancer profiles and no matched treated-cell measurements. It therefore supplies no evidence of hepatic, obesity-related or clinical predictive accuracy.

## What this experiment supports

Canonicalization made the four representations produce the same normalized tokenized prompt **within each cell profile**. The three profile-specific prompts remained distinct. That verifies input identity, not output accuracy; canonical A still failed strict eligibility twice.

The practical finding is narrower and useful: report the number of attempted and eligible calls together with expression comparisons, preserve the checking rules, and distinguish consistency from biological validation.

This was a post-pilot exploratory study with one compound, one dose and four fixed strings. A broader test requires more compounds, more equivalent encodings and measured responses in the intended cell system.

All attempts, protocols, prompts, token records, numerical arrays and reanalysis code are available in the [public repository](https://github.com/micababu/cellgemma-atorvastatin-smiles). The [full report](../RESULTS.md) separates strict results, post-hoc sensitivities and the limits of interpretation.

## Sources

1. RDKit. [SMILES and molecular file functions](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html); PubChem. [Atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823).
2. Google. [CellGemma inference guide](https://gemma.ai/models/cellgemma/inference/).
3. Google. [Pinned official inference notebook](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb).
4. Babula M, MOSAIC. [Study data and methods](https://github.com/micababu/cellgemma-atorvastatin-smiles).
