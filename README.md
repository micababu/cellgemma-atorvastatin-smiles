# Does CellGemma give the same prediction for the same molecule?

We tested four chemically equivalent ways to write **atorvastatin free acid** at 1.0 µM in three A549 lung cancer cell profiles. A SMILES string describes a molecule in text. The same atoms, bonds and stereochemistry can be written in different orders or with a different convention for aromatic bonds.

**The clearest difference was whether a run produced a usable gene-expression profile.** Seven of nine canonical runs passed quality checks. With the same atom order written in Kekulé notation, zero of nine passed. The two other aromatic spellings passed in seven and eight of nine runs.

Only **two of nine** planned expression comparisons had all the required pairs. Their expression differences were **1.26× and 1.04×** the variation observed when repeating canonical SMILES with different seeds. Both were below the prespecified twofold engineering flag. The other seven comparisons remain unresolved. The identical-input replay matched all **1,745 generated tokens** and the saved expression vectors.

![Out of nine scheduled predictions per representation, seven canonical, zero Kekulé, seven traversal 1 and eight traversal 2 outputs passed expression quality checks.](atorvastatin/figures/generation_outcomes.png)

## Data and methods

| What you want to inspect | Where to go |
|---|---|
| Read the scientific report on GitHub | [English](atorvastatin/RESULTS.md) · [Polski](atorvastatin/RESULTS.pl.md) |
| Download both complete HTML reports, figures and data for offline reading | [Download the bilingual study (ZIP)](https://github.com/micababu/cellgemma-atorvastatin-smiles/archive/refs/tags/v1.1.0.zip). Extract it and open `atorvastatin/RESULTS.html` (English) or `atorvastatin/RESULTS.pl.html` (polski). |
| Find the raw output, vectors and analysis tables | [Public data and file guide](data/README.md) |
| Understand the controls, QC rules, metric and protocol amendments | [Methods and reproducibility](methods/README.md) |
| Inspect the actual cloud execution | [Executed notebook](atorvastatin/Atorvastatin_v3.saved.ipynb) |
| Check the model, chemical identity and prior community observations | [Source audit](CellGemma_results/sources/SOURCE_AUDIT.md) |

All **36 planned atorvastatin calls and one technical replay** are in the raw archive. Twenty-two primary calls passed expression QC. Raw failed generations remain available. A failed run contributes to the failure count and has no expression score. The first public version is tagged `v1.0.0`. Edition `v1.1.0` presents the same experiment in English and Polish, with ten figures tracing the results back to the data. [File checksums](SHA256SUMS)

## What this means in practice

A pharmaceutical research team can use this workflow to test how often a model returns an interpretable result, how reproducible it is and which genes it moves beyond the assay’s mean-shift baseline. In all 22 eligible calls, HMGCR’s small positive total change came entirely from that baseline. This study measures computational behavior for one compound and dose. Testing biological accuracy or using the results to prioritize compounds requires matched experimental measurements.

Panobinostat was evaluated in a separate pilot. Its canonical output reached both the original and extended token limits without a documented end. That pilot supplies no expression comparison between equivalent SMILES. [Separate pilot findings](followup/RESULTS.md)

The study used the public Google DeepMind CellGemma model and the Tahoe chemical decoder. The repository records an independent computational experiment. [Upstream sources and attribution](THIRD_PARTY_NOTICES.md)
