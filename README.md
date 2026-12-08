# Same molecule, different SMILES: a CellGemma study

**Michał Babula · MOSAIC**  
Independent exploratory computational study · 8 December 2026

This study asks whether four chemically equivalent descriptions of **atorvastatin free acid** produce comparable outputs from Google DeepMind's CellGemma. All prompts used the name **Compound_X**, a concentration of **1.0 µM**, the same three bundled **A549** source profiles and the **Tahoe** expression decoder.

The strongest result concerns **eligibility for analysis**. Under the study's original strict output checks, the four representations yielded **7, 0, 7 and 8 eligible outputs out of nine attempts each**. A post-hoc sensitivity analysis discarded tokens outside the decoder vocabulary, following Google's parsing step, while retaining this study's completion, direction-consistency and numerical checks. The corresponding counts were **7, 1, 7 and 8**.

| Representation | Original strict checks | Post-hoc vocabulary-filtering sensitivity |
|---|---:|---:|
| A · Canonical aromatic | 7/9 | 7/9 |
| B · One Kekulé string, same atom order | 0/9 | 1/9 |
| C · Aromatic traversal 1 | 7/9 | 7/9 |
| D · Aromatic traversal 2 | 8/9 | 8/9 |

These are results for **one specific string in each condition**, not failure rates for every string using a given notation. The sensitivity analysis is not a reproduction of a complete official QC policy.

All **36 planned calls and one technical replay** were acquired. Under strict QC, **22 primary calls** were eligible. Only **two of nine** planned expression contrasts had the complete seed pairs required by the protocol. Their residual-distance ratios were **1.255 and 1.040**, relative to ordinary canonical-input sampling variation. Seven contrasts remain unresolved. The exact replay reproduced **1,745 generated tokens** and the saved expression vectors.

![Eligibility under strict QC and the post-hoc vocabulary-filtering sensitivity](atorvastatin/figures/publication/01_qc_yield.png)

## Read the study

| Material | Link |
|---|---|
| Full scientific report | [English](atorvastatin/RESULTS.md) · [Polski](atorvastatin/RESULTS.pl.md) · [English PDF](atorvastatin/publication/CellGemma_Study.pdf) · [Polski PDF](atorvastatin/publication/CellGemma_Study.pl.pdf) |
| Short article | [English](atorvastatin/publication/article.md) · [Polski](atorvastatin/publication/article.pl.md) · [English PDF](atorvastatin/publication/CellGemma_Article.pdf) · [Polski PDF](atorvastatin/publication/CellGemma_Article.pl.pdf) |
| LinkedIn text | [English](atorvastatin/publication/linkedin_post.md) · [Polski](atorvastatin/publication/linkedin_post.pl.md) |
| LinkedIn visual | [GIF](atorvastatin/publication/CellGemma_LinkedIn.gif) · [MP4](atorvastatin/publication/CellGemma_LinkedIn.mp4) · [Poster](atorvastatin/publication/poster.png) |
| CPU reproduction notebook | [Reanalyse the saved records](atorvastatin/publication/Reproduce_Study.ipynb) |
| Methods and reproduction | [Methods](methods/README.md) |
| Raw records and analysis tables | [Data guide](data/README.md) |
| Executed cloud notebook | [Recorded execution](atorvastatin/Atorvastatin_v3.saved.ipynb) |
| Original study protocol | [Atorvastatin protocol](atorvastatin/PROTOCOL.md) |
| Model, chemistry and community sources | [Source audit](CellGemma_results/sources/SOURCE_AUDIT.md) |

Download the [complete repository ZIP](https://github.com/micababu/cellgemma-atorvastatin-smiles/archive/refs/heads/main.zip), including the self-contained English and Polish HTML reports, raw records and publication assets.

## Scope of the finding

This is an audit of a **name-blinded computational workflow**. A549 is a lung cancer cell line. There are no matched treated-cell measurements in this study, so the results do not establish biological accuracy, hepatic pharmacology, therapeutic benefit or the model's internal mechanism.

Canonicalizing the four representations produced the same tokenized prompt within each source profile. That establishes input identity after normalization; it does not establish accuracy of the resulting predictions. The separate [panobinostat pilot](followup/RESULTS.md) is archived and is not included in the atorvastatin denominators.

The raw checkpoint preserves failed and eligible generations. Under the original strict checks, excluded primary calls accounted for **80.2% of primary generation time**. This describes recorded model-generation timers, excluding setup, downloads, analysis and the technical replay.

[Upstream sources and attribution](THIRD_PARTY_NOTICES.md) · [Checksums](SHA256SUMS) · [Citation metadata](CITATION.cff)
