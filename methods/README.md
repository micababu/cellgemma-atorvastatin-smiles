# Methods and reproducibility

## Scientific question

Does rewriting the same chemical structure change CellGemma’s gene-expression prediction more than repeating the same input with different random seeds? We measured two outcomes separately. The first is whether a call produced an eligible expression profile. The second is the distance between eligible profiles.

## Inputs and controls

- **Molecule.** Atorvastatin free acid, PubChem CID 60823, at 1.0 µM. All four strings represent the same neutral stereoisomer with full InChIKey `XUKUURHRXDUEBC-KAYWLYCHSA-N`. RDKit checked identity and stereochemistry. [Identity checks](../CellGemma_results/qc/chemical_identity.csv) · [PubChem](https://pubchem.ncbi.nlm.nih.gov/compound/60823)
- **Representations.** A was canonical aromatic SMILES. B used explicit Kekulé bonds with the same traversal. C and D used two distinct aromatic traversals. The twelve original cell-and-spelling prompts reduced to three unique prompts after canonicalization. [Input verification](../atorvastatin/input_verification.csv)
- **Cell and model.** Three bundled untreated A549 profiles, Tahoe chemical-perturbation decoder, drug name `Compound_X`, fixed prompt template and concentration. The model, tokenizer and decoder came from revision `6212145e0131d3744171739ea5232afc6aaa7c76`. [Pinned model files](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76)
- **Sampling.** Native BF16 model inference on one NVIDIA L4 with float32 expression reconstruction. Seeds 101, 202 and 303, temperature 0.7, top-k 64, top-p 0.95 and a ceiling of 12,200 new tokens. A separate exact replay repeated profile 0, canonical SMILES and seed 101. [Frozen schedule](../atorvastatin/planned_slots.json)

## Eligibility and primary calculation

An eligible prediction ended with token ID 1 or 106, had interpretable signed gene tokens in the decoder vocabulary with no contradictory directions, and produced finite numerical vectors. Each acquired run was retained in the archive. A capped generation was excluded from reconstruction. Terminated runs with other QC failures were excluded from primary expression comparisons.

The Tahoe baseline is `b = max(0, x + m)`, where `x` is source expression and `m` is the assay’s mean shift. For predicted expression `y`, total change is `y − x` and residual change is `y − b`. The primary distance was root mean squared difference across 19,720 residual coordinates. The denominator was the median of three different-seed canonical distances. The numerator was the median of three same-seed canonical-versus-alternative distances in that profile.

A ratio required all six pairwise distances, a passing replay and a sampling denominator greater than 10⁻⁸. A ratio above 2 was an exploratory engineering flag. A comparison was flagged as weak if the median residual-to-baseline-shift RMS ratio was at most 0.10 on both sides. Seeds and source profiles are computational controls. The experiment has no independent treated biological replicates or measured atorvastatin response for validation. [Atorvastatin protocol amendment](../atorvastatin/PROTOCOL.md)

## Repeat the CPU analysis

The local analysis was checked with Python 3.12.6. Create a virtual environment and activate it for your shell. Run the following from the repository root.

```sh
python -m pip install -r requirements-analysis.txt
python prepare_reanalysis.py
python -m unittest discover -s atorvastatin/cloud/tests
python atorvastatin/verify_inputs.py
python atorvastatin/analyze.py atorvastatin/Atorvastatin_v3_37.zip recomputed
```

The preparation script verifies the raw archive checksum, restores the exact source records and fetches the pinned tokenizer, configuration and small Tahoe decoder. It checks each downloaded asset against the archived SHA-256. With a local model snapshot, use `python prepare_reanalysis.py --snapshot PATH_TO_SNAPSHOT`. To inspect the raw files alone, `python prepare_reanalysis.py --only-extract` uses only the Python standard library.

Compare the six CSVs and `summary.json` in `recomputed/` with the [deposited analysis](../atorvastatin/analysis). The study audit independently reapplies the official expression decoder to eligible runs. Run `python atorvastatin/report.py` to regenerate the outcome tables, figures and reports. To rebuild just the English and Polish HTML and Markdown reports from the saved figures and tables, run `python atorvastatin/scientific_report.py` after preparation. Both HTML editions embed ten figures, the underlying data and the executed notebook. The five additional quantitative charts have compact layouts for narrow screens. [English report](../atorvastatin/RESULTS.md) · [Raport po polsku](../atorvastatin/RESULTS.pl.md)

## Rerun inference

Open the [public notebook in Colab](https://colab.research.google.com/github/micababu/cellgemma-atorvastatin-smiles/blob/main/atorvastatin/Atorvastatin_v3.ipynb) and select an NVIDIA L4. The notebook verifies hardware, restores frozen prompts, runs the CPU integrity tests and saves cumulative checkpoints. The model download and GPU compute are required only for new generations. The original run used 203.40 minutes of generation time, including replay, and peaked at 15.06 GiB allocated. Use the [executed notebook](../atorvastatin/Atorvastatin_v3.saved.ipynb) to inspect the original receipts.

## Protocol history

The original two-compound pilot used an 8,192-token ceiling. Canonical panobinostat reached that limit. The diagnostic rerun reproduced the full prefix and reached a 12,200-token ceiling without a documented end. The subsequently recorded amendment specified a separate atorvastatin-only study using the higher ceiling. All 36 atorvastatin combinations and the replay were acquired anew. [Original protocol](../CellGemma_results/package/PROTOCOL.md) · [Pilot diagnostic](../followup/RESULTS.md) · [Diagnostic amendment](../followup/PROTOCOL.md) · [Source audit](../CellGemma_results/sources/SOURCE_AUDIT.md)
