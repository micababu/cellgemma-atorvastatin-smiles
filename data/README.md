# Experiment data

The primary dataset contains **all 36 planned atorvastatin calls and one exact replay**. The original strict rules admit 22 primary outputs. A post-hoc sensitivity that discards only out-of-vocabulary gene tokens while retaining the other experiment checks admits 23. The replay is a technical control and is excluded from all primary denominators.

## Evidence for the three lessons

| Lesson | Evidence to inspect |
|---|---|
| Molecular input preparation | Exact strings and identity checks in the raw chemistry manifest; strict yields of 7/0/7/8 in the QC tables; `normalization` in [publication_facts.json](../atorvastatin/analysis/publication_facts.json) records identical normalized prompts within each profile and confirms that no new normalized inference was run |
| Computational efficiency | Primary run timings and strict eligibility in [publication_run_qc.csv](../atorvastatin/analysis/publication_run_qc.csv); aggregate allocations in [publication_runtime.csv](../atorvastatin/analysis/publication_runtime.csv) |
| Baseline and residual interpretation | Total-change and residual arrays in the checkpoint; per-run and summary gene-panel tables below; all 22 strictly eligible HMGCR residuals are zero |

The report's **9.13 generation minutes per usable output** is computed as `200.7676069945 / 22`: generation time across all 36 primary attempts divided by the 22 outputs passing strict QC. It includes time spent on excluded attempts. It is not the average duration of a successful generation or an end-to-end project runtime. The [methods](../methods/README.md#computational-efficiency) define both denominators.

## Raw records

[Complete raw checkpoint](https://github.com/micababu/cellgemma-atorvastatin-smiles/raw/refs/heads/main/atorvastatin/Atorvastatin_v3_37.zip) · [Repository file record](../atorvastatin/Atorvastatin_v3_37.zip)

SHA-256: `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`

| Path inside the ZIP | Contents |
|---|---|
| `outputs/runs/*.json` | Exact SMILES, profile, seed, dose, generated text and token IDs, termination, original QC, generation time and GPU memory |
| `outputs/prompts/*.txt` | Submitted prompt text; the corresponding run JSON stores tokenized input |
| `outputs/vectors/*.npz` | Stored expression arrays for calls with reconstruction; capped calls have no arrays, and diagnostic arrays do not confer eligibility |
| `outputs/controls.json` | Three supplied A549 profiles and the ordered gene vocabulary |
| `outputs/chemistry_manifest.json` | Chemical forms, exact SMILES and identity checks |
| `outputs/experiment.json`, `outputs/protocol_lock.json` | Frozen settings and integrity hashes |
| `outputs/sessions/*.json`, `outputs/exact_replay.json` | Acquisition environment, decoder provenance and replay receipt |

The raw checkpoint and recorded protocols are preserved. Post-hoc calculations are separate derived outputs; they do not replace archived QC flags.

## Expression arrays

Each vector has 19,720 entries ordered by `controls["genes"]`. The `change` vector is predicted expression minus the source profile. The `residual` vector is predicted expression minus the shared mean-shift baseline. Values use natural-log1p normalized-expression units, not log2 fold change.

Omitted genes receive zero residual in the official reconstruction. They may still have nonzero total change because the baseline incorporates Tahoe's average shift. Failure to produce an eligible expression vector is missing information, not a zero biological response.

## Deposited analyses

| File | Meaning |
|---|---|
| [coverage.csv](../atorvastatin/analysis/coverage.csv) | One row per call, including replay; original strict eligibility, failure reasons and timing |
| [qc_by_representation.csv](../atorvastatin/analysis/qc_by_representation.csv) | Nine primary calls per representation; failure categories can overlap |
| [ratios.csv](../atorvastatin/analysis/ratios.csv) | Primary and sensitivity distance ratios; select `vector=residual` for the nine primary contrasts; blank means unavailable |
| [pairs.csv](../atorvastatin/analysis/pairs.csv) | Eligible planned pairs and their distances/correlations; includes both canonical seed comparisons and cross-SMILES comparisons |
| [residual_matrix.csv](../atorvastatin/analysis/residual_matrix.csv) | Within-profile residual distances; one triangle including self-pairs |
| [markers.csv](../atorvastatin/analysis/markers.csv) | Predefined cholesterol and stress genes in the 22 strictly eligible primary outputs |
| [duplicate_handling.csv](../atorvastatin/analysis/duplicate_handling.csv) | Sensitivity to removing same-direction gene repeats |
| [summary.json](../atorvastatin/analysis/summary.json) | Acquisition, replay, time, memory and raw-archive checksum |
| [Saved-record analysis](../atorvastatin/reproduce/analyze_publication.py) | Independent saved-record calculations, including the post-hoc vocabulary-filtering sensitivity |

The independent saved-record analysis also provides the following derived experiment tables:

| File | Meaning |
|---|---|
| [publication_facts.json](../atorvastatin/analysis/publication_facts.json) | Machine-readable findings, chemical identity, run-level checks, reconstruction verification and provenance |
| [publication_run_qc.csv](../atorvastatin/analysis/publication_run_qc.csv) | Strict and vocabulary-filtered eligibility for every saved call, including the separate replay |
| [publication_qc_summary.csv](../atorvastatin/analysis/publication_qc_summary.csv) | Representation-level summaries for both QC policies |
| [publication_pairs.csv](../atorvastatin/analysis/publication_pairs.csv) | Paired expression metrics with explicit QC-policy and vector labels |
| [publication_ratios.csv](../atorvastatin/analysis/publication_ratios.csv) | Completeness and ratio estimates under each QC policy and reconstruction sensitivity |
| [publication_gene_panel.csv](../atorvastatin/analysis/publication_gene_panel.csv) | Per-run cholesterol and stress-panel results |
| [publication_gene_summary.csv](../atorvastatin/analysis/publication_gene_summary.csv) | Gene-panel summaries for each QC policy |
| [publication_runtime.csv](../atorvastatin/analysis/publication_runtime.csv) | Generation time allocated to eligible and excluded outputs under each policy |

The 17-pair correlation summary combines six within-canonical seed pairs and eleven matched-seed cross-SMILES pairs. Several pairs share a run. It must not be described as seventeen independent representation comparisons.

The sensitivity changes A/B/C/D eligibility from 7/0/7/8 to 7/1/7/8. The extra output is B, profile 1, seed 101, after filtering `+CIMAP1B` and `+CIST1`. Completion, malformed-token, contradictory-direction and numerical checks remain in force. This is a specified parser sensitivity, not a claim to have applied a complete official QC policy.

## Read one prediction

From the repository root, this example requires Python and NumPy:

```python
import io
import json
import zipfile
import numpy as np

run_id = "atorvastatin__p0__reference_aromatic__s101"
with zipfile.ZipFile("atorvastatin/Atorvastatin_v3_37.zip") as archive:
    record = json.loads(archive.read(f"outputs/runs/{run_id}.json"))
    genes = json.loads(archive.read("outputs/controls.json"))["genes"]
    assert record["primary_eligible"]
    with np.load(
        io.BytesIO(archive.read(f"outputs/vectors/{run_id}.npz")),
        allow_pickle=False,
    ) as vectors:
        index = genes.index("HMGCR")
        print(
            record["generated_token_count"],
            vectors["change"][index],
            vectors["residual"][index],
        )
```

This canonical call generated 1,745 tokens. HMGCR has approximately +0.00489 total change and zero residual: its apparent increase is fully accounted for by the baseline. This is an interpretation of the model output, not measured drug activity.

See [methods and reproduction commands](../methods/README.md), the [illustrated experiment PDF](../atorvastatin/CellGemma_Experiment.pdf), the [HTML report](../atorvastatin/RESULTS.html) and the [report text](../atorvastatin/RESULTS.md).
