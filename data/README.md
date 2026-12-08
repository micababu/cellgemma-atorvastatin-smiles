# Study data

The primary dataset contains **36 atorvastatin runs and one exact replay**. Every planned call was acquired. The 22 primary runs that passed expression quality checks contribute to the expression analysis. The replay is a technical control and is excluded from all primary denominators.

## Raw records and numerical arrays

[Download the complete raw checkpoint](https://github.com/micababu/cellgemma-atorvastatin-smiles/raw/refs/heads/main/atorvastatin/Atorvastatin_v3_37.zip) · [Browse its GitHub file record](../atorvastatin/Atorvastatin_v3_37.zip)

SHA-256 · `a5ec6f014b7e7a2b032db863af7e73ac7dc9bf2129536f367474cee06d48ec01`

| Path inside the ZIP | Contents |
|---|---|
| `outputs/runs/*.json` | One record per call, including exact SMILES, cell, seed, dose, generated text, token IDs, termination, QC, generation duration and peak allocated GPU memory. |
| `outputs/prompts/*.txt` | The exact submitted text for each call. The corresponding JSON contains the tokenized input. |
| `outputs/vectors/*.npz` | NumPy arrays for calls with a reconstruction. Truncated calls have no vector. Some terminated failures have diagnostic arrays and remain excluded from analysis. |
| `outputs/controls.json` | The three source profiles and the ordered vocabulary shared by the expression arrays. |
| `outputs/chemistry_manifest.json`, `outputs/experiment.json`, `outputs/protocol_lock.json` | Chemical identity, frozen settings and integrity hashes. The study schedule identifies the four primary spellings. |
| `outputs/sessions/*.json`, `outputs/exact_replay.json` | Physical GPU, software environment, decoder digest and replay receipt. |

The vector `change` is predicted expression minus the input cell. The vector `residual` is predicted expression minus the shared mean-shift baseline. Each has 19,720 values in the order of `controls["genes"]`, on a normalized log1p scale. The full arrays and token records support independent reanalysis without GPU inference.

## Analysis tables

| Table | Unit of observation and interpretation |
|---|---|
| [Acquisition and QC](../atorvastatin/analysis/coverage.csv) | One row per planned call, including the replay. Use `eligible` to identify interpretable expression and `reason` to inspect failures. |
| [QC by molecular representation](../atorvastatin/analysis/qc_by_representation.csv) | One row per spelling, nine primary calls per row. Failure reasons can overlap. |
| [Primary and sensitivity ratios](../atorvastatin/analysis/ratios.csv) | One row per profile, alternative spelling and vector type. Select `vector=residual` for the nine primary contrasts. A blank ratio is unavailable. |
| [Pairwise measures](../atorvastatin/analysis/pairs.csv) | One row per eligible planned pair and vector type. Includes RMSD, mean absolute difference, Pearson, Spearman, cosine and signed top-gene overlap. |
| [Residual distances](../atorvastatin/analysis/residual_matrix.csv) | Within-profile distances between eligible primary runs. The table stores one triangle, including self-pairs. |
| [Predefined genes](../atorvastatin/analysis/markers.csv) | One row per eligible primary run and gene, with total and residual change. |
| [Duplicate-gene sensitivity](../atorvastatin/analysis/duplicate_handling.csv) | Comparison of each eligible reconstruction with its same-direction deduplicated version. |
| [Study summary](../atorvastatin/analysis/summary.json) | Replay status, acquisition and eligibility counts, time, memory and raw-archive checksum. |

## Read a saved prediction

From the repository root, this example uses only Python and NumPy.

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
    with np.load(io.BytesIO(archive.read(f"outputs/vectors/{run_id}.npz")), allow_pickle=False) as vectors:
        index = genes.index("HMGCR")
        print(record["generated_token_count"], vectors["change"][index], vectors["residual"][index])
```

This canonical run generated 1,745 tokens. HMGCR has a total change of approximately +0.00489 and a residual of zero. [Full methods](../methods/README.md)
