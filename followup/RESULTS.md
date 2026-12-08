# Why panobinostat reached the generation ceiling

Increasing the generation allowance from 8,192 to 12,200 reproduced the entire original sequence and added 4,008 tokens without a documented end. In both runs the software stopped at its configured limit. The decoded gene lists remained incomplete. The full SMILES comparison remains inconclusive.

## Evidence from the rerun

| Canonical call, A549 profile 0, seed 101 | Tokens | End observed | Eligible | Generation seconds | Peak GiB |
|---|---:|---|---|---:|---:|
| Panobinostat | 12,200 | No | No | 1137.1 | 15.05 |
| Panobinostat replay | 12,200 | No | No | 1129.4 | 15.06 |
| Atorvastatin free acid | 1,745 | Yes | Yes | 162.4 | 15.06 |

The recorded GPU was NVIDIA L4. Its native BF16 run used identical frozen input token IDs to the original L4 reference. The same-seed replay reproduced all 12,200 generated tokens. Total generation time was 40.48 minutes. All three prescribed pilot calls ran. Only atorvastatin met the expression quality criteria.

## What kept generation going

At all eight measured positions from 8,189 through 8,196, the sampler assigned zero probability to both end tokens. At step 8,191, EOS had raw rank 5. Temperature scaling preserves rank, so EOS was inside the top 64 there. The cumulative-probability filter (top-p 0.95 at temperature 0.7) removed it. At step 8,192, both end tokens ranked below the best 64 and top-k already excluded them. Across 100 probed positions in the full reference trajectory, an end token had positive post-filter probability at 0 positions. These measurements sample four consecutive positions per 512 plus the immediate cutoff boundary. Unprobed positions may behave differently.

The final panobinostat text had 3,050 positive and 3,050 negative mentions. There were 1,446 repeated same-direction mentions. The genes assigned both directions were JCAD, PAQR5, TPI1. The original 8,192-token prefix already contained a TPI1 direction conflict by signed mention 3,060. A later EOS could establish termination but could not repair this stored conflict. The data identify the immediate stopping and filtering mechanisms. They do not determine why the trained model prefers continuation on this prompt.

## Protocol and interpretation

The v2 notebook used a common 12,200-token ceiling for both compounds, preserved the original cloud prompts, and passively recorded stop-token ranks and probabilities. Colab was asked for A100. Its runtime lock identified an L4, which the user approved. All seeds, doses, model and decoder revisions, sampling and scientific QC rules were preserved. All 26 supplied CPU integrity tests passed with the revised code. Both truncated panobinostat calls were excluded from expression reconstruction.

Atorvastatin's independent CPU reconstruction had a maximum absolute residual error of 2.68e-07 normalized log1p units.

Atorvastatin illustrates the limits of intermittent probes. At 0 of its 16 probed positions was an end token available, yet it generated EOS at the unprobed terminal step 1745. The panobinostat probe counts likewise cannot establish continuous suppression throughout its output.

The larger allowance did not resolve panobinostat's termination or direction conflicts. The remaining 70 design slots were gated. No equivalent-SMILES comparison or representation-to-sampling ratio can be estimated.

[Protocol amendment](PROTOCOL.md) · [Measured pilot CSV](measured/pilot_comparison.csv) · [Observed token ranks](measured/stop_token_ranks.pdf) · [Complete raw Colab checkpoint](CellGemma_v2_pilot.zip) · [Original experiment](../CellGemma_results/qc/PILOT_DIAGNOSIS.md)

The deposited diagnostic CSV and token-rank figure are provided with the raw Colab checkpoint. The main atorvastatin comparison is documented in the [experiment report](../atorvastatin/RESULTS.md); its CPU reanalysis is described in [Data and methods](../methods/README.md). Both experiments share the [pinned source evidence](../CellGemma_results/sources/SOURCE_AUDIT.md).

Cloud checkpoint SHA-256 `50354649a230ecd4baa0b60ca6f50bb33d47cc85d68ee55fb31068b9fea22b02`.
