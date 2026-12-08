# Atorvastatin-only SMILES comparison · amendment v3

The two-compound pilot failed on panobinostat. Its reported outputs and all v1/v2 conclusions remain archived in their original directories. The user authorized a separate, post-pilot atorvastatin-free-acid comparison. This amendment was recorded before running the new comparison.

Run all 36 combinations of four chemically verified SMILES strings, seeds 101/202/303 and bundled A549 profiles 0/1/2, plus one identical-input technical replay of profile 0, canonical SMILES, seed 101. Acquire all calls on an NVIDIA L4 in native BF16. Start with that canonical reference and replay. Use the original seeded job order for other calls. Do not mix earlier outputs into the 36. Report matching with the archived atorvastatin canonical control separately.

Keep the v2 ceiling of 12,200 new tokens, the exact frozen cloud prompts and token IDs, Compound_X at 1.0 µM, the Tahoe decoder, pinned model revision, temperature 0.7, top-k 64 and top-p 0.95. Retain the passive end-token probes. Require a terminal ID of 1 or 106, eligible signed genes and finite expression reconstruction. Preserve every failed call and skip redecoding truncated sequences. A failed individual output changes the availability of its comparisons. Other scheduled inputs still run. A failed technical replay makes the engineering ratios unevaluable.

The primary metric is RMS difference of the 19,720-gene residual vector, separately per profile and alternative representation. Divide the median of three matched-seed distances by the median of the three between-seed canonical distances. Require complete triplets and a denominator above 1e-8. Preserve all available pairwise distances and total-change and deduplicated sensitivities. A ratio above two is an exploratory engineering flag. Both median response-to-baseline RMS magnitudes at or below 0.10 flag a potentially uninformative comparison. These inputs are computational controls, not independent biological replicates.

Checkpoint each prediction immediately and export cumulative ZIPs between bounded batches. No panobinostat inference is scheduled in v3.
