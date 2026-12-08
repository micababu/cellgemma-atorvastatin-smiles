# Does the same molecule produce the same CellGemma prediction?

**Prespecified computational audit, version 1.0**  
Michał Babula, MOSAIC. Prepared 7 December 2026. Status: protocol and CPU verification completed; model inference pending.

## 1. Objective

Measure whether equivalent SMILES representations of a fixed molecule produce changes in CellGemma output that exceed ordinary variation from repeated generation. Keep chemical identity, cellular input, nominal concentration, model revision, precision, decoder and prompt template fixed.

The initial endpoint is **representation sensitivity**. It is not drug potency, target engagement, treatment efficacy or biological accuracy. A representation difference cannot identify the model's internal mechanism. A lack of difference on two compounds cannot establish general chemical understanding.

The study has two useful outcomes. If sensitivity persists beyond technical variation, quantify its extent and test an input-normalization remedy. If it does not, report the tested range and the uncertainty. Both outcomes should be publishable without changing the research question after seeing the results.

## 2. Source checks that changed the design

The community repository's Experiment 8 really contains mean composite scores 0.04327 for canonical panobinostat and 0.00232 for an equivalent reordered string. Those correspond to 43.3 and 2.3 after the repository's multiplication by 1,000. The ethanol comparator has the same selected score, but its full listed gene predictions are different. This was not a confusion between the noncanonical and ethanol rows.[1]

The evidence has limitations: three profiles, one alternative representation, 4-bit inference, different seeds and imported reference runs. All 18 stored records report exactly 280 generated tokens, the script's cap; no EOS termination record is available. Because list lengths enter the expression decoder, this is a reason to repeat the comparison with complete outputs, not proof that the original observation is false.[1,2]

Tahoe's public chemical metadata includes Kekulé strings. Its panobinostat entry also omits explicit E/Z information. Therefore, "Tahoe aromatic versus PubChem Kekulé" is not an established account of the training pipeline. Our core variants come from one fully specified parent structure. Dataset strings failing exact stereo identity are excluded from the invariance comparison.[3,4]

Direct inspection of the supplied controls found 100 A549 profiles for `tahoe` and 100 K562 profiles for `k562`. It did not find bundled HepG2/C3A controls. The first audit uses A549; liver-derived controls are a separate extension.[5]

The complete 379-row Tahoe drug-name table contains panobinostat, rosiglitazone and fenofibrate. Our name search did not find atorvastatin or simvastatin. This is a source-metadata observation, not proof of actual training exposure or absence across CellGemma's other datasets. Preserve that unresolved status.[3]

## 3. Fixed choices

| Element | Primary protocol |
| --- | --- |
| Model | `google/cellgemma-e4b` |
| Model revision | `6212145e0131d3744171739ea5232afc6aaa7c76` |
| Decoder | `tahoe`, from the same model revision |
| Source cells | Bundled A549 profiles 0, 1, 2, chosen before inference |
| Compounds | Panobinostat, 0.5 µM; atorvastatin free acid, 1.0 µM |
| Role of panobinostat | Technical reference compound used in the official example and community audit |
| Role of atorvastatin | Metabolic-drug example; its cellular response is not assumed to be positive |
| Name field | `Compound_X` for every primary condition |
| Chemical state | Fixed stereochemistry, charge, fragments, formula and connectivity |
| Generation | Sampling enabled; temperature 0.7; top-k 64; top-p 0.95 |
| Output ceiling | 8,192 new tokens, with EOS/end-of-turn verification |
| Precision | Native BF16 for the language model; official float32 expression decoder |
| Seeds | 101, 202, 303, reused as blocks across equivalent representations |
| Order | Pilot controls first; remaining comparisons shuffled with fixed seed 20261207 |
| Primary vectors | Perturbation-specific residuals beyond the mean-shift baseline |
| Units | Difference in normalized natural-log1p expression, not log2 fold change |

The 0.5 µM panobinostat condition matches the official example and an observed Tahoe condition. Atorvastatin 1 µM is a fixed exploratory input, supported as an experimentally used concentration in a separate HepG2 record, but not a matched A549 biological ground truth. These concentrations must not be used to compare the compounds' potency.[2,3,6]

Do not introduce a time field into the strict prompt. The model's source datasets contain experimental timing, but this protocol does not assume that a free-text "2 hours" or "24 hours" intervention is calibrated.

## 4. Chemical identity and four primary conditions

The verified parent compounds are PubChem atorvastatin CID 60823, full InChIKey `XUKUURHRXDUEBC-KAYWLYCHSA-N`, and panobinostat CID 6918837, `FPOHNWQLNRZRFC-ZHACJKMWSA-N`.[4]

| ID | Input | Isolated question |
| --- | --- | --- |
| `reference_aromatic` | RDKit canonical aromatic isomeric SMILES | Fixed reference |
| `kekule` | Equivalent Kekulé notation preserving the reference atom/ring traversal | Sensitivity to aromatic/bond notation |
| `random_1` | First prespecified distinct randomized aromatic isomeric SMILES | Sensitivity to traversal order |
| `random_2` | Second prespecified distinct randomized aromatic isomeric SMILES | Whether the ordering result extends beyond one example |

`chemistry.py` also archives the exact PubChem representation. Running it as an optional fifth condition tests the practical effect of accepting an external source's representation. This is an end-to-end formatting comparison; it can change more than aromatic notation alone.

For every admitted variant, require all of the following: successful parsing; exact canonical isomeric SMILES equality; full InChIKey equality; equal formula, charge, fragment count, atom count and bond count. Reject atom maps, wildcards, trailing names and unspecified stereochemistry when the reference is specified. The fixed-traversal Kekulé serializer is round-trip checked for identity and indexed connectivity. Random strings are generated with an explicit RDKit seed, deduplicated and selected before any model calls.[7]

**Do not silently remove salts, neutralize charge, discard stereochemistry or change tautomers.** Those operations can change the supplied chemical entity. They belong to a separate standardization study. The Tahoe panobinostat string is retained as provenance but fails the specified-stereochemistry comparison; it is not one of the primary four inputs.

## 5. Staged execution and actual call counts

### Pilot: 3 calls

1. Panobinostat reference on A549 profile 0, seed 101.
2. Exact repeat of that input with the same seed.
3. Atorvastatin reference on the same profile, seed 101.

This verifies the runtime, full completion, reconstruction and repeatability. It does not evaluate representation sensitivity yet. The same-seed repeat is a technical check, not an extra biological replicate.

### Screen: 25 calls cumulatively

Two drugs × four representations × three seeds × one source profile = 24 comparisons, plus one exact repeat. The three pilot calls are reused; the screen adds 22 calls.

This is the smallest coherent initial screen in the supplied workflow. It estimates within-prompt variation and includes two randomized representations. It remains exploratory.

### Confirmation: 73 calls cumulatively

Run the same design on profiles 0, 1 and 2: two drugs × four representations × three seeds × three profiles = 72 calls, plus the same exact repeat. Confirmation adds 48 calls to a completed screen.

The three profiles are separate model input contexts. They are not three independent donors, wells or biological treatment experiments. Three seeds per condition estimate technical sampling variability only. A broader statistical benchmark would require additional compounds, contexts and a larger prespecified sampling plan.

### Optional source-format extension

Adding the exact PubChem string for each drug increases the screen to 31 calls and confirmation to 91 calls cumulatively. Decide whether to include it before examining its results. Do not replace a failed random string with one that gives a more dramatic result.

### Time and resource budget

Use a 24-GB-class L4 or a larger native-BF16 GPU. BF16 model weights and generation memory may require more than the weight size alone; record actual peak allocation. The user's 12-GB card is appropriate for CPU preparation and analysis, and for a separately labeled future quantization study.[2]

There is no promised universal minutes-per-call figure. Time the pilot. Estimate remaining compute from the observed median and inspect the saved per-call timings for variability. If the measured median were five minutes, 25 calls would imply about 125 minutes of generation; that is an illustration, not a measured runtime. Download, load and output-length variation add uncertainty.

The supplied runner checks its time budget between calls. It may exceed the budget by one in-progress call. It saves each completed result and can resume the same stage after a simple budget stop. It blocks routine resume after a QC failure.

## 6. Model input and output controls

Retain the exact official preamble and labels, Gemma turn wrapper, 1,000-gene source ranking and matching mean-shift prior. `Compound_X` remains constant so the primary contrast is not a drug-name ablation. If this name differs from normal deployment, record that limitation; test true-name prompting only as a separate follow-up.[2]

For source expression x and the decoder's global mean delta m:

`baseline = max(0, x + m)`

The official decoder reconstructs residuals r from the ranked signed gene list and baseline. Preserve its direction-specific ranks and its list-length features:

`predicted = baseline + r`

`total_change = predicted - x`

The primary comparison uses r. Total-change correlations are secondary because shared baseline values can make two outputs look similar even when the drug-specific components differ. A gene absent from the residual list retains the mean-shift baseline; it is not automatically unchanged relative to the source cell.[2]

`max_new_tokens=8192` is a ceiling. It does not mean every response should be exactly 8,192 tokens. Save the last token and require a recognized stopping token. Token-cap termination is retained as an incomplete record and excluded from the primary decoded analysis. Do not truncate all outputs to an arbitrary common length to make them comparable.

The parser records out-of-dataset gene tokens, malformed text, duplicate genes and opposing signs. Out-of-dataset genes are discarded as in the official implementation; opposing signs and malformed text stop the automatic workflow. Same-sign duplicates retain the official last-assignment behavior and are reported. The code also computes a clearly labeled first-occurrence deduplication sensitivity analysis; that analysis is not the official decoder protocol.

## 7. Primary analysis

For each drug and source profile separately, calculate three reference-to-reference distances from its three seeds. For each alternative representation calculate three reference-to-alternative distances, pairing the same seed.

The distance is RMSE across the fixed gene universe, using the residual vector. Let D_same be the median reference-to-reference distance and D_variant the median paired cross-representation distance:

`descriptive_distance_ratio = D_variant / D_same`

Report both absolute distances and their ratio. The prespecified ratio >2 flag is an engineering screen for follow-up, not a validated acceptance boundary, p-value or proof of biological failure. Pairwise distances share runs and are not independent observations. Matched seeds are useful blocking but do not turn these comparisons into a calibrated hypothesis test.

If D_same is effectively zero, report the absolute cross-representation difference and label the ratio undefined. Do not insert a small denominator to manufacture a large ratio. The runner explicitly flags zero reference variation with a nonzero cross-representation difference.

Secondary outputs are residual cosine similarity, signed top-100 residual-gene overlap, total-change Pearson correlation and residual response strength. Near-zero reference response makes a "response collapse" question uninformative. Similar flat predictions do not establish that the model understands molecular identity.

The first plot shows same-input variation beside the three equivalent-representation comparisons. Display every prespecified drug/profile contrast, including weak effects and failures. The accompanying tables remain stratified by source profile. Reference and variant response magnitudes help distinguish a representation difference from a near-zero baseline.

Gene panels are descriptive context only: cholesterol-related genes HMGCR, HMGCS1, LDLR, PCSK9 and SREBF2; stress genes ATF4, DDIT3, HSPA5 and HMOX1; and selected community markers CALR, HSP90AA1, HSP90B1 and SMAD3. They are neither a toxicity assay nor a validated score of metabolic efficacy. Do not tune a weighted "obesity score" after looking at the results.

## 8. Input normalization as a practical remedy

The chemistry module verifies that every admitted variant maps to exactly the same canonical isomeric reference after a fixed RDKit normalization step. The procedure does not desalt or neutralize.

At the application boundary, normalize before prompt construction. Assert byte-identical resulting prompts and token IDs for equivalent inputs. Given identical prompts and seeds, this is an identity check on the software pipeline; it is not evidence that the underlying model learned graph invariance or that the canonical prediction is biologically correct. The exact-replay control checks the remaining numerical repeatability.

If model differences are observed in the raw-input audit, this supplies a concrete deployment improvement: use a pinned, identity-preserving input serializer and record the original structure alongside it. Do not claim that RDKit canonicalization necessarily recreates CellGemma's training strings.

## 9. Stop rules and provenance

Stop and retain evidence when chemical identity fails; source metadata or normalization is wrong; the expected gene universe differs; hardware cannot run the declared precision; model/decoder revisions differ; the prompt would exceed context; a response ends at the token ceiling; output has opposing signs or malformed text; numeric reconstruction is invalid; or the identical-prompt replay differs.

A replay failure may be numerical nondeterminism, not a model defect. Investigate it before running a large screen. Do not conceal failed calls, delete them to unblock resume, shorten outputs or quietly switch to 4-bit. A necessary protocol correction gets a new version and output directory.

The experiment lock includes code, chemistry, controls, priors and configuration hashes. Each result binds to that lock. Runtime records include package versions, GPU, CUDA, attention settings, decoder checksum and effective generation configuration. Reusing an output directory with changed software or hardware is refused.

Save raw prompt text, raw token IDs, decoded text, full gene vectors, seed, time, peak GPU allocation and stop reason. Download the results archive after each completed stage. Protect against Colab runtime deletion by keeping a local copy or using an already authorized persistent output location.

## 10. Decision language for the post and article

| Observed outcome | Defensible statement |
| --- | --- |
| Equivalent representations differ beyond ordinary sampling variation in all prespecified contexts | "The tested implementation was sensitive to equivalent SMILES representations under these conditions." |
| Only one drug or one representation differs | "Sensitivity was conditional; report the successful and unsuccessful contrasts together." |
| Differences are comparable to repeat variation | "The test did not find a clear representation effect beyond sampling variation in the selected cases." |
| All reference and variant residuals are nearly zero | "This setup was uninformative for testing loss of a strong drug-specific response." |
| Incomplete outputs or failed technical replay | "The experiment could not support a reliable comparison until the implementation issue was resolved." |
| Fixed preprocessing makes prompts identical | "Input normalization removes this representation difference at the pipeline boundary; biological accuracy remains untested." |

Do not write "proved memorization," "the model cannot read chemistry," "the drug is inactive," "this predicts weight loss," or "all canonical SMILES are safe." A scientifically useful post can explain a narrow, reproducible limitation or a failure to reproduce a reported problem.

## References

1. tinhnhatpham. CellGemma 8 GB immunotherapy repository. Experiment 8 script and raw output, commit ac4b60606280315c5996c4a641777cf1b75c8c52. [Script](https://github.com/tinhnhatpham/cellgemma-8gb-immunotherapy/blob/ac4b60606280315c5996c4a641777cf1b75c8c52/scripts/run_exp8_sar_smiles_audit.py). [Results](https://github.com/tinhnhatpham/cellgemma-8gb-immunotherapy/blob/ac4b60606280315c5996c4a641777cf1b75c8c52/results/exp8_sar_smiles_results.json).
2. Google DeepMind. [CellGemma inference guide](https://gemma.ai/models/cellgemma/inference/) and [model card](https://gemma.ai/models/cellgemma/model-card/). Accessed 7 December 2026.
3. Tahoe Bio. [Tahoe-100M drug metadata](https://huggingface.co/datasets/tahoebio/Tahoe-100M/viewer/drug_metadata/train). Full dated snapshots and query scope are included in `data/`.
4. NCBI PubChem. [Atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823); [Panobinostat, CID 6918837](https://pubchem.ncbi.nlm.nih.gov/compound/6918837). Exact strings and identities archived in `data/compound_sources.json`.
5. Google DeepMind. [Bundled control file](https://huggingface.co/google/cellgemma-e4b/blob/6212145e0131d3744171739ea5232afc6aaa7c76/controls_sample.json). File SHA256 and inspection results in `data/official_source_audit.json`.
6. NCBI GEO. [GSM5415793, HEPG2 atorvastatin](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5415793).
7. RDKit. [Molecular serialization API](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolfiles.html) and [MolStandardize API](https://www.rdkit.org/docs/source/rdkit.Chem.MolStandardize.rdMolStandardize.html).
8. Google DeepMind. [Predicting Transcriptional Responses to Diverse Perturbations with CellGemma](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf), Methods M.2.2, Table M.4 and cross-dataset holdout description.
