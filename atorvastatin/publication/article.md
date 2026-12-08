# Does a Virtual Cell Recognize the Same Molecule Twice?

## Executive summary

Changing how we wrote atorvastatin changed how often CellGemma produced an interpretable prediction. Seven of nine calls using canonical aromatic SMILES passed our expression checks. None of nine using the equivalent Kekulé string passed. A different question was harder to answer. In the two comparisons with enough valid predictions, changing atom traversal produced residual-expression differences 1.26 and 1.04 times the model’s own sampling variation. Seven other planned comparisons lacked the complete data needed to estimate that ratio.

## Why molecular representation matters

SMILES records a molecule as a line of text. One can start at different atoms or write aromatic bonds in different ways while preserving the molecule and its stereochemistry. A text model can consequently receive different token sequences for the same drug. CellGemma generates signed gene lists from a cell profile and a perturbation prompt. A separate decoder reconstructs continuous expression. Both stages matter when assessing the output.¹˒²

## Research question

We asked whether equivalent strings change a prediction more than resampling the identical canonical input. A community study reported different panobinostat marker scores from two SMILES strings. Its deposited records used four-bit inference, different seeds and a 280-token ceiling. They lack a terminal token or stop reason. Those observations motivated a controlled comparison.³

## Experimental methodology

We verified four strings for atorvastatin free acid against its chemical identity, including stereochemistry and full InChIKey.⁴ Each string entered the same prompt as Compound_X at 1.0 µM. We used three bundled A549 control profiles, the Tahoe chemical decoder and seeds 101, 202 and 303. This gave 36 primary predictions and one identical-input, identical-seed replay. The model ran in native BF16 on a single NVIDIA L4.¹˒²˒⁵

For each alternative and profile, we compared three matched-seed distances with the three pairwise distances between canonical seeds. The metric was root mean squared difference across 19,720 genes after subtracting the shared mean-shift baseline. We required all six distances, a usable denominator and a successful replay. Each call had a 12,200-token ceiling. We retained every raw output and excluded truncated or invalid calls from the expression comparison.

## Results

Twenty-two of 36 primary predictions passed. The two reordered aromatic strings passed in seven and eight of nine calls, respectively. Five Kekulé calls reached the token ceiling. Eight contained a gene assigned both directions. These categories overlap. The replay reproduced all 1,745 generated tokens and the stored expression vectors exactly.⁶

For traversal 1 in profile 0, the median matched-seed distance was 0.01437 compared with 0.01145 between canonical seeds. For traversal 2 in profile 1, the corresponding values were 0.01727 and 0.01661. Both ratios fell below the exploratory engineering flag of two. Retaining only the first same-direction occurrence of a gene raised the ratios to 1.37 and 1.16. Across the 22 eligible calls, HMGCR, LDLR, PCSK9, HMGCS1 and SREBF2 all had zero residual beyond baseline.⁶

## Scientific interpretation

The strongest evidence concerns output usability. Every Kekulé call failed under the same rules applied to all four strings. The size of a Kekulé expression effect remains unknown. The two evaluable traversal comparisons were on the scale of ordinary sampling variation. Their results cannot establish robustness for the unevaluable cases.

## Implications for pharmaceutical AI

A screening workflow can record input normalization, count attempted and eligible predictions, retain stop reasons and repeat a canonical reference across seeds. Canonicalization collapsed the four strings to one tokenized prompt per profile here. It removes this source of input variation. Biological accuracy still requires comparison with measured responses.

## Limitations

This post-pilot study tested one compound, three computational cell inputs and one model configuration. The separate panobinostat pilot remained truncated even at 12,200 tokens. A549 is a lung cancer line. The cholesterol panel provides pathway context, and its values cannot establish liver pharmacology or protein activity.⁷ The cells and seeds are computational controls, and the thousands of genes do not supply independent biological replicates.

## Conclusion

For atorvastatin in these A549 inputs, the choice of SMILES affected the yield of usable predictions. Evidence for an additional effect on decoded expression was limited. Reporting both outcomes makes a virtual screen easier to interpret.

## References

1. Google DeepMind. [CellGemma model card](https://gemma.ai/models/cellgemma/model-card/).
2. Google. [CellGemma inference and expression reconstruction](https://gemma.ai/models/cellgemma/inference/).
3. Pham TN. [Community CellGemma experiments 7 and 8, audited revision](https://github.com/tinhnhatpham/cellgemma-8gb-immunotherapy/tree/ac4b60606280315c5996c4a641777cf1b75c8c52).
4. National Center for Biotechnology Information. [PubChem compound summary for atorvastatin, CID 60823](https://pubchem.ncbi.nlm.nih.gov/compound/60823).
5. Tahoe Therapeutics. [Tahoe-100M dataset](https://huggingface.co/datasets/tahoebio/Tahoe-100M).
6. CellGemma SMILES study. Atorvastatin v3 computational results, 8 December 2026. [Quality-control table](../analysis/coverage.csv) · [Paired contrasts](../analysis/ratios.csv).
7. Reactome. [Regulation of cholesterol biosynthesis by SREBP](https://reactome.org/content/detail/R-HSA-1655829).
