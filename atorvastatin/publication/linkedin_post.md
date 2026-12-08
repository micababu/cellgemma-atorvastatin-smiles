I tested CellGemma with four chemically equivalent descriptions of atorvastatin. The clearest difference was how often the output passed quality checks.

SMILES writes a molecular structure as text. I verified that all four strings described the same molecule, including stereochemistry.

Each entered the model as “Compound_X” at 1 µM, using three A549 cell profiles and three random seeds: nine attempts per string.

Under my study's strict output checks:

• Canonical aromatic SMILES: 7/9 eligible outputs.  
• One equivalent Kekulé string: 0/9.  
• Two alternative aromatic strings: 7/9 and 8/9.

The checking rules matter. A post-hoc analysis discarded unrecognized gene tokens, following Google's parsing step, while retaining the other study checks. The Kekulé result became 1/9.

Comparing gene-expression predictions was harder. Only two of nine planned contrasts had complete data. Their differences were 1.26 and 1.04 times the observed sampling variation. The other seven remain unresolved.

This finding is specific to one compound, these strings and this setup. It does not show that the model cannot understand chemistry or that Kekulé notation generally fails.

For teams assessing virtual-cell tools, I would report two things together: the predictions and how many attempted runs were eligible for analysis.

All 36 attempts, the replay, code and report are public:

https://github.com/micababu/cellgemma-atorvastatin-smiles

#ComputationalBiology #AI #DrugDiscovery
