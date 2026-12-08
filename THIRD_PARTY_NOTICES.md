# Sources and attribution

Google DeepMind developed CellGemma. Google’s pinned example defines the prompt, decoder and reconstruction used by the study. The official notebook retains its copyright header. The model repository and example code identify Apache License 2.0. The scientific study records its own predictions. [CellGemma model card](https://gemma.ai/models/cellgemma/model-card/) · [Pinned Google notebook](https://github.com/google-gemma/docs/blob/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb) · [Upstream license text](CellGemma_results/package/APACHE-2.0.txt)

The frozen A549 control inputs and global mean shift are from the chemical perturbation example in Google’s model repository. The public Tahoe-100M dataset and its drug metadata are attributed to Tahoe Therapeutics, with CC0-1.0 identified on the dataset card. [Pinned model files](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76) · [Tahoe-100M dataset card](https://huggingface.co/datasets/tahoebio/Tahoe-100M)

The archived community scripts and selected records come from the separate CellGemma 8 GB immunotherapy project. The upstream license is included with those materials. Their results are discussed as prior observations. [Audited upstream revision](https://github.com/tinhnhatpham/cellgemma-8gb-immunotherapy/tree/ac4b60606280315c5996c4a641777cf1b75c8c52) · [Community license](CellGemma_results/sources/community/LICENSE)

Chemical identity was checked against PubChem. The full audit records source revisions, verification dates and relevant limits. [Atorvastatin free acid](https://pubchem.ncbi.nlm.nih.gov/compound/60823) · [Study source audit](CellGemma_results/sources/SOURCE_AUDIT.md)
