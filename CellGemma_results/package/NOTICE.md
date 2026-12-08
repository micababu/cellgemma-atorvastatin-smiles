# Attribution and scope

The CellGemma prompt template, expression-decoder architecture and reconstruction approach are adapted from Google DeepMind's public CellGemma examples and Apache-2.0 model repository. Copyright remains with the respective authors. Sources:

- https://huggingface.co/google/cellgemma-e4b
- https://gemma.ai/models/cellgemma/inference/
- https://github.com/google-gemma/docs

Model weights are not redistributed. The runner downloads the pinned official checkpoint only when explicitly invoked. Tahoe-100M metadata is released under CC0-1.0 according to its dataset card; the supplied copies retain source URLs, capture times and hashes. The community repository is cited as prior work; its inference implementation is not used by this runner.

Chemical structure fixtures are factual records from NCBI PubChem. RDKit is used under its own distribution license. The pinned Transformers dependency retains its Apache-2.0 license.

This package implements a computational reliability audit. No CellGemma results, biological measurements, therapeutic claims or new drug discoveries were generated during package preparation. Original scripts and protocol text prepared for this project may be modified; a change to the experimental protocol must be versioned to preserve interpretation and reproducibility.
