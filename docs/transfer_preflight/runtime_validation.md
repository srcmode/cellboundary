# CB014 validation report

Source artifact `experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz` was read without modification. Repeat 1 and repeat 2 embeddings were compared for the 24 cell Wilk pilot subset.

scGPT embeddings were 24 by 512, exact equal, maximum absolute difference 0.0. Geneformer embeddings were 24 by 256, exact equal, maximum absolute difference 0.0.

Transfer Preflight returned PASS for stability for both models. Overall disposition remained UNKNOWN because historical manifests do not record every required compatibility field. That unknown disposition is intentional and does not weaken the exact repeat finding.

The result covers 24 Wilk pilot cells under the recorded deterministic route only. It does not prove stability under different seeds, preprocessing, versions, cohorts or stochastic truncation.

Machine readable evidence is `experiments/CB-027-transfer-preflight/validation_results.json`. Case reports are under `experiments/CB-027-transfer-preflight/cb014-scgpt` and `experiments/CB-027-transfer-preflight/cb014-geneformer`.
