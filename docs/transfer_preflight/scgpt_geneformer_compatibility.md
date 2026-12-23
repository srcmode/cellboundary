# scGPT and Geneformer compatibility report

CB024-R1 saved embeddings were assessed for direct embedding comparison. No foundation inference was run.

scGPT embeddings are 4395 by 512. Geneformer embeddings are 4395 by 256. Recorded input scales differ, quantile binned log1p against rank value encoding. Checkpoint identity, architecture, training vocabulary, input dimension and preprocessing steps differ. Both artifacts record truncation burden, 3816 scGPT cells and 2219 Geneformer cells. The frozen label gate excludes nine author labels.

Transfer Preflight returned overall FAIL. Pairwise mismatch gates were gene vocabulary, input scale, checkpoint and artifact compatibility. Shared burden gates were truncation and label compatibility because both artifacts carry truncation and the same excluded labels. Unknown gates were manifest completeness, label rejection, donor leakage, pretraining overlap and stability.

The embeddings must not be merged or ranked as one direct geometry. This FAIL does not forbid a bounded pipeline comparison on identical cells, labels and folds with preprocessing asymmetry stated. It does not prove which pipeline is biologically correct.

Machine readable evidence is `experiments/CB-027-transfer-preflight/validation_results.json`. The case report is under `experiments/CB-027-transfer-preflight/scgpt-vs-geneformer-cb024-r1`.
