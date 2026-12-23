# Identity validation report

CB024-R1 sampling manifest, embeddings and probabilities were read without modification.

The sampling manifest contains 4395 cells and 47 donors. Embedding source row identity matched the sampling manifest exactly. Probability source row identity matched the sampling manifest exactly. Cell identifiers derived from source rows were unique and identical in order. Transfer Preflight returned PASS for cell identity with 4395 reference cells, 4395 candidate cells, 47 reference donors and 47 candidate donors.

Overall disposition for the identity check manifest was FAIL because the same recorded artifact carries truncation burden and excluded source labels. Those failures bound unrestricted reuse. They do not contradict the identity PASS.

Machine readable evidence is `experiments/CB-027-transfer-preflight/validation_results.json`. The case report is under `experiments/CB-027-transfer-preflight/identity-cb024-r1`.
