# CellBoundary Transfer Preflight report

## Executive summary

Operation saved_probability_reuse. Overall disposition FAIL.
Gates PASS 3. FAIL 2. UNKNOWN 8.
No numerical trust score is produced. Individual failures and unknowns remain visible.

## Inputs inspected

Reference artifact CB011-wilk-reference-probabilities.
Candidate artifact CB011-wilk-random-truncation-replicates.
Input hash experiments/CB-011-truncation-sensitivity/dataset_manifest.json fabaecc36da0d7a7464be4d78c6e1e28c9e26d953ee215fcbb0269d64b4c0c37.
Input hash experiments/CB-011-truncation-sensitivity/model_manifest.json 6867dd9a00ead537f1be56d7aa825f64f0e646458bb6a2b91ba9b6f20812444d.
Input hash experiments/CB-011-truncation-sensitivity/probabilities_full.npz 5cae4a98265650b9796180c0132ee4b551d3778817db19bba1cf8f502c9e7569.

## Compatibility findings

### manifest_completeness UNKNOWN

- Required provenance fields are missing and remain UNKNOWN.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.cells.donor_ids
- Missing candidate.cells.ids
- Missing candidate.genes.ids
- Missing candidate.genes.namespace
- Missing candidate.genes.vocabulary_version
- Missing candidate.labels.definitions
- Missing reference.cells.donor_ids
- Missing reference.cells.ids
- Missing reference.genes.ids
- Missing reference.genes.namespace
- Missing reference.genes.vocabulary_version
- Missing reference.labels.definitions

### cell_identity UNKNOWN

- Cell identity cannot be established.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.cells.ids
- Missing reference.cells.ids

### gene_vocabulary UNKNOWN

- Gene identity or vocabulary evidence is incomplete.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.genes.ids
- Missing candidate.genes.namespace
- Missing candidate.genes.vocabulary_version
- Missing reference.genes.ids
- Missing reference.genes.namespace
- Missing reference.genes.vocabulary_version
- Details {}

### input_scale PASS

- Documented input scales match.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Details {"values": {"candidate": "quantile_binned_log1p", "reference": "quantile_binned_log1p"}}

### checkpoint PASS

- Recorded checkpoint and preprocessing contract fields match.
- Evidence experiments/CB-011-truncation-sensitivity/model_manifest.json

### truncation FAIL

- reference records 612 truncated cells.
- reference records 24 cells with truncation related label flips.
- candidate records 612 truncated cells.
- candidate records 24 cells with truncation related label flips.
- Truncation information loss is present and must bound reuse.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Evidence experiments/CB-011-truncation-sensitivity/probabilities_full.npz
- Details {"candidate": {"label_flip_cells": 24, "rule": "random gene sampling replicates", "sequence_limit": 1200, "total_cells": 2100, "truncated_cells": 612}, "reference": {"label_flip_cells": 24, "rule": "random gene sampling replicates", "sequence_limit": 1200, "total_cells": 2100, "truncated_cells": 612}}

### label_compatibility UNKNOWN

- Label semantics cannot be established from names alone.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.labels.definitions
- Missing candidate.labels.mapping_version
- Missing reference.labels.definitions
- Missing reference.labels.mapping_version
- Details {"candidate": {"excluded_labels": [], "unlisted_labels": [], "vocabulary_size": 8}, "reference": {"excluded_labels": [], "unlisted_labels": [], "vocabulary_size": 8}}

### label_rejection UNKNOWN

- Rejection behaviour cannot be established.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.labels.rejection.supported
- Missing reference.labels.rejection.supported

### donor_leakage UNKNOWN

- Donor separation is unverified, not confirmed absent leakage.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.cells.donor_ids
- Missing candidate.cells.ids
- Missing candidate.cells.partitions.train_and_test
- Missing reference.cells.donor_ids
- Missing reference.cells.ids
- Missing reference.cells.partitions.train_and_test
- Details {}

### pretraining_overlap UNKNOWN

- Pretraining overlap is potential or UNKNOWN. Missing documentation is not evidence of absence.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.pretraining_overlap.status
- Missing reference.pretraining_overlap.status
- Details {"candidate": {"evidence_refs": [], "status": null}, "reference": {"evidence_refs": [], "status": null}}

### batch_confounders UNKNOWN

- Batch and confounder structure is not fully crossed in recorded counts.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Missing candidate.batch.batch_by_group
- Missing reference.batch.batch_by_group
- Details {"candidate": {}, "reference": {}}

### stability FAIL

- reference records 24 label flip cells across saved replicates.
- candidate records 24 label flip cells across saved replicates.
- Evidence experiments/CB-011-truncation-sensitivity/probabilities_full.npz
- Missing candidate.stability.exact_equal_or_recorded_tolerance
- Missing reference.stability.exact_equal_or_recorded_tolerance
- Details {"candidate": {"any_replicate_flip_rate": 0.011428571428571429, "label_flip_cells": 24, "replicates": 5}, "reference": {"any_replicate_flip_rate": 0.011428571428571429, "label_flip_cells": 24, "replicates": 5}}

### artifact_compatibility PASS

- Recorded artifact kind and shape are compatible with the named operation.
- Evidence experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- Details {"candidate": {"kind": "probabilities", "shape": [2100, 8]}, "reference": {"kind": "probabilities", "shape": [2100, 8]}}

## Failed checks

- truncation
- stability

## Unknown checks

- manifest_completeness
- cell_identity
- gene_vocabulary
- label_compatibility
- label_rejection
- donor_leakage
- pretraining_overlap
- batch_confounders

## Evidence supporting findings

- experiments/CB-011-truncation-sensitivity/dataset_manifest.json
- experiments/CB-011-truncation-sensitivity/model_manifest.json
- experiments/CB-011-truncation-sensitivity/probabilities_full.npz

## Confounders and limitations

- Recorded compatibility is not proof of biological validity.
- Missing evidence remains UNKNOWN and blocks a PASS disposition.
- Batch association does not prove causation.
- Label names do not prove identical biological meanings.

## Recommended corrective actions

- Supply the missing fields from source evidence before claiming compatibility.
- Record namespace, vocabulary version and explicit gene identifiers with mapping provenance.
- Report truncation burden and stability, use a validated longer context route, or restrict conclusions.
- Report instability and test whether donor level conclusions change.

## Reproducibility information

Run identifier 379d5daf14e44f0543322aa89f69ed9e9900e8c99bcdaf3fc92195a53f075888.
Schema version 1.0.
Foundation inference run false. Network used false.

## Final disposition

FAIL.
