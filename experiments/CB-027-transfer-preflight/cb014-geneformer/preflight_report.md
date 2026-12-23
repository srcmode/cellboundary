# CellBoundary Transfer Preflight report

## Executive summary

Operation direct_embedding_comparison. Overall disposition UNKNOWN.
Gates PASS 2. FAIL 0. UNKNOWN 11.
No numerical trust score is produced. Individual failures and unknowns remain visible.

## Inputs inspected

Reference artifact CB014-geneformer-rep1.
Candidate artifact CB014-geneformer-rep2.
Input hash experiments/CB-014-runtime-reproducibility/dataset_manifest.json 357e8de7a8dc3a1de8c168dc7e1fc64f0b29645a74e277b60e4f0df5a0b4596c.
Input hash experiments/CB-014-runtime-reproducibility/model_manifest.json 1769627c1ebae56c68e6024289057107c033c2e9f55f0d07d7264d7a25f6789a.
Input hash experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz 6a5c5e87c0020275eebd02a956ee437b8bb23daee9b53c1032c2a72a35a0e1d4.

## Compatibility findings

### manifest_completeness UNKNOWN

- Required provenance fields are missing and remain UNKNOWN.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.cells.donor_ids
- Missing candidate.cells.ids
- Missing candidate.genes.ids
- Missing candidate.genes.namespace
- Missing candidate.genes.vocabulary_version
- Missing candidate.labels.definitions
- Missing candidate.labels.vocabulary
- Missing candidate.model.architecture
- Missing candidate.model.input_dimension
- Missing candidate.model.training_vocabulary
- Missing candidate.model.version
- Missing candidate.preprocessing.input_scale
- Missing candidate.preprocessing.steps
- Missing reference.cells.donor_ids
- Missing reference.cells.ids
- Missing reference.genes.ids
- Missing reference.genes.namespace
- Missing reference.genes.vocabulary_version
- Missing reference.labels.definitions
- Missing reference.labels.vocabulary
- Missing reference.model.architecture
- Missing reference.model.input_dimension
- Missing reference.model.training_vocabulary
- Missing reference.model.version
- Missing reference.preprocessing.input_scale
- Missing reference.preprocessing.steps

### cell_identity UNKNOWN

- Cell identity cannot be established.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.cells.ids
- Missing reference.cells.ids

### gene_vocabulary UNKNOWN

- Gene identity or vocabulary evidence is incomplete.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.genes.ids
- Missing candidate.genes.namespace
- Missing candidate.genes.vocabulary_version
- Missing reference.genes.ids
- Missing reference.genes.namespace
- Missing reference.genes.vocabulary_version
- Details {}

### input_scale UNKNOWN

- Input scale is missing or not a recognised documented scale. No transformation was inferred.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.preprocessing.input_scale
- Missing reference.preprocessing.input_scale
- Details {"values": {"candidate": null, "reference": null}}

### checkpoint UNKNOWN

- Checkpoint identity cannot be established from model names alone.
- Evidence experiments/CB-014-runtime-reproducibility/model_manifest.json
- Missing candidate.model.architecture
- Missing candidate.model.input_dimension
- Missing candidate.model.training_vocabulary
- Missing candidate.model.version
- Missing candidate.preprocessing.steps
- Missing reference.model.architecture
- Missing reference.model.input_dimension
- Missing reference.model.training_vocabulary
- Missing reference.model.version
- Missing reference.preprocessing.steps

### truncation UNKNOWN

- Truncation burden cannot be established.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.truncation.rule
- Missing candidate.truncation.sequence_limit
- Missing candidate.truncation.total_cells
- Missing candidate.truncation.truncated_cells
- Missing reference.truncation.rule
- Missing reference.truncation.sequence_limit
- Missing reference.truncation.total_cells
- Missing reference.truncation.truncated_cells
- Details {"candidate": {}, "reference": {}}

### label_compatibility UNKNOWN

- Label semantics cannot be established from names alone.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.labels.definitions
- Missing candidate.labels.mapping_version
- Missing candidate.labels.vocabulary
- Missing reference.labels.definitions
- Missing reference.labels.mapping_version
- Missing reference.labels.vocabulary
- Details {"candidate": {"excluded_labels": [], "unlisted_labels": [], "vocabulary_size": null}, "reference": {"excluded_labels": [], "unlisted_labels": [], "vocabulary_size": null}}

### label_rejection UNKNOWN

- Rejection behaviour cannot be established.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.labels.rejection.supported
- Missing reference.labels.rejection.supported

### donor_leakage UNKNOWN

- Donor separation is unverified, not confirmed absent leakage.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.cells.donor_ids
- Missing candidate.cells.ids
- Missing candidate.cells.partitions.train_and_test
- Missing reference.cells.donor_ids
- Missing reference.cells.ids
- Missing reference.cells.partitions.train_and_test
- Details {}

### pretraining_overlap UNKNOWN

- Pretraining overlap is potential or UNKNOWN. Missing documentation is not evidence of absence.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.pretraining_overlap.status
- Missing reference.pretraining_overlap.status
- Details {"candidate": {"evidence_refs": [], "status": null}, "reference": {"evidence_refs": [], "status": null}}

### batch_confounders UNKNOWN

- Batch and confounder structure is not fully crossed in recorded counts.
- Evidence experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- Missing candidate.batch.batch_by_group
- Missing reference.batch.batch_by_group
- Details {"candidate": {}, "reference": {}}

### stability PASS

- Recorded repeat evidence is exact or within its recorded tolerance across at least two replicates. Label flips are claimed only where recorded.
- Evidence experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz
- Details {"candidate": {"exact_equal": true, "maximum_absolute_difference": 0.0, "median_cosine": 0.9999999999999999, "minimum_cosine": 0.9999999999999999, "replicates": 2}, "reference": {"exact_equal": true, "maximum_absolute_difference": 0.0, "median_cosine": 0.9999999999999999, "minimum_cosine": 0.9999999999999999, "replicates": 2}}

### artifact_compatibility PASS

- Recorded artifact kind and shape are compatible with the named operation.
- Evidence experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz
- Details {"candidate": {"kind": "embedding", "shape": [24, 256]}, "reference": {"kind": "embedding", "shape": [24, 256]}}

## Failed checks

- None.

## Unknown checks

- manifest_completeness
- cell_identity
- gene_vocabulary
- input_scale
- checkpoint
- truncation
- label_compatibility
- label_rejection
- donor_leakage
- pretraining_overlap
- batch_confounders

## Evidence supporting findings

- experiments/CB-014-runtime-reproducibility/dataset_manifest.json
- experiments/CB-014-runtime-reproducibility/model_manifest.json
- experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz

## Confounders and limitations

- Recorded compatibility is not proof of biological validity.
- Missing evidence remains UNKNOWN and blocks a PASS disposition.
- Batch association does not prove causation.
- Label names do not prove identical biological meanings.

## Recommended corrective actions

- Supply the missing fields from source evidence before claiming compatibility.
- Record namespace, vocabulary version and explicit gene identifiers with mapping provenance.
- Record the exact input scale and preprocessing steps from source evidence.

## Reproducibility information

Run identifier 03d158a75166d73bd1cf69a0ece96b3894762263b3b710c8d32cbaa4e213dfd6.
Schema version 1.0.
Foundation inference run false. Network used false.

## Final disposition

UNKNOWN.
