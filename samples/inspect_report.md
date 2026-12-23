# Sample inspect output

Generated locally from the public PBMC3k pilot file in this project with redacted mode. Command was cellboundary inspect on the pilot h5ad against scgpt-blood. Metadata only. No raw counts and no raw cell or donor identifiers are included.

# CellBoundary Transfer Preflight report

## Executive summary

Operation bounded_pipeline_comparison. Overall disposition FAIL.
Gates PASS 0. FAIL 1. UNKNOWN 12.
No numerical trust score is produced. Individual failures and unknowns remain visible.

## Inputs inspected

Reference artifact scgpt-blood-contract.
Candidate artifact pbmc3k\_cellxgene\_example.
Input hash candidate\_manifest b5b7b38ac41b07665e64778b0fae9af15f375b311ba201116383708e7043c7e4.
Input hash reference\_manifest 428620a9ad0f009d0eabfdf6a9f73d26f9899a300e26a954131892474c438c8e.

## Why this is more than gene overlap

The thirteen gates also check cell identity, input scale, checkpoint contract, truncation exposure, label meaning and rejection, donor leakage, pretraining overlap evidence, batch confounding, stability, and artifact shape. Each gate carries findings, missing proof, and corrective actions. CI exit codes are PASS 0, FAIL 10, and UNKNOWN 11.

## Compatibility findings

### manifest_completeness UNKNOWN

- Required provenance fields are missing and remain UNKNOWN.
- Missing candidate.cells.donor\_ids
- Missing candidate.dataset.id
- Missing candidate.dataset.organism
- Missing candidate.dataset.provenance
- Missing candidate.dataset.version
- Missing candidate.genes.vocabulary\_version
- Missing candidate.labels.definitions
- Missing candidate.labels.vocabulary
- Missing candidate.preprocessing.input\_scale
- Missing candidate.preprocessing.steps
- Missing reference.cells.donor\_ids
- Missing reference.dataset.id
- Missing reference.dataset.organism
- Missing reference.dataset.provenance
- Missing reference.dataset.version
- Missing reference.genes.ids
- Missing reference.labels.definitions
- Missing reference.labels.vocabulary

### cell_identity UNKNOWN

- Cell identity cannot be established.
- Missing candidate.cells.donor\_ids
- Missing reference.cells.donor\_ids

### gene_vocabulary UNKNOWN

- Gene identity or vocabulary evidence is incomplete.
- Missing candidate.genes.unresolved\_mappings
- Missing candidate.genes.vocabulary\_version
- Missing reference.genes.ids
- Missing reference.genes.unresolved\_mappings
- Details {}

### input_scale UNKNOWN

- Input scale is missing or not a recognised documented scale. No transformation was inferred.
- Missing candidate.preprocessing.input\_scale
- Details {"values": {"candidate": null, "reference": "quantile\_binned\_log1p"}}

### checkpoint UNKNOWN

- Checkpoint identity cannot be established from model names alone.
- Missing candidate.preprocessing.steps

### truncation FAIL

- candidate records 240 truncated cells.
- Truncation information loss is present and must bound reuse.
- Evidence candidate inspect\_record.json
- Missing candidate.truncation.label\_flip\_cells
- Details {"candidate": {"rule": "detected genes per cell above sequence limit from selected metadata column", "sequence\_limit": 1199, "total\_cells": 2638, "truncated\_cells": 240}, "reference": {"label\_flip\_cells": 0, "rule": "detected genes per cell above sequence limit from selected metadata column", "sequence\_limit": 1199, "total\_cells": 2638, "truncated\_cells": 0}}

### label_compatibility UNKNOWN

- Label semantics cannot be established from names alone.
- Missing candidate.labels.definitions
- Missing candidate.labels.excluded
- Missing candidate.labels.mapping\_version
- Missing candidate.labels.unlisted
- Missing candidate.labels.vocabulary
- Missing reference.labels.definitions
- Missing reference.labels.excluded
- Missing reference.labels.mapping\_version
- Missing reference.labels.unlisted
- Missing reference.labels.vocabulary
- Details {"candidate": {"excluded\_labels": \[\], "unlisted\_labels": \[\], "vocabulary\_size": null}, "reference": {"excluded\_labels": \[\], "unlisted\_labels": \[\], "vocabulary\_size": null}}

### label_rejection UNKNOWN

- Rejection behaviour cannot be established.
- Missing candidate.labels.rejection.supported
- Missing reference.labels.rejection.supported

### donor_leakage UNKNOWN

- Donor separation is unverified, not confirmed absent leakage.
- Missing candidate.cells.donor\_ids
- Missing candidate.cells.partitions.train\_and\_test
- Missing reference.cells.donor\_ids
- Missing reference.cells.partitions.train\_and\_test
- Details {}

### pretraining_overlap UNKNOWN

- Pretraining overlap is potential or UNKNOWN. Missing documentation is not evidence of absence.
- Missing candidate.pretraining\_overlap.status
- Missing reference.pretraining\_overlap.status
- Details {"candidate": {"evidence\_refs": \[\], "status": "unknown"}, "reference": {"evidence\_refs": \[\], "status": "unknown"}}

### batch_confounders UNKNOWN

- Batch and confounder structure is not fully crossed in recorded counts.
- Missing candidate.batch.batch\_by\_group
- Missing candidate.batch.batch\_field
- Missing candidate.batch.group\_field
- Missing reference.batch.batch\_by\_group
- Missing reference.batch.batch\_field
- Missing reference.batch.group\_field
- Details {"candidate": {}, "reference": {}}

### stability UNKNOWN

- Prediction or embedding stability cannot be established. No tolerance was invented.
- Missing candidate.stability
- Missing reference.stability
- Details {"candidate": {}, "reference": {}}

### artifact_compatibility UNKNOWN

- Recorded artifact kind and shape are compatible with the named operation.
- Gate evidence is not recorded for both artifacts, so PASS is blocked. Evidence from one artifact does not cover the other.
- Evidence candidate inspect\_record.json
- Missing reference.gate\_evidence.artifact\_compatibility
- Details {"candidate": {"kind": "expression\_matrix", "shape": \[2638, 1838\]}, "reference": {"kind": "embedding", "shape": \[2638, 512\]}}

## Failed checks

- truncation

## Unknown checks

- manifest_completeness
- cell_identity
- gene_vocabulary
- input_scale
- checkpoint
- label_compatibility
- label_rejection
- donor_leakage
- pretraining_overlap
- batch_confounders
- stability
- artifact_compatibility

## Evidence supporting findings

- inspect\_record.json

## Confounders and limitations

- Recorded compatibility is not proof of biological validity.
- Missing evidence remains UNKNOWN and blocks a PASS disposition.
- Batch association does not prove causation.
- Label names do not prove identical biological meanings.

## Recommended corrective actions

- Supply the missing fields from source evidence before claiming compatibility.
- Record namespace, vocabulary version and explicit gene identifiers with mapping provenance.
- Record the exact input scale and preprocessing steps from source evidence.
- Report truncation burden and stability, use a validated longer context route, or restrict conclusions.

## Reproducibility information

Run identifier 32b0a13a3029f5991ca51df55c4ed5c29bd5c25bc3998628dcf9972b3a14f26a.
Schema version 1.2.
Foundation inference run false. Network used false.

## Final disposition

FAIL.
