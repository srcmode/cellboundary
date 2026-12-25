# Sample inspect output

Generated locally from the public PBMC3k pilot file in this project
with redacted mode. Command was cellboundary inspect on the pilot
h5ad against scgpt-blood. Metadata only. No raw counts and no raw
cell or donor identifiers are included.

The JSON beside this file, samples/inspect_report.json, is the
recorded report, schema 1.2. This Markdown was regenerated from
that JSON with the current report renderer in package version
0.1.0, so it matches what explain and report markdown print
today. Regenerate it with scripts/regenerate_sample_report.py
after any rendering change. The recorded verdicts did not change.
Overall FAIL, 0 gates passing, 1 failing, 12 unknown. That is
output format only, not gate validation, and no external user
result is claimed.

Operation bounded_pipeline_comparison means the cohort was checked
as a candidate against the built in scgpt-blood checkpoint
contract, which is the reference side below. Reference side
missing fields are therefore the checkpoint publisher or
maintainer side of the queue, not fields the cohort holder can
supply from their file. The explain section names the owner of
every missing field.

Read the truncation FAIL with its caveat. Gene vocabulary overlap
is UNKNOWN here because no checkpoint vocabulary file was
supplied, so the 240 cells above the token limit are counted on
detected genes. That is an upper bound on truncation exposure,
not proof that 240 cells lose vocabulary genes. Supplying the
vocabulary file from your own copy of the model is what bounds
it exactly.

# CellBoundary Transfer Preflight report

## Immediate decision

BLOCKED: 240 of 2638 cells exceed the checkpoint token limit of 1199 detected genes.

Do these three things next:
1. Reduce or separately process cells above 1199 detected genes, or use a validated longer context route.
2. Supply the checkpoint vocabulary file. Owner: you, the candidate cohort or artifact holder, the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract.
3. Record the cohort input scale from preprocessing provenance. Owner: you, the candidate cohort or artifact holder.

Do not claim checkpoint reuse until these are resolved.

The remaining 12 UNKNOWN gates are provenance gaps. They block PASS, but they do not change the immediate blocked decision above.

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

## How to resolve UNKNOWN

Overall disposition FAIL. UNKNOWN means the proof is not there. It is not a soft pass, and it blocks PASS until the named evidence is supplied from source records. Nothing below is inferred or auto-filled. UNKNOWN is the work queue. It tells you exactly what evidence must be supplied before the artifact can be approved for reuse.

UNKNOWN gates: 12

Who owns the missing evidence:
- you, the candidate cohort or artifact holder: 26 missing field(s) across 9 gate(s). Resolvability: resolvable from your source records.
- the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract: 23 missing field(s) across 8 gate(s). Resolvability: not fixable from your cohort file.
- the checkpoint publisher or another third party holding the source record: 2 missing field(s) across 1 gate(s). Resolvability: third party. It may stay UNKNOWN permanently if no training record exists.
- the artifact producer, and it may need new analysis: 2 missing field(s) across 1 gate(s). Resolvability: resolvable only if replicate evidence exists or is produced.
Reference side and third party items are not fixable from your cohort file. They stay UNKNOWN until that owner supplies the record, and some may stay UNKNOWN permanently if no source record exists.

Highest-priority actions:
1. Record cell identifiers for both artifacts, hashed if needed.
2. Complete the named manifest fields from source records.
3. Add checkpoint identity evidence from your own copy of the model.
4. Supply the checkpoint vocabulary file.
5. Record the cohort input scale from preprocessing provenance.
6. Record label definitions and mapping version for both sides.
7. Record the label rejection behaviour from the artifact record.
8. Add donor separated train and test partitions.
9. Record batch and group structure before correction.
10. Record replicate stability evidence for the saved artifact.
11. Supply pretraining overlap evidence with provenance.
12. Record artifact kind and shape and confirm the named operation.

### Cohort metadata

- Gate `cell_identity` is UNKNOWN.
  Missing: candidate.cells.donor_ids, reference.cells.donor_ids
  Owner: you, the candidate cohort or artifact holder (candidate.cells.donor_ids). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.cells.donor_ids). Resolvability: not fixable from your cohort file.
  Why not inferred: Cell identity cannot be inferred from cell counts or row order. Two artifacts with the same shape may hold different cells.
  Decision risk: Rows may be compared across different cells, so agreement or disagreement may be an artifact of misalignment.
  Evidence needed: Recorded cell identifiers for both artifacts in the manifest `cells.ids` field. Hashed identifiers are fine.
  Resolvable from: metadata
  Next action: Record cell identifiers from the source artifacts (hashed if needed) and re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking

- Gate `manifest_completeness` is UNKNOWN.
  Missing: candidate.cells.donor_ids, candidate.dataset.id, candidate.dataset.organism, candidate.dataset.provenance, candidate.dataset.version, candidate.genes.vocabulary_version, candidate.labels.definitions, candidate.labels.vocabulary, candidate.preprocessing.input_scale, candidate.preprocessing.steps, reference.cells.donor_ids, reference.dataset.id, reference.dataset.organism, reference.dataset.provenance, reference.dataset.version, reference.genes.ids, reference.labels.definitions, reference.labels.vocabulary
  Owner: you, the candidate cohort or artifact holder (candidate.cells.donor_ids, candidate.dataset.id, candidate.dataset.organism, candidate.dataset.provenance, candidate.dataset.version, candidate.genes.vocabulary_version, candidate.labels.definitions, candidate.labels.vocabulary, candidate.preprocessing.input_scale, candidate.preprocessing.steps). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.cells.donor_ids, reference.dataset.id, reference.dataset.organism, reference.dataset.provenance, reference.dataset.version, reference.genes.ids, reference.labels.definitions, reference.labels.vocabulary). Resolvability: not fixable from your cohort file.
  Why not inferred: A missing manifest field is missing provenance. Guessing it would manufacture the record the gate exists to check.
  Decision risk: The reuse decision would rest on an incomplete record, so a reviewer cannot tell what artifact was approved for what cohort.
  Evidence needed: The missing fields named below, recorded in the manifest from source records (dataset, organism, provenance, artifact identity).
  Resolvable from: source manifest
  Next action: Fill the named fields from source records, rebuild the manifest with `cellboundary manifest` or `cellboundary auto`, then re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking
  Report corrective action: Supply the missing fields from source evidence before claiming compatibility.

### Checkpoint identity

- Gate `checkpoint` is UNKNOWN.
  Missing: candidate.preprocessing.steps
  Owner: you, the candidate cohort or artifact holder (candidate.preprocessing.steps). Resolvability: resolvable from your source records.
  Why not inferred: Agreement between two recorded manifests does not prove the actual checkpoint is the one named. Identity needs checkpoint evidence, not a matching label.
  Decision risk: The team may approve reuse of a different checkpoint than the one named in the record.
  Evidence needed: Checkpoint config, vocabulary, or file evidence from your own copy of the model. Files are hashed as bytes, weights and code are never loaded.
  Resolvable from: evidence file
  Next action: Re-run inspect with `--checkpoint-config config.json`, `--checkpoint-vocab vocab.json`, or `--checkpoint-file <local checkpoint file>` as available, then re-check this gate.
  Disposition: owner unassigned, waiver none, expiry none, blocking

### Gene vocabulary

- Gate `gene_vocabulary` is UNKNOWN.
  Missing: candidate.genes.unresolved_mappings, candidate.genes.vocabulary_version, reference.genes.ids, reference.genes.unresolved_mappings
  Owner: you, the candidate cohort or artifact holder (candidate.genes.unresolved_mappings, candidate.genes.vocabulary_version). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.genes.ids, reference.genes.unresolved_mappings). Resolvability: not fixable from your cohort file.
  Why not inferred: Exact gene overlap needs the checkpoint vocabulary. No vocabulary list is bundled or invented, and symbol similarity is not overlap proof.
  Decision risk: Genes outside the checkpoint vocabulary may be silently dropped, so the comparison may not cover the biology claimed.
  Evidence needed: The checkpoint vocabulary file from your own copy of the model, plus the cohort gene identifiers and namespace in the manifest `genes` fields.
  Resolvable from: evidence file
  Next action: Re-run inspect with `--checkpoint-vocab vocab.json` (add `--vocabulary-version` and `--checkpoint-vocab-complete` only when source evidence supports them), or record both vocabularies in the manifests and re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking
  Report corrective action: Record namespace, vocabulary version and explicit gene identifiers with mapping provenance.

### Preprocessing and input scale

- Gate `input_scale` is UNKNOWN.
  Missing: candidate.preprocessing.input_scale
  Owner: you, the candidate cohort or artifact holder (candidate.preprocessing.input_scale). Resolvability: resolvable from your source records.
  Why not inferred: Input scale is never inferred from count values. Raw, normalized, log, and binned inputs can look similar after the fact.
  Decision risk: The artifact may receive inputs on a scale it was not built for, so outputs may be distorted before any comparison starts.
  Evidence needed: The documented cohort input scale from preprocessing records, in the manifest `preprocessing.input_scale` field.
  Resolvable from: source manifest
  Next action: Re-run inspect with `--input-scale <documented scale>` and `--preprocessing-step` for each recorded step, or record them in the manifest and re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking
  Report corrective action: Record the exact input scale and preprocessing steps from source evidence.

### Labels and label definitions

- Gate `label_compatibility` is UNKNOWN.
  Missing: candidate.labels.definitions, candidate.labels.excluded, candidate.labels.mapping_version, candidate.labels.unlisted, candidate.labels.vocabulary, reference.labels.definitions, reference.labels.excluded, reference.labels.mapping_version, reference.labels.unlisted, reference.labels.vocabulary
  Owner: you, the candidate cohort or artifact holder (candidate.labels.definitions, candidate.labels.excluded, candidate.labels.mapping_version, candidate.labels.unlisted, candidate.labels.vocabulary). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.labels.definitions, reference.labels.excluded, reference.labels.mapping_version, reference.labels.unlisted, reference.labels.vocabulary). Resolvability: not fixable from your cohort file.
  Why not inferred: Matching label names do not prove matching biological meanings. Definitions and mapping versions are the evidence, not the strings.
  Decision risk: Same named labels may mean different biology on each side, so label agreement may be a naming coincidence.
  Evidence needed: Label vocabulary, definitions, and mapping version for both sides in the manifest `labels` fields.
  Resolvable from: source manifest
  Next action: Record label definitions and the mapping version from source annotation records for both artifacts, then re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking

- Gate `label_rejection` is UNKNOWN.
  Missing: candidate.labels.rejection.supported, reference.labels.rejection.supported
  Owner: you, the candidate cohort or artifact holder (candidate.labels.rejection.supported). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.labels.rejection.supported). Resolvability: not fixable from your cohort file.
  Why not inferred: Whether unlisted labels are rejected, and how, is a property of the saved artifact. It is not assumed from the label vocabulary.
  Decision risk: Unlisted labels may be forced into known classes instead of rejected, hiding cohort differences.
  Evidence needed: The rejection record in the manifest `labels.rejection` fields: supported or not, and the method.
  Resolvable from: source manifest
  Next action: Record the rejection behaviour from the artifact documentation or evaluation record, then re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking

### Donor partitions

- Gate `donor_leakage` is UNKNOWN.
  Missing: candidate.cells.donor_ids, candidate.cells.partitions.train_and_test, reference.cells.donor_ids, reference.cells.partitions.train_and_test
  Owner: you, the candidate cohort or artifact holder (candidate.cells.donor_ids, candidate.cells.partitions.train_and_test). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.cells.donor_ids, reference.cells.partitions.train_and_test). Resolvability: not fixable from your cohort file.
  Why not inferred: Donor overlap cannot be inferred from cell counts or split names. It needs donor identifiers per partition.
  Decision risk: The same donor may sit on both sides of an evaluation, so performance may reflect donor recognition, not transfer.
  Evidence needed: Donor identifiers and train/test partitions in the manifest `cells.donor_ids` and `cells.partitions` fields. Hashed identifiers are fine.
  Resolvable from: metadata
  Next action: Record donor and partition columns (inspect auto-detects common names, or pass `--donor-column` and `--partition-column`), then re-run.
  Disposition: owner unassigned, waiver none, expiry none, blocking

### Batch structure

- Gate `batch_confounders` is UNKNOWN.
  Missing: candidate.batch.batch_by_group, candidate.batch.batch_field, candidate.batch.group_field, reference.batch.batch_by_group, reference.batch.batch_field, reference.batch.group_field
  Owner: you, the candidate cohort or artifact holder (candidate.batch.batch_by_group, candidate.batch.batch_field, candidate.batch.group_field). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.batch.batch_by_group, reference.batch.batch_field, reference.batch.group_field). Resolvability: not fixable from your cohort file.
  Why not inferred: Batch confounding needs the batch-by-group structure. Correction applied before recording it obscures the very signal this gate checks.
  Decision risk: Batch structure may line up with the groups being compared, so a technical effect may read as biology.
  Evidence needed: Batch and group structure in the manifest `batch` fields, recorded before correction.
  Resolvable from: metadata
  Next action: Record the batch column (inspect auto-detects common names, or pass `--batch-column`) and group structure, then re-run.
  Disposition: owner unassigned, waiver none, expiry none, blocking

### Stability evidence

- Gate `stability` is UNKNOWN.
  Missing: candidate.stability, reference.stability
  Owner: the artifact producer, and it may need new analysis (candidate.stability, reference.stability). Resolvability: resolvable only if replicate evidence exists or is produced.
  Why not inferred: Stability of a saved artifact is measured, not assumed. One run cannot prove replicate behaviour.
  Decision risk: The saved artifact may not reproduce itself, so the decision may rest on one unstable run.
  Evidence needed: Replicate or stability evidence in the manifest `stability` fields: exact equality, maximum absolute difference, label flips, replicate count.
  Resolvable from: new analysis
  Next action: Record stability evidence from replicate runs of the saved artifact, then re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking

### Pretraining-overlap evidence

- Gate `pretraining_overlap` is UNKNOWN.
  Missing: candidate.pretraining_overlap.status, reference.pretraining_overlap.status
  Owner: the checkpoint publisher or another third party holding the source record (candidate.pretraining_overlap.status, reference.pretraining_overlap.status). Resolvability: third party. It may stay UNKNOWN permanently if no training record exists.
  Why not inferred: A checkpoint trained on public atlases may already contain this cohort. Absence of a record is not evidence of absence.
  Decision risk: The checkpoint may already have seen this cohort in pretraining, so results may not show transfer to unseen data.
  Evidence needed: Cohort-specific pretraining-overlap evidence with a provenance record, in the manifest `pretraining_overlap` fields.
  Resolvable from: evidence file
  Next action: Supply overlap evidence from the checkpoint training record or a documented cohort check. Without it, this gate stays UNKNOWN and blocks PASS.
  Disposition: owner unassigned, waiver none, expiry none, blocking

### Artifact compatibility

- Gate `artifact_compatibility` is UNKNOWN.
  Missing: reference.gate_evidence.artifact_compatibility
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.gate_evidence.artifact_compatibility). Resolvability: not fixable from your cohort file.
  Why not inferred: Compatibility is for the named operation. Shape alone does not prove the artifact kind supports it.
  Decision risk: The artifact kind may not support the named operation, so the reuse may be invalid before evidence quality matters.
  Evidence needed: Artifact kind, shape, and the named operation in the manifest `artifact` fields and the preflight `--operation` choice.
  Resolvable from: source manifest
  Next action: Record artifact kind and shape from the saved artifact and confirm the `--operation` names the reuse you actually intend, then re-run preflight.
  Disposition: owner unassigned, waiver none, expiry none, blocking

After supplying evidence, re-run inspect or preflight and check the new report. Supplying a value you cannot source does not resolve UNKNOWN honestly.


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
Reproducibility status legacy not recorded.
No foundation model inference was run and no network was used.

## Final disposition

FAIL.
