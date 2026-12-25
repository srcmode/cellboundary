# Sample inspect output

Generated locally from the public PBMC3k pilot file in this project
with redacted mode. Command was cellboundary inspect on the pilot
h5ad against scgpt-blood. Metadata only. No raw counts and no raw
cell or donor identifiers are included.

The JSON beside this file, samples/inspect_report.json, is the
recorded report, schema 1.3. It was produced by the current
engine in package version 0.1.0, not re-rendered from an older
verdict. Overall UNKNOWN, 1 gates passing, 0
failing, 12 unknown. That is output format only, not gate
validation, and no external user result is claimed. Regenerate the
verdicts with scripts/regenerate_sample_report.py --cohort
pbmc3k.h5ad after any engine change, and the Markdown alone with
no arguments after a rendering change.

This sample supports explain only. The evidence manifests the
report references are not shipped in samples/, so verify-report
on this JSON alone reports that evidence as missing. That is a
limit of the sample bundle, not corruption. Verify needs a fresh
inspect run with its evidence directory. The real cohort run
page gives that sequence. Inside the report, evidence integrity
reads VERIFIED, meaning the evidence files present at run time
matched the digests recorded in the report. Verify-report on an
unsigned report says CONSISTENT_UNAUTHENTICATED with exit 12,
because consistency inside an unsigned report does not
authenticate the report itself. Both are true on their own
basis.

Operation checkpoint_to_cohort means the cohort was checked
against the built in scgpt-blood checkpoint contract, which is
the reference side below. The older sample used
bounded_pipeline_comparison, which meant cohort to cohort and
asked the checkpoint contract for cohort evidence it cannot have.
Reference side missing fields are therefore the checkpoint
publisher or maintainer side of the queue, not fields the cohort
holder can supply from their file. The explain section names the
owner of every missing field.

Read the truncation UNKNOWN with its caveat. Gene vocabulary
overlap is UNKNOWN here because no checkpoint vocabulary file was
supplied, so the 240 cells above the token limit are counted on
detected genes before vocabulary mapping. That is an upper bound
on truncation exposure, not proof that 240 cells lose vocabulary
genes, and an upper bound cannot support FAIL. Supplying the
vocabulary file from your own copy of the model is what bounds
it exactly. An earlier sample headlined FAIL on that upper bound.
That headline was wrong and this sample replaces it.

# CellBoundary Transfer Preflight report

## Immediate decision

NOT APPROVED. Proof is missing. UNKNOWN is not a soft pass, so reuse is not approved yet.

Do these three things next:
1. Supply the checkpoint vocabulary file from your own copy of the model. Owner: you, the candidate cohort or artifact holder.
2. Record the cohort input scale from preprocessing provenance. Owner: you, the candidate cohort or artifact holder.
3. Add checkpoint identity evidence from your own copy of the model. Owner: you, the candidate cohort or artifact holder.

12 UNKNOWN gates are provenance gaps. They are the blocker. Supplying the named evidence is what moves this decision. Completing the actions above will not by itself approve reuse. 5 reference side field(s), 1 third party field(s), 1 artifact producer field(s) in this queue are not fixable from your cohort file. Reference side fields on a built in contract are a maintainer limit with no date promised, and pretraining evidence may stay UNKNOWN permanently if no training record exists. PASS is not reachable from your side alone on this report. The deliverable today is the work queue and the risk record, not approval.

## Executive summary

Operation checkpoint_to_cohort. Overall disposition UNKNOWN.
Gates PASS 1. FAIL 0. UNKNOWN 12.
No numerical trust score is produced. Individual failures and unknowns remain visible.
Evidence integrity VERIFIED on a independent_recomputation basis.
Checkpoint compatibility UNKNOWN.
Reproducibility status PARTIALLY_REPRODUCIBLE.
Framework cellboundary.transfer\_preflight version 1.3. Generated at 2026-12-25T12:45:35.542097Z.
Reason codes ARCHITECTURE_UNVERIFIED, ARTIFACT_COMPATIBILITY_PASS, BATCH_CONFOUNDERS_UNKNOWN, CELL_IDENTITY_UNKNOWN, CHECKPOINT_CONFIG_UNAVAILABLE, CHECKPOINT_IDENTITY_UNESTABLISHED, CHECKPOINT_UNKNOWN, CHECKPOINT_VERSION_UNESTABLISHED, CRITICAL_INFORMATION_MISSING, DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES, DONOR_LEAKAGE_UNKNOWN, DUPLICATE_CHECK_INCOMPLETE, EMBEDDING_DIMENSION_UNESTABLISHED, EVIDENCE_CONTENT_PARSED_AND_CROSS_CHECKED, GENE_NAMESPACE_MATCHES_AFTER_NORMALIZATION, GENE_VOCABULARY_UNKNOWN, INPUT_SCALE_UNKNOWN, LABEL_COMPATIBILITY_UNKNOWN, LABEL_REJECTION_UNKNOWN, MANIFEST_COMPLETENESS_UNKNOWN, OVERALL_UNKNOWN, PREPROCESSING_CONTRACT_UNESTABLISHED, PRETRAINING_OVERLAP_UNKNOWN, STABILITY_UNKNOWN, TRUNCATION_UNKNOWN, VOCABULARY_LIST_UNAVAILABLE, VOCABULARY_OVERLAP_UNESTABLISHED, VOCABULARY_VERSION_UNESTABLISHED.

## Scope of PASS, VERIFIED, and COMPATIBLE

- PASS covers the recorded fields only. It is not biological safety, it does not prove the gates predict transfer failure, and gate validity is unproven.
- VERIFIED means the evidence files present locally match the recorded hashes, their parsed measured values match the recorded claims, and, where a manifest binding was supplied at issuance, the measured values match that manifest. Evidence that measures nothing the manifest records does not verify. The report itself is unsigned unless a trusted digest supplied out of band matches it.
- COMPATIBLE covers recorded metadata only. It is not proof that the checkpoint and cohort are biologically compatible.

## Inputs inspected

Reference artifact scgpt-blood-contract.
Candidate artifact redacted\_dc2922a0c70d5517833685d7ed04354c.
Input hash candidate\_manifest c0d27c4fec22a20c7a1ec6bdfb483d86493776ebd4ca66cd7b62f1ab35da1ce7.
Input hash reference\_manifest 034afe2dbd3b3b87b5f7c9c8a1ba91b1197024ea3669c50b0128f2612a1e9fea.
reference dataset UNKNOWN version UNKNOWN. Checkpoint scgpt-blood version perturblab/scgpt-blood revision f750d986.
candidate dataset UNKNOWN version UNKNOWN. Checkpoint UNKNOWN version UNKNOWN.

## Why this is more than gene overlap

The thirteen gates also check cell identity, input scale, checkpoint contract, truncation exposure, label meaning and rejection, donor leakage, pretraining overlap evidence, batch confounding, stability, and artifact shape. Each gate carries findings, missing proof, and corrective actions. CI exit codes are PASS 0, FAIL 10, and UNKNOWN 11.

## Compatibility findings

### manifest_completeness UNKNOWN

- Required provenance fields are missing and remain UNKNOWN.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.cells.donor\_ids
- Missing candidate.dataset.assay
- Missing candidate.dataset.chemistry
- Missing candidate.dataset.genome\_build
- Missing candidate.dataset.id
- Missing candidate.dataset.median\_genes\_per\_cell\_basis
- Missing candidate.dataset.organism
- Missing candidate.dataset.provenance
- Missing candidate.dataset.taxon\_id
- Missing candidate.dataset.tissue
- Missing candidate.dataset.version
- Missing candidate.genes.vocabulary\_version
- Missing candidate.labels.definitions
- Missing candidate.labels.vocabulary
- Missing candidate.preprocessing.input\_scale
- Missing candidate.preprocessing.steps
- Missing reference.dataset.genome\_build
- Missing reference.dataset.taxon\_id
- Missing reference.genes.ids
- Reason codes CRITICAL_INFORMATION_MISSING, MANIFEST_COMPLETENESS_UNKNOWN
- Details {"operation\_kind": "checkpoint\_to\_cohort"}

### cell_identity UNKNOWN

- Cell identity cannot be established.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.cells.donor\_ids
- Reason codes CELL_IDENTITY_UNKNOWN, CRITICAL_INFORMATION_MISSING

### gene_vocabulary UNKNOWN

- Gene identity, panel provenance or measured coverage evidence is incomplete. A subset panel alone is not a failure.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.genes.unresolved\_mappings
- Missing candidate.genes.vocabulary\_version
- Missing reference.genes.ids
- Reason codes CRITICAL_INFORMATION_MISSING, GENE_VOCABULARY_UNKNOWN
- Details {"candidate\_blank\_ids": 0, "operation\_kind": "checkpoint\_to\_cohort"}

### input_scale UNKNOWN

- Input scale is missing or not a recognised documented scale. No transformation was inferred.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.preprocessing.input\_scale
- Reason codes CRITICAL_INFORMATION_MISSING, INPUT_SCALE_UNKNOWN
- Details {"values": {"candidate": null, "reference": "quantile\_binned\_log1p"}}

### checkpoint UNKNOWN

- Checkpoint contract identity cannot be established from model names alone.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.preprocessing.parameters
- Missing candidate.preprocessing.steps
- Missing reference.model.label\_vocabulary
- Missing reference.preprocessing.parameters
- Reason codes CHECKPOINT_UNKNOWN, CRITICAL_INFORMATION_MISSING
- Details {"operation\_kind": "checkpoint\_to\_cohort"}

### truncation UNKNOWN

- candidate truncation exposure is 240 of 2638 cells above the sequence limit before vocabulary mapping. That is an upper bound on exposure, not measured truncation, so it caps at UNKNOWN. Recorded label flips, if any, are judged as measured harm.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.truncation.count\_mass\_lost\_fraction
- Missing candidate.truncation.excess\_genes\_median
- Missing candidate.truncation.excess\_genes\_p95
- Missing candidate.truncation.label\_flip\_cells
- Missing candidate.truncation.marker\_genes\_lost\_fraction
- Missing candidate.truncation.measured\_after\_vocabulary\_mapping
- Missing candidate.truncation.truncated\_counts\_by\_batch
- Missing candidate.truncation.truncated\_counts\_by\_donor
- Missing candidate.truncation.truncated\_counts\_by\_label
- Reason codes CRITICAL_INFORMATION_MISSING, TRUNCATION_UNKNOWN
- Details {"candidate": {"measurement\_basis": "upper\_bound\_pre\_vocabulary", "rule": "detected genes per cell above sequence limit from selected metadata column", "sequence\_limit": 1199, "total\_cells": 2638, "truncated\_cells": 240, "truncated\_fraction": 0.09097801364670205}, "operation\_kind": "checkpoint\_to\_cohort", "reference": {"sequence\_limit": 1199}}

### label_compatibility UNKNOWN

- Label semantics cannot be established from names alone. Ontology identifiers, annotation provenance and per label counts are required.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.labels.annotation\_provenance
- Missing candidate.labels.counts
- Missing candidate.labels.definitions
- Missing candidate.labels.excluded
- Missing candidate.labels.mapping\_version
- Missing candidate.labels.ontology\_ids
- Missing candidate.labels.unlisted
- Missing candidate.labels.vocabulary
- Missing reference.model.label\_vocabulary
- Reason codes CRITICAL_INFORMATION_MISSING, LABEL_COMPATIBILITY_UNKNOWN
- Details {"candidate": {"counts": null, "excluded\_labels": \[\], "unlisted\_labels": \[\], "vocabulary\_size": null}, "operation\_kind": "checkpoint\_to\_cohort"}

### label_rejection UNKNOWN

- Rejection behaviour cannot be established from a method name. Measured coverage and accepted error with denominators against recorded bounds with materiality floors are required.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.labels.rejection.supported
- Reason codes CRITICAL_INFORMATION_MISSING, LABEL_REJECTION_UNKNOWN
- Details {"operation\_kind": "checkpoint\_to\_cohort"}

### donor_leakage UNKNOWN

- Donor separation and fit scope are unverified, not confirmed absent leakage.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.cells.donor\_identity\_basis
- Missing candidate.cells.donor\_identity\_namespace
- Missing candidate.cells.donor\_ids
- Missing candidate.cells.fit\_scope
- Reason codes CRITICAL_INFORMATION_MISSING, DONOR_LEAKAGE_UNKNOWN
- Details {"operation\_kind": "checkpoint\_to\_cohort"}

### pretraining_overlap UNKNOWN

- Pretraining overlap is potential or UNKNOWN. A hashed file alone is not structured corpus evidence, and missing documentation is not evidence of absence.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.pretraining\_overlap.status
- Reason codes CRITICAL_INFORMATION_MISSING, PRETRAINING_OVERLAP_UNKNOWN
- Details {"candidate": {"corpus\_name": null, "corpus\_version": null, "evidence\_refs": \[\], "overlap\_level": null, "status": "unknown"}, "operation\_kind": "checkpoint\_to\_cohort"}

### batch_confounders UNKNOWN

- Batch and confounder structure is not fully crossed in recorded counts for the stated claim scope.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.batch.batch\_by\_donor
- Missing candidate.batch.batch\_by\_group
- Missing candidate.batch.batch\_by\_label
- Missing candidate.batch.batch\_by\_label\_by\_group
- Missing candidate.batch.batch\_field
- Missing candidate.batch.claim\_scope
- Missing candidate.batch.group\_field
- Reason codes BATCH_CONFOUNDERS_UNKNOWN, CRITICAL_INFORMATION_MISSING
- Details {"candidate": {}, "operation\_kind": "checkpoint\_to\_cohort"}

### stability UNKNOWN

- Prediction or embedding stability cannot be established. A recognised perturbation, recorded flip bound with a materiality cap and bounded tolerance are required. Exact determinism alone is a software check.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Missing candidate.stability
- Reason codes CRITICAL_INFORMATION_MISSING, STABILITY_UNKNOWN
- Details {"candidate": {}, "operation\_kind": "checkpoint\_to\_cohort"}

### artifact_compatibility PASS

- Recorded artifact kind and shape are compatible with the named operation.
- Evidence reference checkpoint\_contract\_manifest.json
- Evidence candidate candidate\_manifest.json
- Reason codes ARTIFACT_COMPATIBILITY_PASS
- Details {"candidate": {"kind": "expression\_matrix", "shape": \[2638, 1838\]}, "operation\_kind": "checkpoint\_to\_cohort", "reference": {}}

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
- stability

## Evidence supporting findings

- candidate\_manifest.json
- checkpoint\_contract\_manifest.json

## Evidence integrity

Status VERIFIED. Verification basis independent_recomputation.
SHA-256 proves integrity against the recorded digest, not truth of the contents.
- candidate\_manifest.json VERIFIED independent_recomputation DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES, EVIDENCE_CONTENT_PARSED_AND_CROSS_CHECKED
- checkpoint\_contract\_manifest.json VERIFIED independent_recomputation DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES, EVIDENCE_CONTENT_PARSED_AND_CROSS_CHECKED

## Checkpoint compatibility

Status UNKNOWN. Comparison basis observed\_checkpoint\_metadata.
Metadata existing alone is UNKNOWN. No downloads, untrusted code, or weights were used.
- vocabulary_availability UNKNOWN VOCABULARY_LIST_UNAVAILABLE
  - No checkpoint vocabulary list is available. Vocabulary size, version, or hash metadata alone does not establish gene compatibility.
- gene_namespace COMPATIBLE GENE_NAMESPACE_MATCHES_AFTER_NORMALIZATION
  - Candidate and checkpoint gene namespaces match after namespace normalization.
- vocabulary_duplicates UNKNOWN DUPLICATE_CHECK_INCOMPLETE
  - Duplicate gene identifiers cannot be ruled out without both gene lists.
- vocabulary_version UNKNOWN VOCABULARY_VERSION_UNESTABLISHED
  - Vocabulary version compatibility cannot be established from the recorded values.
- vocabulary_overlap UNKNOWN VOCABULARY_OVERLAP_UNESTABLISHED
  - Exact vocabulary overlap cannot be computed without both gene lists.
- architecture_config UNKNOWN ARCHITECTURE_UNVERIFIED, CHECKPOINT_CONFIG_UNAVAILABLE
  - Architecture compatibility cannot be established from contract metadata alone.
  - No observed checkpoint config metadata was supplied.
- dimensionality UNKNOWN EMBEDDING_DIMENSION_UNESTABLISHED
  - Dimensionality compatibility cannot be established from contract metadata alone.
- preprocessing UNKNOWN PREPROCESSING_CONTRACT_UNESTABLISHED
  - Preprocessing compatibility cannot be established. Input scale is never inferred from count values.
- checkpoint_identity UNKNOWN CHECKPOINT_IDENTITY_UNESTABLISHED, CHECKPOINT_VERSION_UNESTABLISHED
  - Checkpoint identity cannot be established from a model name alone.

## Report quality

Critical failed gates none.
Critical unknown gates manifest_completeness, cell_identity, gene_vocabulary, input_scale, checkpoint, truncation, label_compatibility, label_rejection, donor_leakage, pretraining_overlap, batch_confounders, stability.
Missing critical information candidate.batch.batch\_by\_donor, candidate.batch.batch\_by\_group, candidate.batch.batch\_by\_label, candidate.batch.batch\_by\_label\_by\_group, candidate.batch.batch\_field, candidate.batch.claim\_scope, candidate.batch.group\_field, candidate.cells.donor\_identity\_basis, candidate.cells.donor\_identity\_namespace, candidate.cells.donor\_ids, candidate.cells.fit\_scope, candidate.dataset.assay, candidate.dataset.chemistry, candidate.dataset.genome\_build, candidate.dataset.id, candidate.dataset.median\_genes\_per\_cell\_basis, candidate.dataset.organism, candidate.dataset.provenance, candidate.dataset.taxon\_id, candidate.dataset.tissue, candidate.dataset.version, candidate.genes.unresolved\_mappings, candidate.genes.vocabulary\_version, candidate.labels.annotation\_provenance, candidate.labels.counts, candidate.labels.definitions, candidate.labels.excluded, candidate.labels.mapping\_version, candidate.labels.ontology\_ids, candidate.labels.rejection.supported, candidate.labels.unlisted, candidate.labels.vocabulary, candidate.preprocessing.input\_scale, candidate.preprocessing.parameters, candidate.preprocessing.steps, candidate.pretraining\_overlap.status, candidate.stability, candidate.truncation.count\_mass\_lost\_fraction, candidate.truncation.excess\_genes\_median, candidate.truncation.excess\_genes\_p95, candidate.truncation.label\_flip\_cells, candidate.truncation.marker\_genes\_lost\_fraction, candidate.truncation.measured\_after\_vocabulary\_mapping, candidate.truncation.truncated\_counts\_by\_batch, candidate.truncation.truncated\_counts\_by\_donor, candidate.truncation.truncated\_counts\_by\_label, checkpoint.candidate.input\_scale, checkpoint.candidate.preprocessing\_steps, checkpoint.checkpoint\_vocabulary\_list, checkpoint.observed\_checkpoint\_architecture, checkpoint.observed\_checkpoint\_config, checkpoint.observed\_checkpoint\_sha256, checkpoint.observed\_embedding\_dimension, checkpoint.observed\_model\_version, checkpoint.supplied\_vocabulary\_version, reference.dataset.genome\_build, reference.dataset.taxon\_id, reference.genes.ids, reference.model.label\_vocabulary, reference.preprocessing.parameters.
- Warning Overall disposition does not conceal individual FAIL or UNKNOWN gates.
- Warning Compatibility on recorded fields is not proof of biological validity.
- Warning No numerical trust score is produced.
- Warning SHA-256 proves integrity against the recorded digest, not truth of the contents.
- Warning Checkpoint compatibility is UNKNOWN.

## How to resolve UNKNOWN

PASS covers the recorded fields only. It is not biological safety, it does not prove the gates predict transfer failure, and gate validity is unproven. VERIFIED means the evidence files present locally match the recorded hashes, their parsed measured values match the recorded claims, and, where a manifest binding was supplied at issuance, the measured values match that manifest. Evidence that measures nothing the manifest records does not verify. The report itself is unsigned unless a trusted digest supplied out of band matches it. COMPATIBLE covers recorded metadata only. It is not proof that the checkpoint and cohort are biologically compatible.

Overall disposition UNKNOWN. UNKNOWN means the proof is not there. It is not a soft pass, and it blocks PASS until the named evidence is supplied from source records. Nothing below is inferred or auto-filled. UNKNOWN is the work queue. It tells you exactly what evidence must be supplied before the artifact can be approved for reuse.

UNKNOWN gates: 12

Who owns the missing evidence:
- you, the candidate cohort or artifact holder: 44 unique missing field(s) across 10 gate(s). Resolvability: resolvable from your source records.
- the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract: 5 unique missing field(s) across 4 gate(s). Resolvability: not fixable from your cohort file.
- the checkpoint publisher or another third party holding the source record: 1 unique missing field(s) across 1 gate(s). Resolvability: third party. It may stay UNKNOWN permanently if no training record exists.
- the artifact producer, and it may need new analysis: 1 unique missing field(s) across 1 gate(s). Resolvability: resolvable only if replicate evidence exists or is produced.
Fields repeat across gates, so the counts above count each field once per owner. Reference side and third party items are not fixable from your cohort file. They stay UNKNOWN until that owner supplies the record, and some may stay UNKNOWN permanently if no source record exists.
If this report used a built in checkpoint contract, the reference side fields are a known limit of that contract today. The maintainer has not supplied them and no date is promised, so treat them as permanent until the contract is updated. They are not yours to fill from your cohort file.

The three actions to do first are ranked in the immediate decision at the top of this output. The full queue below is grouped by evidence type. It is not a second ranking.

Source records to supply, largest first. One record supplies every field under it, so the field count is not the job count.
- candidate dataset record: 10 field(s), blocks manifest_completeness. Owner: you, the candidate cohort or artifact holder.
- candidate label record: 9 field(s), blocks manifest_completeness, label_compatibility, label_rejection. Owner: you, the candidate cohort or artifact holder.
- candidate truncation measurement: 9 field(s), blocks truncation. Owner: you, the candidate cohort or artifact holder.
- candidate batch table: 7 field(s), blocks batch_confounders. Owner: you, the candidate cohort or artifact holder.
- candidate cell and donor record: 4 field(s), blocks cell_identity, manifest_completeness, donor_leakage. Owner: you, the candidate cohort or artifact holder.
- candidate preprocessing record: 3 field(s), blocks manifest_completeness, checkpoint, input_scale. Owner: you, the candidate cohort or artifact holder.
- candidate gene vocabulary record: 2 field(s), blocks manifest_completeness, gene_vocabulary. Owner: you, the candidate cohort or artifact holder.
- reference dataset record: 2 field(s), blocks manifest_completeness. Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract.
- candidate pretraining overlap record: 1 field(s), blocks pretraining_overlap. Owner: the checkpoint publisher or another third party holding the source record.
- candidate stability evidence: 1 field(s), blocks stability. Owner: the artifact producer, and it may need new analysis.
- reference gene vocabulary record: 1 field(s), blocks manifest_completeness, gene_vocabulary. Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract.
- reference checkpoint identity record: 1 field(s), blocks checkpoint, label_compatibility. Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract.
- reference preprocessing record: 1 field(s), blocks checkpoint. Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract.

### Cohort metadata

- Gate `cell_identity` is UNKNOWN.
  Missing: candidate.cells.donor_ids
  Owner: you, the candidate cohort or artifact holder (candidate.cells.donor_ids). Resolvability: resolvable from your source records.
  Why not inferred: Cell identity cannot be inferred from cell counts or row order. Two artifacts with the same shape may hold different cells.
  Decision risk: Rows may be compared across different cells, so agreement or disagreement may be an artifact of misalignment.
  Evidence needed: Recorded cell identifiers for both artifacts in the manifest `cells.ids` field. Hashed identifiers are fine.
  Resolvable from: metadata
  Next action: Record cell identifiers from the source artifacts (hashed if needed) and re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record verified cell and donor identifiers for both artifacts and align artifacts by that identity before reuse.

- Gate `manifest_completeness` is UNKNOWN.
  Missing: candidate.cells.donor_ids, candidate.dataset.assay, candidate.dataset.chemistry, candidate.dataset.genome_build, candidate.dataset.id, candidate.dataset.median_genes_per_cell_basis, candidate.dataset.organism, candidate.dataset.provenance, candidate.dataset.taxon_id, candidate.dataset.tissue, candidate.dataset.version, candidate.genes.vocabulary_version, candidate.labels.definitions, candidate.labels.vocabulary, candidate.preprocessing.input_scale, candidate.preprocessing.steps, reference.dataset.genome_build, reference.dataset.taxon_id, reference.genes.ids
  Owner: you, the candidate cohort or artifact holder (candidate.cells.donor_ids, candidate.dataset.assay, candidate.dataset.chemistry, candidate.dataset.genome_build, candidate.dataset.id, candidate.dataset.median_genes_per_cell_basis, candidate.dataset.organism, candidate.dataset.provenance, candidate.dataset.taxon_id, candidate.dataset.tissue, candidate.dataset.version, candidate.genes.vocabulary_version, candidate.labels.definitions, candidate.labels.vocabulary, candidate.preprocessing.input_scale, candidate.preprocessing.steps). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.dataset.genome_build, reference.dataset.taxon_id, reference.genes.ids). Resolvability: not fixable from your cohort file.
  Why not inferred: A missing manifest field is missing provenance. Guessing it would manufacture the record the gate exists to check.
  Decision risk: The reuse decision would rest on an incomplete record, so a reviewer cannot tell what artifact was approved for what cohort.
  Evidence needed: The missing fields named below, recorded in the manifest from source records (dataset, organism, provenance, artifact identity).
  Resolvable from: source manifest
  Next action: Fill the named fields from source records, rebuild the manifest with `cellboundary manifest` or `cellboundary auto`, then re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Supply the missing fields from source evidence before claiming compatibility.

### Checkpoint identity

- Gate `checkpoint` is UNKNOWN.
  Missing: candidate.preprocessing.parameters, candidate.preprocessing.steps, reference.model.label_vocabulary, reference.preprocessing.parameters
  Owner: you, the candidate cohort or artifact holder (candidate.preprocessing.parameters, candidate.preprocessing.steps). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.model.label_vocabulary, reference.preprocessing.parameters). Resolvability: not fixable from your cohort file.
  Why not inferred: Agreement between two recorded manifests does not prove the actual checkpoint is the one named. Identity needs checkpoint evidence, not a matching label.
  Decision risk: The team may approve reuse of a different checkpoint than the one named in the record.
  Evidence needed: Checkpoint config, vocabulary, or file evidence from your own copy of the model. Files are hashed as bytes, weights and code are never loaded.
  Resolvable from: evidence file
  Next action: Re-run inspect with `--checkpoint-config config.json`, `--checkpoint-vocab vocab.json`, or `--checkpoint-file <local checkpoint file>` as available, then re-check this gate.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record the full checkpoint contract from source evidence and use the same verified checkpoint contract for direct comparison or state a bounded pipeline comparison.

### Gene vocabulary

- Gate `gene_vocabulary` is UNKNOWN.
  Missing: candidate.genes.unresolved_mappings, candidate.genes.vocabulary_version, reference.genes.ids
  Owner: you, the candidate cohort or artifact holder (candidate.genes.unresolved_mappings, candidate.genes.vocabulary_version). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.genes.ids). Resolvability: not fixable from your cohort file.
  Why not inferred: Exact gene overlap needs the checkpoint vocabulary. No vocabulary list is bundled or invented, and symbol similarity is not overlap proof.
  Decision risk: Genes outside the checkpoint vocabulary may be silently dropped, so the comparison may not cover the biology claimed.
  Evidence needed: The checkpoint vocabulary file from your own copy of the model, plus the cohort gene identifiers and namespace in the manifest `genes` fields.
  Resolvable from: evidence file
  Next action: Re-run inspect with `--checkpoint-vocab vocab.json` (add `--vocabulary-version` and `--checkpoint-vocab-complete` only when source evidence supports them), or record both vocabularies in the manifests and re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record namespace, vocabulary version, panel provenance and recorded coverage bound from source evidence.

### Preprocessing and input scale

- Gate `input_scale` is UNKNOWN.
  Missing: candidate.preprocessing.input_scale
  Owner: you, the candidate cohort or artifact holder (candidate.preprocessing.input_scale). Resolvability: resolvable from your source records.
  Why not inferred: Input scale is never inferred from count values. Raw, normalized, log, and binned inputs can look similar after the fact.
  Decision risk: The artifact may receive inputs on a scale it was not built for, so outputs may be distorted before any comparison starts.
  Evidence needed: The documented cohort input scale from preprocessing records, in the manifest `preprocessing.input_scale` field.
  Resolvable from: source manifest
  Next action: Re-run inspect with `--input-scale <documented scale>` and `--preprocessing-step` for each recorded step, or record them in the manifest and re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record the exact input scale and preprocessing steps from source evidence.

- Gate `truncation` is UNKNOWN.
  Missing: candidate.truncation.count_mass_lost_fraction, candidate.truncation.excess_genes_median, candidate.truncation.excess_genes_p95, candidate.truncation.label_flip_cells, candidate.truncation.marker_genes_lost_fraction, candidate.truncation.measured_after_vocabulary_mapping, candidate.truncation.truncated_counts_by_batch, candidate.truncation.truncated_counts_by_donor, candidate.truncation.truncated_counts_by_label
  Owner: you, the candidate cohort or artifact holder (candidate.truncation.count_mass_lost_fraction, candidate.truncation.excess_genes_median, candidate.truncation.excess_genes_p95, candidate.truncation.label_flip_cells, candidate.truncation.marker_genes_lost_fraction, candidate.truncation.measured_after_vocabulary_mapping, candidate.truncation.truncated_counts_by_batch, candidate.truncation.truncated_counts_by_donor, candidate.truncation.truncated_counts_by_label). Resolvability: resolvable from your source records.
  Why not inferred: Truncation exposure depends on detected genes per cell against the checkpoint token limit. It cannot be read off the embedding shape.
  Decision risk: Cells above the token limit may lose genes before embedding, so part of the cohort may be represented by truncated inputs.
  Evidence needed: Detected genes per cell metadata, the checkpoint sequence limit, truncated cell count, and label-flip evidence in the manifest `truncation` fields.
  Resolvable from: metadata
  Next action: Record a detected-genes column (inspect auto-detects common names, or pass `--genes-per-cell-column`) and the truncation record, then re-run.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record sequence limit, truncation rule, truncated cells, total cells and label flip cells from source evidence, or restrict conclusions for truncation burden.

### Labels and label definitions

- Gate `label_compatibility` is UNKNOWN.
  Missing: candidate.labels.annotation_provenance, candidate.labels.counts, candidate.labels.definitions, candidate.labels.excluded, candidate.labels.mapping_version, candidate.labels.ontology_ids, candidate.labels.unlisted, candidate.labels.vocabulary, reference.model.label_vocabulary
  Owner: you, the candidate cohort or artifact holder (candidate.labels.annotation_provenance, candidate.labels.counts, candidate.labels.definitions, candidate.labels.excluded, candidate.labels.mapping_version, candidate.labels.ontology_ids, candidate.labels.unlisted, candidate.labels.vocabulary). Resolvability: resolvable from your source records.
  Owner: the reference side holder, meaning the checkpoint publisher or the maintainer for a built in contract (reference.model.label_vocabulary). Resolvability: not fixable from your cohort file.
  Why not inferred: Matching label names do not prove matching biological meanings. Definitions and mapping versions are the evidence, not the strings.
  Decision risk: Same named labels may mean different biology on each side, so label agreement may be a naming coincidence.
  Evidence needed: Label vocabulary, definitions, and mapping version for both sides in the manifest `labels` fields.
  Resolvable from: source manifest
  Next action: Record label definitions and the mapping version from source annotation records for both artifacts, then re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record label vocabulary, definitions, mapping version, excluded and unlisted labels, and use a versioned complete label map.

- Gate `label_rejection` is UNKNOWN.
  Missing: candidate.labels.rejection.supported
  Owner: you, the candidate cohort or artifact holder (candidate.labels.rejection.supported). Resolvability: resolvable from your source records.
  Why not inferred: Whether unlisted labels are rejected, and how, is a property of the saved artifact. It is not assumed from the label vocabulary.
  Decision risk: Unlisted labels may be forced into known classes instead of rejected, hiding cohort differences.
  Evidence needed: The rejection record in the manifest `labels.rejection` fields: supported or not, and the method.
  Resolvable from: source manifest
  Next action: Record the rejection behaviour from the artifact documentation or evaluation record, then re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record whether rejection or abstention is supported and the method used, or state that novel and unsupported states are forced into known classes.

### Donor partitions

- Gate `donor_leakage` is UNKNOWN.
  Missing: candidate.cells.donor_identity_basis, candidate.cells.donor_identity_namespace, candidate.cells.donor_ids, candidate.cells.fit_scope
  Owner: you, the candidate cohort or artifact holder (candidate.cells.donor_identity_basis, candidate.cells.donor_identity_namespace, candidate.cells.donor_ids, candidate.cells.fit_scope). Resolvability: resolvable from your source records.
  Why not inferred: Donor overlap cannot be inferred from cell counts or split names. It needs donor identifiers per partition.
  Decision risk: The same donor may sit on both sides of an evaluation, so performance may reflect donor recognition, not transfer.
  Evidence needed: Donor identifiers and train/test partitions in the manifest `cells.donor_ids` and `cells.partitions` fields. Hashed identifiers are fine.
  Resolvable from: metadata
  Next action: Record donor and partition columns (inspect auto-detects common names, or pass `--donor-column` and `--partition-column`), then re-run.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record cell, donor and train and test partition identifiers and rebuild partitions with donor separation before claiming held out evaluation.

### Batch structure

- Gate `batch_confounders` is UNKNOWN.
  Missing: candidate.batch.batch_by_donor, candidate.batch.batch_by_group, candidate.batch.batch_by_label, candidate.batch.batch_by_label_by_group, candidate.batch.batch_field, candidate.batch.claim_scope, candidate.batch.group_field
  Owner: you, the candidate cohort or artifact holder (candidate.batch.batch_by_donor, candidate.batch.batch_by_group, candidate.batch.batch_by_label, candidate.batch.batch_by_label_by_group, candidate.batch.batch_field, candidate.batch.claim_scope, candidate.batch.group_field). Resolvability: resolvable from your source records.
  Why not inferred: Batch confounding needs the batch-by-group structure. Correction applied before recording it obscures the very signal this gate checks.
  Decision risk: Batch structure may line up with the groups being compared, so a technical effect may read as biology.
  Evidence needed: Batch and group structure in the manifest `batch` fields, recorded before correction.
  Resolvable from: metadata
  Next action: Record the batch column (inspect auto-detects common names, or pass `--batch-column`) and group structure, then re-run.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record batch and group fields with crossed batch by group counts, or restrict claims to descriptive association.

### Stability evidence

- Gate `stability` is UNKNOWN.
  Missing: candidate.stability
  Owner: the artifact producer, and it may need new analysis (candidate.stability). Resolvability: resolvable only if replicate evidence exists or is produced.
  Why not inferred: Stability of a saved artifact is measured, not assumed. One run cannot prove replicate behaviour.
  Decision risk: The saved artifact may not reproduce itself, so the decision may rest on one unstable run.
  Evidence needed: Replicate or stability evidence in the manifest `stability` fields: exact equality, maximum absolute difference, label flips, replicate count.
  Resolvable from: new analysis
  Next action: Record stability evidence from replicate runs of the saved artifact, then re-run preflight.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record repeat stability evidence across at least two replicates with exact equality or a recorded tolerance and basis, and report instability.

### Pretraining-overlap evidence

- Gate `pretraining_overlap` is UNKNOWN.
  Missing: candidate.pretraining_overlap.status
  Owner: the checkpoint publisher or another third party holding the source record (candidate.pretraining_overlap.status). Resolvability: third party. It may stay UNKNOWN permanently if no training record exists.
  Why not inferred: A checkpoint trained on public atlases may already contain this cohort. Absence of a record is not evidence of absence.
  Decision risk: The checkpoint may already have seen this cohort in pretraining, so results may not show transfer to unseen data.
  Evidence needed: Cohort-specific pretraining-overlap evidence with a provenance record, in the manifest `pretraining_overlap` fields.
  Resolvable from: evidence file
  Next action: Supply overlap evidence from the checkpoint training record or a documented cohort check. Without it, this gate stays UNKNOWN and blocks PASS.
  Waiver disposition: waiver owner unassigned, requester none, approver none, waiver none, expiry none, blocking. The evidence owner above is who can supply the proof. A waiver owner is a person who accepts the gap, and unassigned means nobody has. Waiver names are free text supplied by the caller. Nothing here verifies who those people are.
  Report corrective action: Record pretraining overlap status with evidence files inside the evidence base and matching digests, or do not present the result as clean unseen cohort generalisation.

After supplying evidence, re-run inspect or preflight and check the new report. Supplying a value you cannot source does not resolve UNKNOWN honestly.


## Confounders and limitations

- Recorded compatibility is not proof of biological validity.
- Missing evidence remains UNKNOWN and blocks a PASS disposition.
- Batch association does not prove causation.
- Label names do not prove identical biological meanings.

## Recommended corrective actions

- Supply the missing fields from source evidence before claiming compatibility.
- Record verified cell and donor identifiers for both artifacts and align artifacts by that identity before reuse.
- Record namespace, vocabulary version, panel provenance and recorded coverage bound from source evidence.
- Record the exact input scale and preprocessing steps from source evidence.
- Record the full checkpoint contract from source evidence and use the same verified checkpoint contract for direct comparison or state a bounded pipeline comparison.
- Record sequence limit, truncation rule, truncated cells, total cells and label flip cells from source evidence, or restrict conclusions for truncation burden.
- Record label vocabulary, definitions, mapping version, excluded and unlisted labels, and use a versioned complete label map.
- Record whether rejection or abstention is supported and the method used, or state that novel and unsupported states are forced into known classes.
- Record cell, donor and train and test partition identifiers and rebuild partitions with donor separation before claiming held out evaluation.
- Record pretraining overlap status with evidence files inside the evidence base and matching digests, or do not present the result as clean unseen cohort generalisation.
- Record batch and group fields with crossed batch by group counts, or restrict claims to descriptive association.
- Record repeat stability evidence across at least two replicates with exact equality or a recorded tolerance and basis, and report instability.
- Supply the local checkpoint vocabulary file for exact overlap.
- Supply the vocabulary version and file digest from the checkpoint source.
- Supply candidate gene identifiers and the local checkpoint vocabulary list.
- Supply local checkpoint config JSON metadata. Weights and code are not loaded.
- Supply checkpoint config metadata or the declared embedding dimension from source evidence.
- Record candidate input scale and preprocessing steps from source evidence.
- Supply a local checkpoint file to hash or a pinned checkpoint digest and version from source evidence.

## Reproducibility information

Run identifier a9c6184ca80095c9031a9d0fd49e6987cb381c9d1bc30fe27cc7cd004d4d0111.
Schema version 1.3.
Reproducibility status PARTIALLY\_REPRODUCIBLE.
No foundation model inference was run and no network was used.

## Final disposition

UNKNOWN.
