# CellBoundary Transfer Preflight

Transfer Preflight checks whether saved computational biology artifacts are compatible for a named reuse operation. It can build manifests automatically from local artifact metadata, or read existing versioned JSON manifests and recorded evidence. It does not run foundation models, train models, normalize data, contact external services, use telemetry or produce a trust score.

## Inspect one cohort against a known checkpoint

`cellboundary inspect cohort.h5ad --checkpoint scgpt-blood` is the
fastest entry point. The module and script equivalents are
`PYTHONPATH=src python3 -m cellboundary inspect cohort.h5ad --checkpoint scgpt-blood`
and `PYTHONPATH=src python3 scripts/cellboundary_inspect.py cohort.h5ad --checkpoint scgpt-blood`.

Inspect reads obs and var metadata and detected genes per cell
metadata. From uns it reads only allowlisted scalar input scale
keys. Those keys are `input_scale`, `expression_scale`,
`preprocessing_input_scale`, and `scale`, and only when the value is
a recognised documented scale. Every other uns entry is not read.
Its value and key name are not copied into outputs. X count values
are never opened. Non scalar uns values are not read. Donor, label, batch, partition, and
n_genes columns are auto detected from common obs names and can be named
explicitly. Cell and donor identifiers are hashed. The command writes
`candidate_manifest.json`, `checkpoint_contract_manifest.json`,
`inspect_record.json`, `report.json`, `report.md`, and
`evidence_integrity.json`, then exits 0 for PASS, 10 for FAIL, or 11
for UNKNOWN.
UNKNOWN is the work queue. It tells you exactly what evidence
must be supplied before the artifact can be approved for reuse.

Built in contracts are `scgpt-blood`, `scgpt-human`,
`geneformer-v1-10m`, and `geneformer-v2-104m`. Registry fields are
limited to verified contract facts with sources recorded in
`inspect_record.json`. Missing hashes, versions, or exact vocabulary
sizes stay missing and block PASS where the gate needs them.

Exact vocabulary overlap is computed only when `--checkpoint-vocab`
supplies a local vocab.json, JSON list, CSV, or text token list.
Overlap is reported exactly and after namespace normalization.
Ensembl version suffixes are removed for comparison. Human gene
symbols are upper cased for comparison. Recorded identifiers are not
rewritten. Duplicate candidate genes and duplicate vocabulary entries
are reported after normalization. Duplicate JSON vocabulary keys are
preserved as duplicate evidence instead of being silently collapsed.
A local checkpoint config JSON file can be supplied with
`--checkpoint-config`. Only allowlisted scalar config fields are read
as data. A local checkpoint file can be supplied with
`--checkpoint-file` and is hashed without loading weights. No
checkpoint code is executed and nothing is downloaded. Candidate
preprocessing steps can be recorded with repeated
`--preprocessing-step` flags in order. They are never copied from the
checkpoint contract. No
verified vocabulary list is bundled, so overlap is UNKNOWN without that
file. HGNC alias mismatch is computed only when `--gene-mapping`
supplies a local source and target CSV. Expression scale is taken only
from scalar uns metadata or `--input-scale` and is otherwise UNKNOWN.
Total counts metadata distribution is reported as metadata only and does
not prove scale. Truncation exposure uses n_genes metadata against the
checkpoint gene token limit and is an upper bound when vocabulary
overlap is UNKNOWN, because genes outside the vocabulary would not enter
the sequence.

The reference manifest is a checkpoint contract template applied to the
same cohort identity, labels, batch, and partitions. It is not a second
measured artifact. A PASS would cover recorded contract fields only and
would not prove biological validity, correct labels, absent batch
effects, or absent pretraining overlap.

## Automatic manifest building and data boundary

One command builds both manifests and runs all thirteen gates.

`cellboundary auto --reference reference.h5ad --candidate candidate.h5ad --donor-column donor_id --label-column cell_type --batch-column batch --partition-column split --embedding-key X_scGPT --out-dir preflight-out`

The checkout script `scripts/transfer_preflight_auto.py` is a thin wrapper over the same command.

For h5ad files the builder reads obs and var metadata only. It never reads X count values, raw values, layer values, obsm values or obsp values. Shape comes from obs and var index lengths. A selected obsm embedding entry contributes shape only. The builder does not read uns values. Only uns key names are recorded in the build record. Inspect is stricter and reads only the allowlisted scalar input scale keys named above. Donor, label, batch, group, partition and detected genes per cell columns are read only when named on the command line. Known var identifier columns such as gene_ids and ensembl_id are detected from var column names. Use `--gene-id-column` to choose another column.

Cell, donor, partition and batch identifiers are HMAC hashed by default with a key generated for the run and never written to disk. A pair built in one command remains comparable. Raw cell barcodes and donor identifiers are not exported. `--identity-mode omit` exports no identity lists. `--identity-mode raw` exists only for trusted local work where raw identifiers are required. `--redacted` pseudonymizes gene and label strings, column names, custom partition values and source identity with keyed tokens whose run key is never written out, and writes redacted JSON and Markdown reports beside the normal reports. Pseudonymization is not anonymization. Equal values share a token within one bundle and counts, shapes and timing can still identify a cohort. Tokens are random per run by default. A holder who must compare redacted runs can pass `--pseudonym-key-file` with a secret file of at least 32 bytes, kept private and outside the output directory. The same key and value then give the same token across runs, the key is never written to outputs, and the inspect record states the bundle is cross run linkable. Anyone holding the key can test candidate values against tokens, so treat the key file as a secret. Evidence file names are tokens in redacted mode, so `verify-report` resolves a redacted reference by its recorded digest among regular files at the top of the evidence directory you supply, within a bounded scan. If no file there matches the digest, integrity caps at UNVERIFIED and the report says why.

The builder derives cell order, donor assignment, train and test partitions, label vocabulary, gene identifiers, gene namespace, batch by group counts, artifact shape and truncation exposure. Truncation exposure needs `--genes-per-cell-column` and `--sequence-limit`. It uses detected genes metadata and never counts X. Optional `--gene-mapping` reads a local CSV with source and target identifier columns and records mapped, unmapped, ambiguous and Ensembl target mismatch counts. Unresolved mappings enter the manifest and fail the gene gate honestly.

Checkpoint, preprocessing scale and steps, label definitions, vocabulary versions, organism, dataset provenance and pretraining evidence cannot be derived safely from artifact metadata. Optional flags record them from source evidence. A checkpoint file can be hashed without loading weights. Anything not supplied stays unknown in the build record, is omitted from the manifest and blocks PASS. The build record lists every metadata path read, every class of data not read, available column names, unknown fields, hashes of gene and label vocabularies, donor count and partition hashes. In redacted mode those names and paths are pseudonym tokens and the vocabulary hashes are keyed.

NPZ, CSV and parquet artifacts are supported. NPZ matrix shape comes from npy headers inside the archive. Matrix values are not loaded. Only named metadata arrays and known cell, gene and label vocabulary arrays are read. CSV parsing scans rows but retains only selected metadata, header and shape. Parquet reads schema, row count metadata and selected columns only.

This is the value beyond a short gene overlap script. The same run checks donor leakage across partitions and artifacts, label vocabulary drift, truncation burden, checkpoint and preprocessing contract, input scale, pretraining overlap evidence, batch by group confounding, stability evidence, cell order and artifact shape. Every gate returns PASS, FAIL or UNKNOWN with corrective actions. Exit codes are PASS 0, FAIL 10 and UNKNOWN 11 for CI.

## Inputs

Each manifest uses schema version 1.0 or 1.1 and an artifact
identifier. Schema 1.1 adds structured provenance and an
`evidence_provenance` list. Schema 1.0 manifests remain readable.
They report UNKNOWN overall when evidence is unverified. Legacy
schema never preserves a PASS. Migration to 1.1 is explicit through
`migrate_manifest`. Migration adds empty provenance when no records
are supplied. Empty provenance remains unverified and blocks overall
PASS until complete records and real evidence files are supplied. Sections describe dataset, cells, genes, labels, preprocessing, model checkpoint, truncation, pretraining overlap, batch structure, stability, artifact shape and provenance. The schemas are
`schemas/transfer_preflight_manifest_v1.schema.json` and
`schemas/transfer_preflight_manifest_v1_1.schema.json`. Missing scientific facts are allowed in the file and produce UNKNOWN gates. They are never filled by inference.

Gene identifiers must be explicit for a gene PASS. Similar names across namespaces are not treated as equivalent. Label definitions must be explicit for a label PASS. Identical label names alone are insufficient. Checkpoint identity requires recorded version, architecture, hash, training vocabulary, input dimension and preprocessing steps. Model name alone is insufficient.

## Install tiers

The core command line tool needs only Python 3.11 or newer standard library, with `PYTHONPATH=src`. Automatic h5ad inspection needs optional h5py, from the `h5ad` extra or the pinned `requirements-manifest-builder.txt`. NPZ metadata inspection needs numpy. Parquet inspection needs optional pyarrow. Missing optional readers produce a clear install message and do not affect core preflight. Saved artifact validation also needs the minimal set in `requirements-preflight.txt` (numpy and pandas plus pandas companions including six, pinned except the tzdata lower bound, proved on Python 3.12.3). The full `requirements.txt` and foundation stack are not needed for either tier. Offline install of the minimal set still needs those wheels present locally.

## Command

The installed command covers inspect, preflight, auto, manifest, explain, verify-report, migrate-report, kit, tutorial and schemas. The kit and tutorial live in the package, so a wheel install carries the commands and packaged schemas with no checkout. It does not carry the docs, sample report or audit page. Performance evidence, the CI summary and the gate validity registry remain scripts in a checkout.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
cellboundary preflight --reference reference.json --candidate candidate.json --operation same_cells --json-out report.json --markdown-out report.md --evidence-base evidence
cellboundary auto --reference reference.h5ad --candidate candidate.h5ad --out-dir preflight-out
cellboundary manifest --input artifact.h5ad --out manifest.json --record-out build_record.json
cellboundary verify-report report.json --evidence-base evidence
cellboundary migrate-report old-report.json --out migrated-report.json
cellboundary schemas
cellboundary schemas --out-dir schemas-out
cellboundary --version
```

The `verify` and `migrate` short names work as aliases for `verify-report` and `migrate-report`. Checkout scripts such as `scripts/transfer_preflight.py`, `scripts/transfer_preflight_auto.py` and `scripts/build_preflight_manifest.py` are thin wrappers over the same implementation.

The preflight command requires an explicit operation. The three operations have different gate semantics and cannot be safely inferred from two manifests. The auto command defaults to cohort_to_cohort. Inspect uses checkpoint_to_cohort. same_cells compares two artifacts on the same cells, so cell identity, gene set and order must match. checkpoint_to_cohort checks one candidate cohort against a checkpoint contract, so the reference carries no cohort cells, labels or batches of its own and a subset gene panel is normal. cohort_to_cohort checks transfer to a genuinely new cohort, so different cells, donors, dataset identity and batch identifiers are normal and donor overlap with the reference is leakage. Legacy operation names still work. direct_embedding_comparison and saved_probability_reuse mean same_cells, and bounded_pipeline_comparison means cohort_to_cohort. Unknown operations are rejected.

FAIL requires measured incompatibility. Missing evidence is UNKNOWN and blocks PASS. Truncation counted before vocabulary mapping is exposure, an upper bound that caps at UNKNOWN, but a recorded label flip count is measured harm and is judged under every basis. Recorded bounds have materiality floors. A bound that would ratify total truncation, total label flips, zero rejection coverage or zero marker coverage cannot support PASS, and a measured value beyond the floor fails however weak the recorded bound is. The floors are judgement calls. No cohort outcome data in this project validates them, and the timing of a recorded bound is not verified, so findings call it a recorded bound. Batch confounding is measured in proportions and in per group concentration, so one confounded group cannot be diluted by crossed groups, and a within cohort claim scope cannot certify a cross cohort operation. Gene coverage semantics depend on the operation. For cohort_to_cohort both sides are comparable measured panels, so reference coverage and candidate coverage both govern against recorded bounds with materiality floors. For checkpoint_to_cohort the reference is a checkpoint vocabulary, a dictionary of genes the model can tokenise rather than an input panel a cohort is expected to reproduce, so reference coverage is reported as a descriptive value only and never fails or blocks PASS on its own. What governs there is candidate panel coverage, the absolute number of matched genes, a verified namespace, and a declared policy that unmatched genes are dropped. Candidate coverage at or above 0.90 with at least 1000 matched genes can pass. Candidate coverage from 0.50 to 0.90, fewer than 1000 matched genes, or no declared dropping policy is UNKNOWN. No matched genes, or candidate coverage below 0.50 on a declared panel, FAILs. An explicitly recorded min_reference_coverage_fraction is honoured as a user requirement, and inspect does not set one by default. Unresolved mappings that sit in the candidate panel are the unmatched panel genes and are governed by candidate coverage. Unresolved mappings outside the declared panel keep the materiality cap. These thresholds are operational judgement. No cohort outcome data in this project validates them. Marker and expressed coverage values are judged under both operations, not only recorded. Pretraining PASS needs the checked accession list to cover the dataset accession, a real cutoff date and a recognised method, and it records a declaration rather than proving absence. Donor PASS needs fit scope, a recognised donor identity basis, a shared donor identity namespace and at least three donors in each of train and test. Label PASS needs ontology identifiers that identify distinct labels, and excluded labels cap the gate at UNKNOWN. Stability PASS needs a recognised perturbation, flip count and rate that reconcile, and exact equality only where the perturbation should not change the result. Fraction denominators are bound to their recorded universes. A denominator larger than the recorded cell count, panel, marker universe, expressed universe or total counts fails, and a denominator with no recorded universe caps at UNKNOWN. Label mappings are judged edge by edge against ontology identifiers and definitions, so a semantic swap or a many to one collapse cannot pass. Rare label harm, per label rejection coverage, donor support counted in cells, partition by label, truncation severity and loss uncertainty, batch exclusivity without dilution, the three way batch by label by group table, stability flip count with label, donor and batch breakdowns and perturbation magnitude, and a joint harm budget across harm, coverage loss, association and prevalence terms all block PASS when the recorded evidence does not support it. A within cohort scope is a bounded claim and caps at UNKNOWN. Every threshold in this paragraph is an unvalidated judgement call. No cohort outcome data in this project validates them, and PASS still means recorded fields only. Assay, chemistry, tissue, taxon, genome build and median genes per cell are recorded context fields. Absent fields are UNKNOWN. A recorded difference is named as a difference, not as missing paperwork.

The manifest builder can emit the fields a PASS needs. Label counts and batch by label and batch by donor tables are derived from columns the builder already reads. Context, fit scope, panel coverage with its numerators, denominators and recorded bounds, ontology identifiers, rejection, measured truncation, structured pretraining and stability records are supplied through builder options, command line flags such as `--marker-coverage-numerator` and `--min-marker-coverage-fraction`, or a JSON evidence sidecar with `--evidence-sidecar`. Anything not supplied stays UNKNOWN. The builder does not invent it.

Exit code is 0 for PASS, 10 for FAIL, 11 for UNKNOWN and 2 for invalid input. Input and output paths must be distinct. Outputs must not overwrite inputs or evidence files.

## Outputs

JSON follows `schemas/transfer_preflight_report_v1_3.schema.json` for
engine 1.3 reports. Legacy 1.2, 1.1, and 1.0 reports remain readable
by `validate_report`. A new report contains the deterministic run
identifier, generated timestamp, framework name and version, input
artifact identifiers and hashes when supplied, dataset and checkpoint
identities for both sides, thirteen gates, evidence integrity,
checkpoint compatibility, report quality, machine reason codes,
warnings, missing information, corrective actions, and reproducibility
information. The generated timestamp is excluded from the run
identifier so identical inputs keep the same run identifier.

Every gate is PASS, FAIL, or UNKNOWN and every gate is critical.
Overall disposition is FAIL if any gate fails. It is UNKNOWN if any
gate is unknown. Overall PASS requires every gate PASS, checkpoint
compatibility COMPATIBLE, and evidence integrity VERIFIED. That rule
covers every manifest schema version. Evidence that is UNVERIFIED,
MISSING, or INVALID blocks overall PASS and caps the disposition at
UNKNOWN when no gate fails. Legacy schema 1.0 manifests still parse.
Unverified legacy evidence reports UNKNOWN. It never preserves a
PASS disposition. The report shows the evidence status, a warning,
and the PASS blocked reason code. Markdown contains
summary, inputs, identities, findings, failed checks, unknown checks,
evidence integrity, checkpoint compatibility, report quality,
limitations, corrective actions, reproducibility, and overall result.

## Evidence integrity

Each provenance record carries the evidence reference, SHA-256
digest, creation time with timezone, source identity, software name,
software version, dataset identity, and checkpoint identity. It may
also carry an evidence_id, a kind, a subject_id, claims naming the
measured values the evidence must show, and field_sources mapping
manifest fields to evidence ids. The record schema is
`schemas/evidence_provenance_v1.schema.json`. Missing fields stay
null. Missing provenance is never VERIFIED. Evidence ids must be
unique and every field_sources target must exist in the evidence
list. A dangling reference caps PASS at UNKNOWN.

SHA proves integrity not truth. A matching SHA-256 digest proves the
bytes match the recorded digest. It does not prove the contents are
true, complete, or scientifically valid.

Evidence states are VERIFIED, UNVERIFIED, MISSING, and INVALID.
Overall PASS requires VERIFIED evidence for every manifest schema
version, legacy schema 1.0 included. Gate evidence and pretraining
evidence files must be real files under the evidence base.
VERIFIED requires complete provenance, independent recomputation
of the digest from the referenced local file, and evidence content
that parses into measured values matching the recorded claims. A
structured evidence record is a JSON object with kind, subject_id,
and a measured object. The subject_id must be the dataset or
checkpoint identity recorded in the provenance record. Measured
values include checkpoint_sha256,
vocabulary_size, donor_count, label_set, and accession_ids.
Recognised structured artifacts such as a manifest, a build record,
a checkpoint config, a vocabulary, label definitions, or a gene
mapping are parsed in their own shape. A checkpoint file must look
like binary checkpoint bytes. One line of free text cannot support
VERIFIED, however well its hash matches. Measured values that
contradict the claims, the subject, or the recorded dataset and
checkpoint identities are INVALID. A digest carried in a manifest
or report is self reported until recomputation happens.
A bare evidence reference without provenance is UNVERIFIED. No
evidence referenced is MISSING. A referenced file that is absent is
MISSING. A digest mismatch is INVALID because the evidence was
modified or the wrong file was supplied. Malformed provenance,
conflicting digests for one reference, a future creation time, and a
reference escaping the evidence directory are INVALID.

Inspect computes digests from the exact manifest bytes it writes and
from any supplied vocabulary, mapping, config, or checkpoint file.
After writing, inspect recomputes those digests from disk and writes
`evidence_integrity.json`. Later modification or removal can be
checked with `cellboundary verify-report report.json
--evidence-base out-dir`. Repeat `--evidence-base` when supplied
files live in other directories. Only local files under an explicit
evidence directory are read.

The report itself is unsigned. Verification recomputes evidence
bytes and parsed measured values against the report, and recomputes
the overall disposition from the gate results, the recomputed
evidence status, and checkpoint compatibility. Editing gate
verdicts to PASS in an unsigned report does not verify, because
the stored overall then disagrees with the gates or the evidence
does not support the PASS. Verification does not authenticate the
report or its gate results. A fully forged
consistent report with fake evidence passes the same internal
checks. Consistency alone is therefore reported as
CONSISTENT_UNAUTHENTICATED with exit 12. Supply
`--expected-report-sha256` with a trusted digest of the report file
obtained out of band for a VERIFIED verdict with exit 0. A digest
mismatch exits 10. INVALID evidence exits 10. MISSING or UNVERIFIED
evidence exits 11. The `--consistency-only` flag exits 0 on internal
consistency alone for local checks where the unsigned limit is
understood. It must not be used as a CI authenticity gate.

The manifest builder records provenance only for local files it
hashes. It does not hash the source h5ad file because hashing the
whole file would read count matrix bytes outside the metadata
boundary.

## Checkpoint verification

Checkpoint verification is metadata only. It checks vocabulary
availability, gene namespace after normalization, duplicate and
namespace invalid identifiers, vocabulary version and file digest and
size, normalized vocabulary overlap, architecture and config values,
embedding dimensionality, preprocessing scale and steps, and
checkpoint digest and version. Outcomes are COMPATIBLE,
INCOMPATIBLE, and UNKNOWN. The result schema is
`schemas/checkpoint_verification_v1.schema.json`.

Metadata existing alone is UNKNOWN. A recorded vocabulary size,
version, or hash without the vocabulary list does not establish gene
compatibility. A recorded architecture or dimension without an
observed config or declared counterpart does not establish
compatibility. A recorded checkpoint hash without an observed file
hash is self reported identity in strict inspect mode. COMPATIBLE
requires every critical check to pass on comparable values. Recorded
contradictions are INCOMPATIBLE. Missing comparable values remain
UNKNOWN.

Verification does not download model code, execute downloaded code, or
load arbitrary checkpoint weights. A supplied checkpoint file is hashed
as bytes. A supplied config file is parsed as JSON data, and only
allowlisted scalar fields are kept. A supplied vocabulary file is read
as JSON, CSV, or text data.

Candidate genes outside the checkpoint vocabulary make overlap
UNKNOWN by default because bounded reuse may drop them but no
dropping policy has been established. The `--allow-unmatched-genes`
inspect flag records that dropping policy explicitly. Full coverage
can be required in the Python API.

Transfer Preflight pair reports compare the two recorded checkpoint
contracts and label that basis as recorded manifest comparison. That
does not independently verify a checkpoint file. Inspect uses strict
observed metadata mode and does not pass contract fields copied into
the candidate manifest as observed checkpoint evidence.

## Report quality and migration

Report quality records overall disposition, gate counts, critical
failed and unknown gates, evidence status and verification basis,
checkpoint compatibility status, missing critical information,
warnings, reproducibility status, corrective actions, machine reason
codes, framework version, timestamp, dataset identities, checkpoint
identities, and migration state. PASS cannot conceal an UNKNOWN
critical gate. Structural validation rejects a fabricated PASS with
an unknown gate, incompatible or unknown checkpoint compatibility,
or evidence that is not VERIFIED.

Legacy reports can be migrated explicitly with `cellboundary
migrate-report old-report.json --out migrated-report.json` or the
`migrate_report` Python function. Migration preserves the original
run identifier and labels it as migrated. It does not invent a
timestamp, identities, evidence provenance, or checkpoint
compatibility. Those remain null, UNVERIFIED, or UNKNOWN. A legacy
PASS becomes UNKNOWN after migration because the new critical quality
dimensions cannot be established from the legacy report.

## Gate meaning

Each gate judges recorded evidence for the named operation. PASS means the recorded evidence supports that gate. It does not mean the cohort is biologically valid, the labels are correct, batch effects are absent, or the artifact will perform. Pretraining PASS in particular records a structured declaration tied to the dataset accession. It does not establish absence from a corpus.

## Limits

PASS covers the recorded fields only. It is not biological safety,
it does not prove the gates predict transfer failure, and gate
validity is unproven. VERIFIED means the evidence files present
locally match the recorded hashes and their parsed measured values
match the recorded claims. The report itself is unsigned unless a
trusted digest supplied out of band matches it. COMPATIBLE covers
recorded metadata only. It is not proof that the checkpoint and
cohort are biologically compatible. These qualifiers travel with
the tokens in CLI output, report Markdown, and the pass_scope,
verified_scope, and compatible_scope fields in report JSON. Exit
codes are unchanged.

A PASS is limited to recorded fields and the named operation. It is not proof of biological validity, correct labels, absent batch effects, absent pretraining overlap beyond recorded evidence, or commercial value. A FAIL for direct embedding comparison does not forbid a separately bounded pipeline comparison. UNKNOWN blocks a PASS disposition.

A waiver record in an explain dispositions sidecar never turns
UNKNOWN into PASS and never changes the exit code. Owner,
requester, and approver must be non trivial identity strings, not
placeholders such as test, admin, or x. Requester and approver
must differ. The decision date must not be in the future and
expiry must be at most 180 days after it, so a year 9999 expiry is
rejected. The scope gate must be a known gate. An expired waiver
shows blocking in explain, consistent with exit code 11.

## Reproduction

Run fixture tests with `PYTHONPATH=src .venv/bin/python -m unittest tests.test_transfer_preflight tests.test_manifest_builder tests.test_inspect tests.test_evidence_integrity tests.test_checkpoint_verification tests.test_report_quality -v`.

Run real saved artifact validation with `PYTHONPATH=src .venv/bin/python scripts/validate_cb027_transfer_preflight.py --output-dir results/cb027-validation`.

Outputs are written under `experiments/CB-027-transfer-preflight`. Input hashes are recorded in each case report and in `validation_results.json`. The validation script asserts 4395 cells, 47 donors, CB011 flips of 7 Kang and 24 Wilk cells, CB014 exact repeats, and cross model direct comparison FAIL.

## Performance evidence companion

The performance evidence companion adds `cellboundary.performance_evidence` as a separate companion for saved probabilities. It does not change the thirteen gate report or its schema. It requires candidate probabilities, baseline probabilities, labels, donor identifiers, cell identifiers, class names and a decision rule recorded before results. Identical rows and rule timing and split roles are recorded assertions unless an outer validation script checks them against saved artifacts. Missing evidence gives UNKNOWN. Malformed evidence raises an input error. A post hoc rule blocks PASS but does not hide a descriptive FAIL. PASS also needs at least ten donors and at least twenty cells per donor and bounded tolerances and one candidate family size. Baseline PASS requires the donor bootstrap interval to support non inferiority within the recorded material margin. Material donor mean disadvantage with an interval below zero gives FAIL. Calibration PASS requires recorded tolerances for equal width and equal count top label ECE, classwise ECE macro and per class maximum, donor ECE q90 and maximum, log loss ratio, Brier ratio, exact and near saturation error rates, balanced accuracy, per class recall and minimum class support. Calibration disposition is a point estimate disposition with no donor clustered interval. Unknown decision rule fields are rejected.

Metric definitions are named in every report. Brier sum over classes and Brier average over classes are separate fields because historical CB024-R1 Brier divides by class count. Top label ECE is reported with equal width and equal count bins. Classwise ECE and donor ECE distribution are reported because one pooled ECE value can hide class and donor structure. Scope is one candidate against one baseline. Multiple candidate familywise error needs a separate recorded multiplicity rule.

CB024-R1 scGPT and Geneformer fail baseline comparison against logistic regression. Calibration stays UNKNOWN because calibration tolerances were not frozen before results. Census hosted embedding manifests stay UNKNOWN because probabilities, labels, donor identifiers, baseline and decision rule are absent. This companion is packaged evidence completeness and refusal. Baseline checking and calibration checking are prior art and are not claimed as new methods.

The performance evidence CLI adds `scripts/performance_evidence.py` and `schemas/performance_evidence_report_v1.schema.json`. The CLI reads one strict JSON bundle with candidate and baseline probabilities, labels, donor and cell identifiers, classes, decision rule and evidence references. Duplicate keys and non standard constants and unknown keys are input errors with exit code 2. PASS exits 0, FAIL exits 10 and UNKNOWN exits 11. Output must not already exist. Structural report validation does not prove authenticity.
