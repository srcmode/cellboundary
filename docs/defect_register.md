# Defect register. Adversarial privacy and acceptance testing

## Fix run status

The repository owner approved hardening this repository. The
implementation fixes below were applied without weakening the
failing assertions.

D01 to D14 and D16 are fixed in implementation. D15 was UNKNOWN in
the original environment because pyarrow was absent. On
2026-12-25 the parquet privacy test ran without skipping on
Python 3.12.3 with pyarrow 27.0.0 and passed, including a sensitive
unselected column name. D15 is therefore resolved locally. A
parquet job in GitHub CI is still pending the owner adding the
wider workflow file, so no CI parquet claim is made yet. The
original D15 record below is kept as history.

Verification note added 2026-12-25. Every named test in this
register was run again on Python 3.12.3 with h5py 3.16.0 and
pyarrow 27.0.0 present, so no privacy test skipped. D01 to D16
all pass locally. The count is sixteen fixed, none open, and
one item still awaiting CI confirmation, which is D15. Ten
observations at the end of this file remain documented
behaviour rather than defects, and none of them is counted as
fixed. Local verification is not CI confirmation. D15 stays
unconfirmed in CI until the owner activates the prepared
workflow and its parquet job passes with the pyarrow import
assertion in the log.

Legacy disposition preservation was removed. Missing or unverified
evidence now caps overall disposition at UNKNOWN for every manifest
schema version. Legacy schema 1.0 manifests still parse and report
UNKNOWN. They no longer preserve PASS.

Test fixtures were then updated to the new evidence rule without
weakening assertions. Complete pair fixtures that assert PASS use
schema 1.1 manifests with complete evidence provenance and real
gate and pretraining evidence files under the evidence base.
Tamper tests start from a genuine verified PASS report and then
tamper. Legacy schema 1.0 pairs without provenance assert UNKNOWN
overall with UNVERIFIED evidence. The inspect file set expectation
includes evidence_integrity.json.

The targeted suite after those fixture updates ran 115 tests with
114 passing, none failing and 1 skipped. The skip is parquet under
D15 because pyarrow is not installed.

Neighbouring suites ran 86 tests with all 86 passing and none
failing. Exact commands and results are in
docs/acceptance_test_report.md.

Installed wheel verification was run outside the test suite. A wheel
built offline was installed into a fresh virtual environment with no
index access. The installed command ran version, help, schemas list
and export, preflight with verified evidence at PASS exit 0, verify
and verify-report at exit 0, legacy unverified preflight at UNKNOWN
exit 11, invalid input at exit 2, manifest building from CSV, auto
pair building from CSV in redacted mode at UNKNOWN exit 11, migrate
at exit 0, and parquet manifest building at exit 2 with a clear
pyarrow message. Packaged schemas were present in the wheel under
cellboundary/schemas.

Note added later. The verify exit 0 lines in this register and
in the acceptance report describe the behaviour at that time,
and a trusted digest or consistency only route can still exit
0. Current behaviour for a consistent unsigned report with no
trusted digest is CONSISTENT_UNAUTHENTICATED with exit 12. Do
not read the older lines as the current contract.

Baseline was commit c1da0c7 with 416 tests passing in the project
virtual environment. Testing ran against the working tree while the
evidence integrity, checkpoint verification, report schema 1.3 and
packaging changes were landing. Results below are from the final
targeted run recorded in docs/acceptance_test_report.md.

A failing test in this register is deliberate. It encodes the contract
an external user relies on. Do not weaken the assertion to make the
suite green. Fix the implementation or record a decision that the
behaviour is intended and update the test with that decision named.

Severity scale. High means a false PASS or a secret in a shareable
artifact. Medium means a wrong disposition, a silently dropped check
or a broken external flow. Low means inconsistency or information
exposure with a local workaround.

## D01. Fabricated gate evidence still earns PASS on legacy manifests

Severity high. Status fixed. Overall PASS now requires VERIFIED evidence for every manifest schema version. Bare references to missing files assess as MISSING and references escaping the evidence base assess as INVALID. Legacy manifests parse and report UNKNOWN.

Reproduction before fix. Take a complete manifest pair. Replace every
gate_evidence reference on both sides with does/not/exist-xyz.pdf.
Run run_preflight with an evidence base.

Expected. Overall disposition is not PASS. Bare references to absent
files are unverified assertions and missing proof blocks PASS.

Actual. Overall PASS. The new evidence_integrity section correctly
reports UNVERIFIED and report_quality lists missing critical evidence
information, yet overall_disposition remains PASS for schema 1.0
manifests under a legacy migration reason code. Any user can keep
writing schema 1.0 manifests and bypass evidence verification forever.

Test. tests/test_adversarial_gates.py
test_fabricated_gate_evidence_must_not_pass.

Fix direction. Legacy manifests should cap at UNKNOWN unless verified
evidence is supplied, or the legacy bypass needs an explicit opt in
flag that is recorded in the report and off by default.

## D02. Pretraining evidence outside the evidence base supports PASS

Severity high. Status fixed. Pretraining evidence must resolve inside the evidence base, including symlink resolution. Absolute and relative escapes report UNKNOWN and cannot support PASS. No evidence base also reports UNKNOWN.

Reproduction before fix. Point pretraining_overlap evidence_refs at
../outside-evidence.txt or at an absolute path outside the evidence
base, with a digest matching that file. Run run_preflight.

Expected. The pretraining_overlap gate is UNKNOWN or FAIL. Evidence
must be confined to the evidence base, as evidence_integrity already
enforces for provenance records including symlink escapes.

Actual. Overall PASS. The pretraining gate resolves relative and
absolute paths anywhere on disk and only checks the digest. A digest
match on an unrelated file outside the base is treated as evidence of
no pretraining overlap.

Test. tests/test_adversarial_gates.py
test_pretraining_evidence_path_escape_must_not_pass.

## D03. Model dimension contradicting embedding width passes

Severity medium. Status fixed. A shared recorded model input dimension contradicting embedding width fails artifact compatibility. Differing recorded dimensions remain blocked by the checkpoint gate.

Reproduction before fix. Set model.input_dimension to 999 on both manifests
while artifact shape stays 4 by 2 and kind stays embedding.

Expected. No PASS. Recorded evidence contradicts itself, so the
checkpoint or artifact_compatibility gate must not pass.

Actual. Overall PASS. The checkpoint gate only compares the dimension
across artifacts. The artifact gate never compares shape width with
the recorded model dimension.

Test. tests/test_adversarial_gates.py
test_dimension_input_dimension_conflicts_embedding_width.

## D04. Ten non PASS gates carry no corrective action

Severity medium. Status fixed. Every FAIL and UNKNOWN gate carries a corrective action. The report validator enforces this for schema 1.3 and migrated legacy reports gain actions.

Reproduction before fix. Run two minimal manifests with only schema_version and
artifact_id. Inspect corrective_actions on every UNKNOWN gate.

Expected. Every FAIL and UNKNOWN gate tells the user what to fix
next. The guide promises corrective actions on every gate.

Actual. cell_identity, checkpoint, truncation, label_compatibility,
label_rejection, donor_leakage, pretraining_overlap,
batch_confounders, stability and artifact_compatibility return empty
corrective_actions in the UNKNOWN state. Several also return none on
FAIL, including artifact_compatibility.

Test. tests/test_adversarial_gates.py
test_every_nonpass_gate_carries_corrective_action.

## D05. Unknown dataset fields are silently accepted

Severity low. Status fixed. Unknown dataset fields are rejected in manifest validation and in both manifest JSON schemas, consistent with other sections.

Reproduction before fix. Add a surprise field inside the dataset section of a
manifest and call validate_manifest.

Expected. A structural error, consistent with every other section.
Unknown fields can hide a misspelled provenance fact that the user
believes was recorded.

Actual. No error. Provenance unknown fields were fixed during this
testing run. Dataset unknown fields remain accepted.

Test. tests/test_adversarial_gates.py
test_unexpected_dataset_and_provenance_fields_rejected.

## D06. Engine emits a report its own validator rejects

Severity medium. Status fixed. A malformed checkpoint hash remains a manifest and checkpoint FAIL in a valid report. Report identity records null instead of copying a non digest value. The pair command returns FAIL exit 10.

Reproduction before fix. Set candidate model.checkpoint_sha256 to 64 copies of
the letter z. Run run_preflight, then validate_report on the result.

Expected. A valid report with manifest_completeness FAIL and
checkpoint FAIL, or a clean input error before any report exists.

Actual. run_preflight returns a report and validate_report rejects it
with identity checkpoint_sha256 must be null or sha256. Through
scripts/transfer_preflight.py this surfaces as an invalid report exit
instead of the FAIL exit code 10 that CI relies on.

Test. tests/test_adversarial_gates.py
test_manifest_non_hex_checkpoint_hash_fails.

## D07. Inspect copies arbitrary scalar uns values into the record

Severity high. Status fixed. Inspect reads only allowlisted input scale uns keys with recognised scale values. The allowlisted keys are input_scale, expression_scale, preprocessing_input_scale and scale. Other uns values are not read into the record and their key names are not echoed in skipped notes.

Reproduction before fix. Write an h5ad file with scalar uns entries named
secret_scalar and api_token holding secret strings. Run inspect in
default mode and in redacted mode. Search every output file.

Expected. Only allowlisted scalar metadata needed for the contract is
exported, for example input_scale. Arbitrary uns values stay local.
The documentation calls these safe scalar values, which they are not.

Actual. Both secret strings appear verbatim in inspect_record.json in
default and redacted mode. Any token, path or patient note stored as
a scalar uns value is copied into the shareable record.

Tests. tests/test_privacy_exports.py
test_inspect_default_hides_identity_matrix_and_uns_secrets and
test_inspect_redacted_hides_genes_labels_uns_and_filename.

## D08. Redacted inspect keeps the source file name as identity

Severity medium. Status fixed. Redacted inspect hashes source file identity, artifact identity and dataset identity. The builder supports redacted source identity and auto redacted mode uses it.

Reproduction before fix. Name the cohort file with a secret string in the file
name. Run inspect with redacted mode. Search every output file.

Expected. Redacted output is shareable. Artifact identity and source
file name are hashed or replaced.

Actual. The secret file name stem appears as artifact_id and
source_file across the candidate manifest, inspect record, report
JSON and report Markdown.

Test. tests/test_privacy_exports.py
test_inspect_redacted_hides_genes_labels_uns_and_filename.

## D09. Redacted report only scrubs gate details

Severity high. Status fixed. Redacted reports scrub identities, evidence references, findings, missing information, gate details, checkpoint checks and vocabulary, evidence provenance and report quality identities. The redacted report still validates.

Reproduction before fix. Build a report whose artifact_id, gate evidence
reference and batch group names contain secret strings. Call
redact_report. Search the JSON and the rendered Markdown.

Expected. No secret anywhere in the redacted report. The guide
recommends attaching the redacted report to a public issue.

Actual. Gate details are scrubbed. Artifact identity, evidence
references and findings keep the secret verbatim in JSON and
Markdown.

Test. tests/test_privacy_exports.py
test_redact_report_scrubs_details_and_all_other_fields.

## D10. Omit identity mode still exports raw batch identifiers

Severity medium. Status fixed. Omit identity mode hashes batch identifiers and exports no raw batch identity. The build record flags raw batch export only in raw mode.

Reproduction before fix. Build a manifest with identity_mode omit from an h5ad
file whose batch values are secret strings.

Expected. No raw identity of any kind. Batch identifiers are identity
and should be hashed or omitted in omit mode.

Actual. Cell and donor lists are omitted. batch_by_group keys are the
raw batch strings.

Test. tests/test_privacy_exports.py
test_builder_omit_mode_exports_no_raw_batch_identity.

## D11. Missing column error enumerates every obs column

Severity low. Status fixed. Missing column errors name only the requested column and do not enumerate other obs columns.

Reproduction before fix. Run inspect with a donor column name that does not
exist, on a cohort that also has diagnosis and private_note columns.

Expected. The error names the requested column only. Other column
names can themselves be sensitive and errors end up in shared logs.

Actual. The error lists every available obs column name.

Test. tests/test_privacy_exports.py
test_error_messages_do_not_enumerate_other_columns.

## D12. NPZ batch structure is silently dropped

Severity medium. Status fixed. NPZ batch structure falls back from the group role to the selected label array, matching h5ad and CSV. Batch without group or label values is noted in the build record and remains UNKNOWN.

Reproduction before fix. Build a manifest from an NPZ artifact with donor,
label, batch and partition arrays selected. Inspect the manifest.

Expected. batch_by_group counts crossed with the selected label
column, exactly as the h5ad and CSV builders produce, with
batch_confounders gate evidence recorded.

Actual. No batch section and no batch gate evidence. The NPZ
extractor never falls back from the group role to the selected label
array, so a checkable confounding gate silently becomes UNKNOWN and
the user is not told why.

Test. tests/test_privacy_exports.py
test_npz_builder_hashed_redacted_and_batch_present.

## D13. Installed command has no version flag

Severity low. Status fixed. The installed command and module entry point accept --version and exit 0 with the package version.

Reproduction before fix. Run cellboundary --version, or python -m cellboundary
--version.

Expected. Exit 0 with the package version, for support reports and CI
logs.

Actual. Exit 2 with a usage error saying a command is required.

Test. tests/test_acceptance_external.py
test_help_exit_0_and_version_available.

## D14. Manifest pair script uses exit 1 for invalid input

Severity low. Status fixed. Invalid input exits 2 without a traceback across preflight, auto, manifest, inspect, verify and migrate commands and their checkout script wrappers. PASS is 0, FAIL is 10 and UNKNOWN is 11.

Reproduction before fix. Run scripts/transfer_preflight.py with a corrupt
manifest, a wrong schema version, or a missing manifest file.

Expected. Exit 2, matching the installed inspect command, the new
verify-report and migrate-report commands, and argparse usage errors.
CI needs one invalid input code apart from FAIL 10 and UNKNOWN 11.

Actual. Exit 1 with an invalid input message and no traceback.

Test. tests/test_acceptance_external.py
test_invalid_and_missing_inputs_exit_2_without_traceback.

## D15. Parquet export privacy

Severity blocker for that format only. Status fixed and verified
locally on 2026-12-25. Python 3.12.3, pyarrow 27.0.0, the parquet
privacy test passed without skipping. It covers hashed cell, donor,
batch and label values, an unselected private value, a sensitive
unselected column name, and the recorded shape. The missing
dependency error path also names pyarrow and the cellboundary
parquet extra clearly and does not echo file content. GitHub CI
confirmation is still pending the owner adding the wider workflow
file with its parquet job.

Original record, kept as history. Status was UNKNOWN in the
original environment. No parquet behaviour claim was made until
pyarrow was present and the test ran without skipping.

pyarrow is not installed in the project virtual environment, so no
parquet artifact could be built or inspected. The builder error path
was checked. It names pyarrow clearly and does not echo file content.
The parquet privacy test skips with that reason and will exercise
hashed and redacted exports wherever pyarrow is present. No claim is
made about parquet behaviour until it runs.

Test. tests/test_privacy_exports.py
test_parquet_builder_or_clear_optional_dependency_error.

## D16. Installed package cannot run the manifest pair flow

Severity medium. Status fixed. The installed command provides preflight, auto, manifest, verify-report with verify alias, migrate-report with migrate alias, inspect, schemas and --version. Schemas are packaged under cellboundary/schemas and can be listed or exported. Checkout scripts are thin wrappers over the same CLI implementation. A verified evidence PASS pair was reproduced from the installed wheel alone.

Reproduction before fix. Build the wheel, install it into a fresh environment
with no index access, and look for a pair preflight command. The
wheel contains the cellboundary package only. Scripts and schemas are
not installed.

Expected. An external user who installs the package can run every
documented flow, including two manifest preflight and automatic pair
building, without a repository checkout.

Actual. The installed command offers inspect, verify-report and
migrate-report. Manifest pair preflight and automatic pair building
exist only as scripts in a checkout. A valid PASS pair flow therefore
cannot be reproduced from the installed artifact alone.

Evidence. tests/test_acceptance_external.py
test_wheel_installs_and_console_command_runs_elsewhere checks wheel
contents and the installed command from another directory. The pair
flow is tested through the installed preflight subcommand in
ManifestPairAcceptanceTests. Help for inspect, preflight, auto,
manifest, verify-report, migrate-report and schemas is checked, and
--version exits 0.

## Observations that are not recorded as defects

These behaviours were probed and are documented or defensible. They
are listed so a future decision can revisit them with eyes open.

Stability tolerance is self certified. A maximum difference of 1e8
inside a recorded tolerance of 1e9 passes when any tolerance_basis
string is present. The basis is not verified and preregistration is
not checked by this engine.

Label rejection methods may differ across artifacts and still pass.
The gate checks that a method exists on both sides, not that the
methods match.

Truncation limits and rules may differ across artifacts and still
pass when both record zero truncated cells. No information loss is
recorded on either side, so the pass is defensible.

Artifact kind and shape may differ under bounded_pipeline_comparison.
That operation bounds the claim rather than comparing geometry, and
checkpoint differences already cap it at UNKNOWN.

Batch group vocabulary is not tied to the label vocabulary. A group
field can legitimately be condition or site rather than cell type.

Build records list available column names, metadata key names and the
source file name in default mode. That is documented behaviour for
local debugging. D07, D08 and D11 cover the cases where it crosses
into secrets, redacted output and error logs.

Build records carry unkeyed SHA-256 digests of the label and gene
vocabularies. A guessed vocabulary can be confirmed against the
digest. Label and gene vocabularies are usually not secret, but the
digest should not be treated as redaction.

Output files use default permissions from the process umask. Reports
with hashed identifiers are world readable on a typical umask. No
restrictive mode is set.

A failed manifest pair run leaves earlier report files in place.
Stale outputs can be mistaken for fresh ones. The script protects
inputs and evidence from overwrite and writes atomically, which was
verified, but it does not refuse pre existing outputs.

A digest proves bytes match a recorded digest. It does not prove the
contents are true. A licence file with a matching digest satisfies
the pretraining evidence hash check today. The evidence integrity
module states this limit in its output and the report carries the
warning. Content truth remains a human review responsibility and
stays UNKNOWN to the tool.
