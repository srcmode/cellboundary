# Acceptance test report. Adversarial privacy and external user testing

## Scope and ownership

This work added three test files and two documents and changed no
implementation code.

New tests live in tests/test_adversarial_gates.py,
tests/test_privacy_exports.py and tests/test_acceptance_external.py.
Defects are recorded in docs/defect_register.md. This report records
what was actually run and what actually happened.

Baseline was commit c1da0c7 with 416 tests passing in the project
virtual environment. During this run another worker landed
evidence_integrity.py, checkpoint_verification.py, report schema 1.3
with reason codes, manifest schema 1.1, checkpoint registry and
inspect changes, verify-report and migrate-report commands, and
packaging changes with a dependency free core. Tests were designed
against the public APIs present at run time, including the two new
modules. Where behaviour still falls short of the external contract
the test fails on purpose and the defect register names it.

No commit and no push were made by this work.

Sections before the post fix run record the original defect finding
run. The post fix run at the end records the current evidence rule
and current results. Overall PASS requires VERIFIED evidence for
every manifest schema version. Legacy unverified evidence reports
UNKNOWN.

## Commands run

Targeted suite, from the repository root.

PYTHONPATH=src .venv/bin/python -m unittest tests.test_adversarial_gates tests.test_privacy_exports tests.test_acceptance_external -v

Existing neighbouring suites, for integration context.

PYTHONPATH=src .venv/bin/python -m unittest tests.test_transfer_preflight tests.test_manifest_builder tests.test_inspect tests.test_packaging

## Actual results

Targeted suite. 115 tests ran in about 20 seconds. 99 passed.
15 failed. 1 skipped. No errors.

By file. test_adversarial_gates ran 83 tests with 7 failures.
test_privacy_exports ran 15 tests with 6 failures and 1 skip.
test_acceptance_external ran 17 tests with 2 failures.

Neighbouring existing suites. 65 tests ran and all passed.

The full 416 test suite was not rerun by this work. No claim is made
about it beyond the baseline supplied at the start.

The one skip is parquet. pyarrow is not installed in the project
virtual environment, so parquet export privacy is UNKNOWN here. Only
the missing dependency error path was checked. It names pyarrow
clearly and does not echo file content. See defect D15.

## Adversarial gate coverage

All thirteen gates are covered from a complete schema 1.1 fixture
pair that earns PASS only with VERIFIED evidence. Complete
provenance records cover gate and pretraining evidence, and the
real evidence files are created in a temporary evidence base. Every
scenario asserts the target gate outcome, the evidence reference and
its attribution by side, the corrective action where one is recorded,
the missing information entry where one is expected, and that
unrelated gates stay PASS. Scenarios that legitimately touch a second
gate name it explicitly.

Covered scenario families. Missing fields for every required path.
Modified evidence bytes. Missing evidence files and missing
artifacts. Incorrect gene namespace, vocabulary version, duplicates,
order and unresolved mappings. Input scale mismatch, unknown scale
and conflicting scale detail. Checkpoint hash, version, architecture,
training vocabulary, dimension and preprocessing step differences
across all three operations. Truncation burden and label flips.
Label definition, order, exclusion, unlisted, duplicate and mapping
version inconsistency. Rejection unsupported, absent and methodless.
Donor leakage within an artifact, across artifacts, through empty
partitions and through partition lists that contradict cell donors.
Batch perfect confounding, unreconciled counts, uncrossed structure
and definition differences. Pretraining confirmed, potential,
unknown, evidence absent, evidence missing, evidence modified and
evidence base absent. Stability flips, flip rate, conflicting exact
claims, tolerance with and without basis, cosine below threshold and
single replicate. Artifact kind, shape and probability width.
Unexpected fields at top level and inside sections. Corrupted
manifest files with duplicate keys and non standard JSON constants.
Malformed types including booleans where integers belong. Conflicting
evidence inside one manifest. Report tampering across disposition,
gate results, evidence, schema version and trust score injection.
Markdown escaping of untrusted strings. Deterministic run identity
and sensitivity to tampering.

UNKNOWN is preserved throughout. Two minimal manifests return
UNKNOWN on all thirteen gates and overall. Removing any required
field blocks PASS. Missing proof never becomes PASS in any scenario
except the two evidence defects D01 and D02, which are exactly the
failures recorded.

Evidence integrity module tests cover verified only after independent
recomputation, self reported and bare references never verified,
modified and missing and conflicting evidence, path escape and
symlink escape, incomplete and malformed and future dated
provenance, empty evidence, and saved report verification detecting
bytes changed after the report was issued.

Checkpoint verification module tests cover a fully observed
compatible checkpoint, metadata existing alone staying UNKNOWN,
tampered checkpoint file bytes, self reported digest staying UNKNOWN,
namespace and dimension and scale mismatches, duplicate genes after
Ensembl version and human symbol normalization, unmatched genes with
and without a dropping policy, and strict vocabulary and config
metadata loaders that retain no nested secret values.

Report contract tests cover schema version, gate and top level reason
codes, evidence attribution by side, and validator rejection of
tampered reports.

Adversarial failures. Seven failures map to defects D01 to D06.
Fabricated gate evidence earns PASS on legacy manifests. Pretraining
evidence outside the evidence base supports PASS. A model dimension
contradicting embedding width passes. Ten UNKNOWN gates carry no
corrective action. Unknown dataset fields are accepted. The engine
emits a report its own validator rejects for a malformed checkpoint
hash.

## Privacy coverage

Distinct secret strings were planted in cell, donor, batch, label,
gene, diagnosis, unselected column, uns scalar, uns array, matrix,
embedding, layer and file name positions. Exported manifests, build
records, inspect records, reports, Markdown, redacted reports and
error messages were searched for those strings. Formats exercised
were h5ad, CSV and NPZ with real files, plus parquet error handling
only because pyarrow is absent.

Verified clean. Hashed builder mode hides raw cell, donor and batch
identifiers, diagnosis and unselected values, matrix and embedding
sentinels, and the HMAC key itself. Redacted builder mode also hides
gene and label strings and batch group names. HMAC output is
deterministic under one key, unlinkable across keys, domain separated
between cell and donor, and full length hex. Raw identity mode is
explicit and flagged in the build record and still exports no matrix
values. Inspect hides cell, donor and batch identity and matrix
sentinels. The automatic pair script in redacted mode hides identity,
gene and label strings across every output file. The manifest pair
script leaves no temporary files on success or failure. Corrupt h5ad
errors carry no file content and no traceback.

Privacy failures. Six failures map to defects D07 to D12. Inspect
copies arbitrary scalar uns values, including a token shaped secret,
into inspect_record.json in default and redacted mode. Redacted
inspect keeps the secret source file name as artifact identity.
Redact report scrubs gate details only and leaves artifact identity,
evidence references and findings untouched. Omit identity mode still
exports raw batch identifiers. A missing column error enumerates
every obs column name. NPZ batch structure is silently dropped when
the label array is selected without a separate group array.

Documented exposures were asserted as documented and are not counted
as defects. Default builder mode exports gene and label strings.
Raw mode exports raw identifiers by explicit request. Build records
name available columns and the source file in default mode.

## External acceptance coverage

Real subprocesses only. No mocked success anywhere in this file.

Installation. A wheel was built offline from copied distributable
source with no index access and no build isolation, using an
interpreter that already had setuptools and wheel. The wheel was
installed with no index and no dependencies into a fresh virtual
environment. The installed console command ran help from a different
working directory with no PYTHONPATH. Core import and UNKNOWN
preservation were checked in that clean environment. Inspect without
the h5ad extra failed clearly at exit 2 with no traceback. Wheel
contents were checked. The package modules are present. Experiments
and h5ad data are absent. Scripts and schemas are not in the wheel,
which is defect D16.

Manifest pair flow through the checkout script. Valid pair PASS at
exit 0 with JSON and Markdown checked gate by gate. Incompatible
scale FAIL at exit 10 with only input_scale failed. Incomplete pair
UNKNOWN at exit 11. Output paths refusing to overwrite inputs and
pretraining evidence, with inputs verified untouched. Tampered
evidence bytes turning PASS into FAIL with a changed run identity.
Tampered candidate manifest turning PASS into UNKNOWN with a changed
run identity and a recorded input hash that no longer matches the
file. Tampered report JSON detected by the validator. Verify-report
command reporting legacy evidence as UNVERIFIED at exit 11 and never
zero after tampering. Migrate-report preserving UNKNOWN, producing a
valid report, inventing no verified evidence, and refusing to
overwrite its input at exit 2.

Inspect flow. Valid cohort report with thirteen gates, valid JSON,
Markdown naming every gate, exit code matching the inspect record,
vocabulary overlap UNKNOWN without a supplied vocabulary, no X values
read, no network, and no identity secrets in any output. Incomplete
cohort UNKNOWN on every gate at exit 11. Incompatible supplied
vocabulary and input scale FAIL at exit 10. Redacted inspect hiding
identity, gene and label secrets. Automatic pair flow with a missing
candidate failing without a traceback and writing no report.

Invalid input handling. No command, missing arguments, missing
cohort, unknown checkpoint, corrupt h5ad, wrong extension, missing
vocabulary file and unknown input scale all exit 2 with no traceback
through the installed command shape. Help exits 0.

Acceptance failures. Two failures map to defects D13 and D14. The
installed command has no version flag and answers exit 2. The
manifest pair script answers exit 1 for corrupt, wrong schema and
missing manifests instead of the exit 2 used everywhere else.

Exit code contract as observed. PASS is 0. FAIL is 10. UNKNOWN is 11.
Invalid input is 2 through the installed command and 1 through the
manifest pair script. That split is defect D14.

## Blockers and remaining UNKNOWN

Parquet behaviour is UNKNOWN until pyarrow is available. See D15.

A valid PASS cannot be reproduced from the installed package alone
because the pair flow is not installed. See D16. Inspect alone
truthfully cannot PASS without supplied evidence, which is correct
behaviour and was verified.

Evidence content truth is UNKNOWN to the tool by design. A digest
proves bytes match a recorded digest, not that the contents support
the claim. Legacy manifest evidence bypass D01 and pretraining path
escape D02 are the two places where that limit currently becomes a
false PASS rather than an UNKNOWN.

Full suite status after the concurrent integration is UNKNOWN to
this work. Only the targeted suite and the neighbouring suites above
were run.

## Recommendation

Fix D01, D02, D07 and D09 first. They are the false PASS and
shareable secret defects. Then D06 and D12, which break CI exit
semantics and silently drop a confounding check. The remaining
defects are small and each has a failing test ready to turn green.

## Post fix run

John approved hardening this repository. Implementation fixes for
D01 to D14 and D16 were applied. D15 parquet behaviour remains
UNKNOWN because pyarrow is not installed in the project virtual
environment. No commit and no push were made by this work.

The governing evidence rule changed. Missing or unverified evidence
must not PASS overall. Legacy disposition preservation was removed.
Legacy schema 1.0 manifests still parse and report UNKNOWN. Overall
PASS now requires every gate PASS, checkpoint compatibility
COMPATIBLE and evidence integrity VERIFIED.

Targeted command after fixes.

PYTHONPATH=src .venv/bin/python -m unittest tests.test_adversarial_gates tests.test_privacy_exports tests.test_acceptance_external

Actual result after fixture updates. 115 tests ran. 114 passed.
None failed. 1 skipped. The skip is parquet under D15 because
pyarrow is not installed in the project virtual environment.

Complete pair fixtures that assert PASS now use schema 1.1
manifests with complete evidence provenance records for gate and
pretraining evidence. The referenced evidence files are real files
written under the evidence base, and their digests are recomputed
before evidence counts as VERIFIED. Tamper tests start from a
genuine verified PASS report or pair run and then tamper with
evidence bytes, manifest bytes, or report fields. Legacy schema 1.0
pairs without provenance assert UNKNOWN overall with UNVERIFIED
evidence, even when every gate passes. Verify report on a genuine
PASS report exits 0 with VERIFIED evidence. After evidence tamper
it exits 10 with INVALID evidence. On a legacy unverified report it
exits 11 with UNVERIFIED evidence. Inspect output expectations
include evidence_integrity.json with candidate_manifest.json,
checkpoint_contract_manifest.json, inspect_record.json, report.json
and report.md. Help for inspect, preflight, auto, manifest,
verify-report, migrate-report and schemas exits 0, and --version
exits 0. Assertions were not weakened to reach green.

Neighbouring command after fixes.

PYTHONPATH=src .venv/bin/python -m unittest tests.test_transfer_preflight tests.test_manifest_builder tests.test_inspect tests.test_packaging tests.test_report_quality tests.test_evidence_integrity tests.test_checkpoint_verification

Actual result. 86 tests ran. All 86 passed. None failed. None
skipped. Report quality legacy fields assert UNKNOWN overall with
UNVERIFIED evidence and the PASS blocked reason code. Migration
starts from a genuine verified PASS report stripped to the legacy
1.2 contract, then migrates to UNKNOWN with UNVERIFIED evidence and
UNKNOWN checkpoint compatibility. Modified evidence after a genuine
PASS assesses INVALID and blocks PASS on rerun. Missing evidence
assesses MISSING and blocks PASS on rerun.

Installed wheel verification after fixes was run outside the test
suite. A wheel was built offline from copied distributable source and
installed with no index and no dependencies into a fresh virtual
environment. Packaged schemas were present in the wheel under
cellboundary/schemas. From another working directory with no
PYTHONPATH, the installed command returned version exit 0, help exit
0, schemas list and export exit 0, verified evidence preflight PASS
exit 0, verify and verify-report exit 0 with VERIFIED evidence,
legacy unverified preflight UNKNOWN exit 11, corrupt manifest exit
2 without traceback, CSV manifest building exit 0 with batch counts,
CSV auto pair redacted UNKNOWN exit 11 with redacted report files,
migrate exit 0, and parquet manifest building exit 2 naming pyarrow
and the cellboundary parquet extra without echoing file content.

Exit code contract after fixes. PASS is 0. FAIL is 10. UNKNOWN is
11. Invalid input is 2 across installed commands and checkout script
wrappers.


## Addendum, 2026-12-25

The sections above are the original acceptance run and are kept
unchanged as history. Two statements there are now superseded.

Parquet is no longer UNKNOWN. On Python 3.12.3 with pyarrow
27.0.0, `test_parquet_builder_or_clear_optional_dependency_error`
ran without skipping and passed. The fixture now also plants a
sensitive unselected column name, and neither that name nor the
planted cell, donor, batch, label or unselected values appear in
the manifest or build record in redacted mode. Defect D15 is
resolved locally. GitHub CI parquet confirmation still waits on
the owner adding the wider workflow file.

External validation still has not happened. No external tester
has run the kit, and internal runs of the synthetic fixtures are
not external validation.

Verify-report exit codes have also changed since the run above.
A consistent unsigned report with no trusted digest now returns
CONSISTENT_UNAUTHENTICATED with exit 12. Exit 0 needs a trusted
report digest supplied out of band, or the consistency only
flag. The older exit 0 lines above are history, not the current
contract.
