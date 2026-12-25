# Changelog

All notable changes to CellBoundary are recorded here. The format
follows Keep a Changelog, and versions follow Semantic Versioning.
Entries describe what actually shipped. Planned work belongs in
issues and preregistrations, not here.

## [Unreleased]

Version stays 0.1.0 with no tag and no release until the owner
cuts one. Everything below is unreleased. No PyPI package exists
and no CI matrix beyond one Ubuntu Python 3.12 job is active.
The prepared workflows in `docs/prepared_workflows/` are not in
`.github/workflows/` and claim nothing until the owner copies
them and a matrix run is green.

### Added

- The validation kit and tutorial clean pairs are now invented
  1000 cell fixtures with 10 donors, 100 genes and recorded
  numerators, denominators and bounds throughout. A 12 cell pair
  cannot certify the recorded rates, so it capped at UNKNOWN and
  taught the wrong lesson. The larger pair can earn PASS on
  mechanics only. It is still invented and says nothing
  biological. All eighteen kit scenarios match their expected
  outcome again. The manifest builder can now record marker and
  expressed coverage numerators and denominators with their
  bounds, through options, command line flags or the evidence
  sidecar, so a builder pair can pass the gene gate when the
  coverage evidence is really supplied. Report Markdown now
  prints the scope of PASS, VERIFIED and COMPATIBLE in every
  report, not only on some command paths. The sample report
  Markdown was regenerated from its recorded JSON. Its verdicts
  did not change.
- Evidence content parsing. VERIFIED now requires evidence that
  parses into measured values matching the recorded claims, not
  only a matching hash. Free text evidence is UNVERIFIED and caps
  PASS at UNKNOWN. Provenance field_sources must point at evidence
  ids that exist, evidence ids must be unique, and dangling
  references cap PASS at UNKNOWN. Waiver records reject placeholder
  identities, future decision dates, and expiry more than 180 days
  after the decision. PASS, VERIFIED, and COMPATIBLE carry recorded
  fields only qualifiers in CLI output, report Markdown, and report
  JSON scope fields. Verify-report recomputes the overall
  disposition from the gates, so editing gate verdicts to PASS in
  an unsigned report does not verify. The HDF5 forbidden tree walk
  has no depth cap, so a hard link to a deeply nested forbidden
  object is refused. The validation kit clean pair is labelled
  synthetic mechanics only, not biological.
- `cellboundary kit` and `cellboundary tutorial` installed
  commands. The external validation kit and AnnData tutorial now
  live in the package, so a locally built wheel carries the whole
  first run with no checkout. The checkout scripts run the same
  code. This is release readiness. No wheel is published yet.
- Kit success output now ends with the own cohort command, the
  explain command, both tester report files, what the scenarios
  folder holds, and the exact issue template address for
  returning a report. Feedback questions are labelled for
  returning testers only, so a learner is not handed a form
  instead of a next step.
- UNKNOWN owners in `explain` and report markdown. Every missing
  field names who can supply it, you, the reference side holder,
  a third party, or the artifact producer, and whether it is
  fixable from your cohort file at all. Owner counts count each
  field once per owner. Reference side fields on a built in
  contract are stated as a known limit with no date promised.
- Immediate decision section at the top of the report markdown
  and the `explain` output. Blocked reason first, at most three
  next actions with one owner each, then what the remaining
  UNKNOWN gates mean. The full evidence work queue follows below
  it as one grouped queue, not a second ranking.
  fixable from your cohort file at all.
- Prepared CI matrix and PyPI publish workflows at
  `docs/prepared_workflows/` for the owner to copy into
  `.github/workflows/`. They are not active, no CI matrix is
  claimed, and no PyPI package has been published yet.
- Buyable reuse audit pilot at `docs/reuse_audit.md`, for one
  buyer, a client side scientist accepting a contested CRO
  deliverable. One artifact, one cohort, one operation, report,
  explain output and written disposition, 10 working days from
  complete inputs, fixed fee of 2,500 dollars as a test ask. No
  customers, no revenue, no paid pilot yet.

- Operation specific gate semantics. `same_cells`,
  `checkpoint_to_cohort` and `cohort_to_cohort` replace one
  strict comparison for every use, so a genuinely new donor
  disjoint cohort with a subset panel can PASS on complete
  evidence. Legacy operation names keep their meaning.
- UNKNOWN waiver disposition records in `explain`. Waiver owner,
  waiver status, reason and expiry per gate, stated separately
  from the evidence owner. A waiver never turns UNKNOWN into
  PASS.
- `cellboundary explain report.json` (alias `remediation`) groups
  UNKNOWN gates by evidence category and names what is missing,
  why it is not inferred, the exact evidence input needed, and
  the next action. UNKNOWN stays blocking. The same section
  appears in Markdown reports with UNKNOWN gates.
- Five minute first run in the README. Light checkout including
  `.github`, virtual environment, core install with no third
  party dependencies, then the synthetic validation kit ending
  in the recorded 18/18 line. The result is labelled software
  mechanics only. The learn the report next step installs the
  h5ad extra before the tutorial, the same journey the tutorial
  page describes, so the first tutorial run touches an h5ad.
- Real cohort run record at `docs/real_cohort_run.md`, with copy
  paste download, checksum, expected exit codes and expected
  immediate decision lines to compare against. Current inspect,
  preflight, explain and verify on the public PBMC3k file give
  UNKNOWN overall, one gate passing, none failing, twelve
  unknown. Supplying sourced label and genes per cell columns
  shrank the missing field list and did not move the verdict.
  This is a real metadata run, not gate validation and not an
  external user result.
- External validation kit and protocol. The eighteen planted
  scenarios are synthetic software fixtures with known expected
  outcomes. They check installation and gate behaviour only.
  They are not biological evidence, and no external tester has
  run the kit yet.
- AnnData tutorial. Without a user cohort it uses clearly
  labelled synthetic fixtures to show the mechanics. Synthetic
  output is not a cohort verdict and validates no scientific
  claim.
- Single receiving side audit offer at `docs/reuse_audit.md`.
  Proposed only. No customers, no published price.
- UNKNOWN disposition records in `explain`. A JSON sidecar per
  gate with owner, requester, approver, waiver status, reason,
  decision date, expiry, artifact, cohort, operation and report.
  Requester and approver must differ and the scope must match the
  report, or the gate stays blocking. A waiver never turns UNKNOWN
  into PASS and never changes the exit code. The sidecar is not in
  the report schema, not hashed and not signed.
- Gate validity protocol rebuilt. Degradation, optimism and
  documentation families are never pooled, power is exact
  Fisher, and the registry validator rejects mutated
  registries. Prepared, not registered, not run.
- Gate validity protocol tightened after adversarial review.
  Sampling frame file with stratum quotas and a sampling cap,
  executable outcome script with fixed transfer routes and a
  clean-donor optimism contrast, clean PASS primary group with
  recorded FAIL dose, a defined primary analysis set with
  overflow pairs, and a validator that checks provenance
  against the protocol, outcome script and frame files.
  Optimism and documentation contrasts are exploratory. Still
  prepared, not registered, not run, and no validity is claimed.
- Planted kit expanded to 18 scenarios covering a FAIL for
  each of the 13 gates, a benign identical pair and a graded
  truncation scenario. It is labelled a determinism check
  only, with no sensitivity or specificity meaning.
- Prepared CI matrix and PyPI publish workflows at
  `docs/prepared_workflows/` for the owner to copy into
  `.github/workflows/`. They are not active, no CI matrix is
  claimed, and no PyPI package has been published yet. The
  publish workflow is release only, OIDC, tag checked against
  the package version, build before publish. Owner setup is in
  the release checklist.
- Release checklist covering version bump, tagging, PyPI pending
  publisher setup, and Bioconda and scverse listing
  prerequisites.

### Changed

- Sample PBMC3k report regenerated with the current engine from
  the public cohort file, schema 1.3, operation
  checkpoint_to_cohort, overall UNKNOWN with one gate passing,
  none failing and twelve unknown. The earlier sample headlined
  FAIL on a truncation upper bound and kept that verdict through
  a renderer only regeneration. That headline was wrong. The
  regeneration script now reruns inspect with `--cohort` and
  reads the header counts from the report itself.
- README trimmed and corrected. Decision, first run, output and
  limits first, buyer positioning below the run, limits stated
  once, redacted mode in the shareable inspect example, PBMC3k
  verdict matching the sample and the real run page, wheel
  carriage stated as readiness rather than a user benefit, and
  the reproduce and experiment archive links fixed for the
  sparse checkout.
- Commercial positioning in the README and synthetic use case
  examples at `docs/use_cases.md` for CRO, biotech platform and
  biobank or atlas workflows. Examples are labelled synthetic.
  No customer, user, revenue or market claim is made. UNKNOWN
  is explained as the work queue with decision risk and
  resolution source per gate. UNKNOWN semantics are unchanged.
- Parquet range capped at `pyarrow>=14,<28` in the extra and the
  requirements file, matching the newest major verified
  locally. The dead `six` pin left the preflight requirements.
  Optional stack skew is now stated in the installation guide,
  including the two different torch routes. The source
  distribution now includes `configs/` and the real cohort run
  page.

### Fixed

- Second security review findings. HDF5 hard links are checked by
  object address against X, raw, layers, obsp and obsm, so metadata
  cannot alias count data. `verify-report` no longer calls an
  unsigned consistent report VERIFIED. It reports
  CONSISTENT_UNAUTHENTICATED with exit 12 unless a trusted report
  digest is supplied out of band. Kit and tutorial writers use the
  safe output path at 0600 with owner only output directories.
  Redaction checks retained known fields against known vocabularies
  and scrubs case and unicode variants. Parser caps are cumulative
  across selected metadata and apply at the command line entry
  points. A redacted `auto` run writes only the redacted report and
  refuses raw identity mode.
- Security review findings. Geneformer dictionaries are hash
  checked before unpickling, h5ad metadata reads refuse soft
  and external links and path injection, evidence digests are
  no longer disclosed on mismatch, `verify-report` cross
  checks gate evidence claims, outputs refuse symlinks and
  input collisions at 0600, redaction scrubs short identifiers
  and unknown fields, parser caps and clean errors, NPZ
  duplicate and header checks, type tagged identifier hashes.
- Truncation exposure counted before vocabulary mapping is
  UNKNOWN, not FAIL. FAIL needs measured material burden or
  label flips above a prespecified bound. No immediate decision
  action rests on an upper bound stated as a measured failure.
- Gates check risk, not paperwork. Batch confounding by
  proportions, pretraining PASS needs structured corpus
  evidence, donor fit scope, label ontology and provenance,
  stability needs a named perturbation and bounded flips.
  Absent tractable fields stay UNKNOWN.
- Biology review fixes. Materiality floors on recorded bounds
  so total truncation, total flips, zero rejection coverage and
  zero marker coverage cannot PASS. Marker and expressed gene
  coverage judged, reference coverage judged for checkpoint
  operations, panel scope and batch claim scope are enums, per
  group batch exclusivity, pretraining accessions tied to the
  dataset accession with a parsed cutoff date, donor support
  and identity namespace requirements, ontology identifier
  uniqueness, excluded labels cap at UNKNOWN, truncation loss
  fields read, stability flip count reconciled with rate, taxon
  and genome build and depth context, and builder options plus
  an evidence sidecar so a PASSable manifest can be built from
  real data. The floors are unvalidated judgement calls.

### Changed

- Sample PBMC3k report markdown regenerated from the recorded
  JSON with the current renderer, decision first, UNKNOWN owners
  named, truncation caveat stated. Recorded verdicts unchanged.
- README trimmed. Decision, first run, output and limits first,
  buyer positioning below the run, limits stated once, redacted
  mode in the shareable inspect example.

### Added

- Immediate decision section at the top of the report markdown
  and the `explain` output. Blocked reason first, at most three
  next actions, then what the remaining UNKNOWN gates mean.
  The full evidence work queue follows below it.
- Copy paste download command and checksum check for the public
  PBMC3k cohort in `docs/real_cohort_run.md`.

- Commercial positioning in the README and synthetic use case
  examples at `docs/use_cases.md` for CRO, biotech platform and
  biobank or atlas workflows. Examples are labelled synthetic. No
  customer, user, revenue or market claim is made. UNKNOWN is
  explained as the work queue, and `explain` now adds a compact
  highest priority action list with decision risk and resolution
  source per gate. UNKNOWN semantics are unchanged.

- Five minute first run in the README. Light checkout, virtual
  environment, core install with no third party dependencies, then
  the synthetic validation kit ending in the recorded 18/18 line.
  The result is labelled software mechanics only, with tutorial,
  own cohort and CI as the three next steps. Installation,
  tutorial and external validation docs now follow the same order.
- Real cohort run record at `docs/real_cohort_run.md`. Current
  inspect, preflight, explain and verify on the public PBMC3k
  file gave FAIL on truncation with twelve UNKNOWN gates.
  Supplying sourced label, genes per cell and organism evidence
  shrank the missing field list and did not move the verdict.
  This is a real metadata run, not gate validation and not an
  external user result.

- `cellboundary explain report.json` (alias `remediation`) groups
  UNKNOWN gates by evidence category and names what is missing,
  why it is not inferred, the exact evidence input needed, and the
  next action. UNKNOWN stays blocking. The same section appears in
  Markdown reports with UNKNOWN gates.
- PyPI Trusted Publisher workflow prepared at
  `.github/workflows/publish.yml`, prepared locally for the owner
  to add. Release-only, OIDC, tag checked against the package
  version, build before publish. No PyPI package has been
  published yet, and no CI matrix beyond Ubuntu Python 3.12 is
  shipped. Owner setup is in the release
  checklist.

### Fixed

- Tutorial fallback without h5py now writes the documented
  `tutorial-out/report.json` and `report.md`, labelled synthetic
  inside the report, so the documented CI summary command works
  on every tutorial path. Its summary now points at the clean
  PASS pair and at a report with an UNKNOWN queue instead of
  sending the reader to explain a planted FAIL.
- Packaging licence metadata moved to the SPDX form
  (`license = "MIT"`) with setuptools 77 or newer, removing the
  deprecated table-style licence and licence classifier
  warnings. Empty gate details no longer print in report
  markdown.
- Parquet export privacy, defect D15, verified locally on
  2026-12-25 with pyarrow 27.0.0 on Python 3.12.3. The test now
  also plants a sensitive unselected column name. GitHub CI
  parquet confirmation still waits on the owner adding the
  wider workflow file, so no CI matrix is claimed here.

## [0.1.0] - 2026-12-20

First public source release. Not published to PyPI. Installation
was from a repository checkout. Recorded here honestly rather than
backdated as a package release.

### Added

- Transfer Preflight: thirteen PASS, FAIL or UNKNOWN gates for
  reusing a saved biological AI artifact on a new cohort, covering
  manifest completeness, cell identity, gene vocabulary, input
  scale, checkpoint contract, truncation, label compatibility,
  label rejection, donor leakage, pretraining overlap, batch
  confounding, stability and artifact compatibility. Overall PASS
  requires every gate to pass, a COMPATIBLE checkpoint, and
  VERIFIED evidence. UNKNOWN is not a soft pass.
- `cellboundary` command line tool with `inspect`, `preflight`,
  `auto`, `manifest`, `verify-report`, `migrate-report` and
  `schemas` commands. Metadata only: expression values are never
  read, data stays local, no network call, no telemetry.
- Checkpoint registry with four built-in contracts
  (`scgpt-blood`, `scgpt-human`, `geneformer-v1-10m`,
  `geneformer-v2-104m`), recording only verified fields.
- Performance evidence companion gate for saved probability
  artifacts, comparing a candidate with a baseline under a rule
  recorded before results were seen.
- Zero-dependency core package. h5ad, parquet, scientific and
  foundation-model stacks are optional extras with pinned
  requirements files for reproduction.
- Research record CB-001 to CB-027, including negative and flawed
  results kept and labelled, corrected reruns as separate
  experiments, preregistrations, and provenance documentation.
  Headline result: on AIDA donor-held-out evaluation, logistic
  regression (0.9793) beat frozen scGPT (0.9554) and Geneformer
  (0.9347) under the recorded allocation and limits.

No version tag or GitHub release exists yet, so this file has no
release links. Add them only when the tag and release are real.
