# Changelog

All notable changes to CellBoundary are recorded here. The format
follows Keep a Changelog, and versions follow Semantic Versioning.
Entries describe what actually shipped. Planned work belongs in
issues and preregistrations, not here.

## [Unreleased]

### Added

- `cellboundary kit` and `cellboundary tutorial` installed
  commands. The external validation kit and AnnData tutorial now
  live in the package, so a wheel install carries the whole first
  run with no checkout. The checkout scripts run the same code.
- UNKNOWN owners in `explain` and report markdown. Every missing
  field names who can supply it, you, the reference side holder,
  a third party, or the artifact producer, and whether it is
  fixable from your cohort file at all.
- Prepared CI matrix and PyPI publish workflows at
  `docs/prepared_workflows/` for the owner to copy into
  `.github/workflows/`. They are not active, no CI matrix is
  claimed, and no PyPI package has been published yet.
- Single receiving side audit offer at `docs/reuse_audit.md`.
  Proposed only. No customers, no published price.

- Operation specific gate semantics. `same_cells`,
  `checkpoint_to_cohort` and `cohort_to_cohort` replace one
  strict comparison for every use, so a genuinely new donor
  disjoint cohort with a subset panel can PASS on complete
  evidence. Legacy operation names keep their meaning.
- UNKNOWN disposition records in `explain`. Owner, waiver
  status, reason and expiry per gate. A waiver never turns
  UNKNOWN into PASS.
- Gate validity protocol rebuilt. Degradation, optimism and
  documentation families are never pooled, power is exact
  Fisher, and the registry validator rejects mutated
  registries. Prepared, not registered, not run.

### Fixed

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
  label flips above a prespecified bound.
- Gates check risk, not paperwork. Batch confounding by
  proportions, pretraining PASS needs structured corpus
  evidence, donor fit scope, label ontology and provenance,
  stability needs a named perturbation and bounded flips.
  Absent tractable fields stay UNKNOWN.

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
  the synthetic validation kit ending in the recorded 10/10 line.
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
  on every tutorial path.
- Packaging licence metadata moved to the SPDX form
  (`license = "MIT"`) with setuptools 77 or newer, removing the
  deprecated table-style licence and licence classifier warnings.

- Parquet export privacy, defect D15, verified locally on
  2026-12-25 with pyarrow 27.0.0 on Python 3.12.3. The test now
  also plants a sensitive unselected column name. GitHub CI
  parquet confirmation still waits on the owner adding the wider
  workflow file, so no CI matrix is claimed here.

### Added

- External validation kit and protocol. The ten planted scenarios
  are synthetic software fixtures with known expected outcomes.
  They check installation and gate behaviour only. They are not
  biological evidence, and no external tester has run the kit yet.
- AnnData tutorial. Without a user cohort it uses clearly labelled
  synthetic fixtures to show the mechanics. Synthetic output is
  not a cohort verdict and validates no scientific claim.
- Release checklist covering version bump, tagging, PyPI pending
  publisher setup, and Bioconda and scverse listing prerequisites.
  The wider CI workflow file still needs to be added by the
  repository owner, so no CI matrix is claimed as shipped here.
  The PyPI publish workflow is prepared locally for the owner to
  add, but no PyPI package has
  been published.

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
