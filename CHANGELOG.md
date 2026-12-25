# Changelog

All notable changes to CellBoundary are recorded here. The format
follows Keep a Changelog, and versions follow Semantic Versioning.
Entries describe what actually shipped. Planned work belongs in
issues and preregistrations, not here.

## [Unreleased]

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
