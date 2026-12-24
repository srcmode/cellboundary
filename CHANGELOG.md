# Changelog

All notable changes to CellBoundary are recorded here. The format
follows Keep a Changelog, and versions follow Semantic Versioning.
Entries describe what actually shipped. Planned work belongs in
issues and preregistrations, not here.

## [Unreleased]

### Fixed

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
  The CI and PyPI workflow files are not in this change yet. They
  still need to be added by the repository owner, so no CI matrix
  or PyPI publishing is claimed as shipped here.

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
