# Changelog

All notable changes to CellBoundary are recorded here. The format
follows Keep a Changelog, and versions follow Semantic Versioning.
Entries describe what actually shipped. Planned work belongs in
issues and preregistrations, not here.

## [Unreleased]

### Added

- Continuous integration matrix: standard-library-only core suites
  on Ubuntu and macOS across Python 3.11, 3.12 and 3.13 with no
  third-party installs, the full suite on the pinned scientific stack
  (Python 3.12, where the pins are proven together), and a parquet
  job that installs the `parquet` extra and runs the parquet
  privacy test so defect D15 can close on evidence instead of
  remaining UNKNOWN.
- PyPI Trusted Publishing workflow, triggered only when a GitHub
  Release is published, authenticated by OIDC with no stored token,
  and refusing to publish when the release tag does not match the
  package version.
- Release checklist covering version bump, tagging, PyPI pending
  publisher setup, and Bioconda and scverse listing prerequisites.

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

[Unreleased]: https://github.com/srcmode/cellboundary/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/srcmode/cellboundary/releases/tag/v0.1.0
