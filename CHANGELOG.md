# Changelog

All notable changes to CellBoundary are recorded here. The format
follows Keep a Changelog, and versions follow Semantic Versioning.
Entries describe what actually shipped. Planned work belongs in
issues and preregistrations, not here.

## [Unreleased]

Version stays 0.1.0 with no tag and no release until the owner
cuts one. Everything below is unreleased. No PyPI package exists
and no CI matrix beyond one Ubuntu Python 3.12 job is active.
The workflow files in `docs/workflows/` are not in
`.github/workflows/` and claim nothing until the owner copies
them and a matrix run is green.

### Fixed

- Explain actions follow the missing fields in the report. After
  checkpoint vocabulary and config evidence is supplied and exact
  overlap is measured, the top actions no longer tell the user to
  supply that evidence again. They name the candidate gene
  vocabulary, preprocessing and label fields still missing.
- Checkpoint config reading recognises scGPT field names
  embsize, ntoken and max_seq_len, with nlayers, nheads, d_hid
  and n_bins recorded. A real scGPT args.json now compares
  against the contract instead of reading as no config supplied,
  and dimensionality can pass on the recorded embedding size.

### Added

- Pretraining overlap status no_pretraining records a model
  trained from scratch. There is no pretraining corpus to name,
  so the gate no longer forces a fabricated corpus identity. It
  still needs checked accessions covering the dataset, a donor
  comparison against an empty corpus with zero corpus donors and
  zero overlapping donors, and hashed evidence. Training donor
  overlap stays with the donor leakage gate. The builder and both
  manifest schemas accept the status.
- Inspect evidence binding no longer reads INVALID on a correct
  supplied checkpoint vocabulary and config. The vocabulary binds
  to the checkpoint contract rather than the candidate panel, so
  unmatched candidate genes are a coverage fact and not evidence
  contradicting a manifest. A config sequence length binds to the
  contract total sequence length rather than the gene token limit
  that excludes the CLS token, and scGPT config fields ntoken and
  embsize are recognised. In redacted mode set valued bindings
  are dropped because raw evidence values cannot match pseudonyms
  in the manifests. The real PBMC3k run against scGPT blood with
  the supplied vocabulary and config now records evidence
  integrity VERIFIED in redacted and plain mode, UNKNOWN overall
  with 1 PASS, 0 FAIL and 12 UNKNOWN gates, 1686 of 1838
  candidate genes matched and 152 unmatched. Gate validity
  remains unproven.
- Reference coverage for checkpoint_to_cohort is descriptive
  only. A checkpoint vocabulary is a dictionary, not an input
  panel, so a normal panel no longer fails for covering a small
  share of it. Candidate coverage, absolute matched gene count,
  namespace and a declared unmatched dropping policy govern,
  with candidate coverage at or above 0.90 and at least 1000
  matched genes able to pass, the 0.50 to 0.90 band UNKNOWN,
  and below 0.50 or no matched genes FAIL. The thresholds are
  operational judgement, not validated constants. An explicitly
  recorded min_reference_coverage_fraction is still honoured as
  a user requirement, and inspect sets none by default.
  cohort_to_cohort keeps both coverages governing. The real
  PBMC3k against scGPT blood run now ends UNKNOWN overall with
  1 PASS, 0 FAIL and 12 UNKNOWN gates, and the gene vocabulary
  gate is UNKNOWN on missing marker, expressed, panel
  provenance, panel selection scope and vocabulary version
  evidence rather than FAIL on reference coverage.
- The prepared wider CI workflow pointed its parquet job at a
  test module renamed in the plain wording pass, so that job
  would have failed on collection when first activated. It now
  names the current module, and a release readiness test checks
  every test name in the prepared workflow against the tree and
  requires the optional stack import assertions. Installation
  docs and the release checklist now separate declared, locally
  tested, CI-verified and unverified combinations, with the
  first green matrix run left blank until it exists. The wider
  workflow is still not active.
- Distribution tests no longer skip when the ambient setuptools
  predates the licence metadata floor. They build with the pinned
  setuptools and wheel from `requirements-dev.txt` in a throwaway
  environment, so the active CI job runs them.
- Redacted manifests and reports no longer carry supplied free
  text in fields that should hold known values, crafted reports
  cannot inject markup or terminal escapes into the markdown
  report, explain and verify output is safe for one terminal
  line, and malformed evidence references and deeply nested
  inputs fail closed with a plain message instead of a crash.
- A real evidence check on PBMC3k against scGPT blood is recorded
  in docs/pbmc3k_scgpt.md. Exact vocabulary overlap
  is 1,686 of 1,838 candidate genes. Donor, partition, label
  provenance, input scale, pretraining overlap and stability
  evidence were not found and stay UNKNOWN. Two semantic defects
  from that run are fixed. A known organism name stays comparable
  under redaction instead of tokenising into a false mismatch, and
  a legacy slash gene symbol in the real vocabulary no longer
  makes the checkpoint read incompatible.
- Inspect refuses column assignments that cannot carry the claimed
  role. One obs column cannot be donor, batch and partition at
  once, and a known per cell count column cannot be recorded as
  donor, label, batch or partition. Both patterns earned gate
  credit on a real cohort before this change.
- Explain groups missing fields by the source record that supplies
  them, largest first, in text, markdown and JSON. The field count
  is no longer presented as the job count.
- Inspect accepts a holder pseudonym key file of at least 32
  bytes. Redacted tokens then match across runs made with the same
  key. The key is never written to outputs and the record states
  that the bundle is cross run linkable. Without a key file tokens
  stay random per run.
- Evidence supplied in redacted mode can verify again. The file
  name is a token, so verification resolves it by the recorded
  digest among regular files at the top of the evidence directory
  the caller supplied, within a bounded scan. No matching digest
  caps integrity at UNVERIFIED with the reason stated.
- The PBMC3k sample report was regenerated from the checksum
  verified public file with the current engine. It now records 44
  candidate side missing fields. The shipped sample said 35.
- A gate validity preparation record freezes that real verdict and
  its report hash, and states the registration steps still owed.
  The protocol remains prepared, not registered, and gate validity
  remains unproven.
- The external evaluator package is complete on paper. A feedback
  template and matching issue template ask the nine questions the
  success criteria need, and the protocol now covers prerequisites,
  reading UNKNOWN, reproducing a run, limitations and contact.
  No tester has run it yet.
- The CI and publish workflow files now fail loudly when an
  optional stack is missing instead of passing on skips, use
  current action versions, and the publish build runs tests and
  checks the built files before any upload. Neither workflow is
  active. Draft 0.1.0 release notes state plainly that no
  release, tag or PyPI package exists yet.
- The experiment index links in the contributing guide and the
  documentation index now point at the repository copy. The
  archive is pruned from the source distribution, so the old
  relative links broke for a reader who unpacked it. A packaging
  test now checks that every relative link in a shipped markdown
  file resolves inside the source distribution.
- The source distribution now carries every document the README
  and the documentation index link to, including the provenance
  reconciliation, acceptance test report, research program,
  reproducibility audit, defect register, foundation model
  feasibility, CB-010 pretraining overlap and unseen cohort
  candidates pages. Before this, unpacking the sdist and
  following those links hit missing files. The experiment
  archive, preregistrations, literature notes and provenance
  records stay repository only, and the documentation index now
  says so plainly. A packaging test guards the list. This is
  release readiness only. No PyPI package or tagged release
  exists yet.
- Gate-validity protocol revision, still prepared and not
  registered, with no pair sampled and no outcome measured. The
  reference feature route is fixed as log1p normalisation, 2000
  highest variance genes and 50 principal components, recorded
  with feature and input hashes, and the outcome script fits the
  stated logistic objective with a vectorised numpy and scipy
  trainer that finishes realistic cohort sizes. It rejects
  non-finite values and partial clean donor flags. Stage 2
  external pairs live in their own capped registry section,
  outside the frame, quotas and primary analysis set. Registration
  fields now record venue, identifier, URL and the deposited
  bundle, all null until a real deposit happens. Dose bands mark
  incomplete severity records instead of calling them low, and
  the majority baseline label set pairing is named. The sdist
  now carries the outcome script, frame template and `.gitignore`
  so the shipped protocol and its tests run from an unpacked
  sdist. Citation metadata names an author and no release date,
  because no release exists, and package classifiers name only
  the CI-proven Python 3.12. Kit and tutorial install guidance
  detects a checkout instead of printing a current-directory
  install command to wheel users. The CI workflow in docs/workflows now
  installs the built wheel into a clean venv and runs the kit
  and tutorial outside the checkout. It is not active, and no
  CI matrix is claimed.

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
  commands. They live in the package, so a locally built wheel
  carries the commands and packaged schemas with no checkout. It
  does not carry the docs, sample report or audit page. The
  checkout scripts run the same code. This is release readiness.
  No wheel is published yet. The first run is now the real
  PBMC3k inspect and explain path in the README. The kit and the
  synthetic tutorial fixture are secondary mechanics checks, not
  the first run and not product proof.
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
  it as one grouped queue, not a second ranking. The immediate
  decision now also says when completing the three actions will
  not by itself approve reuse, names the reference side, third
  party and producer fields that are not fixable from the cohort
  file, and states whether PASS is reachable from the reader
  side alone. Default text explain is a compact queue with each
  missing field named once. Full rationale is behind verbose
  text, markdown and JSON.
- Prepared CI matrix and PyPI publish workflows at
  `docs/workflows/` for the owner to copy into
  `.github/workflows/`. They are not active, no CI matrix is
  claimed. No PyPI package has been published yet. The publish
  workflow is release only, OIDC, tag checked against the
  package version, build before publish. Owner setup is in
  the release checklist.
- Buyable reuse audit pilot at `docs/reuse_audit.md`, for one
  buyer, a client side scientist accepting a contested CRO
  deliverable. One artifact, one cohort, one operation, report,
  explain output and written disposition, 10 working days from
  complete inputs, fixed fee of 2,500 dollars as a first price. No
  customers, no revenue, no paid pilot yet.

- Operation specific gate semantics. `same_cells`,
  `checkpoint_to_cohort` and `cohort_to_cohort` replace one
  strict comparison for every use, so a genuinely new donor
  disjoint cohort with a subset panel can PASS on complete
  evidence. Legacy operation names keep their meaning.
- UNKNOWN waiver disposition records in `explain`. A JSON
  sidecar per gate with owner, requester, approver, waiver
  status, reason, decision date, expiry, artifact, cohort,
  operation and report, stated separately from the evidence
  owner. Owner, requester and approver must all differ and the
  scope must match the report, or the gate stays blocking. A
  waiver never turns UNKNOWN into PASS and never changes the
  exit code. The sidecar is not in the report schema, not
  hashed and not signed.
- `cellboundary explain report.json` (alias `remediation`) groups
  UNKNOWN gates by evidence category and names what is missing,
  why it is not inferred, the exact evidence input needed, and
  the next action. UNKNOWN stays blocking. The same section
  appears in Markdown reports with UNKNOWN gates.
- First run on a real cohort in the README. Light checkout,
  virtual environment, h5ad extra, exact PBMC3k download with
  checksum, inspect and explain ending UNKNOWN with exit 11. No
  time is claimed for it, because no external tester has timed
  it. The synthetic kit and tutorial fixture moved out of the
  first user path and are labelled secondary mechanics checks.
  The star prompt was removed.
- Real cohort run record at `docs/real_cohort_run.md`, with copy
  paste download, checksum, expected exit codes and expected
  immediate decision lines to compare against. Current inspect,
  preflight, explain and verify on the public PBMC3k file give
  UNKNOWN overall, one gate passing, none failing, twelve
  unknown. Verify-report on the unsigned report is
  CONSISTENT_UNAUTHENTICATED with exit 12. Supplying sourced
  label and genes per cell columns shrank the missing field
  list and did not move the verdict. Candidate side manifest
  completeness fields fell from 15 to 14 and candidate side
  label compatibility fields fell from 8 to 6.
  This is a real metadata run, not gate validation and not an
  external user result.
- External usability protocol. The centre is a real PBMC3k run
  and own cohort runs the project did not select. The eighteen
  planted kit scenarios are a secondary mechanics check only.
  They are not biological evidence, and no external tester
  report has been received yet.
- AnnData tutorial on a real cohort, the public PBMC3k file or
  the reader cohort. Without a cohort it runs a labelled
  synthetic mechanics fixture only. That fixture panel now holds
  2000 genes, so its recorded detected gene counts are possible
  inside the panel. The earlier 1500 detected genes in a 3 gene
  panel could not exist and has been fixed.
- Single receiving side audit offer at `docs/reuse_audit.md`,
  with private email first contact, signatory named in written
  terms before data moves, and payment and contracting route
  stated in those terms. No customers, no revenue, no paid
  pilot. The 2,500 dollar figure is a published first price.
- Gate validity protocol rebuilt. Degradation, optimism and
  documentation families are never pooled, power is exact
  Fisher, and the registry validator rejects mutated
  registries. Prepared, not registered, not run.
- Gate validity protocol tightened after review.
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
- Commercial positioning in the README and one buyer workflow
  at `docs/use_cases.md`, the receiving side CRO audit decision.
  The three synthetic producer examples with invented outcomes
  were removed. No customer, user, revenue or market claim is
  made. UNKNOWN is explained as the work queue with decision
  risk and resolution source per gate. UNKNOWN semantics are
  unchanged. Waiver records now require owner, requester and
  approver to all differ.
- Parquet range capped at `pyarrow>=14,<28` in the extra and the
  requirements file, matching the newest major verified
  locally. The dead `six` pin left the preflight requirements.
  Optional stack skew is now stated in the installation guide,
  including the two different torch routes. The source
  distribution now includes `configs/` and the real cohort run
  page.

### Fixed

- Random inputs. The CI summary script now
  applies the same strict report contract as explain and
  verify-report, so a tampered report no longer prints an all
  PASS gate table in CI. The real cohort run page now expects
  verify-report exit 12, CONSISTENT_UNAUTHENTICATED, for its
  unsigned report. A JSON checkpoint vocabulary saved without a
  .json name is rejected by content instead of matching nothing
  and failing the cohort. Invalid waiver disposition records are
  named in explain output instead of dropped in silence. A blank
  gene identifier produces a report with a FAIL gene vocabulary
  gate naming the blank entries, instead of no report at all.
  Directory and existing file path errors read in plain words,
  with no errno text or descriptor number. The kit validates the
  checkpoint name before running synthetic fixtures, so a bad
  name no longer prints a synthetic PASS summary first.
- Biology bounds. The joint harm budget now counts
  rejection coverage loss, marker and expressed coverage loss,
  batch association and prevalence movement beside the harm
  fractions, and caps PASS when the summed share of caps reaches
  the budget even if no three fractions cross the old trigger.
  Harm summed inside one label across truncation, stability and
  accepted error caps at UNKNOWN. A stability perturbation below
  a material magnitude, and a tolerance that is large against the
  recorded embedding scale, no longer carry PASS. The manifest
  builder records the median genes per cell basis, the batch by
  label by group table and donor comparison namespace, and hashes
  donor, batch and label breakdown keys with the same domains as
  the identity and vocabulary tables. Provenance and field
  identity strings are recognised by exact vocabulary, so a
  string that merely contains a recognised word, or negates it,
  stays UNKNOWN.
- Security. HDF5 metadata reads refuse
  virtual datasets, external storage datasets and non built in
  filters, and refuse scalar variable length strings whose length
  cannot be bounded before reading. Parquet metadata size checks
  fail closed. Supplied strings in a redacted manifest are
  tokenised in every free text field, with recognised enum values
  and schema field names kept so the gates can still judge them.
  Evidence must measure values the manifest records, provenance
  field sources that form a cycle are invalid, and a record with
  no claims does not verify. Waiver identities compare after
  normalisation, so spacing, zero width characters and confusable
  letters do not turn one person into two, and a waiver reason
  must state the reason in at least 20 characters.
- Security. HDF5 hard links are checked by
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
- Security. Geneformer dictionaries are hash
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
- Biology bounds. Materiality floors on recorded bounds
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

- Packaging licence metadata moved to the SPDX form
  (`license = "MIT"`) with setuptools 77 or newer, removing the
  deprecated table-style licence and licence classifier
  warnings. Empty gate details no longer print in report
  markdown. Classifiers now name only Python 3.12, the one
  version proven by CI today.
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
