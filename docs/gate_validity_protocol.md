# Prospective gate-validity protocol

Status: preregistration-ready draft. Not yet registered, not yet run.
No pair has been sampled under this protocol, no verdict recorded
under it, and no outcome measured under it. Nothing in this document
claims that CellBoundary's gates are valid predictors. This is the
protocol that would test whether they are.

Companion files:

- `docs/gate_validity_pairs_template.json` — machine-readable
  registry template for recording a pair's verdict before its outcome.
- `scripts/gate_validity_registry.py` — stdlib-only validator for a
  registry file (required fields, verdict-before-outcome timestamps,
  overall/gate consistency, hash-only identifiers).

## 1. Question

When a saved single-cell AI artifact (embedding, classifier, or
bounded pipeline output) is reused on a new cohort, does the
CellBoundary Transfer Preflight verdict — overall PASS, FAIL, or
UNKNOWN, and the 13 underlying gates — prospectively predict
downstream transfer failure?

The 13 gates are: `manifest_completeness`, `cell_identity`,
`gene_vocabulary`, `input_scale`, `checkpoint`, `truncation`,
`label_compatibility`, `label_rejection`, `donor_leakage`,
`pretraining_overlap`, `batch_confounders`, `stability`,
`artifact_compatibility`. Overall disposition is FAIL if any gate
fails, UNKNOWN if any gate is unknown and none fails, and PASS only
if every gate passes, the checkpoint is COMPATIBLE, and evidence
integrity is VERIFIED. UNKNOWN means proof is missing; it is not a
soft pass, and in this protocol it is analysed as its own category,
never pooled with PASS or FAIL in the primary analysis.

## 2. Hypotheses

Primary hypothesis (H1): artifact–cohort pairs whose frozen overall
verdict is FAIL have a higher rate of material transfer failure
(Section 6) than pairs whose frozen verdict is PASS.

Null hypothesis (H0): the material-failure rate does not differ
between FAIL-verdict and PASS-verdict pairs; any observed difference
is consistent with chance at the prespecified alpha.

Secondary hypotheses, each tested only as specified in Section 8:

- H2: UNKNOWN-verdict pairs have a material-failure rate between, or
  indistinguishable from, the PASS and FAIL rates. No direction is
  assumed in advance; UNKNOWN is an evidence state, not a risk score.
- H3: continuous degradation (Section 6) is larger for FAIL than
  PASS pairs.
- H4 (exploratory, per gate): individual gate FAILs are associated
  with material failure in the direction the gate's rationale
  predicts. Per-gate results are hypothesis-generating unless they
  survive the multiple-comparison control in Section 8.

What this protocol does not test: whether foundation models are
better or worse than baselines in general; whether any single gate
threshold is optimal; clinical validity of any label; fine-tuning
outcomes (Section 11).

## 3. Unit of analysis

The unit is one **artifact–cohort pair**: one saved artifact, with a
recorded checkpoint contract and preprocessing provenance, evaluated
for one named operation (`direct_embedding_comparison`,
`saved_probability_reuse`, or `bounded_pipeline_comparison`) on one
new cohort that was not used to produce the artifact.

Rules:

- A pair is eligible only if a donor-held-out outcome can be
  measured on the new cohort (donor identifiers available to the
  outcome analyst under the privacy rules in Section 11) and a
  within-cohort reference performance can be measured on the same
  task and label definition.
- The same artifact may appear in several pairs with different
  cohorts, and the same cohort with several artifacts. Pairs are
  therefore not fully independent; Section 8 prespecifies a
  sensitivity analysis for this clustering rather than pretending
  independence.
- Planted-defect / synthetic pairs (for example the external
  validation kit scenarios) are **excluded** from all validity
  analyses. They test mechanics, not predictive validity. They may
  be recorded in a separate registry marked `stratum: "synthetic"`
  for methods development only.
- Pairs whose outcome was already inspected by anyone on the study
  team before the verdict freeze are ineligible for the primary
  analysis. This explicitly excludes reusing already-published
  CellBoundary experiment outcomes (CB-001 to CB-027) as validity
  evidence: their outcomes are known, so verdicts recorded now
  would not be prospective. They may motivate hypotheses; they
  cannot confirm them.

## 4. Sampling pairs

### 4.1 Stage 1: public cohorts and checkpoints

Goal: a sampling frame defined before outcomes are seen, so pairs
are not chosen because they are expected to confirm the gates.

1. Enumerate the frame first. Before any verdict is computed, list
   candidate public cohorts meeting prespecified eligibility
   criteria (human single-cell RNA-seq; donor identifiers present;
   cell-type labels with a recorded definition or ontology mapping;
   licence permitting this use; not used to train the artifact
   under test as far as public records show) and candidate saved
   artifacts/checkpoints with a recordable contract (initially the
   built-in contracts `scgpt-blood`, `scgpt-human`,
   `geneformer-v1-10m`, `geneformer-v2-104m`, extended only by
   amendment). Freeze the frame list and its hash in the registry.
2. Order candidate pairs deterministically by the lowercase hex
   SHA-256 of the UTF-8 bytes of frame hash, artifact identifier
   and cohort identifier joined by a single newline, with no
   trailing newline and identifiers exactly as frozen in the
   frame. Ties, which would require a hash collision, break by
   artifact then cohort identifier in byte order. Take
   pairs in that order within prespecified strata (checkpoint
   family; tissue: PBMC vs non-PBMC; operation). Deterministic
   hash ordering is not true random sampling from a population of
   all possible pairs — no such population is enumerable — but it
   removes per-pair author discretion after the frame is frozen.
3. PASS pairs will be rare if evidence packs are left as found,
   because missing provenance correctly yields UNKNOWN. To obtain
   PASS pairs without altering data, the first half of pairs in hash order within each stratum,
   rounded up, receives a **complete evidence pack**: the analyst assembles the
   missing provenance from source records (vocabulary file, label
   definitions, partition records, checkpoint hash) before the
   verdict is computed. Completing evidence is allowed; changing
   the artifact, cohort, labels, or thresholds to obtain a PASS is
   not. Whether a pair received evidence completion is recorded in
   the registry (`evidence_completion: true/false`) and examined
   as a covariate, because evidence-completed pairs may differ
   systematically from as-found pairs.
4. Exclusions after sampling are allowed only for prespecified
   technical reasons (licence withdrawal, donor identifiers absent
   on inspection, outcome not measurable), each logged with reason
   and timestamp before outcome measurement. Excluding a pair
   because its verdict or expected outcome is inconvenient is a
   protocol violation and must be reported as such.

Residual bias, stated honestly: the frame is author-enumerated, so
frame-construction bias remains even with hash ordering. Public
cohorts over-represent PBMC, healthy donors, and well-resourced
consortia. Checkpoint contracts are limited to families the author
has already studied. Stage 1 therefore estimates gate validity for
public, mostly-PBMC, frozen-artifact reuse — not for single-cell
transfer in general. Stage 2 exists to reduce, not eliminate, this.

### 4.2 Stage 2: external pairs

External pairs come from researchers reusing artifacts on cohorts
the author did not select, recruited through the external validation
kit and community channels. The external contributor (or the study
team, from a redacted report) records and freezes the verdict
**before** measuring or revealing the outcome, using the same
registry format. Contributors consent to the verdict and the
aggregate outcome being recorded; no raw data, donor identifiers,
gene lists, or label strings enter the registry (Section 11).

External pairs are analysed separately first, then pooled with
Stage 1 only in a prespecified sensitivity analysis, because their
sampling mechanism (self-selection by motivated users) differs.

### 4.3 Target numbers

Planning assumptions, not established facts: if PASS pairs fail
materially 10% of the time and FAIL pairs 50% of the time, roughly
18–20 pairs per verdict group give about 80% power for a two-sided
Fisher exact test at alpha 0.05. If the true rates are 10% vs 30%,
roughly 60+ per group would be needed, which is likely infeasible
in Stage 1. The protocol therefore targets:

- Stage 1: at least 40 eligible pairs total, aiming for at least
  15 PASS and 15 FAIL, with UNKNOWN pairs recorded as they occur.
- Stage 2: at least 20 external pairs before any pooled claim.

If PASS pairs cannot be obtained despite evidence completion, that
is itself a finding about the UNKNOWN rate (Section 7) and must be
reported, not worked around by relaxing PASS criteria.

## 5. Verdict freezing and blinding

For each pair, in this order:

1. Compute the preflight verdict from metadata and evidence packs
   only. The verdict analyst does not inspect outcome data,
   embeddings' downstream performance, or label–prediction
   agreement for the pair.
2. Record the verdict in the registry: overall disposition, all 13
   gate results, evidence-integrity status, checkpoint contract
   identifier, operation, stratum, evidence-completion flag,
   report hash (SHA-256 of the canonical report file), and
   `recorded_at` timestamp with timezone.
3. Freeze: compute the verdict freeze hash with
   `scripts/gate_validity_registry.py hash-verdict`, and commit the
   registry file to version control (or an equivalent timestamped,
   append-only store) before outcome measurement begins. The
   commit hash and freeze hash are recorded in the study log.
   Amending a frozen verdict creates a new registry version with
   the amendment reason; the original remains visible. Silent
   edits invalidate the pair for the primary analysis.
4. Measure the outcome (Section 6) with a frozen outcome script
   whose hash is recorded before first use. Where personnel allow,
   the outcome analyst is not the verdict analyst and does not see
   gate results until the outcome is recorded. Where the same
   person must do both (expected in Stage 1), this is declared per
   pair (`same_analyst: true`) and the freeze-then-measure order,
   plus the frozen outcome script, is the safeguard; residual
   bias from single-analyst pairs is a stated limitation.
5. Record the outcome with `measured_at` strictly after
   `recorded_at`. The registry validator rejects any pair whose
   outcome timestamp is not after its verdict timestamp.

## 6. Primary outcome

Task: cell-type annotation under the cohort's recorded label
definition, unless a pair's named operation prespecifies a different
task by amendment before its verdict freeze.

For each pair, compute donor-mean performance (unweighted mean over
donors of per-donor macro-F1; accuracy reported alongside):

- **Transfer performance**: the saved artifact applied to the new
  cohort as-is, evaluated on held-out donors of the new cohort
  (donors not used for any fitting, thresholding, or label mapping
  decisions for this pair).
- **Within-cohort reference performance**: the same task trained
  and evaluated within the new cohort under donor-held-out splits
  (for example logistic regression on the cohort's own features, or
  the artifact's representation with a probe trained on training
  donors only — the reference method is fixed per stratum by
  amendment before outcomes, not chosen per pair after seeing
  results).

**Degradation** = within-cohort reference donor-mean macro-F1
minus transfer donor-mean macro-F1. Positive degradation means
reuse lost performance relative to what the cohort itself supports.

**Material transfer failure** (primary binary outcome) =
degradation >= 0.05 (five macro-F1 points, donor-mean).

Justification and honesty about the threshold: 0.05 is a decision
threshold chosen for this protocol, not an established constant of
the field. It is set above the 0.01 materiality bound used in
CellBoundary's truncation work (CB-011), because a validity study
should count failures a practitioner would act on, not noise-level
differences; and below the donor-mean gaps observed between frozen
foundation-model probes and logistic baselines in CB-024-R1
(0.024–0.045 accuracy), so the study is not tuned to guarantee
either answer. Sensitivity analyses at 0.02 and 0.10 are
prespecified (Section 8). If conclusions flip across these
thresholds, that fragility is the result and must be reported as
such.

Pairs where the within-cohort reference itself is near chance are
flagged (`reference_near_chance: true` when reference donor-mean
macro-F1 is at most 1 divided by the number of classes plus 0.05) and excluded from the primary analysis, because degradation
is uninterpretable when there is nothing to lose. The count of such
pairs is reported.

## 7. Secondary outcomes

- **UNKNOWN rate**: proportion of pairs (and of gates) returning
  UNKNOWN, overall and by stratum and evidence-completion flag.
  This answers the usability question: a tool that mostly says
  UNKNOWN may be correct and still be routed around.
- **Per-gate predictive value**: for each gate, material-failure
  rate among pairs where that gate FAILs vs PASSes (UNKNOWN shown
  separately), with exact confidence intervals.
- **Calibration**: observed material-failure rate within each
  overall verdict category (PASS / UNKNOWN / FAIL), with exact
  intervals. The gates do not output probabilities, so calibration
  here means: does the ordinal verdict order the observed risk,
  and are PASS pairs actually low-risk in absolute terms?
- **Continuous degradation** distribution by verdict category.
- **Baseline comparison**: transfer performance vs a simple
  within-cohort baseline (logistic regression), reported
  descriptively. Beating or losing to a baseline is not the
  primary outcome; degradation relative to the cohort's own
  reference is.
- **Process outcomes**: time to assemble evidence pack, proportion
  of pairs needing evidence completion to reach any non-UNKNOWN
  verdict, exclusion count and reasons.

## 8. Analysis plan

Analysis population: all eligible pairs with a frozen verdict and a
measured outcome, analysed by frozen verdict regardless of later
amendments (amended pairs also shown in a sensitivity analysis).

Primary analysis (H1 vs H0):

- 2x2 table: verdict (FAIL vs PASS) by material failure (yes/no).
- Fisher's exact test, two-sided, alpha 0.05. Report the risk
  difference with a Newcombe score interval and each group's rate
  with a Clopper–Pearson exact interval. With small n, intervals
  will be wide; report them anyway and do not upgrade language
  beyond what they support.
- Sensitivity: Barnard's exact test; materiality thresholds 0.02
  and 0.10; Stage 1 and Stage 2 separately and pooled; excluding
  `same_analyst` pairs; excluding evidence-completed pairs.

Secondary analyses:

- UNKNOWN group rate with exact interval, compared descriptively
  and, if counts allow, by Fisher tests against PASS and FAIL with
  Holm correction across the secondary family.
- Continuous degradation: exact/permutation Mann–Whitney test
  (permutation with fixed seed, at least 100,000 permutations or
  exact enumeration if feasible) and Hodges–Lehmann median
  difference with interval.
- Per-gate analyses: 13 Fisher tests, Holm–Bonferroni controlled
  within the per-gate family; unadjusted p-values also shown and
  labelled exploratory. Gates with fewer than 5 FAIL or 5 PASS
  pairs are reported descriptively only — no test.
- Clustering sensitivity: because artifacts and cohorts repeat
  across pairs, repeat the primary comparison using one pair per
  artifact (first by hash order) and one per cohort, and report
  whether the direction and approximate magnitude survive. Formal
  mixed models are not prespecified: with the target n they would
  be over-parameterised and would manufacture precision.
- No interim efficacy looks. One blinded feasibility check after
  12 pairs may examine only aggregate UNKNOWN rate, exclusion
  rate, and evidence-completion burden — not failure rates by
  verdict — to decide whether sampling must be extended.

Missing outcomes: pairs with a frozen verdict but no measurable
outcome are counted and their verdict distribution reported. If
missingness differs by verdict, the primary result is flagged as
at risk of bias rather than adjusted away.

## 9. Falsification and recalibration rules

The gates, as a predictive instrument, are **not supported** if any
of the following holds in the primary analysis:

- The FAIL-vs-PASS risk difference is near zero or negative, or
  its interval includes zero with an upper bound below a
  practically useful effect (prespecified as +0.15 risk
  difference): verdicts do not separate risk enough to act on.
- PASS pairs fail materially at a rate whose exact interval lower
  bound exceeds 0.10: PASS is not safe enough to trust as
  "reuse is defensible", and PASS criteria must tighten or the
  claim must narrow.
- FAIL pairs succeed (no material failure) at a rate comparable to
  PASS pairs: FAIL is crying wolf, and the responsible gates or
  thresholds must be identified via per-gate analysis and
  recalibrated or downgraded to warnings.

Recalibration, if triggered, is a new versioned change: threshold
or gate-logic changes are proposed from Stage 1 data, frozen, and
then evaluated on **new** pairs (Stage 2 or a fresh Stage 1 frame),
never re-scored on the pairs that suggested the change and
reported as validation. Recalibration history is kept public,
including changes that made results worse.

A null or negative result is a publishable result under this
protocol. Suppressing it, or redefining the outcome after seeing
it, violates the protocol.

## 10. Stopping rules

- Stop sampling Stage 1 when 40 eligible pairs with outcomes are
  recorded, or when the frozen frame is exhausted, whichever comes
  first. Frame exhaustion before 15 PASS or 15 FAIL pairs is
  reported as a feasibility result, not remedied by hand-picking
  pairs outside the frame without an amendment.
- Stop and amend before continuing if: the blinded feasibility
  check finds UNKNOWN rate above 80% despite evidence completion
  (the study cannot answer its question as designed); outcome
  measurement proves impossible for more than one third of sampled
  pairs; or a privacy/licence problem is found in any pair.
- No stopping early for a promising or unpromising primary result.
  There are no interim efficacy analyses to stop on.
- External (Stage 2) recruitment stops at 20 pairs or 12 months
  after Stage 1 analysis, whichever first; shortfall is reported.

## 11. Data, privacy, and limitations

Privacy and data rules:

- The registry contains hashes and aggregate numbers only: no donor
  identifiers, cell identifiers, gene lists, label strings, file
  paths, or filenames. The validator rejects identity-bearing
  fields and path/email-like strings. Artifact and cohort are
  referenced by SHA-256 hash; the mapping from hash to source is
  kept outside the registry under the data licence terms.
- Verdict computation is metadata-only, consistent with
  CellBoundary's design: expression values are not read for the
  verdict. Outcome measurement necessarily uses expression data
  under each cohort's licence and governance; only aggregate
  donor-mean metrics enter the registry.
- External contributors submit redacted verdicts and aggregate
  outcomes; raw or donor-level data never leaves their environment
  for this study.

Limitations, stated in advance:

- **PBMC bias.** Public frames and the author's prior work are
  PBMC-heavy. Validity in PBMC does not establish validity in
  tissue, disease, or rare-cell settings.
- **Frozen vs fine-tuning.** This protocol tests reuse of saved,
  frozen artifacts. If most real reuse is fine-tuning, the gates
  may be valid for a shrinking slice of practice. A fine-tuning
  variant would need its own protocol and outcome definition.
- **Preprint dependence.** The cleanest donor-leakage and
  pretraining-overlap quantifications motivating some gates are
  2026 preprints. Gate rationales resting on them are provisional
  until peer review and replication.
- **Label truth.** Annotation labels are treated as the task
  definition, not as biological truth. Degradation measures
  agreement with the cohort's labelling process.
- **Single-analyst bias** in Stage 1, mitigated but not eliminated
  by freezing and frozen outcome scripts.
- **Threshold arbitrariness.** The 0.05 materiality threshold and
  several gate thresholds rest on judgement. Sensitivity analyses
  bound, but do not remove, this arbitrariness.
- **Non-independence** of pairs sharing artifacts or cohorts,
  addressed by sensitivity analyses rather than full modelling.

## 12. Amendments and reporting

Amendments are dated, versioned, and appended — never edited into
the original text silently. Each amendment states what changed,
why, and whether any verdicts or outcomes had been seen at the
time. The final report follows this protocol section by section,
reports every prespecified analysis (including null and
unflattering ones), and distinguishes confirmatory results
(Sections 2 and 8, primary) from exploratory ones (per-gate,
process outcomes).

Registration: before Stage 1 sampling, freeze this document's hash
in the registry header (`protocol_hash`) and record the
registration location and date. Until then, this draft makes no
confirmatory claim.
