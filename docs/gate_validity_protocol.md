# Prospective gate-validity protocol

Status: prepared, not registered, not run. No pair has been sampled
under this protocol, no verdict has been recorded under it, and no
outcome has been measured under it. Nothing in this document claims
that CellBoundary gates predict transfer failure. This is the design
that would test whether they do, family by family.

Companion files:

- `docs/gate_validity_pairs_template.json` is the synthetic registry
  template. Its hashes and dates are invented examples.
- `scripts/gate_validity_registry.py` is the stdlib-only validator.
  It enforces the fixed threshold, fixed metric, value ranges,
  minimum donors, exact field sets, family verdicts, and external
  freeze proof described below.

## 1. Question and gate families

When a saved single-cell AI artifact is reused on a new cohort, do
CellBoundary Transfer Preflight gate verdicts, frozen before the
outcome is measured, predict the harm each gate is meant to warn
about?

The 13 gates do not predict the same harm, and some predict harm in
opposite directions. Pooling them into one overall FAIL group and
testing that group for performance loss would mix performance loss,
optimistic bias, undefined comparisons, and paperwork mismatch. A
leakage FAIL can make transfer performance look better, not worse.
This protocol therefore splits the gates into three families in
advance and never pools opposite-signed families in one contrast.
The overall PASS, FAIL, or UNKNOWN disposition is still recorded for
reporting. It is not a primary analysis group.

Degradation family. A FAIL predicts lost performance on transfer.

- `gene_vocabulary`
- `input_scale`
- `truncation`
- `batch_confounders`
- `stability`
- `artifact_compatibility`
- `label_rejection`

Optimism family. A FAIL predicts transfer performance that looks
better than a clean evaluation would support, because evaluation
donors or pretraining data overlap the test cohort.

- `donor_leakage`
- `pretraining_overlap`

Documentation family. A FAIL predicts that the comparison cannot be
reproduced or cannot be defined from the frozen evidence. It makes
no signed performance prediction.

- `manifest_completeness`
- `cell_identity`
- `checkpoint`
- `label_compatibility`

A family verdict is FAIL if any gate in the family fails, UNKNOWN
if any gate in the family is unknown and none fails, and PASS only
if every gate in the family passes. A pair can be degradation PASS
and optimism FAIL at the same time. Family verdicts are recorded in
the registry and the validator recomputes them from the 13 gates.

Overall disposition is FAIL if any gate fails or the checkpoint is
INCOMPATIBLE. It is UNKNOWN if any gate is unknown, the checkpoint
compatibility is UNKNOWN, or evidence integrity is not VERIFIED,
with no FAIL condition present. It is PASS only if every gate
passes, the checkpoint is COMPATIBLE, and evidence integrity is
VERIFIED. UNKNOWN means proof is missing. It is not a soft pass and
it is never pooled with PASS or FAIL.

## 2. Hypotheses

Primary hypothesis H1, degradation family. Pairs with a frozen
degradation family FAIL have a higher material failure rate
(Section 6) than pairs with a frozen degradation family PASS, in
the degradation analysis population defined in Section 8. This is
the one governing confirmatory test.

Secondary hypothesis H2, optimism family. Pairs with a frozen
optimism family FAIL have a higher material optimism rate
(Section 6) than pairs with a frozen optimism family PASS.

Secondary hypothesis H3, documentation family. Pairs with a frozen
documentation family FAIL have a higher reproducibility failure
rate (Section 6) than pairs with a frozen documentation family
PASS.

The null for each hypothesis is no difference in the relevant rate
between the family FAIL and family PASS groups.

UNKNOWN rates are descriptive only. There is no hypothesis that
UNKNOWN sits between PASS and FAIL, because that statement could
not be wrong and would test nothing. Per-gate results are
exploratory. This protocol does not test whether foundation models
beat baselines in general, whether any gate threshold is optimal,
clinical validity of any label, or fine-tuning outcomes.

## 3. Unit of analysis

The unit is one artifact and cohort pair. That is one saved
artifact with a recorded checkpoint contract and preprocessing
provenance, evaluated for one named operation on one new cohort.
Operations are `direct_embedding_comparison`,
`saved_probability_reuse`, and `bounded_pipeline_comparison`. The
task is cell type annotation under the cohort label definition.

A pair is eligible only if all of the following hold before the
verdict is frozen. Donor identifiers are available to the outcome
analyst under the privacy rules in Section 11. At least 10 eligible
donors remain after the cell count rule in Section 6. The artifact
representation or saved probabilities needed for the transfer
evaluation are available. A within-cohort reference can be trained
under Section 6.

The same artifact may appear with different cohorts and the same
cohort with several artifacts, so pairs are not fully independent.
Sampling caps each cohort hash and each artifact hash at three
pairs in the registry. Checkpoint families will still repeat,
because few checkpoint contracts exist. Section 8 prespecifies
clustering sensitivity analyses and states their limits. Fisher
p values assume independent pairs and will be too small to an
unknown degree if clustering is strong. That limit stays attached
to any claim.

Planted-defect and synthetic pairs are excluded from all validity
analyses. They test mechanics, not predictive validity.

Pairs whose outcome was already inspected by anyone on the study
team before the verdict freeze are ineligible. This excludes
reusing CellBoundary experiment outcomes CB-001 to CB-027 as
validity evidence. Their outcomes are known. They may motivate
hypotheses. They cannot confirm them.

## 4. Sampling pairs

### 4.1 Frame and order

Enumerate the frame before any verdict is computed. List candidate
public cohorts meeting prespecified eligibility criteria and
candidate saved artifacts with a recordable contract. The initial
checkpoint contracts are `scgpt-blood`, `scgpt-human`,
`geneformer-v1-10m`, and `geneformer-v2-104m`, extended only by
amendment. Freeze the frame list, its size, and its hash in the
registry before sampling. The registry records `frame_hash`,
`frame_size`, and `frozen_at`.

Order candidate pairs by the lowercase hex SHA-256 of the UTF-8
bytes of frame hash, artifact identifier, and cohort identifier
joined by a single newline with no trailing newline. Identifiers
are exactly as frozen in the frame. Take pairs in that order
within prespecified strata. Strata are checkpoint family, tissue
recorded as PBMC, non-PBMC, or mixed or other, and operation. Each
sampled pair records its `hash_order_rank`, tissue, checkpoint
family, and operation, and the validator checks ranks are unique
and inside the frame size. Hash ordering removes per-pair author
discretion after the frame is frozen. It is not random sampling
from all possible pairs, because no such population is enumerable.

Before registration, an amendment or the registration record must
state the frame size and the number of pairs to be taken from each
stratum. Sampling does not start until those numbers exist. If a
stratum runs out, that shortfall is reported. Pairs are not moved
between strata after verdicts are seen.

### 4.2 Evidence completion for all pairs or none

Every sampled pair receives the same complete evidence attempt
before its verdict is computed. The analyst assembles missing
provenance from source records for every pair, using the same
checklist and the same stopping effort. Completing evidence is
allowed. Changing the artifact, cohort, labels, or thresholds to
obtain a PASS is not. If source records do not exist, the affected
gates stay UNKNOWN.

No pair is left as found while another pair is completed. The
earlier half-and-half design confounded verdict with documentation
effort, because PASS would have come almost entirely from the
completed half. The registry fixes `evidence_policy` to
`complete_all_pairs` and the validator rejects any pair with
`evidence_completion` set to false.

The as-found overall verdict, computed before completion, is
recorded as `as_found_overall` so the as-found UNKNOWN rate can
still be reported. The frozen verdict used in analysis is the
post-completion verdict. The UNKNOWN rate after completion
estimates usability under a complete evidence attempt. It does not
estimate what a user sees with as-found records. Both rates are
reported and neither is substituted for the other.

### 4.3 Exclusions

Exclusions after sampling are allowed only for prespecified
technical reasons. The registry exclusion object records a reason
from a fixed list, the exclusion time, and whether exclusion
happened before the verdict or after the verdict and before the
outcome. An excluded pair has no outcome. Excluding a pair because
its verdict or expected outcome is inconvenient is a protocol
violation and must be reported as such.

### 4.4 External pairs

External pairs come from researchers reusing artifacts on cohorts
the author did not select. The verdict is recorded and frozen
before the outcome is measured or revealed, in the same registry
format and under the same complete evidence rule. External pairs
are analysed separately first. Pooling with Stage 1 pairs is an
exploratory sensitivity analysis only, because external pairs are
self-selected and contributors know their verdict before deciding
whether to finish. The pooled number does not govern any claim.

### 4.5 Target numbers and power

Power below is exact enumeration of the two-sided Fisher exact
test at alpha 0.05 with equal group sizes. It is not a normal
approximation.

| Pairs per group | Power at 10% vs 50% | Power at 10% vs 30% |
| --- | --- | --- |
| 15 | 0.54 | 0.15 |
| 18 | 0.67 | 0.21 |
| 20 | 0.74 | 0.24 |
| 23 | 0.81 | 0.30 |
| 25 | 0.83 | 0.31 |
| 40 | 0.98 | 0.53 |
| 60 | over 0.99 | 0.73 |
| 70 | over 0.99 | 0.81 |

An earlier draft said 18 to 20 pairs per group gave about 80%
power at 10% versus 50%. That was wrong. Exact power at 20 per
group is 0.74, and 80% power needs 23 per group. At 10% versus
30%, 60 per group gives 0.73 power and about 70 per group is
needed for 0.81.

The 10% and 50% planning rates are assumptions used only to size
the study for a large effect. No pilot data estimate the material
failure rate by family verdict, because no real artifact pair has
yet earned a truthful PASS. The event rate will differ by
operation and is unknown before sampling. This study is therefore
powered only for a large separation of about 40 percentage points
in the degradation family. A smaller true separation will most
likely land in the inconclusive region in Section 9. That outcome
licenses no claim that the gates work and no claim that they do
not.

Stage 1 sampling continues until the degradation analysis
population contains 23 degradation FAIL pairs and 23 degradation
PASS pairs with measured outcomes, or the frozen frame is
exhausted, whichever comes first. Sampling does not stop at a
fixed total pair count while one group is short. If the frame is
exhausted first, the result is a feasibility finding and the
primary test is reported as underpowered with its exact interval.
UNKNOWN pairs, optimism family pairs, and documentation family
pairs are recorded as they occur. The optimism and documentation
contrasts use the same decision regions, but they support a
confirmatory claim only if their own groups also reach 23 pairs
each. Otherwise they are secondary estimates with exact intervals.

Residual bias, stated plainly. The frame is author-enumerated.
Public cohorts over-represent PBMC, healthy donors, and
well-resourced consortia. Checkpoint contracts are limited to
families already studied. Stage 1 estimates gate validity for
public, mostly PBMC, frozen-artifact reuse. It does not estimate
validity for single-cell transfer in general.

## 5. Verdict freezing and external proof

For each pair, in this order.

1. Record the as-found overall verdict.
2. Complete the evidence attempt, then compute the verdict from
   metadata and evidence packs only. The verdict analyst does not
   inspect outcome data or label and prediction agreement.
3. Record the verdict in the registry with all 13 gates, the three
   family verdicts, checkpoint compatibility, evidence integrity,
   report hash, and `recorded_at` with timezone.
4. Compute the freeze hash with
   `scripts/gate_validity_registry.py hash-verdict`. The freeze
   hash covers the protocol hash, frame hash, pair fields, and
   verdict fields.
5. Commit the registry to version control or an equivalent
   timestamped append-only store before outcome measurement. Record
   the external proof in `freeze_proof` with proof type, proof
   hash, and proof time. A git proof hash is the full commit hash.
   A timestamped store proof hash is a SHA-256 hash of the store
   receipt. The validator requires the proof time to be at or
   after `recorded_at` and strictly before the outcome
   `measured_at`. Self-asserted timestamps alone are not accepted
   as proof of prospectiveness, and future timestamps are rejected.
6. Measure the outcome with a frozen outcome script whose hash is
   recorded in the registry. Where personnel allow, the outcome
   analyst is not the verdict analyst. Where the same person does
   both, `same_analyst` is true for that pair.

Amending a frozen verdict creates a new registry version with an
amendment record. The original remains visible. Silent edits
invalidate the pair for the primary analysis. The registry
amendments list records each amendment identifier, time, summary
hash, and whether outcomes had been seen before the amendment.

Registration comes before sampling. The registry registration
object records status, registration type, registration time, and
registration proof hash. While status is
`prepared_not_registered`, the other registration fields are null
and the validator rejects any pair with a measured outcome. A
prepared protocol with outcomes recorded under it would not be
prospective, whatever the timestamps say. The protocol hash in the
registry must be the SHA-256 of this document as registered. The
validator rejects an all-zero protocol hash, and validating with
`--protocol docs/gate_validity_protocol.md` checks the registry
protocol hash against the document bytes.

## 6. Outcomes and exact metric definition

### 6.1 Donor-mean macro-F1, defined exactly

The metric is fixed as `donor_mean_macro_f1`. The validator
rejects any other metric string.

Eligible donors are donors with at least 50 cells in the cohort
after prespecified quality control. Donors below 50 cells are
removed before any outcome is computed, and the count removed is
reported in the study log. At least 10 eligible donors are
required. The registry records `n_donors` as the number of
eligible donors evaluated, `min_cells_per_donor` as the smallest
cell count among evaluated donors, and `n_classes` as the number
of classes in the frozen cohort label vocabulary. The validator
rejects fewer than 10 donors, a minimum below 50 cells, or fewer
than 2 classes.

Evaluation uses donor-grouped five-fold cross-validation. Each
eligible donor is a held-out test donor in exactly one fold. Fold
assignment is deterministic from the frozen outcome script and is
fixed before outcomes are seen. Transfer and reference are
evaluated on identical held-out donors. For every donor, both
methods produce a prediction for the same cells, so the comparison
is paired at donor level. The registry records
`paired_heldout_donors` as true and `n_folds` as 5, and the
validator rejects anything else.

For one donor and one method, macro-F1 is computed as follows. The
label set for that donor is the union of the true labels present
in that donor and the labels predicted for that donor by either
method. Using the union of both methods keeps the label set
identical for transfer and reference within a donor. For each
label in that set, F1 is 2TP divided by 2TP plus FP plus FN,
counted within that donor. A label in the union always has a
positive denominator, because it appears in truth, in a prediction,
or in both. A class absent from truth and from both predictions
is not in the set and does not enter the average. Per-donor
macro-F1 is the unweighted mean of F1 over the labels in the set.
Donor-mean macro-F1 is the unweighted mean of per-donor macro-F1
over all eligible donors. A donor with 50 cells and a donor with
5000 cells count equally. That is a deliberate choice, because the
donor is the unit that must generalise, and the minimum cell rule
limits the noise from very small donors.

The registry records this rule as
`label_set_rule: union_true_and_both_predictions_per_donor` and
the validator rejects any other value.

### 6.2 One reference estimand

The reference method is fixed for every pair and every stratum. It
is multinomial logistic regression trained within the cohort on
the cohort own features. The registry records
`reference_method: logistic_regression_cohort_features` and the
validator rejects any other value. A probe on the artifact
representation is a different estimand, because it holds the
representation fixed and measures head transfer only. Probe
references are not pooled into this protocol. If a probe study is
wanted, it needs its own protocol.

Reference training uses training donors only in each fold. Feature
selection, scaling, and any other fitted preprocessing are fitted
on training donors only and then applied to held-out donors.
Fitting preprocessing on all donors would leak held-out
information into the reference and shrink degradation. The exact
feature set, regularisation, and solver settings live in the
frozen outcome script, whose hash is recorded per pair. They are
fixed before the first outcome and changed only by amendment
before further outcomes are measured.

Transfer performance is the saved artifact applied as-is to the
same held-out donors. No fitting, thresholding, or label mapping
decision for a pair may use held-out donors. Any label mapping is
frozen before outcome measurement.

Degradation is reference donor-mean macro-F1 minus transfer
donor-mean macro-F1. Positive degradation means reuse lost
performance against what the cohort itself supports. Negative
degradation means transfer beat the within-cohort reference.

A donor bootstrap interval for degradation is recorded per pair as
`degradation_ci_low` and `degradation_ci_high`. Donors are
resampled with replacement, transfer and reference stay paired
within each resampled donor, and the interval is the percentile
interval from at least 10000 resamples with the seed fixed in the
outcome script. The interval is reported so a degradation of 0.051
from 10 donors is not presented as equal in precision to 0.051
from 47 donors. The primary test stays binary.

### 6.3 Material failure, material optimism, reproducibility failure

Material failure is degradation of at least 0.05. Material
optimism is degradation of at most minus 0.05, meaning transfer
beat the paired within-cohort reference by at least five points.
Material optimism is a signal outcome, not proof of leakage. A
genuinely strong artifact can beat a logistic reference. The
optimism hypothesis is that this happens more often when the
optimism family fails than when it passes.

Reproducibility failure is true when an independent rerun from the
frozen evidence pack alone fails to reproduce the overall verdict
and all 13 gate results exactly, or an evidence hash does not
match, or the label mapping or cell identity needed to define the
comparison cannot be established from the pack. This outcome is
partly definitional for documentation gates, because missing
documentation both causes the FAIL and makes rerun hard. It
measures reproducibility. It does not measure performance validity
and must not be quoted as if it did.

### 6.4 The 0.05 threshold

The materiality threshold is fixed at 0.05 in the validator. A
registry with any other threshold is rejected, so the threshold
cannot be moved after outcomes are seen by editing registry data.

0.05 is a decision threshold chosen for this protocol. It is not
an established constant of the field. It is the loss in donor-mean
macro-F1 at which a practitioner should stop and reconsider reuse
rather than proceed. It sits above the 0.01 materiality bound used
in CellBoundary truncation work CB-011, because a validity study
should count failures a practitioner would act on, not noise-level
differences.

An earlier draft justified 0.05 by saying it sat below the gaps in
CB-024-R1. That was arithmetically backwards and mixed metrics.
CB-024-R1 donor-mean accuracy gaps between frozen foundation model
probes and a logistic baseline were 0.024 and 0.045. Pooled
macro-F1 gaps in the same experiment were about 0.023 and 0.044,
which is a different estimand from donor-mean macro-F1. The 0.05
threshold sits above all four numbers. Read correctly, CB-024-R1
warns that a typical frozen model shortfall against a within-cohort
logistic reference may fall under 0.05, so material failures may
be rare in both groups and the binary outcome may have few events.
That warning is part of the design risk in Section 4.5. The
threshold is not tuned to guarantee either answer, and the
planning rates are not derived from CB-024-R1.

The threshold is absolute while headroom depends on the reference
level. A pair with reference macro-F1 of 0.98 has little room to
fall. A pair with reference of 0.60 has much more. Reference level
and class count are recorded per pair. A descriptive split by
reference level below 0.80 versus at least 0.80 is reported as
exploratory. It does not change the governing threshold.
Sensitivity thresholds at 0.02 and 0.10 are exploratory only. If
conclusions flip across thresholds, that fragility is reported.
The governing result is always the 0.05 result.

### 6.5 Near-chance references and missing outcomes

A majority baseline is computed per pair. In each fold it predicts
the most frequent training-donor class for every held-out cell,
and its donor-mean macro-F1 uses the same label set rule. The
registry records `majority_baseline_macro_f1`. A pair is flagged
`reference_near_chance` when reference donor-mean macro-F1 is at
most the majority baseline plus 0.05. The validator recomputes the
flag from the recorded numbers. A fixed 1 divided by classes rule
is not used, because chance macro-F1 depends on class prevalence.

Near-chance pairs are excluded from the degradation and optimism
populations, because degradation is uninterpretable when the
reference has nothing to lose. They stay in the documentation
population. Excluded and missing-outcome pairs are reported by
family verdict in the main results table, not in a footnote,
because exclusion decided from outcome data can bias the contrast
if it removes one group more than the other. A tipping point
sensitivity analysis is prespecified. Missing or excluded
degradation PASS pairs count as material failures and missing or
excluded degradation FAIL pairs count as successes, then the
reverse. If the decision region changes under either assignment,
the primary result is reported as fragile to missingness.

## 7. Secondary and descriptive outcomes

UNKNOWN rate has one denominator. It is the number of sampled
pairs with a frozen verdict that were not excluded before the
verdict, reported overall and per family. As-found and
post-completion rates are reported separately. Gate-level UNKNOWN
counts are clustered within pairs, because one missing manifest
can make several gates UNKNOWN at once. Gate-level rates are
descriptive and are not treated as 13 independent observations.

Calibration is reported per family. For each family verdict, the
observed rate of the family outcome is reported with a
Clopper-Pearson exact interval. Continuous degradation by
degradation family verdict is reported with its distribution.
Process outcomes are time to complete the evidence attempt,
exclusion count by reason, and the share of pairs whose verdict
changed after completion.

## 8. Analysis plan

Analysis populations are recorded per pair in
`analysis_populations` and recomputed by the validator.

- Degradation population. Not synthetic, not excluded, reference
  not near chance, degradation family PASS or FAIL, optimism
  family not FAIL, and neither `label_compatibility` nor
  `cell_identity` FAIL. Optimism FAIL pairs are kept out because
  leakage masks degradation. Label and cell identity FAIL pairs
  are kept out because the outcome comparison is not defined.
- Optimism population. Not synthetic, not excluded, reference not
  near chance, optimism family PASS or FAIL, degradation family
  not FAIL, and neither `label_compatibility` nor `cell_identity`
  FAIL. Degradation FAIL pairs are kept out because a real
  performance loss can mask optimism.
- Documentation population. Not synthetic, not excluded, and
  documentation family PASS or FAIL. Near-chance status does not
  remove a pair, because reproducibility does not depend on
  reference performance.

Pairs are analysed by frozen family verdict regardless of later
amendments. Amended pairs are also shown in a sensitivity analysis.

The governing primary analysis is one test. It is the two-sided
Fisher exact test at alpha 0.05 on material failure by degradation
family FAIL versus PASS in the degradation population, with the
risk difference and its Newcombe score interval, and each group
rate with a Clopper-Pearson exact interval. The decision regions
in Section 9 are applied to this analysis.

The secondary family contains exactly two tests. They are the
optimism contrast and the documentation contrast, each a two-sided
Fisher exact test with risk difference and Newcombe interval. Holm
correction is applied across these two tests. No other test is in
a confirmatory family.

Everything else is exploratory and labelled exploratory in the
report itself. That includes continuous degradation, per-gate
contrasts, sensitivity thresholds, Stage 2 pooling, excluding
same-analyst pairs, reference level splits, and clustering
sensitivities. Barnard test results are not reported beside Fisher
results, because reporting both invites quoting the smaller p
value. Per-gate contrasts compare gate FAIL pairs against overall
PASS pairs descriptively. Gate attribution needs more pairs than
this design has, and per-gate results are hypothesis-generating.

Clustering sensitivity repeats the primary comparison using one
pair per artifact and one pair per cohort, first by hash order,
and reports an intracluster sensitivity over a stated correlation
range. These analyses throw away data and cannot confirm
magnitude. If they disagree in direction with the primary result,
that disagreement is reported as a limit on the claim. It does not
replace the governing result after the fact.

There are no interim efficacy looks. One feasibility check after
12 sampled pairs may examine aggregate UNKNOWN rate, exclusion
rate, and evidence completion burden only. It may not examine
failure rates by verdict. It is a rough guardrail, not a decision
rule with controlled error rates.

## 9. Support, falsification, and inconclusive regions

Regions are defined on the risk difference, which is the family
FAIL outcome rate minus the family PASS outcome rate, with its
Newcombe 95% interval and the two-sided Fisher exact p value.
The same numeric regions apply to each family contrast. Reachable
examples at 23 pairs per group are given so each region is known
to be attainable at the target size before sampling starts.

Supported. Risk difference at least 0.30, Fisher p below 0.05, and
the PASS unsafe rule below not triggered. Example at 23 per group.
Two material failures in 23 degradation PASS pairs and nine in 23
degradation FAIL pairs give a risk difference of 0.30 and p of
about 0.035. The licensed claim is narrow. In this frame, under a
complete evidence attempt, degradation family FAIL pairs failed
materially at a rate at least 30 points higher than degradation
family PASS pairs, at the 0.05 threshold, for frozen-artifact
reuse of the kind sampled. Nothing broader is licensed.

Not supported. Any one of the following holds.

- The Newcombe interval upper bound is below 0.15. A practically
  useful separation is ruled out. Example at 23 per group. Zero
  failures in both groups give an interval of about minus 0.14 to
  plus 0.14, so this region is reachable at target size. At 15 per
  group it was not reachable even with zero failures in both
  groups, which is one reason the target moved to 23.
- The risk difference is at most 0 and the interval upper bound is
  below 0.30. There is no separation and a support-sized effect is
  ruled out. Example at 23 per group. Two failures in each group
  give a risk difference of 0 and an upper bound of about 0.19.
- The risk difference is at most minus 0.15. The separation runs
  in the wrong direction by a material amount.
- PASS is unsafe. The Clopper-Pearson lower bound for the family
  PASS outcome rate exceeds 0.10. At 23 PASS pairs this needs at
  least six material failures, an observed rate of 26%, whose
  lower bound is about 0.10. If this triggers while the supported
  criteria also hold, the report states both findings. Separation
  was observed and PASS is still not safe enough to trust. The
  overall claim is not supported until PASS criteria tighten or
  the claim narrows, and that change is evaluated on new pairs.

Inconclusive. Every other result. Example at 23 per group. Two
failures in PASS pairs and six in FAIL pairs give a risk
difference of about 0.17 with a wide interval. The licensed claim
is none. The report gives the rates, risk difference, interval,
and p value, and states that the design cannot distinguish a
useful effect from no effect at this size. An inconclusive result
is not evidence that the gates work and not evidence that they do
not. It is not narrated into either claim after the fact.

Recalibration, if triggered, is a new versioned change. Threshold
or gate logic changes are proposed from Stage 1 data, frozen, and
evaluated on new pairs. They are never rescored on the pairs that
suggested the change and reported as validation. A null,
inconclusive, or negative result is a publishable result under
this protocol. Suppressing it or redefining the outcome after
seeing it violates the protocol.

## 10. Stopping rules

Stage 1 sampling stops when the degradation population holds 23
degradation FAIL and 23 degradation PASS pairs with outcomes, or
when the frozen frame is exhausted. Frame exhaustion before target
is a feasibility result. It is not remedied by hand-picking pairs
outside the frame without an amendment made before further
verdicts are computed.

Sampling stops for amendment before continuing if the feasibility
check finds a post-completion UNKNOWN rate above 80%, outcome
measurement is impossible for more than one third of sampled
pairs, or a privacy or licence problem is found. There is no
stopping early for a promising or unpromising primary result.
External recruitment stops at 20 pairs or 12 months after Stage 1
analysis, whichever comes first. Shortfall is reported.

## 11. Data, privacy, and limitations

The registry holds hashes, enums, and aggregate numbers only. It
holds no donor identifiers, cell identifiers, gene lists, label
strings, file paths, or filenames. The validator rejects unknown
fields at every level, identity-bearing keys, and string values
that look like paths, emails, or free text. Artifact and cohort
are referenced by SHA-256 hash. The mapping from hash to source
stays outside the registry under the data licence terms.

Verdict computation is metadata-only. Expression values are not
read for the verdict. Outcome measurement uses expression data
under each cohort licence. Only aggregate donor-mean metrics enter
the registry. External contributors submit redacted verdicts and
aggregate outcomes. Raw and donor-level data never leave their
environment for this study.

Limitations, stated in advance.

- PBMC bias. Public frames are PBMC-heavy. Validity in PBMC does
  not establish validity in tissue, disease, or rare-cell settings.
- Frozen artifacts only. This protocol tests reuse of saved frozen
  artifacts. If most real reuse is fine-tuning, the gates may be
  valid for a shrinking slice of practice.
- One reference estimand. Degradation is measured against a
  within-cohort logistic reference. A different reference asks a
  different question and could give a different answer.
- Material optimism is a signal, not proof of leakage. Strong
  artifacts can beat the reference honestly.
- Documentation outcome is partly definitional, as stated in
  Section 6.3.
- Preprint dependence. Some gate rationales rest on 2026 preprints
  and stay provisional until peer review and replication.
- Label truth. Labels are the task definition, not biological
  truth. Degradation measures agreement with the cohort labelling
  process.
- Single-analyst bias in Stage 1, mitigated by freezing, external
  proof, and a frozen outcome script, not eliminated.
- Threshold arbitrariness. The 0.05 threshold rests on judgement.
  Exploratory thresholds bound that arbitrariness. They do not
  remove it.
- Non-independence of pairs sharing artifacts, cohorts, and
  checkpoint families. Caps and sensitivity analyses limit this.
  They do not remove it, and Fisher p values do not account for it.
- Complete evidence attempt. Results estimate validity after the
  same completion effort for every pair. They do not estimate
  validity under as-found documentation.

## 12. Registry fields the validator enforces

Root fields are schema version, protocol identifier, protocol
hash, materiality threshold fixed at 0.05, evidence policy fixed
to complete all pairs, registration object, frame object,
amendments list, and a non-empty pairs list. Unknown root fields
are rejected.

Pair fields are pair identifier, stratum, operation, task fixed to
cell type annotation, checkpoint contract identifier, checkpoint
family, tissue, artifact hash, cohort hash, hash order rank,
evidence completion fixed to true, as-found overall verdict,
same-analyst flag, exclusion object or null, verdict object, and
outcome object or null. Unknown pair fields are rejected, so an
exclusion cannot be hidden in an invented field.

Verdict fields are recorded time, overall disposition, evidence
integrity, checkpoint compatibility, the 13 gates, the three
family verdicts, report hash, freeze hash, and external freeze
proof. Unknown verdict fields are rejected.

Outcome fields are measured time, metric fixed to donor-mean
macro-F1, reference method fixed to the logistic reference, label
set rule fixed to the union rule, paired held-out donors fixed to
true, five folds, donor count at least 10, minimum cells per donor
at least 50, class count at least 2, reference performance,
transfer performance, degradation, degradation interval, material
failure flag, material optimism flag, majority baseline, near
chance flag, reproducibility failure flag, outcome script hash,
and analysis populations. Performance values must lie in range.
Reference and transfer performance and the majority baseline lie
between 0 and 1. Degradation and its interval lie between minus 1
and 1. Flags must match the recorded numbers. Unknown outcome
fields are rejected.

## 13. Amendments and reporting

Amendments are dated, versioned, and appended. They are never
edited into the original text silently. Each amendment states what
changed, why, and whether verdicts or outcomes had been seen. The
final report follows this protocol section by section, reports
every prespecified analysis including null and unflattering ones,
labels exploratory analyses as exploratory, and states which
decision region in Section 9 the primary result fell in and what
claim that region licenses.

Until registration is recorded in the registry and sampling starts
under it, this document is a prepared protocol only. It reports no
prospective result and supports no validity claim.
