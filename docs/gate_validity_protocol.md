# Prospective gate-validity protocol

Status: prepared, not registered, not run. No pair has been sampled
under this protocol, no verdict has been recorded under it, and no
outcome has been measured under it. Nothing in this document claims
that CellBoundary gates predict transfer failure. This is the design
that would test whether they do, family by family.

Companion files:

- `docs/gate_validity_pairs_template.json` is the synthetic registry
  template. Its hashes and dates are invented examples. It holds
  three synthetic pairs, including one synthetic overall PASS pair
  that shows the PASS stratum is constructible in the schema. It is
  not a real pair and no real artifact pair has earned a truthful
  overall PASS yet.
- `docs/gate_validity_frame_template.json` is the synthetic frame
  template that matches the registry template. It carries a
  synthetic notice inside the file and every entry identifier
  starts with synthetic. It shows the frame file format and the
  stratum quota arithmetic. It is not the study frame. Sampling
  cannot start until a real frame of candidate cohorts and
  artifacts replaces it and is frozen and registered.
- `scripts/gate_validity_outcome.py` is the executable outcome
  script. Section 6.2 states its routes and constants. It needs
  numpy and scipy for the vectorised reference trainer. Its SHA-256
  is recorded in the registry and every outcome must name that hash.
- `scripts/gate_validity_registry.py` is the stdlib-only validator.
  Validation requires the protocol document, the outcome script and
  the frame file, and checks the registry against all three. A
  registry that only agrees with itself is refused. Freeze proof
  hashes are format checked unless a git repository is supplied, in
  which case each git proof must name a real commit containing the
  pair freeze hash and reachable from a remote-tracking ref, so a
  local backdated commit does not pass. Registration identifiers
  and proof locators are pattern checked and recorded so a reader
  can check the public record. The validator cannot reach that
  record itself, and no validation result may be quoted as proof
  of registration. This protocol is prepared, not registered.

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

Primary hypothesis H1, degradation family. Pairs whose only FAILs
are in the degradation family, with optimism and documentation
families PASS, a compatible checkpoint and verified evidence, have
a higher material failure rate (Section 6) than clean overall PASS
pairs, in the degradation analysis population defined in Section 8.
This is the one governing confirmatory test. The PASS group is
overall PASS, not merely degradation family PASS. A pair with
optimism UNKNOWN, documentation FAIL or an incompatible checkpoint
is not in either primary group, because calling it PASS would claim
more than the instrument said.

Exploratory question E1, optimism family. Pairs with a frozen
optimism family FAIL have a higher material optimism rate than
pairs with a frozen optimism family PASS, where material optimism
is the clean contrast in Section 6.3. The estimand is the
undiluted difference between transfer performance on overlapping
donors and transfer performance on verified clean donors.
Beating the logistic reference is not the outcome. A weak leaked artifact can trail the reference and a
strong clean artifact can beat it, so that contrast measures
artifact strength against logistic strength with leakage as one
contributor among several. The clean contrast can still be
confounded by donor difficulty, because clean and overlapping
donors are different donors. E1 is therefore exploratory, reported
with exact intervals, and supports no confirmatory claim.

Exploratory question E2, documentation family. Pairs with a frozen
documentation family FAIL have a higher reproducibility failure
rate (Section 6.3) than pairs with a frozen documentation family
PASS, under a blinded rerun from the frozen evidence pack. The
outcome is partly definitional, because missing documentation both
causes the FAIL and makes the rerun hard. E2 is exploratory for
that reason and supports no confirmatory claim.

There is no Holm correction because there is one confirmatory
test. The two exploratory contrasts are labelled exploratory in
every report table. Quoting either as a confirmed finding would
break this protocol.

The null for H1 is no difference in material failure rate between
the primary groups.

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
analyst under the privacy rules in Section 11. At least 20 eligible
donors remain after the cell count rule in Section 6. The artifact
representation or saved probabilities needed for the transfer
evaluation are available. A within-cohort reference can be trained
under Section 6.

The same artifact may appear with different cohorts and the same
cohort with several artifacts, so pairs are not fully independent.
Sampling caps each cohort hash and each artifact hash at two pairs
in the registry, and the primary analysis set caps each checkpoint
contract at 6 pairs per group. Checkpoint families will still
repeat, because only four checkpoint contracts are named. The cap
matters. At the old cap of 12 pairs from one contract in one
group, cluster size 12 and intracluster correlation 0.3 give a
design effect of 4.3, and 23 pairs per group would carry the
information of about 5 independent pairs per group. At the cap of
6 the same correlation gives a design effect of 2.5 and about 9
independent pairs per group, which is still far below 23. A
cluster bootstrap over four contracts cannot rescue that. The
claim is therefore scoped to the checkpoint contracts sampled.
It is not a claim about checkpoint contracts in general, and
reaching 23 per group under a cap of 6 requires all four
contracts to contribute to each group. If one contract yields no
pair in a group, that group cannot fill and the result is a
feasibility finding under Section 4.5. Section 8 prespecifies
clustering sensitivity analyses over intracluster correlations
0, 0.1 and 0.3 and states their limits. Fisher p values assume
independent pairs and will be too small to an unknown degree if
clustering is strong. That limit stays attached to any claim.

Planted-defect and synthetic pairs are excluded from all validity
analyses. They test mechanics, not predictive validity.

Pairs whose outcome was already inspected by anyone on the study
team before the verdict freeze are ineligible. This excludes
reusing CellBoundary experiment outcomes CB-001 to CB-027 as
validity evidence. Their outcomes are known. They may motivate
hypotheses. They cannot confirm them.

## 4. Sampling pairs

### 4.1 Frame, quotas and order

Enumerate the frame before any verdict is computed. The frame is a
file listing every candidate pair. Each entry holds an artifact
identifier, a cohort identifier, one of the four checkpoint
contracts `scgpt-blood`, `scgpt-human`, `geneformer-v1-10m` and
`geneformer-v2-104m`, a tissue recorded as PBMC, non-PBMC, or mixed
or other, and one of the three operations in Section 3. No other
checkpoint contract and no other operation may enter a registry
pair. A new contract or operation enters by amendment before
further sampling. The frame file stays outside the registry because
it holds identifiers. The registry holds the frame hash, frame
size, freeze time and stratum quotas, and the validator recomputes
the hash and size from the frame file supplied at validation time.

Strata are the 18 combinations of checkpoint family, tissue and
operation. The registry states a quota for every stratum, including
strata with a zero quota. Each quota records how many pairs the
frame holds in that stratum and how many may be sampled. Sample
quotas sum to `max_sampled_pairs`, the prespecified cap on total
sampling in the sampling plan. A quota cannot exceed the pairs the
frame holds in its stratum. These numbers exist before registration
or sampling does not start. The synthetic frame template shows the
arithmetic with invented entries. It is not a frame anyone may
sample from.

Order candidate pairs by the lowercase hex SHA-256 of the UTF-8
bytes of frame hash, artifact identifier, and cohort identifier
joined by a single newline with no trailing newline. Identifiers
are exactly as frozen in the frame. Sampling walks that global
hash order and takes a pair while its stratum quota is unfilled.
Each sampled pair records its global `hash_order_rank` and its
`stratum_rank` within its stratum. The validator recomputes both
ranks from the frame file, checks that sampled stratum ranks are a
prefix with no skipped pair, and checks that the sampled set is
exactly the hash-order prefix under the quotas up to the last
sampled rank. Cherry-picked ranks and quietly skipped pairs fail
validation. Artifact and cohort hashes in the registry are the
SHA-256 of the word artifact or cohort, a newline, and the frame
identifier, and the validator checks them against the frame entry
at the recorded rank. Pair identifiers are sequential in sampling
order, so a dropped sampled pair leaves a visible gap.

Hash ordering removes per-pair author discretion after the frame is
frozen. It is not random sampling from all possible pairs, because
no such population is enumerable. If a stratum runs out, that
shortfall is reported. Pairs are not moved between strata after
verdicts are seen. Quotas protect the sampled mix. They cannot
protect the primary group mix when one verdict is rare, so the
primary report states the stratum, tissue, operation and contract
mix of each primary group beside the governing test. If one
stratum supplies more than half of one primary group and under a
quarter of the other, the report flags verdict and stratum as
confounded in this sample and the stratified sensitivity analysis
in Section 8 is reported with the primary result, not after it.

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
still be reported. Completion does not only add missing evidence
in effect. Source records can turn out worse than the as-found
record suggested, or better, and the engine has no monotonicity
property that protects a settled verdict. An as-found PASS can
become FAIL or UNKNOWN when completion finds an unresolved
mapping or a weak recorded bound. An as-found FAIL can move when
completion supplies the measurement basis that was missing.
Forbidding those flips would either reject honest completions or
teach analysts to complete evidence in ways that avoid flips,
which is the selection pressure this protocol exists to prevent.
Settled verdicts may therefore flip in any direction. Every flip
is recorded in `verdict_flip_direction`, for example
`pass_to_fail`, with null when the verdict did not move, and the
validator checks the recorded direction against the two verdicts.
The frozen verdict used in analysis is the post-completion
verdict. Flip counts by direction are reported as a process
outcome, and a sensitivity analysis repeats the primary contrast
grouped by as-found verdict. A high flip rate, or flips running
mostly one way, is reported as a limit on what the frozen verdict
means. The UNKNOWN rate after completion estimates usability
under a complete evidence attempt. It does not estimate what a
user sees with as-found records. Both rates are reported and
neither is substituted for the other.

### 4.3 Exclusions

Exclusions after sampling are allowed only for prespecified
technical reasons. The registry exclusion object records a reason
from a fixed list, the exclusion time, whether exclusion happened
before the verdict or after the verdict and before the outcome,
and an exclusion hash. A before-verdict exclusion is timestamped
before the verdict and at or after the frame freeze. An
after-verdict exclusion is timestamped after the verdict. The
validator checks both directions. An excluded pair has no outcome. Excluding a pair because
its verdict or expected outcome is inconvenient is a protocol
violation and must be reported as such.

### 4.4 External pairs, Stage 2

External pairs come from researchers reusing artifacts on cohorts
the author did not select. The verdict is recorded and frozen
before the outcome is measured or revealed, under the same
complete evidence rule and with the same verdict, freeze proof
and outcome fields as a Stage 1 pair. They are representable
without contaminating Stage 1 because they live in their own
registry section, `external_pairs`, with sequential `EXT-`
identifiers and stratum `external`. An external pair was never in
the frozen frame, so it carries no hash order rank, no stratum
rank, no stratum quota and no count against `max_sampled_pairs`
or the frame size. The validator rejects an external pair placed
in the Stage 1 pairs list, rejects a duplicate external artifact
and cohort pair, and caps Stage 2 at 20 pairs.

External pairs are in no Stage 1 analysis population. The
degradation, optimism and documentation population flags are
false for every external pair, the primary analysis set flag is
false with overflow reason `external_stage2`, and external FAIL
pairs do not enter the Stage 1 unmeasurable FAIL report. Their
own derived `external_stage2` population flag mirrors the
degradation eligibility rules, clean overall PASS or
degradation-only FAIL inside the eligible reference window, so
the separate Stage 2 analysis has derived membership. External
pairs are analysed separately first. Pooling with Stage 1 pairs
is an exploratory sensitivity analysis only, because external
pairs are self-selected and contributors know their verdict
before deciding whether to finish. The pooled number does not
govern any claim and never enters the governing Fisher test.

### 4.5 Target numbers, power and the analysis set

Power below is exact enumeration of the two-sided Fisher exact
test at alpha 0.05 with equal group sizes. The two-sided Fisher
test in this protocol is the probability-ordering definition.
Both margins are conditioned on, and the p value is the sum of
the hypergeometric probabilities of every table with those
margins whose probability is at most the probability of the
observed table. Doubling a one-sided p value is a different test
and is not used. The risk difference interval is Newcombe
method 10, the square-and-add combination of Wilson score
intervals with no continuity correction. Both variants are named
because each test has several standard definitions that give
different answers on the same table, and two analysts following
this protocol must reach the same decision region. The frozen
outcome script implements exactly these variants. Power is not a
normal approximation.

Fisher's exact test at 23 per group is conservative. Its
unconditional rejection rate under the null is at most about
0.026 across common event rates, roughly half the nominal alpha
of 0.05. That is the price of conditioning on the margins. The
power table reflects it honestly, but a reader comparing against
normal approximation power will think the study is larger than
it is. Barnard's test is not used, for the reason in Section 8.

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
failure rate by verdict, because no real artifact pair has yet
earned a truthful overall PASS. The clean PASS yield is unknown
and may be zero in a real frame. The event rate will differ by
operation and is unknown before sampling. This study is therefore
powered only for a large separation of about 40 percentage points
in the primary contrast. A smaller true separation will most
likely land in the inconclusive region in Section 9. The region
probabilities below are exact enumeration of the Section 9
decision regions at 23 pairs per group, including the PASS unsafe
rule. At rates of 20% against 50%, a separation of 30 points, the
result is supported with probability 0.420, not supported with
probability 0.307 and inconclusive with probability 0.274. Much
of the not-supported mass is the PASS unsafe rule firing, which
is the design working as intended at a 20% PASS failure rate. At
rates of 10% against 30%, a separation of 20 points, the
probabilities are supported 0.228, not supported 0.069 and
inconclusive 0.703. At rates of 20% against 40%, also a
separation of 20 points, they are supported 0.210, not supported
0.321 and inconclusive 0.470. A 20 point separation therefore
lands inconclusive about half to seven times in ten depending on
where the rates sit, and an inconclusive outcome licenses no
claim that the gates work and no claim that they do not.

Feasibility is not established by the power table, and this
protocol does not claim it is. Reaching 23 per group under the
cap of 6 pairs per checkpoint contract per group needs all four
checkpoint contracts contributing to each group. If one contract
yields no clean PASS pair, that group cannot fill. The frame must
therefore hold at least 12 entries for each contract, enough in
principle for 6 pairs in each group, and the validator rejects a
frame below that. That is a necessary condition, not a sufficient
one. The clean PASS yield is unknown and may be zero, since no
real pair has earned overall PASS yet. Fisher p values assume
independent pairs. At intracluster correlation 0.3 and cluster
size 6 the design effect is 2.5, so 23 pairs per group carry
about the information of 9 independent pairs per group, far
under the size the power table assumes. The sampling budget is
fixed in the registered sampling plan before sampling, with
`max_sampled_pairs` at most 200, so replacement sampling is not
open ended. If the yield projection in Section 8 shows a group
cannot fill inside that budget, the result is a feasibility
finding. That outcome is a result of this design, not a licence
to widen the claim, pool external pairs into the primary test,
or keep sampling past the cap.

Stage 1 sampling continues in hash order until the primary
analysis set holds 23 clean PASS pairs and 23 degradation-only
FAIL pairs with measured outcomes, or `max_sampled_pairs` is
reached, or the frozen frame and quotas are exhausted, whichever
comes first. The primary analysis set is the first 23 pairs per
group by global hash order among primary-eligible pairs with
outcomes, subject to at most 6 pairs per checkpoint contract per
group and at most two pairs per artifact or cohort hash. One group
will usually fill first. Pairs sampled after that while waiting
for the other group are recorded, reported in the flow table, and
labelled overflow with the reason group full, contract cap or
artifact and cohort cap. Overflow pairs do not enter the governing
Fisher test, so the equal group sizes behind the power table are
the sizes analysed. They enter only the exploratory all-pairs
sensitivity analysis. Discarding them silently would invite
selection, so the validator derives analysis set membership and
overflow reason for every outcome pair and rejects a registry that
asserts either one differently. UNKNOWN pairs, near-chance and
too-high reference exclusions, missing outcomes and pairs outside
the primary population are likewise recorded as they occur, counted
in the main flow table by verdict, and never capped away.

Replacement sampling has a selection problem that is capped and
reported, not left to the tipping point analysis alone. A
degradation-only FAIL pair whose artifact cannot support the
named operation, for example an artifact compatibility FAIL, may
have no measurable transfer outcome at all. Such a pair can never
enter the primary FAIL group, so continued sampling replaces it
with later pairs and the analysed FAIL group is selected toward
measurable failures. The count of unmeasurable FAIL pairs could
grow without bound while the analysed group stays at 23. The
registry therefore records an `unmeasurable_fail_report` with the
number of sampled primary FAIL pairs that either have an outcome
or were excluded as outcome not measurable, the unmeasurable
count, the unmeasurable rate and a primary result flag. The
validator recomputes all four from the pairs and rejects a
registry that asserts them differently. The rate and count are
reported beside the primary result with the same prominence. If
the unmeasurable rate exceeds 0.25 of sampled primary FAIL
pairs, the flag is `selected_inconclusive` and the primary result
is reported as selected and inconclusive whatever the measured
pairs show. No supported claim may be made from a FAIL group
that lost more than a quarter of its sampled pairs to
unmeasurability.

If the frame, quotas or sampling cap are exhausted before both
groups reach 23, the result is a feasibility finding. The primary
test is reported as underpowered with its exact interval, the
clean PASS yield is reported as a rate with an exact interval, and
no validity claim is made. The optimism and documentation
contrasts are exploratory at any size and use the same decision
regions only as a reporting scale.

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
   degradation gate severities with the recorded manifest
   quantities they are recomputed from, dose band, the verdict
   flip direction under evidence completion, report hash, and
   `recorded_at` with timezone.
4. Compute the freeze hash with
   `scripts/gate_validity_registry.py hash-verdict`. The freeze
   hash covers the protocol hash, frame hash, frame size, frame
   freeze time, stratum quotas, sampling plan, outcome script
   identity, pair fields including both ranks, and verdict fields.
   Editing the frame size, a quota or the outcome script after a
   verdict breaks every freeze hash in the registry.
5. Publish the frozen registry record before outcome measurement,
   in a public git remote or an equivalent public timestamped
   store. Record the external proof in `freeze_proof` with proof
   type, proof hash, proof time and `proof_locator`, the https
   address where a reader can check the public proof. A git proof
   hash is the full commit hash and its locator must end with that
   hash, so the locator names the commit and not a moving branch.
   A timestamped store proof hash is a SHA-256 hash of the store
   receipt and its locator is the public receipt address. The
   validator requires the proof time to be at or after
   `recorded_at` and strictly before the outcome `measured_at`,
   and future timestamps are rejected. Proof hashes are format
   checked only unless validation is run with `--git-repo`, in
   which case a git proof must name a commit that exists in that
   repository, contains the pair freeze hash, is reachable from a
   remote-tracking ref, and was committed within a day of the
   recorded proof time. A local commit with a backdated committer
   date does not pass that check. Push time itself is not recorded
   in git, so remote reachability proves the commit was public by
   validation time, not the hour it was pushed. The registration
   venue timestamp in the registration object is the governing
   public timestamp for the protocol bundle. Reports must say
   which check was run and must not describe format checking as
   proof of prospectiveness.
6. Measure the outcome with `scripts/gate_validity_outcome.py`.
   The registry records the script version, script hash and freeze
   time before registration, and each outcome records the same
   hash, the verdict freeze hash it belongs to, donor-level values
   without donor identifiers, and an outcome hash covering every
   outcome field. Editing an outcome value after measurement
   breaks the outcome hash. Exclusions carry an exclusion hash
   covering the exclusion and the frozen verdict for the same
   reason. Where personnel allow, the outcome analyst is not the
   verdict analyst. Where the same person does both,
   `same_analyst` is true for that pair.

Amending a frozen verdict creates a new registry version with an
amendment record. The original remains visible. Silent edits
invalidate the pair for the primary analysis. The registry
amendments list records each amendment identifier, time, summary
hash, whether outcomes had been seen before the amendment, and the
hash of the preceding amendment, so the list is append only.
Amendments are recorded in time order, after the frame freeze and
after registration. An amendment that claims no outcomes had been
seen while the registry holds an earlier measured outcome fails
validation.

Registration comes before sampling, and it is a registrable act
with a named venue, not a hash typed into a file. The venue is
OSF Registries, or an institutional repository that issues a
public identifier and timestamp for a deposited bundle. The
deposit is one bundle holding this protocol document, the frame
hash with frame size and stratum quotas, the sampling plan
including `max_sampled_pairs`, and the outcome script. The frame
file itself holds artifact and cohort identifiers, so it is not
deposited. Its hash is deposited, which commits the frame
without publishing identifiers, and the frame file is retained
privately and shown to auditors under the data licence terms.
The registry registration object records status, registration
type, registration time, registration proof hash,
`registration_identifier` as the DOI or https identifier the
venue issued, `registration_url` as the https address of the
public record, `deposit_bundle_hash` as the SHA-256 of the
deposited bundle, and `deposited_artifacts` as exactly the four
bundle contents named above. The validator pattern checks the
identifier and URL, checks the bundle contents list exactly, and
requires the frame freeze and outcome script freeze to be at or
before the registration time. While status is
`prepared_not_registered`, every other registration field is
null and the validator rejects any pair with a measured outcome.
That is the state of this protocol today. The fields exist so a
real deposit can be recorded and checked. Nothing has been
deposited, no identifier exists, and no sampling may start. A
prepared protocol with outcomes recorded under it would not be
prospective, whatever the timestamps say. The protocol hash in
the registry must be the SHA-256 of this document as registered.
Validation requires the protocol document, the outcome script and
the frame file, and checks all three hashes against the files
supplied. Registration itself is an external act. This document,
the templates and the validator do not register anything, and the
validator cannot reach the venue record to confirm it. Reports
must give the registration identifier and URL so a reader can.

## 6. Outcomes and exact metric definition

### 6.1 Donor-mean macro-F1, defined exactly

The metric is fixed as `donor_mean_macro_f1`. The validator
rejects any other metric string.

Eligible donors are donors with at least 50 cells in the cohort
after prespecified quality control. Donors below 50 cells are
removed before any outcome is computed, and the count removed is
recorded per pair. At least 20 eligible donors are required. Ten
donors leave degradation noise large against the 0.05 floor. With
a paired per-donor difference standard deviation of 0.10, ten
donors give a standard error near 0.032, so a pair with true
degradation 0.03 records material failure about a quarter of the
time. Twenty donors cut that standard error to about 0.022. The
registry records `n_donors`, `n_donors_removed_low_cells`,
`min_cells_per_donor`, `n_cells_total`, and `n_classes`, with
plausibility ceilings as well as floors. The validator rejects
fewer than 20 or more than 500 donors, a minimum below 50 cells,
or fewer than 2 or more than 100 classes. Donor-level reference,
transfer and majority values are recorded without donor
identifiers, one value per eligible donor. The validator
recomputes every reported mean and the bootstrap interval from
those values, so aggregates cannot be asserted independently of
the donor-level record.

Evaluation uses donor-grouped five-fold cross-validation. Each
eligible donor is a held-out test donor in exactly one fold. Donors
are ordered by the SHA-256 of the fixed fold seed string and donor
identifier joined by a newline, then dealt round robin into folds.
The outcome script fixes that rule. Transfer and reference are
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
counted within that donor. A label predicted only by the other
method has no true or predicted cells for this method, its
denominator is zero, and its F1 is defined as 0. That is what
makes the shared label set penalise both methods for a label
either one invents. A class absent from truth and from both predictions
is not in the set and does not enter the average. Per-donor
macro-F1 is the unweighted mean of F1 over the labels in the set.
Donor-mean macro-F1 is the unweighted mean of per-donor macro-F1
over all eligible donors. A donor with 50 cells and a donor with
5000 cells count equally. That is a deliberate choice, because the
donor is the unit that must generalise, and the minimum cell rule
limits the noise from very small donors.

Worked example, so the estimand is visible before registration.
One donor has true labels A, A, B. Transfer predicts A, B, B.
Reference predicts A, A, C. The label set is A, B and C, because C
is predicted once by the reference even though no cell truly is C.
Transfer F1 values are 0.67 for A, 0.67 for B and 0 for C, giving
per-donor macro-F1 of 0.44. Reference F1 values are 1 for A, 0 for
B and 0 for C, giving 0.33. A rare label predicted once by either
method enters the average for both. Per-donor label sets of
different sizes are averaged as if comparable. That is the defined
estimand. It is not the pooled macro-F1 most readers will assume.

The registry records this rule as
`label_set_rule: union_true_and_both_predictions_per_donor` and
the validator rejects any other value. The majority baseline in
Section 6.5 has its own named pairing. Its per-donor label set is
the union of the true labels and the majority prediction only.
Labels invented by transfer or reference do not enter the majority
label set, so they cannot penalise the baseline, lower it, and
make the near-chance exclusion less likely to fire. The registry
records `majority_label_set_rule:
union_true_and_majority_prediction_per_donor` and the validator
rejects any other value.

### 6.2 One reference estimand and the frozen outcome script

The reference method is fixed for every pair and every stratum. It
is multinomial logistic regression trained within the cohort on
one fixed feature route, named `log1p_hvg2000_pca50_v1`. The
registry records `reference_method:
logistic_regression_cohort_features`, the feature route, the
feature count, a hash of the feature column names, the embedding
dimension and embedding column name hash for the embedding route,
a hash of the exact outcome input CSV bytes, and the numpy and
scipy versions that fitted the reference. The validator rejects
any other route, count or feature names hash. A probe on the
artifact representation is a different estimand, because it holds
the representation fixed and measures head transfer only. Probe
references are not pooled into this protocol. If a probe study is
wanted, it needs its own protocol.

The feature route is exact, so two analysts on the same cohort
build the same features. Start from the cohort raw count matrix
for cells with a donor identifier and a label, remove donors with
fewer than 50 cells, and use the remaining eligible cells. No
further cell or gene filtering is allowed. Normalise each cell to
a total count of 10000, then take log1p. Rank genes by variance of
the normalised log values across eligible cells, descending, with
ties broken by gene identifier ascending, and keep the first 2000
genes. A cohort with fewer than 2000 genes cannot enter this
protocol. Centre each kept gene and scale it by its standard
deviation across eligible cells, clip scaled values to the range
minus 10 to 10, and compute the singular value decomposition of
the cell by gene matrix. The features are the first 50 principal
component scores, in columns `x_pc01` to `x_pc50`, with each
component sign flipped so its largest absolute loading is
positive, ties broken by the first gene in the kept gene order.
This unsupervised step uses no labels and no transfer predictions.
It is fitted on all eligible cells, including held-out donors,
and that transductive scope is part of the named estimand, stated
here so it cannot be chosen quietly per pair. Label-dependent
fitting, the logistic reference itself, uses training donors only
in each fold.

`scripts/gate_validity_outcome.py` is the outcome script. It takes
one row per cell with donor identifier, label, an optional
verified-clean donor flag, exactly the feature columns `x_pc01`
to `x_pc50`, and the transfer inputs for the operation. Any other
`x_` column set is invalid input. Raw counts, normalised
expression, a gene panel or a different number of components are
different estimands and cannot be substituted. Every numeric cell
must be finite. NaN and infinity in feature, embedding or
probability columns are invalid input, rejected before training,
never silently absorbed into a degraded reference. The
`donor_clean` column is either absent entirely, which makes the
clean contrast null, or present and complete for every row. A
partial column with blank flags is invalid input, because unknown
donors would dilute the overlap fraction and the script could emit
an outcome its own validator rejects. Standardisation of the 50
components uses training-donor mean and standard deviation only.
The reference is the minimiser of mean cross entropy plus 0.005
times the squared weight norm, an L2 coefficient of 0.01 in the
gradient, with no penalty on intercepts. It is fitted by L-BFGS-B
from zero weights, at most 200 iterations, function tolerance
1e-12 and projected gradient tolerance 1e-8, with numpy float64
matrix operations and the exact gradient. Defining the reference
as the minimiser of a stated objective keeps the estimand fixed
while finishing realistic cohort sizes. The earlier pure Python
full-batch gradient descent could not finish one fold of 2000
cells, 50 features and 10 classes in 60 seconds, so nobody would
have run Stage 1 with it, and swapping trainers after
registration would have changed the frozen script. Classes are
sorted label order and ties go to the sorted-first label.

Transfer routes are fixed per operation, because the route is part
of the estimand. For `saved_probability_reuse` and
`bounded_pipeline_comparison`, the script reads saved predictions,
or saved label probabilities taking the largest with ties broken
by sorted label. No fitting happens in the script for those
routes. For `direct_embedding_comparison`, something must turn
embeddings into label predictions, and the protocol names it. The
script L2-normalises each cell embedding, builds one centroid per
label from training donors only, and predicts the label whose
centroid has the largest cosine similarity, ties broken by sorted
label. A logistic probe head on the same embeddings would be a
different estimand and is not interchangeable with the centroid
route. No fitting, thresholding, or label mapping decision for a
pair may use held-out donors. Any label mapping is frozen before
outcome measurement.

Degradation is reference donor-mean macro-F1 minus transfer
donor-mean macro-F1. Positive degradation means reuse lost
performance against what the cohort itself supports. Negative
degradation means transfer beat the within-cohort reference. That
negative direction is recorded as transfer advantage and is
descriptive only.

A donor bootstrap interval for degradation is recorded per pair as
`degradation_ci_low` and `degradation_ci_high`. Donors are
resampled with replacement 10000 times with seed 20261225,
transfer and reference stay paired within each resampled donor,
and the percentile interval is expanded to include the point
estimate. The validator recomputes the interval from the recorded
donor-level values with the same algorithm and rejects an interval
that does not match, does not contain the estimate, or claims
precision the donor count cannot support. The primary test stays
binary. Pairs whose interval crosses the 0.05 threshold are
counted by primary group in the main report, because binary
classification at a noisy floor attenuates the risk difference. If
more than a third of primary pairs have intervals crossing the
threshold, the report states that classification noise is large
enough to weaken any supported claim.

### 6.3 Material failure, material optimism, reproducibility failure

Material failure is degradation of at least 0.05.

Material optimism is the clean contrast. The estimand is the
undiluted difference between transfer performance on overlapping
donors and transfer performance on verified clean donors, where a
clean donor is verified disjoint from every fit, pretraining and
selection scope that could leak into the artifact. Transfer
performance on all eligible donors minus transfer performance on
clean donors is not that estimand. It equals the overlap donor
fraction times the overlap-minus-clean difference. At an overlap
fraction of 0.1, a diluted gap of 0.05 would need an undiluted
difference of 0.50. At an overlap fraction of 0.25 it would need
0.20. Thresholding the diluted gap would mostly test how much
overlap there was, not how much leakage inflated performance.
The registry therefore records the diluted gap, the overlap
fraction, clean and overlapping transfer performance, and the
undiluted gap computed as the diluted gap divided by the overlap
fraction. Material optimism is an undiluted gap of at least 0.05.
The undiluted gap is estimable only with at least 10 clean
donors, at least 5 overlapping donors and an overlap fraction of
at least 0.20. Below that minimum the division amplifies
donor-difficulty noise past use, so the undiluted gap and
material optimism are null and the contrast is inconclusive for
that pair, while the diluted gap and overlap fraction are still
recorded. With fewer than 10 clean donors, or with no clean donor
records, the clean contrast fields are null and material
optimism is null, never false. Missing clean evidence is not a
negative result. The validator recomputes the diluted gap, the
overlapping transfer performance and the undiluted gap from the
recorded means and counts. Leakage inflates performance on
overlapping donors relative to clean donors. It does not
guarantee beating a logistic reference, so the earlier reference
contrast is retired as an outcome and kept only as descriptive
transfer advantage. The clean contrast still compares different
donors, so donor difficulty can move it without leakage and
leakage can hide inside an easy clean subset. That is why E1 is
exploratory.

Reproducibility failure is derived from a blinded rerun record,
not asserted as a bare boolean. An analyst who has not seen the
frozen verdict reruns the comparison from the frozen evidence pack
alone under a recorded procedure. The registry records the rerun
overall verdict, whether all 13 gate results matched, whether
evidence hashes matched, the rerun report hash and the procedure
hash. Reproducibility failure is true when the rerun overall
differs from the frozen overall, any gate differs, or an evidence
hash does not match. The validator derives the flag from those
fields. This outcome is partly definitional for documentation
gates, because missing documentation both causes the FAIL and
makes rerun hard. It measures reproducibility. It does not measure
performance validity and must not be quoted as if it did. That is
why E2 is exploratory.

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
fall. A pair with reference of 0.60 has much more, for reasons
unrelated to verdict. The primary population therefore also
requires a reference at or below 0.95, recorded as
`reference_too_high` when it exceeds that ceiling, and a reference
at least 0.10 above the majority baseline under Section 6.5. The
eligible reference window is where a five point loss can occur
without transfer collapsing to majority level and without the
ceiling deciding the answer. Reference level and class count are
recorded per pair. A descriptive split by reference level below
0.80 versus at least 0.80 is reported as exploratory. A
descriptive split by class count is reported beside it, in bands
of 2 to 4, 5 to 9, 10 to 19 and 20 or more classes. The class
split is needed because the 0.05 threshold means different things
at different class counts. Wiping out one label entirely costs
about 0.50 of macro-F1 with two classes, 0.10 with ten and 0.01
with a hundred, and the registry allows 2 to 100 classes. A
material failure in a two class task and a material failure in a
fifty class task are different biological events pooled into one
binary outcome. Both splits report counts and rates by primary
group with no test, and neither changes the governing
threshold. Sensitivity thresholds at 0.02 and
0.10 are exploratory only. If conclusions flip across thresholds,
that fragility is reported. The governing result is always the
0.05 result in the eligible reference window, with excluded pairs
counted by verdict in the main table.

### 6.5 Near-chance references, ceiling references and missing outcomes

A majority baseline is computed per pair. In each fold it predicts
the most frequent training-donor class for every held-out cell,
ties broken by sorted label, and its donor-mean macro-F1 uses the
majority pairing named in Section 6.1, the union of true labels
and the majority prediction only. Reference and transfer invented
labels do not enter that set. The registry records
`majority_baseline_macro_f1` and the donor-level majority values,
so the baseline cannot be asserted as zero to evade exclusion. A
pair is flagged `reference_near_chance` when reference donor-mean
macro-F1 is at most the majority baseline plus 0.10. The margin is
twice the materiality threshold, so a pair just above the floor
can record material failure while transfer stays above majority
level. A fixed 1 divided by classes rule is not used, because
chance macro-F1 depends on class prevalence. A pair is flagged
`reference_too_high` when the reference exceeds 0.95. The validator
recomputes both flags from the recorded numbers.

Near-chance and too-high pairs are excluded from the primary
population, because degradation is uninterpretable when the
reference has nothing to lose or almost no room to fall. They stay
in the documentation population. Excluded and missing-outcome
pairs are reported by family verdict in the main results table,
not in a footnote, because exclusion decided from outcome data can
bias the contrast if it removes one group more than the other. A
tipping point sensitivity analysis is part of the primary result,
reported beside the governing test rather than as an afterthought.
Missing or excluded clean PASS pairs count as material failures
and missing or excluded degradation-only FAIL pairs count as
successes, then the reverse. If the decision region changes under
either assignment, the primary result is reported as fragile to
missingness in the same sentence as the region. The unmeasurable
FAIL rate from Section 4.5 is reported in the same place. Above
0.25 the primary result is flagged selected and inconclusive,
and that flag overrides a supported region on the measured
pairs.

## 7. Exploratory and descriptive outcomes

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
exclusion count by reason, the share of pairs whose verdict
changed after completion, and the verdict flip counts by
direction, including settled PASS to FAIL and FAIL to PASS flips.
Flips are analysed, not treated as protocol violations. The
primary contrast is repeated grouped by as-found verdict as a
sensitivity analysis, and any strong asymmetry in flip direction
is stated beside the primary result.

## 8. Analysis plan

Analysis populations are recorded per pair in
`analysis_populations` and recomputed by the validator.

- Degradation population, the primary population. Not synthetic,
  not excluded, reference inside the eligible window, and either
  clean overall PASS or degradation family FAIL with optimism and
  documentation families PASS, checkpoint COMPATIBLE and evidence
  VERIFIED. Optimism UNKNOWN, documentation FAIL, manifest or
  checkpoint FAIL and checkpoint INCOMPATIBLE all keep a pair out
  of both primary groups. The PASS group is pairs the instrument
  approved outright. The FAIL group is pairs whose only problem is
  in the degradation family. The licensed claim in Section 9 is
  worded for exactly those groups.
- Optimism population, exploratory. Not synthetic, not excluded,
  optimism family PASS or FAIL, a measured clean contrast, neither
  `label_compatibility` nor `cell_identity` FAIL, and checkpoint
  COMPATIBLE. It does not condition on the degradation family,
  because transfer against clean transfer is not masked by a
  degradation loss. Conditioning on a correlated family verdict
  would select a subset whose contrast is not the frame contrast.
- Documentation population, exploratory. Not synthetic, not
  excluded, and documentation family PASS or FAIL. Near-chance
  status does not remove a pair, because reproducibility does not
  depend on reference performance.
- External Stage 2 population, separate. External pairs only, not
  excluded, reference inside the eligible window, and clean
  overall PASS or degradation-only FAIL. Every Stage 1 population
  flag is false for an external pair, and this flag is false for
  every Stage 1 pair. Pooling Stage 2 into Stage 1 is exploratory
  sensitivity analysis only and never governs a claim.

Excluding contaminated pairs from the primary population also
conditions on other family outcomes. If hard cohorts produce FAILs
in several families, the retained pairs are a selected subset and
the primary contrast is the clean contrast, not the frame
contrast. The direction of any remaining selection bias is unknown.
The flow table therefore reports how many sampled pairs each
exclusion removed, by family verdict, and an exploratory
sensitivity analysis repeats the contrast in the wider family
population that admits optimism UNKNOWN and documentation FAIL.
That sensitivity cannot upgrade or replace the governing result.

Degradation FAIL has a dose. The verdict records a severity in
(0, 1] for each failing degradation gate, 0 for each passing gate
and null for each unknown gate, plus a derived dose band.
Severity is not analyst judgement recorded after the verdict. For
each failing gate the verdict also records the manifest
quantities in the table below, in
`degradation_severity_inputs`, and the validator recomputes the
severity from them and rejects a severity that does not match.
Severity inputs are null for passing and unknown gates. A
fraction input may be null when the manifest does not record that
quantity, but at least one quantity behind the FAIL must be
recorded or the severity cannot be checked and validation fails.

| Gate | Recorded quantities | Severity |
| --- | --- | --- |
| `gene_vocabulary` | reference coverage fraction, marker coverage fraction, unresolved mapping fraction | Largest of one minus reference coverage, one minus marker coverage and the unresolved mapping fraction, over the quantities recorded |
| `input_scale` | scale mismatch, true or false | 1 when the documented scales mismatch. The defect is categorical |
| `truncation` | truncated fraction, label flip fraction, count mass lost fraction, marker genes lost fraction | Largest recorded fraction |
| `batch_confounders` | Cramer's V, maximum group exclusivity share | Larger recorded value, capped at 1 |
| `stability` | label flip rate, minimum cosine | Larger of the flip rate and one minus the minimum cosine, over the quantities recorded. Missing replicate evidence is UNKNOWN, not a dose |
| `artifact_compatibility` | operation supported, true or false | 1 when the recorded artifact kind or shape cannot support the named operation. The defect is categorical, and its missing outcome is handled by the unmeasurable FAIL report and the tipping point analysis |
| `label_rejection` | rejection supported, true or false, accepted error rate, coverage fraction | 1 when no rejection path is supported. Otherwise the larger of the accepted error rate and one minus the coverage fraction, over the quantities recorded |

Severity is the maximum over recorded quantities, so a quantity
the manifest does not record can only hide a larger dose. A
recorded severity from partial quantities is a lower bound, not
the dose. Dose bands are single gate low below 0.5, single gate
high at 0.5 or more, single gate incomplete dose, and multi gate
for two or more failing degradation gates. Single gate low is
only available when every quantity behind the failing gate is
recorded. A single failing gate with a recorded severity below
0.5 and any quantity missing is banded `single_gate_incomplete_dose`,
never low, so omission cannot understate the band. A recorded
severity at or above 0.5 stays high even with quantities missing,
because omission can only raise the true dose. Categorical
defects are complete from their boolean alone. Per-gate and dose
reporting carries the incomplete dose count beside any dose
table, and a dose trend that ignores incomplete doses is not
reported as a finding. The primary test pools
degradation FAIL pairs across bands, because the design cannot
power band-level tests. Material failure rates by dose band and by
failing gate are reported descriptively, and a dose trend is
exploratory. A pooled result credits or blames all seven gates for
the behaviour of whichever is common, so no per-gate claim is
licensed. Per-gate rates are shown only for gates with at least
five FAIL pairs in the primary FAIL group. Below that, counts are
shown without rates.

Pairs are analysed by frozen verdict regardless of later
amendments. Amended pairs are also shown in a sensitivity analysis.

The governing primary analysis is one test. It is the two-sided
Fisher exact test, probability-ordering definition, at alpha 0.05
on material failure by degradation-only FAIL versus clean PASS in
the primary analysis set of Section 4.5, with the risk difference
and its Newcombe method 10 interval, and each group rate with a
Clopper-Pearson exact interval. The decision regions in Section 9
are applied to this analysis. The tipping point analysis, the
interval-crossing count, the unmeasurable FAIL count and rate,
the verdict flip counts by direction, and the descriptive splits
by reference level and by class count band are reported with it.
The claim is scoped to the checkpoint contracts sampled, under
the cap of 6 pairs per contract per group.

The optimism and documentation contrasts are exploratory. Each is
reported as a two-sided Fisher exact test, probability-ordering
definition, with risk difference and Newcombe method 10 interval,
labelled exploratory wherever it appears. Pairs whose undiluted
clean contrast is not estimable under Section 6.3 are counted and
reported as inconclusive for the optimism contrast. They are not
counted as no optimism. No Holm correction is applied because
neither contrast is in a confirmatory family, and neither may be
quoted as confirmed.

Everything else is exploratory and labelled exploratory in the
report itself. That includes continuous degradation, dose bands,
per-gate contrasts, sensitivity thresholds, the wider family
population, overflow pairs, Stage 2 pooling, excluding same-analyst
pairs, reference level splits, class count splits, as-found
verdict grouping, and clustering sensitivities.
Barnard test results are not reported beside Fisher results,
because reporting both invites quoting the smaller p value.

Clustering sensitivity repeats the primary comparison using one
pair per artifact and one pair per cohort, first by hash order,
and reports a cluster bootstrap resampling checkpoint contracts,
artifacts and cohorts, with design effects stated at intracluster
correlations 0, 0.1 and 0.3. These analyses throw away data and
cannot confirm magnitude. If they disagree in direction with the
primary result, that disagreement is reported as a limit on the
claim. It does not replace the governing result after the fact.

There are no interim efficacy looks. Feasibility checks after 12
sampled pairs and every 24 sampled pairs after that may examine
aggregate UNKNOWN rate, exclusion rate, unmeasurable FAIL rate,
verdict flip counts by direction, evidence completion burden,
clean PASS yield and degradation-only FAIL yield. They may
not examine failure rates by verdict. The yield check projects
whether the target is reachable. At each check, the projected
pairs needed for 23 clean PASS pairs is 23 divided by the observed
clean PASS rate among sampled pairs with verdicts, with the same
projection for the FAIL group, each with an exact interval on the
rate. If the lower projection bound already exceeds the remaining
sampling cap or the remaining quota in strata that can yield the
group, sampling stops for amendment and the shortfall is reported
as a feasibility finding before the frame is burned. If no clean
PASS pair has appeared in the first 24 sampled pairs, the
projection is reported as unbounded at the observed rate and the
amendment decision is taken then, not after the cap is spent.

## 9. Support, falsification, and inconclusive regions

Regions are defined on the risk difference, which is the family
FAIL outcome rate minus the family PASS outcome rate, with its
Newcombe method 10 95% interval and the two-sided Fisher exact
p value under the probability-ordering definition. For the
primary contrast, an unmeasurable FAIL rate above 0.25 overrides
every region below. The result is reported as selected and
inconclusive, because the analysed FAIL group no longer
represents the sampled FAIL pairs.
The same numeric regions apply to each family contrast. Reachable
examples at 23 pairs per group are given so each region is known
to be attainable at the target size before sampling starts.

Supported. Risk difference at least 0.30, Fisher p below 0.05, and
the PASS unsafe rule below not triggered. Example at 23 per group.
Two material failures in 23 clean PASS pairs and nine in 23
degradation-only FAIL pairs give a risk difference of 0.30 and p
of about 0.035. The licensed claim is narrow. In this frame, under
a complete evidence attempt, pairs whose only FAILs were in the
degradation family failed materially at a rate at least 30 points
higher than clean overall PASS pairs, at the 0.05 threshold, in
the eligible reference window, for frozen-artifact reuse of the
kind sampled and for the checkpoint contracts sampled. It is not
a claim about other checkpoint contracts. Nothing broader is
licensed. In particular, no claim
is licensed about any single gate, about pairs with contamination
from other families, or about the optimism and documentation
families.

Not supported. Any one of the following holds.

- The Newcombe method 10 interval upper bound is below 0.15. A practically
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
- PASS is unsafe. The Clopper-Pearson lower bound for the clean
  PASS material failure rate exceeds 0.10. At 23 PASS pairs this
  needs at least six material failures, an observed rate of 26%,
  whose lower bound is about 0.10. The rule is weak and the report
  must say so. If the true clean PASS failure rate is 20%, double
  the planning rate, the rule fires only about 31% of the time at
  23 pairs. PASS can be unsafe and the rule usually stays silent.
  A silent rule is not evidence that PASS is safe. If this
  triggers while the supported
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

Stage 1 sampling stops when the primary analysis set holds 23
clean PASS and 23 degradation-only FAIL pairs with outcomes, when
`max_sampled_pairs` is reached, or when the frozen frame and
stratum quotas are exhausted. Overflow pairs sampled while one
group was already full are already recorded under Section 4.5 and
do not extend sampling. Exhaustion before target is a feasibility
result with the clean PASS yield stated. It is not remedied by
hand-picking pairs outside the frame without an amendment made
before further verdicts are computed.

Sampling stops for amendment before continuing if a feasibility
check finds a post-completion UNKNOWN rate above 80%, outcome
measurement is impossible for more than one third of sampled
pairs, the yield projection in Section 8 shows a primary group
cannot reach 23 inside the remaining cap and quotas, or a privacy
or licence problem is found. There is no stopping early for a
promising or unpromising primary result. External recruitment
stops at 20 pairs or 12 months after Stage 1 analysis, whichever
comes first. The validator enforces the 20 pair cap on the
`external_pairs` section. Shortfall is reported.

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
- Material optimism is the undiluted clean contrast, and clean
  and overlapping donors are different donors. Donor difficulty
  can move the gap without leakage, and dividing by the overlap
  fraction amplifies that noise, which is why small overlap is
  inconclusive rather than estimated. The optimism contrast is
  exploratory.
- The 0.05 materiality threshold pools tasks with 2 to 100
  classes, where losing one label costs very different amounts
  of macro-F1. The class count split beside the reference level
  split keeps that visible. It does not remove it.
- Replacement sampling selects the analysed FAIL group toward
  measurable failures. The unmeasurable FAIL rate is reported
  beside the primary result, and above 0.25 the result is
  selected and inconclusive. Below that bound some selection
  remains.
- Documentation outcome is partly definitional, as stated in
  Section 6.3. The documentation contrast is exploratory.
- Clean PASS may not exist in the frame at usable yield. No real
  pair has earned overall PASS yet. The yield projection can stop
  the study as a feasibility finding, and that is a result, not a
  failure to report.
- Degradation FAIL pools seven gates at recorded doses. A pooled
  result does not show which gate carries the signal.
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
  checkpoint contracts. The contract cap is 6 pairs per group,
  and the claim is scoped to the contracts sampled. At cluster
  size 12 and intracluster correlation 0.3 the design effect
  would be 4.3. Caps and sensitivity analyses limit this. They
  do not remove it, Fisher p values do not account for it,
  and power does not survive strong clustering.
- Proof hashes are format checked unless git proof verification
  is run against a supplied repository, where the proof commit
  must be reachable from a remote-tracking ref. Push time is not
  in git. Registration identifier, URL and deposit bundle are
  pattern and contents checked, and the venue record itself is
  checked by a reader, not by the validator. Validation is
  consistency and provenance against supplied files, not proof of
  registration. This protocol is not registered yet.
- Dose severity from partial manifest quantities is a lower
  bound. Incomplete single gate doses are banded as incomplete,
  never low, and the incomplete count is reported with dose
  tables. Omission can still hide how large a dose really was.
- The reference feature route fits unsupervised PCA on all
  eligible cells without labels. A different feature route is a
  different estimand, and results do not transfer to raw count,
  gene panel or probe references.
- Complete evidence attempt. Results estimate validity after the
  same completion effort for every pair. They do not estimate
  validity under as-found documentation.

## 12. Registry fields the validator enforces

Root fields are schema version, protocol identifier, protocol
hash, materiality threshold fixed at 0.05, evidence policy fixed
to complete all pairs, registration object with venue type,
identifier, URL, deposit bundle hash and deposited artifacts,
frame object with stratum quotas for all 18 strata, sampling plan
with the target, sampling cap at most 200 and caps including the
contract cap of 6 per group, outcome script object with version,
hash and freeze time, amendments list with a hash chain, the
unmeasurable FAIL report recomputed from the Stage 1 pairs, a
non-empty Stage 1 pairs list, and an `external_pairs` list capped
at 20, empty until Stage 2. Unknown root fields are rejected.
Duplicate JSON keys are rejected at load, so a repeated threshold
cannot hide behind the last value.

Stage 1 pair fields are sequential pair identifier, stratum
public or synthetic, operation from the three named operations,
task fixed to cell type annotation, checkpoint contract from the
four named contracts, checkpoint family, tissue, artifact hash,
cohort hash, global hash order rank, stratum rank, evidence
completion fixed to true, as-found overall verdict, verdict flip
direction under evidence completion or null, same-analyst flag,
exclusion object or null, verdict object, and outcome object or
null. External pair fields are the same except stratum is
external, the identifier is sequential in the `EXT-` series, and
there are no rank fields at all. Unknown pair fields are
rejected, so an exclusion cannot be hidden in an invented field
and an external pair cannot smuggle in a frame rank.

Verdict fields are recorded time, overall disposition, evidence
integrity, checkpoint compatibility, the 13 gates, the three
family verdicts, degradation severities, the recorded manifest
quantities each failing severity is recomputed from, dose band
including the incomplete dose band, report hash, freeze hash, and
external freeze proof with its public locator. Unknown verdict
fields are rejected.

Outcome fields are measured time, metric fixed to donor-mean
macro-F1, reference method fixed to the logistic reference,
reference feature route, count and column names hash fixed to the
Section 6.2 route, embedding dimension and names hash for the
embedding route and null otherwise, outcome input hash, numeric
library versions, label set rule fixed to the union rule,
majority label set rule fixed to the majority pairing, paired
held-out donors fixed to true, five folds, donor counts and cell
counts inside their floors and ceilings, class count, reference
performance, transfer performance, degradation, degradation
interval, donor-level reference, transfer and majority values,
material failure flag, transfer advantage, clean contrast fields
including the diluted gap, overlap fraction, overlapping transfer
performance and the undiluted gap or null when overlap is too
small to estimate it, majority baseline, near-chance and too-high
flags, reproducibility flag with its rerun record, outcome script
hash and version, verdict freeze hash, analysis populations
including the external Stage 2 flag, primary analysis set
membership with overflow reason, and outcome hash. Performance
values must lie in range. Flags, means, the interval and
population membership must match recomputation. Unknown outcome
fields are rejected.

Validation requires the protocol document, outcome script and
frame file. The validator checks the protocol hash, outcome script
hash, frame hash, frame size, quota counts, per-contract frame
counts, both Stage 1 ranks, identity hashes and the sampling
prefix against those files. With `--git-repo` it also checks git
freeze proofs against real commits reachable from a
remote-tracking ref. Without that flag, and for registration and
timestamped-store proofs in all cases, proof hashes are format
checked and locators are pattern checked. The public records
themselves are checked by a reader at the recorded addresses.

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
