# CB024-R1 independent statistics review plan

Written 2026-12-22 before any new cut or recomputation in this review.
Disclosure on timing. The reviewer had already read the preregistration
docs/preregistrations/cb024_r1_aida_confirmatory.md and the reported
metrics.json and audit.md and analysis_report.md before writing this
plan. This plan therefore does not blind the reviewer to the reported
primary result. It freezes the review computations before they are run
so that sensitivity choices cannot be tuned to their outcomes. Every
sensitivity below is post hoc relative to the preregistration unless
the preregistration itself named it. Post hoc results are descriptive
only and cannot upgrade or replace the frozen primary decision.

## Inputs and hard limits

Inputs are only probabilities_full.npz and sampling_manifest.csv.gz in
experiments/CB-024-R1-aida-confirmatory plus metrics.json and audit.json
as the reported values to check against. No model extraction. No
embedding work. No new download. No spend. No push. No publication.
Compute is a small local statistics script and must stay far inside the
resource limits in configs/compute_limits.json. The script is
scripts/review_cb024_r1_stats.py. Outputs are stats_review.json and
stats_review.md in this folder.

## Integrity checks first

Check row count agreement between probabilities and manifest. Check
selected_row_index and source_row alignment row by row. Check y_idx
against broad_label under the class order stored in the npz. Check
probability finiteness and range and row sums. Check duplicate
barcodes. Check donor count and country allocation and cells per donor
and the cap of 12 cells per donor class. Check each donor maps to one
country. Any failure is reported as a discrepancy and the affected
recomputation is still shown with the failure named.

## Frozen recomputation

Donor order is sorted donor_id, matching the runner. Per donor accuracy
for scGPT and Geneformer and logistic comes from argmax of saved
probabilities against y_idx on that donor sampled cells. Primary point
estimate is the unweighted mean of donor paired differences for scGPT
minus logistic and Geneformer minus logistic.

Donor bootstrap uses one NumPy PCG64 stream from seed 20261222 through
numpy.random.default_rng. Indices are rng.integers with low 0 and high
47 and size 20000 by 47. The same indices serve both endpoints.
Interval is the percentile 2.5 and 97.5 with linear interpolation.

Sign flip uses a separate default_rng stream from seed 20261222. Signs
are choice over minus 1 and plus 1 with size 100000 by 47. The same
signs serve both endpoints. Two sided p is 1 plus the count of absolute
permuted means at least the absolute observed mean, divided by 100001.
Holm correction covers the two primary tests with the standard step
down running maximum.

Frozen decision per endpoint is material advantage only when point is
at least 0.01 and interval is above zero and Holm p is below 0.05.
Material disadvantage only when point is at most minus 0.01 and
interval is below zero and Holm p is below 0.05. Every other pattern
is inconclusive or not material. Material wording must not be read as
proof that the true effect exceeds 0.01.

Secondary pooled recomputation per method covers accuracy and balanced
accuracy as mean recall over eight classes and macro F1 and log loss
with natural log and clipping at 1e-15 without renormalization and
Brier score as squared probability error summed over cells and classes
divided by cells times eight and ECE with maximum probability
confidence and ten equal width bins from 0 to 1 with the final bin
including 1 and empty bins contributing zero. Also confusion matrix
and per label recall and per donor and per country accuracy and
calibration bins and McNemar discordant counts and prediction
agreement and confidence saturation share. Secondary donor bootstrap
intervals for balanced accuracy and macro F1 and log loss and Brier and
ECE reuse the same 20000 donor indices by resampling donor cell blocks
and recomputing each metric on the resampled cells.

Comparison rule. Every recomputed value that exists in metrics.json is
compared field by field. Absolute difference above 1e-12 counts as a
discrepancy and is listed with both values. Counts must match exactly.
Bootstrap and sign flip values should match to floating point noise if
the frozen RNG construction is reproduced.

## Post hoc sensitivity set fixed here

Donor influence. Leave one donor out point estimate for each donor and
each endpoint. Report range and the most influential donor in each
direction and the largest absolute shift from the full estimate and
whether every leave one out point stays at or below minus 0.01. Also
jackknife standard error and donor difference standard deviation and
median and quartiles and counts of negative and zero and positive
donor differences. Leave one country out point estimate for each
country. This is descriptive and does not retest the frozen rule.

Country descriptive. Per country donor count and cell count and donor
mean paired difference and donor standard deviation and median and
range and pooled accuracy per method and pooled paired difference.
Country results stay descriptive only. No country confirmatory claim.

Equal country. Equal country weighted paired difference is one quarter
of the sum of the four country donor mean paired differences, as named
in the preregistration. Post hoc interval reuses the same 20000 donor
bootstrap indices, grouping resampled donors by country and averaging
the four country means within each draw. Effective donor count under
equal country weighting is reported from the country donor counts.

Class specific. Per class cell count and recall per method and pooled
recall difference against logistic and donor mean recall difference
across donors who have cells in that class and error counts per method
and the largest confusion destinations. Descriptive only.

Calibration. Frozen ten bin ECE with signed accuracy minus confidence
gap per bin. Post hoc variants are equal width ECE with 5 and 15 and 20
bins and equal count decile ECE and maximum bin gap and mean
confidence minus accuracy and classwise one versus rest ten bin ECE
averaged over classes and donor equal weighted log loss and Brier and
ECE computed within donor then averaged over donors. No calibration
fitting. Raw saved probabilities only.

Donor weighting. Compare the primary donor equal mean against the
pooled cell weighted paired difference and donor mean accuracy per
method and median donor difference and 10 percent trimmed mean donor
difference and a donor level t interval and exact two sided sign test
excluding zero differences and Wilcoxon signed rank test on donor
differences. These are robustness descriptions. None replaces the
frozen bootstrap interval or sign flip p or Holm decision.

## Reporting

Report exact numbers. List every discrepancy or state none found at
the stated tolerance. Keep the allocation specific claim boundary.
Singapore share of donors is stated beside pooled claims. Country and
class and calibration and weighting cuts are labelled post hoc
descriptive. No push and no publication and no spend.

## Amendment recorded during execution

The same indices equal country bootstrap is undefined in draws where a
country is absent from the resample, which happens for Thailand with
four donors. Those draws produced NaN and no interval was read from
them. The equal country interval instead uses a stratified donor
bootstrap that resamples donors with replacement inside each country
at that country donor count, 20000 draws, one NumPy PCG64 stream from
seed 20261223, averaging the four country means in each draw. This
stays post hoc descriptive. Wilcoxon signed rank drops zero donor
differences under the SciPy default and uses its normal approximation
when zeros are present.
