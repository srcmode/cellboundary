# CB020 preregistration: corrected CB009 conformal rerun

Registered 2026-12-21T23:48Z, before any CB020 execution and before any
corrected CB009 performance inspection, at repository commit
8d20cd1368436da3915cf7cedf91270b4c0a47b9. Historical CB-009 headline
metrics were read only to fix the comparison targets below. Historical
artifacts under experiments/CB-009/ are read only inputs and must not be
overwritten, moved, or edited. All new output goes to
experiments/CB-020-cb009-corrected-conformal/. No commit is made.

## Flaw being corrected

Historical CB-009 computed the split conformal quantile as
np.quantile(scores, ceil((n + 1) * (1 - alpha)) / n, method="higher").
At level k/n with method higher that returns the (k + 1)th smallest
score, one rank more conservative than the finite sample correction
k = ceil((n + 1) * (1 - alpha)). Historical conformal and Mondrian
prediction sets were therefore systematically at least as large as the
stated 90 percent nominal design, and historical coverage values are
flawed as evidence for that design. The fixed conformal_quantile in
scripts/run_cb009.py (SHA256
7da9ee1022262188eaedd6ad7d4cf8464c3b6fbc783bce7a0ebda2ce23e8ca68)
returns the kth smallest score directly, or infinity when k exceeds n.
The other fixed code changes in that script are input validation and
explicit nested split construction with no intended numeric effect.
Any numeric difference outside conformal quantities is therefore a
finding to report, not an expected correction effect.

## Question

With the correct finite sample conformal rank, do temperature scaling
and conformal prediction fitted only on training donors still restore
calibration and near nominal 90 percent coverage on held out donors, on
the identical CB-009 cells, folds, methods, and protocol?

## Frozen design

- Data: real CB-004 pilot cells already on disk for both cohorts through
  the unchanged load_pilot path, Kang and Wilk, cap 50 per donor label,
  seed 20261220, with existing CB-004 Geneformer embeddings,
  experiments/CB-004/embeddings_pilot.npz SHA256
  09a1038b66c8896f36579a1e08ae5b733b98935ab522c9ec6c06b7788329ba38.
  No download, no new inference, no synthetic cells. Expected pilot
  sizes Kang 2567 and Wilk 2100 from the saved embedding shapes.
- Protocol identical to historical CB-009: nested leave one donor out.
  Inner donor rotation over training donors produces honest validation
  probabilities. Temperature is fitted on inner validation only by the
  unchanged fit_temperature. The outer donor is untouched until
  evaluation. Methods are Geneformer frozen embedding head and logistic
  counts baseline, fitted by the fixed fit_predict with its historical
  hyperparameters, StandardScaler plus logistic C 1.0 max_iter 1000 for
  Geneformer, log normalized counts with top 2000 variance genes
  selected on training rows only plus logistic C 1.0 max_iter 300
  tol 1e-3 for logistic. Class order is sorted labels per cohort.
- Conformal design identical except the corrected rank: alpha 0.10,
  score 1 minus true class probability after temperature scaling,
  marginal quantile from all inner validation scores, Mondrian
  class conditional quantiles from calibration scores grouped by true
  class with the historical fallback to the marginal quantile when a
  class has fewer than 20 calibration scores. Prediction set includes
  class c when 1 minus p_c is at most the applicable quantile. Empty
  sets remain possible and are reported, not repaired.
- Metrics identical to historical: raw and temperature scaled
  classification_metrics from the unchanged src/cellboundary/metrics.py,
  temperatures by outer donor, marginal conformal empirical coverage,
  mean set size, singleton rate, empty rate, and Mondrian coverage,
  mean set size, and per class coverage. Additional saved quantities
  are marginal and Mondrian quantiles by outer donor and full
  probabilities and prediction sets. No metric is dropped.

## Artifacts to save

metrics.json with the historical structure plus quantiles by outer
donor; historical_comparison.json; fold_manifest.json with per cohort,
method, and outer donor the inner folds, train, validation, and test
donors and cell counts, temperature, marginal quantile, and Mondrian
quantiles; cell_manifest.csv.gz with cohort, pilot row, donor, and
label; probabilities_full.npz with, per cohort and method, outer raw
and temperature scaled full probability matrices in pilot row order,
class order, labels, donors, marginal and Mondrian prediction set
membership, covered flags, and set sizes, plus per outer donor inner
validation raw probabilities, validation labels, and validation donors
so every quantile can be recomputed from saved artifacts;
predictions_full_probabilities.csv.gz with raw and scaled per class
probabilities and set membership per cell and method;
dataset_manifest.json; model_manifest.json; experiment_metadata.json;
analysis_report.md; audit.json; audit.md; environment.txt;
run.log; and sha256sums.txt covering every saved artifact
recursively except itself. Input, script, preregistration, and
historical artifact hashes are recorded in the manifests. Historical
CB-009 metrics SHA256 at registration is
adb2d152e1d94ca7a30ad5f8a9553d648f600dbf02a489b1ad753a8257f508e0 and
must be identical after execution.

## Comparison and audit rules, fixed before execution

- Historical targets, marginal conformal coverage and mean set size:
  Kang Geneformer 0.9049474094273471 and 1.1959485781067394, Kang
  logistic 0.8998831320607713 and 1.0253213868328788, Wilk Geneformer
  0.9042857142857142 and 1.0652380952380953, Wilk logistic
  0.8995238095238095 and 1.0066666666666666. Mondrian coverage and
  mean set size: Kang Geneformer 0.9045578496299181 and
  1.568367744448773, Kang logistic 0.9072847682119205 and
  1.1036229061160887, Wilk Geneformer 0.9085714285714286 and
  1.1585714285714286, Wilk logistic 0.9061904761904762 and
  1.2190476190476192. Signed and absolute differences are reported for
  coverage, set size, singleton and empty rates, and per class
  Mondrian coverage.
- Because the corrected quantile is never larger than the historical
  one rank conservative quantile on identical scores, corrected
  prediction sets must be subsets of the sets the historical rule would
  produce on the same probabilities, so corrected coverage and mean set
  size are expected to be no larger than historical. A violation means
  probabilities, folds, or scores changed and must be investigated and
  reported, not tuned away.
- Raw and temperature scaled metrics and temperatures involve no
  conformal quantity and are expected to reproduce historical values to
  within 1e-6, allowing only environment floating point variation in
  head refits. Larger differences are reported as non reproduction of
  the unchanged parts. No tuning, reseeding, alpha change, or silent
  rerun is permitted. Any diagnostic follow up needs a new
  preregistration amendment recorded before it runs.
- Audit, from saved artifacts reloaded from disk: probability shapes,
  row sums, finiteness; scaled probabilities recomputed from raw
  probabilities and saved per outer donor temperatures; every marginal
  and Mondrian quantile recomputed from saved inner validation
  probabilities, labels, and temperatures by an independent order
  statistic implementation in the audit code, not by calling the fixed
  conformal_quantile; prediction sets, coverage, set sizes, singleton
  and empty rates, and per class Mondrian coverage recomputed from
  saved scaled probabilities and quantiles and matched to metrics.json
  within 1e-9; fold manifest donor disjointness, outer donor absent
  from every inner fold; historical and input hashes unchanged;
  sha256sums verification.

## Claim boundary

CB020 is a corrected rerun on pilot cap sampled cells, so coverage is
for the pilot distribution, not the source cohorts. Inner validation
heads train on fewer donors than the outer head, making calibration
scores slightly pessimistic. One alpha level only. Coverage near
nominal on held out donors does not prove donor exchangeability in
general, and CB020 does not rehabilitate the historical CB-009 coverage
numbers, which stay preserved with their flaw disclosed.
