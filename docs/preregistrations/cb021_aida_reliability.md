# CB021 preregistration: AIDA reliability analysis of CB018 artifacts

Registered 2026-12-21T23:48Z, before computing any CB021 reliability
quantity. Repository commit 8d20cd1, clean tree at registration.
CB018 headline performance was already inspected in prior work and in
this session before this design was frozen, so CB021 is post hoc and
exploratory. It is not confirmatory, not a replication, and cannot
upgrade any CB015 or CB018 claim. No commit is made. All new experiment
output goes to experiments/CB-021-aida-reliability/.

## Inputs, real artifacts only, no new inference

Only saved CB018 artifacts are read, read-only, and their hashes are
verified before and after execution:

- probabilities_full.npz SHA256
  d089dbd179fc281c0a3ff4fbbffab1337ea1503ffc348b033fdd6c8e76d3be31
  (2929 cells, 8 classes, methods scgpt, geneformer, logistic;
  leave-one-donor-out outer probabilities)
- embeddings.npz SHA256
  885f80a2e57f5144e36a2967c19f3e91abbe1d4fa2fa4a5722746a7dfb2c7b14
  (scgpt 2929x512, geneformer 2929x256 frozen embeddings)
- sampling_manifest.csv.gz SHA256
  efa60be1a12c15115255edb16f4e3cac9f15145f34da7c1cccaa405717c830c3
  (donor_id, country, author_label, broad_label per cell)
- selected_counts.npz SHA256
  c8020c131f6ff1e849252fd516677fe9d3293731ee79dbde955cc2ee6477d735
  (saved counts, needed only to refit the logistic baseline head in
  inner folds under the identical CB018 protocol)

No foundation model forward pass, no download, no new cell, donor, or
label selection. The only fitting is linear heads on saved frozen
embeddings and saved counts, exactly the CB018 head protocol
(src/cellboundary/aida.py lodo_probabilities, SHA256
76b647eec6e6f6344018f522f483bc7fd7c932b2e883b7b3fa93bacc4113f216):
StandardScaler plus logistic regression C=1.0, max_iter=1000, lbfgs
for embedding heads; log-normalized counts, top 2000 variance genes
selected on training donors only, logistic regression C=1.0,
max_iter=300, tol=0.001, lbfgs for the logistic baseline.

Why inner head refits are required: calibrating an outer donor on the
saved outer probabilities of the other 19 donors would leak, because
each of those probability rows came from a head trained including the
outer donor. Nested donor calibration therefore needs honest inner
probabilities. For each unordered donor pair {A, B}, one head per
method is trained on the 18 donors excluding A and B and predicts both
A and B cells. The prediction for A is the inner validation row when
B is the outer donor and A is the inner donor, and vice versa. Outer
donor probabilities are the saved CB018 probabilities unchanged
(head trained on the other 19 donors). Inner heads see 18 donors and
outer heads 19, the standard nested mismatch already used in CB-009.

## Frozen analyses, all three methods unless stated

1. Calibration and temperature scaling, nested donor. For each outer
   donor and method, temperature T is fitted by minimizing mean NLL on
   the 19 inner validation donors' inner probabilities, optimizing
   log T over [-2, 3] with bounded scalar minimization, probabilities
   clipped at 1e-15 before log, as in CB-009
   (scripts/run_cb009.py SHA256
   7da9ee1022262188eaedd6ad7d4cf8464c3b6fbc783bce7a0ebda2ce23e8ca68).
   T is applied to the outer donor's saved probabilities. Report per
   outer donor T and pooled raw versus temperature-scaled accuracy,
   balanced accuracy, macro F1, log loss, Brier, ECE (10 equal-width
   confidence bins, src/cellboundary/metrics.py definition), mean
   confidence, mean entropy, and calibration bins. Accuracy must be
   identical raw versus scaled up to exact ties; any difference is
   reported, not hidden.

2. Corrected conformal prediction. Primary nominal coverage 90
   percent (alpha 0.10), secondary 95 percent (alpha 0.05). Score is
   1 minus temperature-scaled probability of the true class on inner
   validation cells. Quantile is the finite-sample corrected order
   statistic, the k-th smallest score with
   k = ceil((n + 1) * (1 - alpha)), or infinity if k > n, never the
   one-rank-more-conservative np.quantile higher rule. Prediction set
   for an outer cell is every class c with 1 - p_scaled(c) <= q.
   Also Mondrian class-conditional conformal at 90 percent: one
   quantile per true class from inner cells of that class, marginal
   quantile as fallback if a class has fewer than 20 inner cells,
   class c included if 1 - p_scaled(c) <= q_c. Report empirical
   coverage, mean and median set size, singleton rate, empty rate,
   full set-size distribution, and per outer donor q. Donor shift
   breaks exchangeability between inner calibration donors and the
   outer donor, so coverage is descriptive evidence about transfer,
   not a coverage guarantee.

3. Selective accuracy. Ranking scores: raw confidence, scaled
   confidence, and for scgpt and geneformer the donor-held-out
   geometry-plus-confidence meta score from analysis 4 (higher meta
   score means riskier, so rank ascending). Coverages 0.50, 0.80,
   0.90, 0.95, retaining k = ceil(coverage * n) cells, ties broken by
   ascending selected_row_index via stable sort. Report selective
   accuracy, realized coverage, and retained error count at each
   coverage, the full risk-coverage curve, and AURC (mean selective
   risk over retained counts 1..n). Also selective accuracy at 90
   percent ranking within each country and within each donor.

4. Failure geometry error detection, donor held out, scgpt and
   geneformer embeddings only (logistic has no embedding). Features
   exactly as CB-008 (scripts/run_cb008.py SHA256
   993df98a2e3173cfccacd1c62588a5d3220e0845437176eed845b31daa996138),
   k = 15: knn_pred_purity, knn_mean_cosine, centroid_margin,
   pred_centroid_cosine, embeddings_norm, donor_centroid_cosine. Reference
   cells and centroids exclude the cell's own donor; only the
   predicted label of the test cell is used, never its true label.
   Predicted label and error come from saved CB018 probabilities.
   Report per-feature error AUROC with CB-008 sign directions,
   confidence and entropy error AUROC and AUPRC, and donor-held-out
   logistic meta-classifiers (StandardScaler plus logistic regression
   C=1.0, max_iter=1000) geometry-only and geometry-plus-confidence.
   Meta training is strictly donor held out: when donor D is the meta
   test donor, training cells from donor E use geometry features
   recomputed with reference excluding both E and D, so no D cell or
   label enters meta training in any form; D test features exclude D
   only. Report meta AUROC and AUPRC and the paired difference versus
   confidence AUROC.

5. Breakdowns per country, per donor, per broad label, and per
   author label, each method: n, donors represented where relevant,
   accuracy, error rate, mean raw and scaled confidence, raw and
   scaled log loss, raw and scaled ECE, 90 percent conformal coverage
   and mean set size, Mondrian coverage and mean set size. Small-n
   strata, especially author labels and single donors, are descriptive
   only. Country is confounded with donor, site, and population group
   in AIDA, so no country effect is attributed causally.

6. Uncertainty. Donor bootstrap, 2000 replicates, seed 20261222,
   resampling the 20 donors with replacement and pooling their cells,
   percentile 95 percent intervals for: scaled minus raw log loss,
   scaled minus raw ECE, 90 percent conformal coverage minus 0.90,
   mean 90 percent set size, selective accuracy at 90 percent raw
   confidence minus overall accuracy, and geometry-plus-confidence
   meta AUROC minus confidence AUROC (foundation methods). Intervals
   describe donor sampling variability of these descriptive
   quantities only.

## Artifacts and audit

Experiment folder holds: preregistration copy and its SHA256,
config.json, input_manifest.json with input hashes before and after,
fold_manifest.json (outer, inner, train donors per pair),
temperatures and conformal quantiles per outer donor and method,
full inner probabilities npz, full outer raw and scaled probabilities
npz and csv.gz with per-cell conformal set size, coverage flags,
selective ranks, geometry features and meta scores csv.gz,
metrics.json, breakdown CSVs per country, donor, broad label, author
label, risk-coverage curves csv.gz, analysis_report.md labelled post
hoc exploratory, limitations.md, experiment_metadata.json,
environment.json and environment.txt, run.log, audit.json,
audit.md, sha256sums.txt covering every file in the folder except
sha256sums.txt itself.

Audit is an independent recomputation from the saved CB021 artifacts
plus CB018 inputs, with its own metric implementations: input hashes
unchanged and equal to this preregistration, row identity and donor,
country, label alignment across manifest, probabilities, embeddings,
probability rows sum to 1, outer raw probabilities byte-equal in value
to CB018 saved probabilities, temperature and conformal quantile
recomputed from saved inner probabilities, scaled probabilities
recomputed from raw and T, conformal sets, coverage and set sizes
recomputed, selective accuracies recomputed, geometry meta AUROC and
confidence AUROC recomputed from saved scores, headline metrics
recomputed, donor disjointness of every fold, and sha256sums
verification. Any failed check is reported as failed with the result
labelled not clean; no silent repair after inspection.
