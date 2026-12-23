# CB024 R1 leakage and preprocessing review plan

Written before any sensitivity computation in this review. This review is
post hoc and independent of the frozen headline. Nothing here replaces,
upgrades, or reopens the CB024 R1 primary result. No new extraction, no
model inference, no download, no spend, no push, and no publication.

## Frozen headline being audited

Forty seven new AIDA donors, Japan 10, Korea 11, Singapore 22, Thailand 4,
4395 cells, cap 12 cells per donor class, leave one donor out. Frozen
scGPT blood CLS embeddings and frozen Geneformer V1 10M mean pooled
embeddings, each with a linear head, against logistic regression on log
normalized counts. Primary estimand is the unweighted donor mean paired
accuracy difference under this allocation. Reported scGPT minus logistic
minus 0.024015 and Geneformer minus logistic minus 0.044807, both
material disadvantage under the frozen rule.

## Sources to inspect

Preregistration docs/preregistrations/cb024_r1_aida_confirmatory.md.
Runner scripts/run_cb024_r1.py. Sampling scripts/prepare_cb024_r1.py and
label gate script. Preprocessing in src/cellboundary/scgpt.py,
geneformer.py, embedding.py, experiment.py, and aida.py. Artifacts
label_gate.json, donor_selection_gate.json, data_manifest.json,
sampling_manifest.csv.gz, cohort_audit.json, model_manifest.json,
detected_genes.npz, embeddings.npz, probabilities_full.npz, metrics.json,
audit.json, and analysis_report.md. Prior CB015 and CB018 sampling
manifests for overlap. Pretraining provenance notes in docs/provenance
and the acquisition records.

## Threats to audit, with severity to assign from evidence

1. Fold leakage. Test donor cells, sample, library, scaler, or gene
selection entering training for that fold. Check runner fold construction
and metrics folds record.
2. Identity overlap. Donor, sample, barcode and sample pair, source row,
and library overlap inside R1 and against CB015 and CB018. Library
overlap with prior work is allowed by design and must be quantified, not
treated as fold leakage.
3. Label construction leakage and label ease. Author labels are
expression derived annotations. Broad mapping merges 26 author labels
into 8 classes and excludes 9 labels. Check excluded fractions, class
support, whether ambiguous or transitional states were removed, and
whether direct gene logistic benefits more from marker defined labels
than frozen embeddings do. This is construct validity, not train test
leakage, unless labels used test information in training.
4. Selection leakage. Donor eligibility requiring at least five cells in
every class, cap 12 sampling, complete label gate, and allocation fixed
before performance. Check whether selection used only metadata and label
counts and whether the sampled cohort is atypical.
5. Preprocessing asymmetry. Gene universe, duplicate collapsing,
normalization denominator, value encoding, sequence length, truncation
rule, pooling, embedding dimension, scaler use, head regularization,
solver tolerance, and iteration caps differ across logistic, scGPT, and
Geneformer. The comparison is therefore pipeline against pipeline, not
representation alone. Quantify detected genes and truncation from saved
artifacts.
6. Truncation and stochastic gene loss. scGPT random gene sampling above
1199 detected vocabulary genes with seeded tie spreading in quantile
binning. Geneformer deterministic rank truncation at 2048. Logistic top
2000 variance genes selected inside training folds with continuous log
values. Check truncated shares overall, by class, country, and donor,
and error rates in truncated against untruncated cells from saved
probabilities. This is descriptive and confounded by detected gene count.
7. Class balance and donor weighting. Cap design near balances classes
but platelet and dendritic cells fall short. Donor accuracy weights
classes by sampled cells inside donor. Check per donor class counts,
pooled class shares, and whether balanced accuracy tells the same story.
8. Singapore dominance. Singapore is 22 of 47 donors and about 46.7
percent of cells. Check country donor mean differences and equal country
weighted difference already in metrics. Country results stay descriptive.
Thailand has only 4 donors.
9. Pretraining exposure. No evidence of public AIDA availability before
scGPT blood or Geneformer V1 cutoffs, private sharing not excluded.
Exposure would favor foundation models, so it cannot explain a deficit,
but it bounds any unseen cohort wording.
10. Head capacity and regularization confounding. Frozen embeddings use
StandardScaler plus LogisticRegression C 1.0. Logistic baseline uses no
scaler, 2000 gene features, C 1.0, different tolerance and iteration cap.
Feature count and scale make nominal C non comparable across methods.
11. Batch and library confounding inside folds. Libraries are disjoint
inside R1 by full library set, but each donor has one sample and library
set structure may align with country, population, sex, and assay. Leave
one donor out still trains on other donors from the same country and
similar libraries. Check library counts per donor and country, and
whether any library appears for more than one selected donor.
12. Probability and metric integrity. Recompute donor differences from
saved probabilities, check row sums, identity alignment between
embeddings, probabilities, detected genes, and manifest source rows.

## Sensitivity allowed in this review

Saved embeddings only. No counts based logistic refit is needed for the
head sensitivity, and no new embedding extraction is allowed. The frozen
logistic probabilities stay the comparator. All sensitivity results are
post hoc, exploratory, and not headline. No tuning claim and no selection
of a best head as a corrected result.

Leave one donor out refits on saved scGPT and Geneformer embeddings:

- Frozen head reproduction. StandardScaler on training donors,
  LogisticRegression C 1.0, lbfgs, max_iter 1000, tol 0.0001, no class
  weight. Must match saved probabilities closely. Any mismatch stops
  interpretation of the other heads until explained.
- Regularization grid. C in 0.01, 0.1, 1, 10, 100 with scaler.
- No scaler at C 1.0, and scaler with class_weight balanced at C 1.0.
- Alternative linear heads. RidgeClassifier style ridge regression on
  one hot labels is not a probability head, so use only heads with a
  clear accuracy readout. LinearDiscriminantAnalysis with shrinkage auto
  where feasible, and nearest centroid on scaler transformed embeddings.
  Report donor mean accuracy difference against frozen logistic
  probabilities for each.
- Dimension matched check is not feasible from saved embeddings alone
  without a projection choice, so it is not run. Note it as a limit.

Also descriptive only, from saved probabilities and manifest:

- Accuracy and paired difference by truncation status, detected gene
  quartile, class, country, and author label.
- Donor difference distribution, sign counts, and influence of leaving
  one country out of the donor mean. This reweights the estimand and is
  not a new confirmatory test.
- Class balance table and per donor class count range.

No bootstrap or p value is attached to post hoc heads. Point donor mean
differences and pooled accuracy only, to avoid implying confirmatory
inference after seeing the headline.

## Outputs

Script in reproducibility_review, JSON with every number used in the
report, and a markdown report with threat table, severity, evidence,
direction of bias where defensible, and what would be needed to resolve
each threat. Severity scale is high for a threat that could plausibly
reverse or invalidate the headline interpretation, moderate for one that
could move the estimate materially or narrow the claim, low for bounded
or already disclosed issues, and none found where checks pass.

## Stop rules

If saved embeddings or probabilities do not align with the manifest, stop
and report identity failure. If frozen head reproduction fails, report
that first and treat alternative heads as uninterpretable. Do not touch
counts, checkpoints, or the AIDA asset.
