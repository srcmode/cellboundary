# CB016 preregistration: clean rerun of CB003

Registered 2026-12-22 (Asia/Dubai) before any CB016 execution, at repository
commit f37243f1e09cda978144d9bc4bfec4534c466a39. Historical CB-003 artifacts
are read only inputs for comparison and must not be overwritten, moved, or
edited. All new output goes to experiments/CB-016-cb003-clean-rerun/.

## Question

Does an independent clean rerun of the frozen CB-003 design, from the same
real Wilk data files already on disk, reproduce the historical headline
leave-one-donor-out (LODO) pooled accuracy 0.9147 (full precision
0.9147188459997329 in experiments/CB-003/metrics.json)?

## Frozen design (identical to CB-003 where possible)

- Data: Wilk et al. 2020 healthy controls H1 to H6, GEO GSE150728, via the
  CZ CELLxGENE harmonized h5ad already at
  data/raw/cb003/wilk_cellxgene_b99d7006.h5ad, SHA256
  488cc9f4be95e95bab854ede5b00985f08bde78956258fbb7ecf0526312f05bd,
  integer raw/X counts only. No download. The loader is
  src/cellboundary/wilk.py load_wilk_healthy, unchanged.
- Labels: deposited cell_type_coarse mapped by the frozen LABEL_MAP to the
  same 8 classes, DC and pDC merged as Dendritic cells, Platelet distinct,
  PB, RBC, Granulocyte and gd T excluded. Expected retained cells 14974
  with the historical label and donor counts; any deviation is a failure
  to preserve and report, not to repair silently.
- Config: configs/cb003.json unchanged (seed 20261220, top_genes 2000,
  logistic_C 1.0, downsample fractions 1.0/0.5/0.25, panel sizes
  2000/500/100, bootstrap_donors 2000), SHA256
  8d4b90e8af9145c1afd5cf4795610a95fe9806afd68a42b6bcff226160656400.
- Primary protocol identical to scripts/run_cb003.py: library size
  log normalization to 10000, top 2000 variance genes selected on training
  donors only, multinomial logistic regression (C=1.0, lbfgs, max_iter
  300, tol 1e-3), LODO over the 6 healthy donors, centroid baseline,
  test only downsampling with the same per donor seeds, 500/100 gene
  panels, donor cluster bootstrap with the same seed, stratified random
  5 fold comparator with the same seed, and cross cohort transfer with
  CB-001 and Kang CB-002 on the 7 shared classes matched by Ensembl gene
  ID with Platelet/Megakaryocytes excluded, using the same on disk
  transfer cohort files. Metrics use src/cellboundary/metrics.py unchanged.
- The only permitted deviations from run_cb003.py are output location,
  experiment identity, and additional saved artifacts listed below. No
  design, seed, split, feature, model, or metric change is permitted. If
  identical execution proves impossible (for example a missing input
  file), execution stops, the failure is preserved in the CB016 folder,
  and no substitute design is run under this preregistration.

## Artifacts to save

Full probability matrices for every arm (LODO logistic, centroid,
downsampling, panels, random 5 fold, and each transfer direction) in a
compressed npz with class order and row identity; predictions_lodo.csv.gz
with full per class probabilities; metrics.json; per_class.csv;
per_donor.csv; confusion_matrix.csv; dataset_manifest.json;
model_manifest.json; experiment_metadata.json; fold_manifest.json with
per fold train and test donors, cell counts, and selected gene indices
and Ensembl IDs; environment.txt; run.log; analysis_report.md;
reproduction_comparison.json; and sha256sums.txt covering every saved
artifact. Input file hashes are recorded in the manifests.

## Comparison rule, fixed before execution

- Exact reproduction: CB016 LODO pooled accuracy differs from
  0.9147188459997329 by at most 1e-12 (equivalently the same number of
  correct cells out of 14974), barcode and label order identical to the
  historical predictions file, and maximum absolute per cell probability
  difference against historical predictions_lodo.csv.gz at most 1e-6.
- Tolerance reproduction: accuracy absolute difference at most 0.001
  (about 15 cells) but not exact. This is reported as reproduced within
  tolerance, with the probability and prediction differences quantified.
- Failure: accuracy absolute difference above 0.001, different retained
  cells, labels, donors, or barcode order, or execution error. Failure
  is preserved as the result. No tuning, reseeding, or silent rerun to
  chase the headline is permitted. Any diagnostic follow up needs a new
  preregistration amendment recorded before it runs.
- Secondary metrics (macro F1, ECE, log loss, Brier, error AUROC, per
  donor accuracy, random 5 fold, transfer accuracies) are compared
  against historical metrics.json with absolute differences reported;
  they do not override the primary rule.

## Claim boundary

CB016 is a reproducibility check of a frozen pipeline on annotation
derived labels. Reproduction does not validate the labels, clinical
utility, or any foundation model claim. Non reproduction does not by
itself identify which input, code path, or environment component caused
the difference; that requires separate diagnosis.
