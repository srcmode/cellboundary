# CB-003 analysis report

## Question
Does the CB-001/CB-002 uncertainty protocol survive donor shift in healthy donors whose libraries were prepared separately, rather than pooled before capture as in Kang (CB-002) or drawn from one donor as in CB-001?

## Data and labels
Wilk et al. 2020 (Nature Medicine, DOI 10.1038/s41591-020-0944-y), GEO GSE150728 healthy controls H1-H6, each profiled as its own Seq-Well sample/library. Counts and labels come from the CZ CELLxGENE Discover harmonized h5ad (dataset version b99d7006-3c5f-4c80-bbd9-3bd4b842b782, CC BY 4.0), integer raw/X slot only; the X slot (SCTransform residuals) was not used. The GEO primary archive (13 per-sample RDS matrices including 6 healthy HIP samples) was downloaded and hashed for provenance. Deposited cell_type_coarse labels were mapped to 8 classes with DC and pDC merged as Dendritic cells and Platelet kept distinct from CB-001/CB-002 Megakaryocytes; PB, RBC, Granulocyte and gd T cells were excluded. Retained: 14974 cells. Labels are annotation-derived, not sorted ground truth, and the harmonized object's label provenance is not fully stated.

## Execution
Leave-one-donor-out over 6 healthy donors with the identical CB-001/CB-002 protocol: library-size log-normalization to 10,000, top-2000 variance genes selected on training donors only, multinomial logistic regression (C=1.0, lbfgs), centroid baseline, test-only downsampling to 50%/25%, 500/100-gene panels, identical uncertainty metrics. Comparators: stratified random 5-fold within Wilk, and cross-cohort transfer with CB-001 and CB-002 on the 7 shared classes matched by Ensembl gene ID (Platelet/Megakaryocytes excluded). CPU only. Runtime 612s.

## Results
LODO pooled accuracy 0.9147, balanced accuracy 0.8673, macro F1 0.8749, log loss 0.5195, Brier 0.1488, ECE 0.0660. Confidence error-detection AUROC 0.8751, AUPRC 0.3686. Selective accuracy at 80% coverage 0.9705, at 50% 0.9911.

Donor-level accuracy mean 0.9126 (SD 0.0296, range 0.8601 donor H6 to 0.9413 donor H2). Donor-bootstrap 95% intervals: accuracy 0.8953-0.9317, macro F1 0.8265-0.9096, error AUROC 0.8540-0.8939, ECE 0.0533-0.0828. With 6 donors these intervals are coarse.

Random 5-fold within Wilk (donors mixed) accuracy 0.9199, macro F1 0.8906, ECE 0.0638, error AUROC 0.8873. For context CB-002 LODO (8 lupus donors, pooled capture) was accuracy 0.9457, macro F1 0.8671, ECE 0.0369, error AUROC 0.9120; CB-001 (one healthy donor, random splits) was accuracy 0.9458, macro F1 0.9128, ECE 0.0376, error AUROC 0.8644. These cohorts differ in chemistry, depth, disease and label provenance, so differences must not be attributed to pooling alone.

Cross-cohort transfer on 7 shared classes: CB-001 to Wilk accuracy 0.8295, macro F1 0.8099, ECE 0.1152; Kang to Wilk accuracy 0.8795, macro F1 0.8724, ECE 0.0797; Wilk to CB-001 accuracy 0.8212, macro F1 0.7952; Wilk to Kang accuracy 0.7678, macro F1 0.7024. Transfer mixes chemistry (Seq-Well versus 10x), depth, disease and study effects.

Centroid LODO accuracy 0.8956, macro F1 0.8755, ECE 0.6489. Downsampling accuracy at 100%/50%/25% was 0.9147/0.8931/0.8508 with ECE 0.0660/0.0835/0.1143. Panel accuracy at 2000/500/100 genes was 0.9147/0.8944/0.8845.

## Failure structure
Weakest classes by LODO recall: Platelet 0.4603 (n=63, mean confidence 0.9872), CD8 T cells 0.8166 (n=2846), Dendritic cells 0.8937 (n=301). Strongest: B cells 0.9898 (n=1869). Largest confusion pairs: NK cells predicted as CD8 T cells (401 cells), CD8 T cells as NK cells (342), CD8 T cells as CD4 T cells (170). Full per-class, per-donor, depth and confusion results are in metrics.json, per_class.csv, per_donor.csv and confusion_matrix.csv. Donor H4 is NK-dominated relative to the other healthy donors, so pooled metrics weight its composition heavily; donor-mean metrics in metrics.json are the safer summary.

## Interpretation
This experiment tests whether uncertainty signals and annotation accuracy generalize to an unseen healthy donor when each donor library is prepared separately. It does not establish clinical validity, biological mechanism, or foundation-model performance. Agreement with deposited annotations measures annotation reproducibility under shift, not truth.

## Limitations
Six healthy donors from one Seq-Well study; harmonized secondary object with incompletely stated label provenance; low Seq-Well depth; Platelet class very small and not identical to CB-001/CB-002 Megakaryocytes; excluded coarse labels (PB, RBC, Granulocyte, gd T) mean the 8-class task is a subset of the deposited annotation; donor bootstrap with 6 donors is coarse; cross-cohort comparisons confound chemistry, depth, disease and label provenance with pooling and donor shift.

## Next experiment
Geneformer V1-10M CPU pilot embeddings under these identical donor splits (CB-002 and CB-003), with exact revision, licence and weights recorded, compared against this logistic protocol.
