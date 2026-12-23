# CB-002 analysis report

## Question
Does the CB-001 uncertainty protocol survive donor shift? When a PBMC annotation model is tested on a donor it never saw, do confidence and entropy still identify errors, and how much do accuracy and calibration degrade versus random cell-level splits?

## Data and labels
Independent cohort: Kang et al. 2018 (Nature Biotechnology, DOI 10.1038/nbt.4042), NCBI GEO GSE96583 batch 2 control arm (GSM2560248). PBMCs from 8 lupus donors, pooled and cultured 6 hours without IFN-beta; donor identity from deposited demuxlet assignments; author-deposited cell-type labels with the same 8 classes as CB-001. Control singlets retained: 12315 cells (doublets and ambiguous droplets excluded, no extra QC filter). Barcode order between deposited metadata and count matrix was verified exactly. Labels are author annotations, not sorted ground truth. The deposited matrix has zero mitochondrial UMIs, so mitochondrial QC is impossible here.

## Execution
Leave-one-donor-out over 8 donors with the identical CB-001 protocol: library-size log-normalization to 10,000, top-2000 variance genes selected on training donors only, multinomial logistic regression (C=1.0, lbfgs), centroid baseline, test-only downsampling to 50%/25%, 500/100-gene panels, identical uncertainty metrics. Comparators: stratified random 5-fold within Kang, and cross-cohort transfer CB-001 to Kang and Kang to CB-001 matched by Ensembl gene ID (32738 shared genes). CPU only. Runtime 478s.

## Results
LODO pooled accuracy 0.9457, balanced accuracy 0.8512, macro F1 0.8671, log loss 0.2526, Brier 0.0911, ECE 0.0369. Confidence error-detection AUROC 0.9120, AUPRC 0.3743. Selective accuracy at 80% coverage 0.9897, at 50% 0.9977.

Donor-level accuracy mean 0.9418 (SD 0.0228, range 0.8980 donor 1039 to 0.9670 donor 1488). Donor-bootstrap 95% intervals: accuracy 0.9322-0.9580, macro F1 0.8472-0.8804, error AUROC 0.9002-0.9239, ECE 0.0300-0.0454. These resample donors, unlike CB-001 cell bootstrap.

Random 5-fold within Kang (donors mixed across folds) accuracy 0.9460, macro F1 0.8673, ECE 0.0377, error AUROC 0.9203. The gap between random-split and donor-held-out performance is the donor-shift cost that CB-001 could not measure. CB-001 itself (one healthy donor, random splits) was accuracy 0.9458, macro F1 0.9128, ECE 0.0376, error AUROC 0.8644.

Cross-cohort transfer: training on CB-001's single healthy donor and testing on all Kang control cells gave accuracy 0.8866, macro F1 0.7661, ECE 0.0435, error AUROC 0.8562. Training on all 8 Kang donors and testing on CB-001 gave accuracy 0.9230, macro F1 0.8742, ECE 0.0597, error AUROC 0.8498. Transfer mixes donor, disease (lupus vs healthy), chemistry and study effects and must not be read as pure donor shift.

Centroid LODO accuracy 0.9212, macro F1 0.8097, ECE 0.6866. Downsampling, panel, per-class, per-donor and depth results are in metrics.json, per_donor.csv and per_class.csv.

## Failure structure
Pooled LODO accuracy nearly equals random-split accuracy, but that pooled number hides donor variation (0.8980-0.9670) and is flattered by the pooled capture design, which removes between-donor library batch effects by construction. Donor shift within one pooled study is therefore a lower bound on donor shift across separately prepared samples. The larger degradation appears only in cross-study transfer (0.8866 CB-001 to Kang), where disease, chemistry and study effects enter.

Errors concentrate at the same boundaries as CB-001, plus one sharper rare-class failure. Megakaryocyte recall was only 0.4754 (58/122) at mean confidence 0.9114, with 34 predicted as CD4 T cells; confident rare-class failure is worse under donor shift than in CB-001 (recall 0.8000, n=15). FCGR3A+ monocyte recall was 0.8106 with 128/739 predicted as CD14+ monocytes, and dendritic recall 0.8177. CD8 recall was 0.8457 (91 predicted CD4, 71 NK), while B-cell and CD4 recall exceeded 0.98. Balanced accuracy (0.8512) and macro F1 (0.8671) expose this rare-class cost that pooled accuracy hides, and both are well below CB-001 (0.8944, 0.9128) despite equal pooled accuracy, because Kang label proportions and rare-class difficulty differ.

Technical downsampling reduced LODO accuracy from 0.9457 to 0.9268 at 50% and 0.8885 at 25%, with ECE rising 0.0369 to 0.0472 to 0.0666, mirroring CB-001. Panel reduction was non-monotonic: 500 genes gave 0.9157 while the top-100 variance subset gave 0.9224, so variance-ranked panel size alone does not order reliability and the 500-gene set apparently adds donor-variable genes faster than signal. Depth-quartile accuracy was 0.9324, 0.9524, 0.9615, 0.9363, again non-monotonic and confounded with cell type; depth must not be read causally.

## Interpretation
This experiment tests whether uncertainty signals and annotation accuracy generalize to unseen donors within one study, and across two studies. It does not establish clinical validity, biological mechanism, or foundation-model performance. Author labels in both cohorts are annotation-derived, so agreement measures annotation reproducibility under shift, not truth.

## Limitations
Eight lupus donors from one pooled study; control arm only; labels and donor calls taken as deposited; zero mitochondrial UMIs in the deposited matrix; CB-001 comparison cohort is one healthy donor with cluster-derived labels; transfer results confound disease, chemistry and study with donor shift; donor bootstrap with 8 donors is coarse.

## Next experiment
Repeat LODO with a CPU-feasible foundation-model embedding (Geneformer V1-10M or scGPT blood checkpoint, exact revision recorded) under these identical donor splits, and add a healthy multi-donor cohort to separate disease from donor shift.
