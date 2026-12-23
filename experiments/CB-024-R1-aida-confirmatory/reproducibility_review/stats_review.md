# CB024-R1 independent statistics review

Plan was frozen in stats_plan.md before any new cut in this review. The reviewer had already read the reported primary values. Sensitivity cuts are post hoc descriptive and cannot replace the frozen decision. No model extraction. No spend. No push. No publication.

## Integrity

Cells 4395. Donors 47. Allocation JP 10 KR 11 SG 22 TH 4. Singapore is 0.4681 of donors so the pooled estimand is allocation specific. Row alignment and label alignment and duplicate barcode checks are in stats_review.json. Duplicate barcodes 0. Max cells per donor class 12.

## Frozen primary recomputation

scgpt minus logistic donor mean -0.024015. Bootstrap 95 percent interval -0.030642 to -0.017367. Raw sign flip p 9.9999e-06 with 0 exceedances in 100000. Holm p 1.99998e-05. Decision material_disadvantage. McNemar discordant 46 method only correct and 151 logistic only correct.

geneformer minus logistic donor mean -0.044807. Bootstrap 95 percent interval -0.053087 to -0.037115. Raw sign flip p 9.9999e-06 with 0 exceedances in 100000. Holm p 1.99998e-05. Decision material_disadvantage. McNemar discordant 36 method only correct and 232 logistic only correct.

Material wording follows the frozen rule only. It does not prove the true effect exceeds 0.01.

## Secondary pooled recomputation

scgpt accuracy 0.955404 balanced accuracy 0.956315 macro F1 0.956378 log loss 0.140962 Brier 0.008857 ECE 0.015236 errors 196.

geneformer accuracy 0.934699 balanced accuracy 0.936164 macro F1 0.936234 log loss 0.184787 Brier 0.012462 ECE 0.023310 errors 287.

logistic accuracy 0.979295 balanced accuracy 0.979723 macro F1 0.979729 log loss 0.069129 Brier 0.004088 ECE 0.007070 errors 91.

## Comparison against reported metrics

Fields compared 752 at absolute tolerance 1e-12. Discrepancies 0.

Not recomputed. truncation rates need detected_genes.npz and are outside the probabilities plus manifest scope of this review.

Not recomputed. fold training details and leakage controls cannot be checked from saved probabilities alone.

## Post hoc donor influence

scgpt donor differences negative 38 zero 2 positive 7 of 47. Median -0.021978 SD 0.023426. Leave one donor out range -0.024990 to -0.022846. Largest shift 0.001169. Most influential toward zero JP_RIK_H002 giving -0.022846. All leave one out points at or below minus 0.01 is True. Jackknife SE 0.003417. Leave one country out points JP -0.020683 KR -0.024790 SG -0.028012 TH -0.023908.

geneformer donor differences negative 44 zero 2 positive 1 of 47. Median -0.043011 SD 0.028095. Leave one donor out range -0.046007 to -0.042806. Largest shift 0.002001. Most influential toward zero JP_RIK_H117 giving -0.042806. All leave one out points at or below minus 0.01 is True. Jackknife SE 0.004098. Leave one country out points JP -0.042739 KR -0.047326 SG -0.045052 TH -0.044334.

## Post hoc country descriptive and equal country

JP donors 10 cells 938. scGPT donor mean -0.036342 SD 0.025539. Geneformer donor mean -0.052456 SD 0.036427. Pooled accuracy scGPT 0.949893 Geneformer 0.933902 logistic 0.986141. Descriptive only.

KR donors 11 cells 1041. scGPT donor mean -0.021476 SD 0.026288. Geneformer donor mean -0.036563 SD 0.025987. Pooled accuracy scGPT 0.956772 Geneformer 0.941402 logistic 0.977906. Descriptive only.

SG donors 22 cells 2051. scGPT donor mean -0.019473 SD 0.020472. Geneformer donor mean -0.044528 SD 0.022241. Pooled accuracy scGPT 0.956607 Geneformer 0.931741 logistic 0.976109. Descriptive only.

TH donors 4 cells 365. scGPT donor mean -0.025157 SD 0.023185. Geneformer donor mean -0.049886 SD 0.043923. Pooled accuracy scGPT 0.958904 Geneformer 0.934247 logistic 0.983562. Descriptive only.

scgpt equal country weighted difference -0.025612 with post hoc stratified bootstrap interval -0.033180 to -0.018191.

geneformer equal country weighted difference -0.045858 with post hoc stratified bootstrap interval -0.058161 to -0.035130.

Effective donor count under equal country weighting 32.8972.

## Post hoc class specific

B cells cells 564. Recall scGPT 1.000000 Geneformer 1.000000 logistic 1.000000. Pooled recall difference scGPT +0.000000 Geneformer +0.000000. Donor mean recall difference scGPT +0.000000 Geneformer +0.000000.

CD4 T cells cells 564. Recall scGPT 0.911348 Geneformer 0.859929 logistic 0.978723. Pooled recall difference scGPT -0.067376 Geneformer -0.118794. Donor mean recall difference scGPT -0.067376 Geneformer -0.118794.

CD8 T cells cells 564. Recall scGPT 0.875887 Geneformer 0.815603 logistic 0.945035. Pooled recall difference scGPT -0.069149 Geneformer -0.129433. Donor mean recall difference scGPT -0.069149 Geneformer -0.129433.

NK cells cells 564. Recall scGPT 0.966312 Geneformer 0.953901 logistic 0.966312. Pooled recall difference scGPT +0.000000 Geneformer -0.012411. Donor mean recall difference scGPT +0.000000 Geneformer -0.012411.

CD14 monocytes cells 564. Recall scGPT 0.957447 Geneformer 0.952128 logistic 0.975177. Pooled recall difference scGPT -0.017730 Geneformer -0.023050. Donor mean recall difference scGPT -0.017730 Geneformer -0.023050.

FCGR3A monocytes cells 558. Recall scGPT 0.983871 Geneformer 0.960573 logistic 0.989247. Pooled recall difference scGPT -0.005376 Geneformer -0.028674. Donor mean recall difference scGPT -0.005910 Geneformer -0.028369.

dendritic cells cells 549. Recall scGPT 0.959927 Geneformer 0.947177 logistic 0.985428. Pooled recall difference scGPT -0.025501 Geneformer -0.038251. Donor mean recall difference scGPT -0.025500 Geneformer -0.045620.

platelet or megakaryocyte lineage cells 468. Recall scGPT 0.995726 Geneformer 1.000000 logistic 0.997863. Pooled recall difference scGPT -0.002137 Geneformer +0.002137. Donor mean recall difference scGPT -0.004306 Geneformer +0.001773.

## Post hoc calibration

scgpt frozen ECE 0.015236. Equal width ECE 5 bins 0.015236 15 bins 0.015598 20 bins 0.018559. Equal count decile ECE 0.013511. Classwise ECE mean 0.004731. Mean confidence 0.968909 minus accuracy +0.013506. Donor equal weighted log loss 0.141159 Brier 0.008885 within donor ECE 0.034389.

geneformer frozen ECE 0.023310. Equal width ECE 5 bins 0.023310 15 bins 0.024270 20 bins 0.023978. Equal count decile ECE 0.022813. Classwise ECE mean 0.006977. Mean confidence 0.957487 minus accuracy +0.022788. Donor equal weighted log loss 0.185003 Brier 0.012492 within donor ECE 0.046237.

logistic frozen ECE 0.007070. Equal width ECE 5 bins 0.006883 15 bins 0.008263 20 bins 0.008628. Equal count decile ECE 0.006449. Classwise ECE mean 0.002686. Mean confidence 0.985741 minus accuracy +0.006446. Donor equal weighted log loss 0.068940 Brier 0.004082 within donor ECE 0.019439.

## Post hoc donor weighting

scgpt donor equal mean -0.024015. Pooled cell weighted difference -0.023891. Median donor difference -0.021978. Trimmed mean -0.023872. Donor t interval -0.030893 to -0.017137. Exact sign test p 3.12131e-06. Wilcoxon p 3.20741e-07.

geneformer donor equal mean -0.044807. Pooled cell weighted difference -0.044596. Median donor difference -0.043011. Trimmed mean -0.043170. Donor t interval -0.053056 to -0.036558. Exact sign test p 2.6148e-12. Wilcoxon p 5.66768e-09.

## Claim boundary

Bounded to sampled new AIDA donors under this allocation specific protocol. No balanced country claim. No country confirmatory claim. No universal unseen cohort claim. Private pretraining exposure cannot be excluded. Full cohort extraction stays NO GO. Publication and push stay blocked.
