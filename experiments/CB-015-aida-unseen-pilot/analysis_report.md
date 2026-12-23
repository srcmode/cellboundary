# CB015 AIDA bounded unseen cohort pilot

## Question
Do frozen scGPT blood and Geneformer V1-10M representations improve donor held out PBMC annotation over logistic regression on a bounded AIDA Data Freeze v2 pilot with no evidence of public availability before model corpus cutoffs.

## Design
Exact pinned AIDA asset SHA256 9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e. Twenty healthy donors were selected by the hashed donor label amendment before sampling or performance inspection. Cap was 20 cells per donor broad label. Selected cells 2900. Classes were B cells, CD4 T cells, CD8 T cells, NK cells, CD14 monocytes, FCGR3A monocytes, dendritic cells, platelet or megakaryocyte lineage. Identical cells and leave one donor out folds were used for every method. Full probabilities are saved.

Runtime gate decision PASS. scGPT projected 1.882 hours. Geneformer projected 0.880 hours. Combined projected 2.829 hours. Peak gate RSS 1.654 GiB.

## Results
scGPT accuracy 0.9397, balanced accuracy 0.9435, macro F1 0.9438, log loss 0.1895, Brier 0.0929, ECE 0.0236, error AUROC 0.9006, error AUPRC 0.3509.

Geneformer accuracy 0.9248, balanced accuracy 0.9297, macro F1 0.9303, log loss 0.2132, Brier 0.1116, ECE 0.0310, error AUROC 0.9037, error AUPRC 0.4179.

Logistic accuracy 0.9734, balanced accuracy 0.9744, macro F1 0.9748, log loss 0.0855, Brier 0.0428, ECE 0.0089, error AUROC 0.9403, error AUPRC 0.2875.

Paired scGPT minus logistic accuracy difference -0.0338 with donor bootstrap 95 percent interval -0.0433 to -0.0238. Decision material_disadvantage.

Paired Geneformer minus logistic accuracy difference -0.0486 with donor bootstrap 95 percent interval -0.0569 to -0.0392. Decision material_disadvantage.

Per donor, per country, per label, confusion matrices, calibration bins, selective accuracy, prediction agreement, confidence saturation, and McNemar counts are in metrics.json.

## Interpretation
This is bounded transfer evidence for sampled AIDA donors under the frozen protocol only. It does not prove universal unseen cohort generalization, clinical utility, ancestry generalization, official preprocessing equivalence, or absence of private pretraining exposure.

## Limitations
Private pre-release sharing cannot be excluded. Author annotations remain label provenance. Country, site, batch, age, sex, population group, depth, and detected genes remain confounders. Pilot cap changes class balance. One checkpoint per model, frozen embeddings, and linear heads were tested. Official Tier 2 preprocessing equivalence is not claimed. Full cohort extraction remains NO GO.

## Independent review revision

Verdict REQUIRES_REVISION. Memory B labels memory_B_IGHMhi and memory_B_IGHMlo were omitted from the B cell map. They contributed 28883 of 77223 unambiguous healthy noncontrol B cells, 37.4 percent. Selected B cells therefore exclude IGHM high and IGHM low memory B cells. This result is exploratory under that narrowed B cell definition unless a newly amended rerun includes both labels.

Allocation was JP 5 KR 5 SG 6 TH 4. India was absent because its author labels could not support eight classes. Donors were label complete and high yield. scGPT sampled genes in 2580 of 2900 cells. Geneformer truncated 1444 of 2900 cells.

Defensible conclusion is both frozen foundation representations were materially worse than logistic regression under this sampled donor design and narrowed label definition. This is not positive bounded transfer evidence.
