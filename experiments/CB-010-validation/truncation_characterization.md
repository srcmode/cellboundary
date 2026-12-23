# CB010 truncation characterization and sensitivity design

## Scope and correction

This is a read-only analysis of the saved CB010 pilot predictions and embeddings plus the real Kang and Wilk pilot count matrices. CB010 artifacts were not changed and no new model inference was run.

The reported Wilk count of 614 cells sampled to maximum length is not the number actually truncated. The CB010 metric counted every cell whose retained sequence had 1199 genes. Two Wilk cells had exactly 1199 detected vocabulary genes and therefore lost no genes. The actual truncation counts are 612 of 2100 Wilk cells (29.14 percent) and 47 of 2567 Kang cells (1.83 percent). The Wilk truncation rate is 15.92 times the Kang rate.

A cell was classified as truncated here only when detected vocabulary genes exceeded 1199, because one of the 1200 sequence positions is the CLS token.

## Depth and vocabulary mapping

| Measure | Kang | Wilk |
|---|---:|---:|
| Pilot cells | 2567 | 2100 |
| Actually truncated | 47 (1.83%) | 612 (29.14%) |
| Exactly 1199 detected vocabulary genes | 0 | 2 |
| Median detected vocabulary genes | 498 | 980.5 |
| 75th percentile detected vocabulary genes | 711 | 1249.5 |
| 90th percentile detected vocabulary genes | 941 | 1472 |
| Maximum detected vocabulary genes | 1906 | 1881 |
| Median raw detected genes | 528 | 1000 |
| Median raw counts | 1239 | 1665.5 |
| Median counts per detected vocabulary gene | 2.539 | 1.681 |
| Median singleton fraction among detected vocabulary genes | 0.714 | 0.753 |
| Input gene columns | 35635 | 24591 |
| Unique vocabulary symbols retained | 26747 | 19663 |

Wilk median detected vocabulary genes are 1.97 times Kang, while median raw counts are only 1.34 times Kang. Vocabulary coverage does not explain the gap. Kang retained 26747 of 32938 unique input symbols (81.2 percent), and Wilk retained 19663 of 24590 (80.0 percent). The immediate cause is therefore the detected-gene distribution crossing the fixed 1199-gene cap, not a larger Wilk gene panel or better vocabulary mapping.

The likely upstream cause is a cohort-level assay and processing difference. Kang is pooled 10x Chromium PBMC data from lupus donors. Wilk is separately prepared Seq-Well PBMC data from healthy donors, supplied through a harmonized CELLxGENE object. Wilk cells carry more detected genes at only moderately higher UMI counts and have fewer counts per detected gene. That pattern is consistent with different capture, sequencing, gene filtering, and matrix-processing behaviour. It does not prove that Seq-Well chemistry alone caused the difference, because disease state, donor composition, cell-type composition, library preparation, sequencing depth, and harmonization are confounded across the two cohorts.

Among truncated cells, median omitted genes were 197 in Wilk and 82 in Kang. Median omitted fraction of detected vocabulary genes was about 14.1 percent in Wilk and 6.4 percent in Kang. Replaying the exact seeded CB010 gene sampling shows median retained raw-count mass of 0.858 in truncated Wilk cells and 0.940 in truncated Kang cells. Random sampling therefore removed more expression mass in Wilk, although retained genes still included most count mass because many omitted genes were low count.

## Donor pattern

Wilk truncation affected every donor but was uneven. H2 and H3 were highest at 36.87 and 36.94 percent. H4 was 32.96 percent, H5 28.10 percent, H1 25.84 percent, and H6 13.73 percent. Median detected vocabulary genes ranged from 798 in H6 to 1093 in H3. This donor gradient supports a library depth or capture component within Wilk, rather than a single donor anomaly.

Kang truncation was sparse in every donor, ranging from 0.40 percent in donor 107 to 2.85 percent in donor 1039. No Kang donor approached the Wilk donor rates.

Full donor counts, medians, and accuracies are in `truncation_summary.json`.

## Label pattern

Wilk truncation was concentrated in transcriptionally richer myeloid populations. FCGR3A+ Monocytes had 128 of 268 cells truncated (47.76 percent), Dendritic cells 124 of 269 (46.10 percent), and CD14+ Monocytes 115 of 300 (38.33 percent). CD8 T cells were 26.67 percent, Platelet 22.22 percent, B cells 17.33 percent, NK cells 16.67 percent, and CD4 T cells 16.33 percent.

Kang showed the same qualitative label ordering at much lower rates. Dendritic cells were highest at 21 of 203 (10.34 percent), followed by CD14+ Monocytes at 3.25 percent and FCGR3A+ Monocytes at 2.46 percent. CD4 T cells and NK cells had no truncated pilot cells.

Truncation is therefore not missing at random. It is associated with donor, label, detected genes, and counts. Any simple truncated versus non-truncated performance contrast is confounded by cell identity and depth.

## Saved prediction analysis

| Cohort and subgroup | n | scGPT accuracy | Logistic accuracy | scGPT minus logistic | scGPT ECE | Logistic ECE |
|---|---:|---:|---:|---:|---:|---:|
| Kang truncated | 47 | 0.6809 | 0.8723 | -0.1915 | 0.2254 | 0.1177 |
| Kang not truncated | 2520 | 0.8651 | 0.8905 | -0.0254 | 0.0721 | 0.0595 |
| Kang 1000 to 1199 genes | 128 | 0.8750 | 0.9063 | -0.0313 | 0.0589 | 0.0552 |
| Kang 1200 to 1400 genes | 39 | 0.7692 | 0.8974 | -0.1282 | 0.1408 | 0.0875 |
| Wilk truncated | 612 | 0.9542 | 0.9199 | +0.0343 | 0.0261 | 0.0547 |
| Wilk not truncated | 1488 | 0.9120 | 0.8864 | +0.0255 | 0.0487 | 0.0712 |
| Wilk 1000 to 1199 genes | 382 | 0.9372 | 0.9319 | +0.0052 | 0.0350 | 0.0576 |
| Wilk 1200 to 1400 genes | 311 | 0.9678 | 0.9325 | +0.0354 | 0.0143 | 0.0480 |

The Wilk result gives no evidence that truncation harmed aggregate classification in the saved run. Truncated Wilk cells had higher scGPT accuracy and lower ECE than non-truncated cells. That must not be read as truncation helping. Truncated cells are deeper and enriched for labels that scGPT classified especially well. The near-threshold contrast also favours cells just above the cap, again consistent with depth and label confounding.

Kang truncated cells performed much worse under scGPT than logistic regression. The subgroup is only 47 cells and is dominated by Dendritic cells and monocytes, so it is a warning signal rather than a stable estimate of truncation harm. It does show that the Kang deficit was not confined to truncated cells, because scGPT also trailed logistic by 0.0254 among the 2520 non-truncated cells.

Mean scGPT confidence was 0.9739 for truncated Wilk cells and 0.9606 for non-truncated Wilk cells. For Kang it was 0.8920 for truncated cells and 0.9372 for non-truncated cells. Confidence therefore tracked the observed subgroup accuracy direction in both cohorts.

## Saved embedding geometry

All saved embeddings remained finite and unit norm. Mean cosine to the leave-one-out own-label centroid was 0.9915 for truncated Wilk cells and 0.9912 for non-truncated Wilk cells. Mean cross-donor 10-nearest-neighbour label purity was 0.8923 for truncated Wilk cells and 0.8674 for non-truncated Wilk cells.

For Kang, mean own-label centroid cosine was 0.9814 for truncated cells and 0.9848 for non-truncated cells. Cross-donor 10-nearest-neighbour label purity was 0.6851 for truncated cells and 0.7865 for non-truncated cells.

These geometry checks are descriptive only. They use saved labels and cannot separate truncation from donor, label, and depth. They support the same conclusion as predictions. No aggregate Wilk embedding degradation is visible, while the small Kang truncated subgroup looks weaker.

## Controlled sensitivity experiment

### Fixed population and controls

Use all 4667 CB010 pilot cells for final classification. Reuse saved embeddings byte for byte for the 4008 non-truncated cells. Run new inference only for the 659 actually truncated cells, plus a fixed parity-control set containing non-truncated and near-threshold cells. Preserve barcode order, donor folds, labels, checkpoint, vocabulary, normalization, binning, CLS handling, and head settings.

Do not overwrite CB010. Write every arm under a new validation directory with its own config, seed list, gene-selection manifest, embeddings, full probabilities, predictions, metrics, execution log, and audit file.

### Arms

Arm A is the saved CB010 result. It used seeded random sampling of 1199 detected vocabulary genes for truncated cells.

Arm B is deterministic top-expression selection. For each truncated cell, retain the 1199 detected vocabulary genes with highest total-count-normalized log expression. Break ties by vocabulary ID. This tests whether random omission of informative high-expression genes matters.

Arm C is five independent seeded random-sampling replicates for truncated cells. This estimates stochastic embedding and prediction variance from the official-style sampling step while holding every other input fixed.

Arm D is expression-stratified selection. Allocate the 1199 positions across expression bins in proportion to detected genes in each bin, then retain highest-expression genes within each bin with vocabulary ID tie breaks. This tests whether preserving the expression distribution is safer than either random or top-expression selection.

Arm E is exploratory full-length inference using all detected genes up to 1906. It must not be called official scGPT protocol. Run it only if official-package parity, memory, and numerical-stability gates pass. Its purpose is to estimate the information lost by the cap, not to replace the checkpoint protocol silently.

### Heads and folds

Use identical leave-one-donor-out folds. Kang has 8 donor folds and Wilk has 6 donor folds.

Evaluate two head protocols for every arm. First, retrain the original LODO scaler and logistic head from saved CB010 embeddings and apply each fold head unchanged to alternative embeddings. This isolates representation change. Second, retrain the scaler and logistic head separately within each arm and fold. This estimates deployable performance under that gene-selection rule. Gene selection for the logistic count baseline remains training-donor only and is unchanged.

### Metrics and audit

Record per-cell embedding cosine distance from Arm A, prediction flips, confidence change, and correctness change. Report accuracy, balanced accuracy, macro F1, log loss, Brier score, ECE, error-detection AUROC, and selective accuracy for each cohort, each donor, truncated cells, non-truncated cells, and near-threshold bands. Use donor bootstrap paired intervals and McNemar discordance for arm contrasts. Save full probability matrices.

The Scientific Auditor must verify barcode order, donor leakage, exact gene lists, seed replay, finite unit-norm embeddings, probability row sums within 1e-6, unchanged non-truncated embeddings, and independent metric recomputation from saved probabilities.

### Compute estimate and failure gates

Benchmark the 32 longest truncated cells before any full arm. CB010 averaged about 0.96 seconds per pilot cell overall, but truncated cells use maximum sequence length. Budget 20 to 30 minutes per 659-cell arm on the same 4-CPU host. Stop and re-estimate if the benchmark projects more than 45 minutes per arm. Five random replicates therefore need a separate protocol check after the first replicate timing is known.

Stop the sensitivity run if official parity fails, barcode or fold identity changes, embeddings are non-finite or not unit norm, probabilities do not sum to one within tolerance, non-truncated controls change beyond numerical tolerance, or projected runtime exceeds the approved cap. Record the failure and do not substitute simulated or substitute embeddings.

### Materiality and decision rule

Treat truncation sensitivity as material if any prespecified arm changes paired accuracy by at least 0.01 in either cohort, flips predictions for at least 2 percent of truncated cells, or produces a donor-bootstrap interval for the arm difference that excludes zero. Report random-replicate variance separately from systematic gene-selection effects.

Recommendation is NO-GO for full-cohort extraction until official inference parity, pretraining-overlap evidence, and this truncation sensitivity analysis pass. The saved Wilk result does not show aggregate truncation harm, but 29.14 percent exposure is too large to ignore, and the Kang truncated subgroup is too weak to dismiss the risk.
