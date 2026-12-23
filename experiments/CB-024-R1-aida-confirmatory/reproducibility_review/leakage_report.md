# CB024 R1 leakage and preprocessing review

This review is post hoc. It does not replace the frozen headline. No new
extraction and no model inference were run. Sensitivity used saved
embeddings and saved probabilities only.

## Bottom line

No fold leakage was found. Test donor, sample, and library never enter
training in any of the 47 leave one donor out folds. Identity alignment
between manifest, embeddings, probabilities, and detected genes checks
pass. The headline deficit is not explained by donor leakage, class
weighting, or a single Singapore effect.

The serious threats are interpretation threats. The comparison is
pipeline against pipeline. Logistic sees continuous log values for the
top 2000 variance genes chosen inside each training fold. scGPT sees a
random 1199 gene subset in 86.8 percent of
cells after per cell quantile binning. Geneformer sees the top 2048
ranked tokens and is truncated in 50.5 percent
of cells. Author labels are expression derived and ambiguous labels were
excluded before sampling. Those facts can favor direct gene logistic and
they narrow what the result proves about representations alone.

## Threat table

| Threat | Severity | Direction | Evidence summary |
| --- | --- | --- | --- |
| Fold donor sample library leakage | none found | none | No test donor, sample, or library in training across 47 folds. Scaler and logistic gene selection fit on training donors only in runner code. |
| Identity misalignment | none found | none | Source rows and selected row index align across manifest, embeddings, and probabilities. Fingerprints match. Probability rows sum to one. |
| Prior cohort overlap | moderate | weakens independence, not fold validity | Donor, sample, source row, and barcode overlap with CB015 and CB018 are all zero. Library overlap is 37 of 37 prior libraries and 1855 R1 cells sit in those libraries. New donors are not new batches relative to prior exploratory work. |
| Preprocessing asymmetry | high | favors logistic | Gene universe, normalization denominator, value encoding, sequence cap, pooling, dimension, scaler, and solver settings all differ. Nominal C 1.0 is not comparable across 2000 gene features and 512 or 256 embedding features. |
| scGPT truncation and random gene loss | high | favors logistic | Median detected vocabulary genes 2090. Truncated cells 3816 of 4395. Mean retained share of detected vocabulary genes 0.611. Gene choice above 1199 is seeded random sampling, not ranked by expression. |
| Geneformer truncation | moderate | favors logistic | Median detected vocabulary genes 2059. Truncated cells 2219 of 4395. Mean retained share 0.886. Truncation keeps highest rank value tokens, so loss is structured rather than random. |
| Label construction and exclusion | moderate | favors direct gene methods and raises all accuracies | Twenty six author labels merge into eight broad classes. Nine author labels are excluded. Excluded share in scope ranges from 6.8 percent to 11.2 percent by country. Ambiguous T, myeloid, MAIT, gamma delta T, ILC, double negative T, plasma, and HSPC cells never enter the task. |
| Donor eligibility and cap sampling | moderate | narrows population | Every selected donor has at least five cells in every class including platelet and dendritic cells. Cap 12 near balances classes. This is not natural PBMC composition and not a random donor sample from AIDA. |
| Class imbalance inside donor accuracy | low | small | Pooled classes range from 468 to 564 cells. Balanced accuracy and pooled accuracy tell the same story for every method. Class weighted head sensitivity below does not reverse either deficit. |
| Singapore dominance | moderate | allocation specific estimand | Singapore is 22 of 47 donors and 46.7 percent of cells. Country donor mean differences are negative in all four countries for both models, so Singapore alone does not create the sign. Thailand has only four donors and no country claim is supported. |
| Pretraining exposure | low for sign, moderate for wording | would favor foundation models | No evidence of public AIDA availability before either corpus cutoff and private sharing cannot be excluded. Exposure cannot explain a foundation deficit. It still blocks a proven decontaminated claim. |
| Head regularization | low to moderate | tested post hoc | Alternative C values, no scaler, balanced class weight, LDA, and nearest centroid on saved embeddings do not reverse either donor mean deficit. Best post hoc heads must not be selected as a corrected headline. |
| Frozen head exact reproduction | low | tiny numerical shift | Refit on saved embeddings agrees with saved predictions on 99.91 percent of scGPT cells and 99.93 percent of Geneformer cells, with max probability differences near 0.05. Donor mean shifts are below 0.0003. Exact bitwise head reproduction is not shown, likely solver and threading numerics, and it cannot move the decision. |
| Batch structure inside R1 | moderate | narrows transfer claim | Libraries are disjoint inside R1 and each library maps to one selected donor. Training still includes same country donors and the same assay. Country, population, and site structure remain entangled. This tests new donor transfer inside AIDA, not new site or new assay transfer. |

## Preprocessing differences in detail

Logistic baseline. Counts over all 35477 gene columns are normalized by
total counts over all genes to 10000, then log1p. Inside each training
fold, genes detected in fewer than three training cells are penalized and
the top 2000 by population variance of log normalized values are kept.
No scaler. LogisticRegression C 1.0, lbfgs, max_iter 300, tol 0.001, no
class weight. Feature values stay continuous and marker genes can receive
direct large weights.

scGPT. Duplicate symbols are summed and only vocabulary genes are kept.
Saved chunk mapping shows 23969 unique vocabulary symbols retained from
35477 input columns with zero duplicate symbol columns collapsed.
Normalization divides by the collapsed vocabulary total, not the all gene
total. Values are log1p, then per cell quantile binned into 51 bins over
detected genes only, with seeded random tie spreading. Above 1199
detected vocabulary genes, genes are sampled at random with seed 20261220
plus source row. CLS embedding is L2 normalized, dimension 512. Head uses
StandardScaler on training donors and LogisticRegression C 1.0,
max_iter 1000, tol 0.0001.

Geneformer. Ensembl IDs map through frozen dictionaries and only token
dictionary genes are kept. Saved chunk mapping shows 19512 kept genes
from 35477 input columns with zero collapsed duplicate columns. Rank
value uses count divided by total counts over all genes, scaled by 10000,
divided by gene median from Genecorpus 30M. Tokens rank descending and
truncate at 2048. Embedding is mean of last hidden states over non pad
tokens, dimension 256, with no L2 normalization in the runner. Head uses
the same scaler and logistic settings as scGPT.

The denominator difference matters. Logistic and Geneformer normalize by
all gene total counts. scGPT normalizes by vocabulary collapsed total.
The value difference matters more. Logistic keeps magnitude. scGPT keeps
within cell quantile bin and then randomly drops most detected genes in
most cells. Geneformer keeps rank order only and drops low rank tokens.
A fair representation claim would need matched information access or a
preprocessing parity arm. The frozen protocol explicitly does not claim
official preprocessing equivalence, and this review agrees that the
headline is a frozen pipeline result.

## Truncation evidence

scGPT truncated accuracy is 0.9502 on
3816 cells against logistic
0.9769 on the same cells. Untruncated scGPT
accuracy is 0.9896 on 579
cells against logistic 0.9948. The untruncated
subset is small and has low detected gene counts, so this split is
descriptive and confounded. It does not prove truncation caused the gap.
It does show the gap is present in both subsets.

Geneformer truncated accuracy is 0.9324 on
2219 cells against logistic
0.9766. Untruncated Geneformer accuracy is
0.9370 on 2176 cells
against logistic 0.9821. Same confounding
warning applies.

Detected gene medians differ by broad label, so truncation burden is not
uniform across classes. Full class, country, author label, and detected
quartile tables are in leakage_sensitivity.json.

## Singapore and country influence

scGPT donor mean difference by country is Japan -0.0363, Korea
-0.0215, Singapore -0.0195, Thailand -0.0252.
Equal country weighting gives
-0.025612 against the
primary -0.024015.
Removing Singapore gives -0.028012 over
25 donors.

Geneformer donor mean difference by country is Japan -0.0525,
Korea -0.0366, Singapore -0.0445, Thailand
-0.0499. Equal country weighting gives
-0.045858 against
the primary -0.044807.
Removing Singapore gives -0.045052 over
25 donors.

Singapore dominance changes the estimand and precision. It does not
create the negative sign in this sample.

## Post hoc head sensitivity on saved embeddings

Frozen head reproduction first. scGPT max absolute probability difference
against saved probabilities is
0.0516 with prediction
agreement 0.9991. Geneformer
max absolute probability difference is
0.0549 with prediction
agreement 0.9993. Reproduction
is near but not exact. Four scGPT predictions and three Geneformer
predictions flip, and donor mean difference shifts by about 0.000007 for
scGPT and 0.000239 for Geneformer. That is a low severity numerical
reproducibility note, not leakage, and it cannot move either decision.

No p values or intervals are attached below. These heads were chosen
after the headline was known. Selecting the best row would be tuning on
the test donors through repeated leave one donor out evaluation.

scGPT heads against frozen logistic probabilities.

| Head | Pooled accuracy | Balanced accuracy | Donor mean difference | Donors better | Donors worse |
| --- | --- | --- | --- | --- | --- |
| logistic_scaler_C0.01 | 0.9490 | 0.9502 | -0.030581 | 1 | 41 |
| logistic_scaler_C0.1 | 0.9554 | 0.9564 | -0.024152 | 6 | 38 |
| logistic_scaler_C1 | 0.9554 | 0.9563 | -0.024008 | 7 | 38 |
| logistic_scaler_C10 | 0.9509 | 0.9519 | -0.028620 | 5 | 38 |
| logistic_scaler_C100 | 0.9472 | 0.9483 | -0.032302 | 3 | 38 |
| logistic_no_scaler_C1 | 0.9131 | 0.9151 | -0.066410 | 0 | 47 |
| logistic_scaler_C1_class_weight_balanced | 0.9554 | 0.9563 | -0.024008 | 7 | 38 |
| lda_shrinkage_auto_scaler | 0.9559 | 0.9569 | -0.023652 | 3 | 40 |
| nearest_centroid_euclidean_scaler | 0.8844 | 0.8871 | -0.095085 | 0 | 47 |

Geneformer heads against frozen logistic probabilities.

| Head | Pooled accuracy | Balanced accuracy | Donor mean difference | Donors better | Donors worse |
| --- | --- | --- | --- | --- |
| logistic_scaler_C0.01 | 0.9322 | 0.9336 | -0.047378 | 0 | 47 |
| logistic_scaler_C0.1 | 0.9388 | 0.9401 | -0.040857 | 1 | 44 |
| logistic_scaler_C1 | 0.9349 | 0.9364 | -0.044568 | 1 | 44 |
| logistic_scaler_C10 | 0.9263 | 0.9279 | -0.053188 | 1 | 46 |
| logistic_scaler_C100 | 0.9160 | 0.9180 | -0.063378 | 0 | 47 |
| logistic_no_scaler_C1 | 0.9408 | 0.9421 | -0.038718 | 0 | 47 |
| logistic_scaler_C1_class_weight_balanced | 0.9347 | 0.9362 | -0.044812 | 1 | 44 |
| lda_shrinkage_auto_scaler | 0.9322 | 0.9337 | -0.047469 | 0 | 46 |
| nearest_centroid_euclidean_scaler | 0.8305 | 0.8342 | -0.149130 | 0 | 47 |

Frozen logistic pooled accuracy is
0.9793 and balanced accuracy is
0.9797. Regularization, class
weighting, and LDA move the foundation readouts within a narrow band and
none reaches logistic. Scaler removal helps Geneformer and hurts scGPT
badly, which fits L2 normalized scGPT embeddings against unnormalized
Geneformer mean pooled embeddings with median norm near 10.3. Nearest
centroid is far worse for both. Head
choice is therefore not a plausible sole explanation. This does not rule
out fine tuning, different pooling, longer context, or official
preprocessing, none of which can be tested from saved embeddings alone.

## Label and selection notes

The complete label gate is a strength. Every observed author label is
mapped or excluded before donor selection, with zero unlisted labels.
The weakness is construct scope. Broad classes merge naive, memory,
atypical, unknown, cytotoxic, and regulatory states where the map says
so. Excluded labels remove several hard or ambiguous populations.
Platelet is a single author label mapped to platelet or megakaryocyte
lineage, while dendritic cells merge cDC1, cDC2, pDC, and SIGLEC6 high
DC. The pooled gap concentrates in CD4 and CD8 T cells. B cells are
perfect for all three methods and platelet accuracy is near perfect for
all three, so easy broad classes dilute the donor mean difference rather
than create it. Small author labels such as cytotoxic CD4 and effector
memory CD4 show very low accuracy for every method, which marks label
heterogeneity inside the broad CD4 class. Per author label accuracy in
the JSON shows the full pattern without changing the frozen task.

Eligibility also selects donors with enough platelet and dendritic cells
to reach five in every class. In scope class support shows platelet
donors with at least five cells are far fewer than CD4 donors. The
sampled task is balanced by design. Real deployment composition,
rare class prevalence, and donor eligibility in clinic are outside the
estimand.

## What would resolve the main threats

A new preregistered arm with preprocessing parity or information matched
baselines, for example logistic restricted to the same retained genes per
cell, logistic on binned values, and foundation embeddings with ranked
rather than random gene retention where the model allows it. A label
arm retaining excluded ambiguous labels as their own classes or as an
open set rejection task. A site held out or assay held out design for
batch transfer. A pretraining manifest or fingerprint audit for exact
cells. None of that is done here, and none can be inferred from saved
embeddings alone.

## Verdict

Leakage controls pass. Interpretation needs the narrow claim. Frozen
scGPT blood and Geneformer V1 10M pipelines, with this preprocessing and
linear heads, underperform direct gene logistic regression on new AIDA
donors under this allocation. The result does not prove the underlying
representations are worse under matched preprocessing, fine tuning, or a
natural composition task. Singapore dominance, prior library reuse,
label exclusion, and truncation must stay beside the headline whenever
it is reported.
