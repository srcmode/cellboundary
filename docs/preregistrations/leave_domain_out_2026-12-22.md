# Leave donor and cohort out evaluation preregistration

Registered 2026-12-22 (Asia/Dubai) before any leave cohort out performance
inspection, at repository commit f37243f1e09cda978144d9bc4bfec4534c466a39.
Only already known within cohort results (CB004, CB010, CB015 reports) and
label, donor, and artifact metadata were inspected to write this plan. No
cross cohort head has been fitted and no cross cohort performance has been
computed or viewed.

## Question

When a linear head is trained on frozen foundation model embeddings from
one PBMC cohort and tested on a different cohort, with no donor overlap
and no new foundation model inference, how well does annotation transfer
across cohorts, and how does that compare between scGPT blood and
Geneformer V1-10M embeddings saved by CB004, CB010, and CB015?

## Domains and separation

- Domain means cohort. Donor is nested inside cohort. Leave cohort out
  therefore also leaves every test donor out of head training. Within
  cohort leave one donor out results already exist (CB004, CB010, CB015)
  and are not recomputed or re inspected here.
- Cohorts: Kang GSE96583 control arm pilot cells (8 donors, cap 50 per
  donor label, CB004/CB010 identical pilot), Wilk GSE150728 healthy pilot
  cells (6 donors, cap 50, identical pilot), AIDA Data Freeze v2 pilot
  cells (20 donors, cap 20, CB015). Pilot sampling is part of each saved
  artifact and cannot be undone; class balance differs from full cohorts
  and differs between cohorts.
- Primary design: all six ordered train cohort to test cohort pairs
  (Kang to Wilk, Wilk to Kang, Kang to AIDA, AIDA to Kang, Wilk to AIDA,
  AIDA to Wilk), separately for scGPT blood embeddings (512 dims, CB010
  Kang/Wilk, CB015 AIDA) and Geneformer V1-10M embeddings (256 dims,
  CB004 Kang/Wilk, CB015 AIDA). Secondary design: leave one cohort out
  pooled training on the other two cohorts, tested on the held cohort,
  same two embedding sets. No other pairing, pooling, or weighting.
- Head protocol identical to CB004/CB010/CB015: StandardScaler fitted on
  training cohort cells only, then LogisticRegression C=1.0, lbfgs,
  max_iter 1000. No class weighting, no calibration fitting, no threshold
  tuning, no test cohort statistics in any fitted object. Embedding
  preprocessing is whatever CB004, CB010, and CB015 froze; it is not
  redone. In particular scGPT seeded gene sampling and truncation burden
  and Geneformer rank token truncation differ by cohort and remain
  confounders.
- No count based logistic baseline is fitted in this experiment, because
  that would require new feature harmonization across cohorts beyond the
  saved embeddings. Historical CB-003 count based Kang/Wilk transfer is
  already known context only and is not a paired comparator here.

## Label harmonization and incompatibility gate

Primary task uses 7 shared broad classes with this fixed map. Kang and
Wilk labels are already in CB004/CB010 form. AIDA broad labels map as
B cells to B cells, CD4 T cells to CD4 T cells, CD8 T cells to CD8 T
cells, NK cells to NK cells, CD14 monocytes to CD14+ Monocytes, FCGR3A
monocytes to FCGR3A+ Monocytes, dendritic cells to Dendritic cells.

Excluded from every arm: Kang Megakaryocytes, Wilk Platelet, and AIDA
platelet or megakaryocyte lineage. These are not identical labels, the
same exclusion CB-003 applied to transfer. Expected retained cells after
exclusion, from metadata only: Kang 2445, Wilk 2037, AIDA 2674.

Known label incompatibilities that do not block execution but bound every
claim: AIDA B cells exclude memory_B_IGHMhi and memory_B_IGHMlo because
of the CB015 label map flaw (REQUIRES_REVISION), so the AIDA B cell class
is a narrowed subset; AIDA CD4 includes Treg and cytotoxic CD4 author
labels; dendritic cell composition differs (AIDA cDC1, cDC2, pDC,
DC_SIGLEC6hi; Wilk DC plus pDC; Kang deposited Dendritic cells); Kang
donors have lupus and pooled capture, Wilk is healthy Seq-Well with
separate libraries, AIDA is healthy 10x 5 prime v2 across countries and
sites. Annotation provenance differs in all three cohorts. Labels are
annotation derived, not sorted ground truth.

Execution gate, checked before any head is fitted: every retained cell
has a mapped label, all 7 classes are present in every train and test
cohort, embedding row counts match prediction metadata row counts for
each cohort and model, embeddings are finite, and donor sets are
disjoint between train and test cohorts. If any check fails, execution
stops, the failure is preserved, and no relabeling or repair is done
under this preregistration. A prespecified sensitivity arm repeats the
primary pairs on 6 classes excluding B cells entirely, to bound the
CB015 narrowed B cell definition. It is reported beside, never instead
of, the primary 7 class result.

## Endpoints and analysis, fixed before execution

- Primary endpoint per ordered pair and model: pooled test accuracy and
  macro F1 on the 7 class task. Primary contrast: scGPT minus Geneformer
  accuracy on identical test cells, paired.
- Secondary: balanced accuracy, log loss, Brier, ECE (10 equal width
  bins), error detection AUROC and AUPRC from confidence, selective
  accuracy at 80 and 90 percent coverage, per class recall, confusion
  matrix, per test donor accuracy with donor mean and SD, and the pooled
  leave one cohort out arms. Metrics use src/cellboundary/metrics.py.
- Uncertainty: donor cluster bootstrap over test donors only (2000
  resamples, seed 20261222) for accuracy and for the paired scGPT minus
  Geneformer accuracy difference, resampling whole test donors with
  replacement and pooling their cells. With 6 Wilk and 8 Kang test
  donors these intervals are coarse and are reported as such. No p value
  driven claim is made; material difference means absolute paired
  accuracy difference at least 0.01 with the bootstrap interval excluding
  zero, the CB015 materiality convention.
- Full probabilities for every arm are saved with cell identity, donor,
  cohort, true label, predicted label, and confidence. An audit script
  or audit section recomputes headline metrics from saved probabilities
  and verifies the execution gate checks, probability row sums, and
  donor disjointness. Audit results are saved in the experiment folder.

## Claim boundary

This measures linear head transfer of frozen embeddings between three
pilot samples under different chemistry, disease, depth, site, sampling
cap, truncation burden, and annotation protocol. Pretraining overlap is
unresolved and differs by cohort (see
docs/provenance/pretraining_overlap_2026-12-22.md), so no arm is clean
unseen cohort generalization for the foundation model itself, even though
head training donors are disjoint. Results do not establish clinical
validity, ancestry generalization, or superiority of either model beyond
these checkpoints, embeddings, heads, and pilot cells. Negative or
near chance transfer is a result and is preserved without design changes.
