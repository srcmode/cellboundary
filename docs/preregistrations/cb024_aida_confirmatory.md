# CB024 confirmatory AIDA design

Registered 2026-12-22. Design only. No execution. No new donor selection.
No new AIDA performance inspection. Execution needs a protocol amendment after
this design and resource check.

## Question and scope

Do frozen scGPT blood and Geneformer V1 10M representations improve
donor held out PBMC annotation over logistic regression on a new AIDA
donor sample that is disjoint from CB015 and CB018 donors.

Scope is healthy AIDA donors from Japan Korea Singapore and Thailand
whose author labels support all eight classes. India is outside scope
because its author labels cannot support the eight class design. No
claim covers India or all AIDA or ancestry in general.

## Data and overlap boundary

Use pinned AIDA Data Freeze v2 asset already on disk. Dataset ID
c838aec3-03ef-4398-b882-0e3912abfff0. Version ID
f89a12c2-7a3b-415b-ab87-bbc550fe17f4. SHA256
9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e.
Licence record is CC BY 4.0 public matrix with attribution. No new
download. No FASTQ. No genotype data. Exclude six Lonza controls.

Safe overlap claim stays no evidence of public availability before
scGPT blood and Geneformer V1 cutoffs. Private sharing cannot be
excluded. Geneformer V2 stays excluded.

## Complete label gate

Before donor selection or sampling, enumerate every author_cell_type
value in eligible metadata. Every value must appear exactly once in
the frozen map below as mapped or excluded. Any unlisted value stops
the study before sampling. No label may be added after performance
inspection. Map file and label counts by country are hashed before
sampling.

Mapped to B cells. naive_B memory_B_unknown atypical_B B_unknown
memory_B_IGHMhi memory_B_IGHMlo.

Mapped to CD4 T cells. CD4+_T_naive CD4+_T_cm CD4+_T_em Treg
CD4+_T_cyt CD4+_T_unknown.

Mapped to CD8 T cells. CD8+_T_naive CD8+_T_GZMBhi CD8+_T_GZMKhi
CD8+_T_unknown.

Mapped to NK cells. CD16+_NK CD56+_NK NK_unknown.

Mapped to CD14 monocytes. CD14+_Monocyte.

Mapped to FCGR3A monocytes. CD16+_Monocyte.

Mapped to dendritic cells. cDC2 cDC1 pDC DC_SIGLEC6hi.

Mapped to platelet or megakaryocyte lineage. Platelet.

Excluded before sampling. T_unknown Myeloid_unknown MAIT gdT_GZMKhi
gdT_GZMBhi ILC dnT Plasma_Cell CD34_HSPC.

Gate checks. Each mapped class must have at least 500 eligible cells
overall and at least 30 donors with five or more cells in that class.
Each selected donor must have at least five cells in every class.
Excluded fraction is reported by country and donor. If any gate fails
the study stops and is reported as infeasible. Classes are not merged
or dropped to rescue feasibility.

## New donor sample

Target 60 new donors disjoint from all CB015 and CB018 donor IDs.
Allocation is Japan 18 Korea 18 Singapore 16 Thailand 8. Thailand cap
reflects library disjointness risk found before CB015. If Thailand
cannot supply eight library disjoint donors the study stops for a protocol decision. Allocation is not silently moved.

Eligible donor rules are healthy normal disease blood primary data
required metadata present raw integer counts at least five cells in
each class and no shared library with another selected donor. Sample
and library IDs must be present. Donor selection uses metadata and
label counts only. No model output or accuracy is viewed.

Selection seed is 20261222. Within country sort eligible donors by
SHA256 of seed plus donor ID. Use round robin across population group
and sex where metadata permits while preserving random order inside
each stratum. Record eligible pool size exclusions selected IDs and
reserve order before sampling. Replacement is allowed only before
sampling and only for metadata gate failure using next reserve donor
in same country. No replacement after embedding or performance work.

Sampling cap is 12 cells per donor class. Maximum cells is 5760.
Sampling seed is 20261222. Sample without replacement inside donor
class. Save barcode donor country population sex age sample library
author label broad label detected genes and total counts. Identical
cells and folds serve every method.

## Power and sample size

Donor is the independent unit. Planning values come from CB018 donor
paired differences. scGPT minus logistic mean was minus 0.0333 with
donor standard deviation 0.0228. Geneformer minus logistic mean was
minus 0.0472 with donor standard deviation 0.0170. These are planning
inputs only and are not confirmatory evidence.

Normal approximation at two sided alpha 0.05 gives 41 donors for
80 percent power and 55 donors for 90 percent power to detect 0.01
paired accuracy difference under scGPT planning standard deviation.
Geneformer needs 23 and 31 donors under its planning standard
deviation. Sixty donors therefore covers the larger planning case
with small allowance for donor loss. If true donor standard deviation
is 25 percent larger then 60 donors gives about 80 percent power for
0.01 and higher power for 0.015. Result can still be inconclusive and
must be reported that way.

Cell cap 12 instead of 20 can raise donor difference variance. This
risk is accepted in power sensitivity above. No interim power check
using CB024 performance is allowed.

## Methods and leakage controls

Methods are frozen scGPT blood CLS embeddings with linear head and
frozen Geneformer V1 10M mean pooled embeddings with linear head and
logistic regression baseline. Preprocessing matches CB010 scGPT and
CB004 Geneformer paths. Official preprocessing equivalence is not
claimed. Checkpoint hashes are recorded before execution.

Leave one donor out folds. Test donor sample and library never enter
training scaler gene selection temperature fitting or calibration for
that fold. Logistic gene selection uses top 2000 variance genes inside
training fold only. Linear heads use StandardScaler on training donors
only and LogisticRegression C 1.0. No tuning on test donors. Duplicate
barcodes stop execution. Duplicate donor sample pairs are reported
and resolved before sampling or study stops.

## Endpoints and multiplicity

Two primary endpoints are paired accuracy difference scGPT minus
logistic and Geneformer minus logistic on identical cells. Donor
bootstrap with 20000 resamples and seed 20261222 gives percentile
95 percent intervals. Donor sign flip permutation gives two sided
p values. Holm correction covers the two primary tests.

Material advantage needs point estimate at least 0.01 interval above
zero and Holm adjusted p below 0.05. Material disadvantage needs
point estimate at most minus 0.01 interval below zero and Holm
adjusted p below 0.05. Every other pattern is inconclusive or not
material. No secondary result upgrades a primary result.

Secondary endpoints are balanced accuracy macro F1 log loss Brier
score ECE error detection AUROC and AUPRC selective accuracy at
80 and 90 percent coverage per donor accuracy per country accuracy
per label recall confusion matrix agreement confidence saturation
truncation rate and McNemar counts. Secondary endpoints are descriptive
with donor bootstrap intervals where donor resampling is valid.

## Runtime and resource gate

Planning rates are scGPT 2.216 seconds per cell and Geneformer
0.596 seconds per cell from CB014. At 5760 cells projected inference
is about 3.55 hours scGPT and 0.95 hours Geneformer. Work is split
across days so daily compute stays below 8 hours and heavy model work
stays below 4 hours. Checkpoint every donor or 256 cells. First
256 cells form runtime gate only and no performance is inspected.
Stop if projection exceeds limits or peak memory exceeds 4 GiB or free

## Failure and stop rules

Stop before sampling if asset hash licence label gate donor pool or
library gate fails. Stop during execution if barcode identity donor
separation checkpoint hash or artifact writing fails. Preserve logs
and partial artifacts. Do not change labels donors cap preprocessing
thresholds or endpoints after performance inspection. Any such change
makes work exploratory and needs new preregistration.

Independent reviewor receives this preregistration and committed
artifacts and claim. Auditor recomputes primary metrics from saved
probabilities and checks label gate donor disjointness sampling cap
hashes leakage controls multiplicity and claim wording.

## Claim boundary

A completed CB024 supports bounded transfer to sampled new AIDA donors
under this protocol only. It does not prove universal unseen cohort
generalization clinical utility ancestry generalization official
preprocessing equivalence or absence of private pretraining exposure.
Full cohort extraction remains NO GO without a separate protocol amendment.
