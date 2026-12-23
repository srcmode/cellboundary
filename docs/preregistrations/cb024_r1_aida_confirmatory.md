# CB024 R1 confirmatory AIDA protocol

Registered 2026-12-22. Protocol and power review only. No donor has been
selected for R1. No cells have been sampled. No embeddings have been
extracted. No model has been run. No R1 performance has been inspected.
Sampling needs a separate protocol amendment after independent protocol audit.

## Why R1 exists

Original CB024 stopped before sampling. Its complete label gate passed.
Its target of 60 library disjoint donors was mathematically impossible.
Japan could supply at most 10. Korea could supply at most 11. Singapore
could supply at most 22. Thailand could supply at most 4. Total maximum
was 47. The original infeasible record stays unchanged. R1 does not
sacrifice statistical validity to preserve the number 60.

## Question and estimand

Do frozen scGPT blood and Geneformer V1 10M representations improve
donor held out PBMC annotation over logistic regression on new AIDA
donors who are disjoint from CB015 and CB018 donors.

The primary estimand is the unweighted mean donor paired accuracy
difference across the R1 allocation of Japan 10 and Korea 11 and
Singapore 22 and Thailand 4. Singapore therefore contributes 46.8
percent of donors. This is an allocation specific pooled estimand. It
is not a balanced four country estimand. Country results are
descriptive only. No country specific confirmatory claim is allowed.
India remains outside scope because its author labels cannot support
the eight class design. No claim covers all AIDA or ancestry in
general.

## Data and overlap boundary

Use the pinned AIDA Data Freeze v2 asset already on disk. Dataset ID
c838aec3-03ef-4398-b882-0e3912abfff0. Version ID
f89a12c2-7a3b-415b-ab87-bbc550fe17f4. SHA256
9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e.
Licence record is CC BY 4.0 public matrix with attribution. No new
download. No FASTQ. No genotype data. Exclude six Lonza controls.

Safe overlap claim stays no evidence of public availability before
scGPT blood and Geneformer V1 cutoffs. Private sharing cannot be
excluded. Geneformer V2 stays excluded.

## Complete label gate retained

Before donor selection or sampling enumerate every author_cell_type
value in eligible metadata. Every value must appear exactly once in
the frozen map below as mapped or excluded. Any unlisted value stops
the study before sampling. No label may be added after performance
inspection. Before donor selection write
experiments/CB-024-R1-aida-confirmatory/label_gate.json. Scope for
every count is normal disease primary blood cells from Japan Korea
Singapore and Thailand after Lonza control exclusion. The artifact
holds observed mapped and excluded author labels and author label
counts by country and broad class counts by country and class totals
and donors with at least five cells in each class and excluded
fractions by country and donor with mapped plus excluded cells as
denominator and asset hash and this preregistration hash. Hash
label_gate.json and record its SHA256 in
experiments/CB-024-R1-aida-confirmatory/donor_selection_gate.json
before any donor is selected.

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

## Feasible allocation verified without selection

Metadata only feasibility work used eligible donor counts and library
sets. It selected no final donor. Eligible donors after prior donor
exclusion and quality gates number Japan 88 and Korea 155 and
Singapore 121 and Thailand 45. Every library set in each country has
at least one eligible donor. Occupied library sets number Japan 10
and Korea 11 and Singapore 22 and Thailand 4. Maximum library
disjoint allocation is therefore exactly 47 under current metadata.
Eligible donors per occupied set range from 1 to 12 in Japan and 12
to 15 in Korea and 2 to 10 in Singapore and 8 to 14 in Thailand.
One Japan library set has only one eligible donor. Loss of that donor
before sampling would reduce total to 46 unless metadata recheck finds
another eligible donor in the same set.

## Donor selection

Target is exactly Japan 10 and Korea 11 and Singapore 22 and Thailand
4. Total is 47 new donors disjoint from all CB015 and CB018 donor IDs.
Eligible donor rules are healthy normal disease blood primary data
required metadata present raw integer counts at least five cells in
each class and no shared library with another selected donor. Sample
and library IDs must be present. Donor selection uses metadata and
label counts only. No model output or accuracy is viewed.

Selection seed is 20261222. Rank key is lowercase hex SHA256 of the
UTF-8 string formed by decimal seed 20261222 immediately followed by
donor ID with no separator. Sort ascending by rank key and break any
tie by donor ID ascending. Library set for a donor is the full sorted
tuple of distinct library IDs on that donor mapped cells. Before
selection verify that distinct library sets are mutually disjoint.
Any partial overlap between library sets stops the study before
selection. Strata are population group and sex
pairs sorted lexicographically by population group then sex. Donors
inside each stratum keep SHA256 rank order. Selection cycles through
strata in that fixed order. At each stratum visit move donors from the
front of its queue to reserve while their library set is already
occupied. Then select the new front donor if one remains. One donor
is selected per stratum visit. Cycles continue until target is met or
a full cycle selects no donor. Record eligible pool size exclusions
selected IDs library sets strata order and reserve order before
sampling. Reserve pool is every unselected eligible donor. Reserve
order inside a country and library set is rank key order.

Replacement is allowed only before sampling and only for a metadata
gate failure. Replacement must come from the same country and same
library set. Try reserve donors in recorded order filtered to that
country and library set until one passes every metadata gate or the
same set reserve is exhausted. If no same set reserve
exists the study stops for a protocol decision. Allocation is not moved to
another country or library set. No replacement is allowed after
embedding or performance work.

Donor loss after sampling has no replacement. Cell loss during
sampling or embedding stops execution if barcode identity cannot be
preserved. A donor with any missing sampled cell embedding or
incomplete probabilities for any method is excluded from every
primary endpoint and the loss is reported with its blinded technical
cause. No donor is excluded because of accuracy or label outcome.
Reduced allocation estimand is the unweighted donor mean across the
actual final country counts. Final country counts and shares must be
reported beside every pooled claim. Confirmatory wording needs final
count at least 44 and country floors Japan 9 and Korea 10 and
Singapore 20 and Thailand 3. Below any floor the result is downgraded
to exploratory and a protocol decision is required before any further claim. If a
proven identity corruption is found after performance inspection the
primary result stays as registered and a corrected sensitivity is
reported apart from it.

Sampling cap is 12 cells per donor class. Maximum cells is 4512.
Sampling seed is 20261222. Sample without replacement inside donor
class. Save barcode donor country population sex age sample library
author label broad label detected genes and total counts. Identical
cells and folds serve every method.

## Power verdict and claim downgrade

Donor is the independent unit. Planning inputs come from exploratory
CB018 donor paired differences and are not confirmatory evidence.
CB018 used 20 donors and cap 20 cells per donor class. scGPT minus
logistic mean was minus 0.0333 with donor standard deviation 0.0228.
Geneformer minus logistic mean was minus 0.0472 with donor standard
deviation 0.0170. Correlation between donor differences was 0.575.
CB015 planning values were similar and are recorded as sensitivity.

Cap 12 can raise donor difference variance because each donor has at
most 96 sampled cells. Planning therefore also uses a conservative
projection at 72 cells per donor. Projected donor standard deviation
is 0.0298 for scGPT and 0.0290 for Geneformer. Projected correlation
at 72 cells per donor is 0.399009. This projection splits observed
donor variance and covariance into between donor and within donor
parts. It is a planning approximation only.

Planning simulation used 200000 bivariate normal donor samples. It is
statistical design work only. It is not biological evidence. The
simulation applied the frozen material rule and Holm correction and a
t interval as an approximation to the donor bootstrap interval and
sign flip test. Exact simulation output is in the R1 power artifact.

At planning means and conservative projected standard deviations 47
donors give material disadvantage power above 0.999 for each endpoint
and for both endpoints jointly. At true difference minus 0.02 for
both endpoints material disadvantage power is 0.989 for scGPT and
0.990 for Geneformer and 0.980 jointly. At true difference minus
0.015 material disadvantage power is 0.867 for scGPT and 0.875 for
Geneformer and 0.788 jointly.

The design is not powered to prove that a true effect is at least
0.01 in magnitude. At true difference exactly minus 0.01 the frozen
material rule also needs the observed point estimate to reach minus
0.01. Material disadvantage power is then about 0.48 for each
endpoint under conservative projected variance. Nonzero disadvantage
power from interval and Holm alone is 0.556 for scGPT and 0.575 for
Geneformer under the same variance. Original 60 donors would not fix
the point estimate threshold problem at a true effect of exactly
0.01. R1 therefore makes no claim that it can reliably establish a
minimum true effect of 0.01.

Power verdict is pass with claim downgrade. Forty seven donors can
support the pooled confirmatory material advantage or material
disadvantage claim under the frozen rule when the true paired
difference is about 0.015 or larger in magnitude under conservative
planning variance. Smaller true effects may end inconclusive and must
be reported that way. No country claim is confirmatory. Equal country
weighting would have effective sample size about 32.9 donors and is
descriptive sensitivity only. It cannot upgrade or replace the
primary pooled result.

## Methods and leakage controls

Methods are frozen scGPT blood CLS embeddings with linear head and
frozen Geneformer V1 10M mean pooled embeddings with linear head and
logistic regression baseline. Preprocessing matches CB010 scGPT and
CB004 Geneformer paths. Official preprocessing equivalence is not
claimed. Frozen scGPT checkpoint SHA256 is
56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41.
Frozen scGPT vocab SHA256 is
9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c.
Frozen scGPT args SHA256 is
1e7f50dd1229e9901a330e6ca1b6d1810748bfe37bca396a30407f742f50942c.
Frozen Geneformer weights SHA256 is
a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14.
Frozen Geneformer config SHA256 is
9cf69ca3bdb0215c4188b54c451b6f02adfe68b8f66011a57d0f32845133fd4b.
Frozen Geneformer token dictionary SHA256 is
ab9dc40973fa5224d77b793e2fd114cacf3d08423ed9c4c49caf0ba9c7f218f1.
Frozen Geneformer median dictionary SHA256 is
b3b589bb5ec75040d05fc44dd6bf0184cf87f3c362cf158d196a6ed3b7fe5f39.
Frozen Geneformer Ensembl mapping dictionary SHA256 is
eac0fb0b3007267871b6305ac0003ceba19d4f28d85686cb9067ecf142787869.
Any hash mismatch stops execution before sampling. scGPT preprocessing
sums duplicate gene symbols and keeps vocabulary genes and normalizes
each cell to total count 10000 and applies log1p and per cell quantile
binning into 51 bins and prepends CLS and uses maximum length 1200.
Seeded tie spreading and seeded gene sampling above 1199 detected
vocabulary genes use NumPy PCG64 seed 20261220 plus source row index.
Embedding is CLS output L2 normalized. Geneformer preprocessing maps
Ensembl IDs through the frozen dictionaries and drops unmapped or
untokenized genes and rank value encodes detected genes by count divided by total count
times 10000 divided by gene median and truncates each sequence to 2048 tokens.
Embedding is mean of last hidden states over non pad tokens. Batch
size is 16 for both models. Preprocessing code
and runner code hashes are recorded in the execution manifest before
sampling. No calibration or temperature fitting is used. Calibration
endpoints use raw saved probabilities.

Leave one donor out folds. Test donor sample and library never enter
training scaler or gene selection for that fold. Logistic gene
selection uses top 2000 variance genes inside training fold only.
Linear heads use StandardScaler on training donors only and
LogisticRegression C 1.0 with lbfgs solver and max_iter 1000 and
default tol 0.0001 and no class weight. Logistic baseline restores
the CB018 baseline exactly. Baseline input is counts normalized to
10000 per cell then log1p with no scaler. Gene selection inside each
training fold ranks genes by population variance of log normalized
training values with variance set to minus 1 for genes detected in
fewer than three training cells. Ties keep original gene column order
through stable descending sort. Top 2000 genes enter
LogisticRegression C 1.0 with lbfgs solver and max_iter 300 and tol
0.001 and no class weight. No tuning on test donors. Duplicate
barcodes stop execution. Duplicate donor sample pairs are reported
and resolved before sampling or study stops.

## Endpoints and multiplicity

Two primary endpoints are paired accuracy difference scGPT minus
logistic and Geneformer minus logistic on identical cells. For each
donor compute accuracy for each method across that donor sampled cells
and then compute the paired difference. Classes enter donor accuracy
in proportion to sampled cells within that donor under the cap and
floor design. Primary point estimate is the
unweighted mean of donor paired differences. It is not a pooled cell
accuracy difference. Donor bootstrap resamples donors with replacement
and recomputes the unweighted donor mean. Bootstrap uses 20000
resamples and seed 20261222 and gives percentile 95 percent intervals
with linear interpolation. One NumPy PCG64 stream from seed 20261222
generates donor resample indices once and the same indices serve both
endpoints.
Intervals are marginal intervals and are not simultaneous intervals.
Donor sign flip permutation flips the sign of each donor paired
difference and recomputes the unweighted donor mean. It uses 100000
random sign assignments from a separate NumPy PCG64 stream with seed
20261222. The same sign assignments serve both endpoints. Two sided p value is one
plus count of absolute permuted means at least the absolute observed
mean divided by 100001. Holm correction covers the two primary tests.
Success is judged per endpoint. Joint success wording is allowed only
when both endpoints separately meet the same material rule.

Material advantage needs point estimate at least 0.01 interval above
zero and Holm adjusted p below 0.05. Material disadvantage needs
point estimate at most minus 0.01 interval below zero and Holm
adjusted p below 0.05. Every other pattern is inconclusive or not
material. No secondary result upgrades a primary result. A material
result under this rule must not be worded as proof that the true
effect exceeds 0.01 because the interval is only required to exclude
zero.

Secondary endpoints use pooled sampled cells unless stated as donor
level. Balanced accuracy is mean recall across eight classes. Macro
F1 is unweighted mean class F1. Log loss uses natural log and clips
each probability at 1e-15 without renormalization. Brier score is sum
over cells and classes of squared probability error divided by cell
count times eight. ECE uses maximum probability confidence and ten
equal width bins from 0 to 1 with the final bin including 1. Each bin
contributes bin cell share times absolute accuracy minus mean
confidence gap. Empty bins contribute zero. Error detection treats
incorrect prediction as positive and one minus confidence as score.
AUROC uses rank statistic with tied scores receiving average ranks.
AUPRC uses step area under the precision recall curve with tied scores
grouped at one threshold. Selective accuracy ranks cells by
confidence descending and keeps ceil of 80 percent and ceil of 90
percent of cells with ties broken by selected row index. Per donor
and per country accuracy are descriptive. Per label recall uses true
label cell count as denominator. Confusion matrix rows are true
labels and columns are predicted labels. Method agreement is share of
cells with equal predicted labels for each method pair. Confidence
saturation is share of cells with maximum probability exactly 1.0.
Truncation rate is share of sampled cells truncated by each model
preprocessing path. McNemar counts compare each foundation method
against logistic on identical cells. Secondary donor bootstrap
intervals use the same donor resample indices and seed and count as
primary intervals for balanced accuracy and macro F1 and log loss and
Brier score and ECE and paired accuracy differences only. Other
secondary endpoints are point descriptive. Equal country weighted
paired difference is one quarter of the sum of country donor mean
paired differences. Secondary endpoints are
descriptive with donor bootstrap intervals where donor resampling is
valid. Equal country weighted paired difference is a descriptive
sensitivity endpoint.

## Runtime and resource gate

Recorded resource limits apply. Daily compute limit is 8 hours.
Daily model time limit is 4 hours. Free disk floor is 100 GB.

Planning rates are scGPT 2.216 seconds per cell and Geneformer
0.596 seconds per cell from CB014. At 4512 cells projected inference
is about 2.78 hours scGPT and 0.75 hours Geneformer. Work is split
across days if needed so limits are not crossed. Checkpoint every donor
or 256 cells. Execution day resource record starts with opening cumulative CellBoundary
compute and heavy model balances for that calendar day.
Stage projections cover metadata preparation and sampling and both
embedding paths and heads and baseline and metrics and bootstrap and
artifact writing and audit. First 256 cells in selected row index
order form runtime gate only. Gate embeddings are reused only when
barcode order and preprocessing fingerprint match the full run.
Projection scales measured gate seconds per cell to remaining cells
and adds fixed stage projections. No performance is inspected at the
gate. Stop if projection exceeds limits or peak
memory exceeds 4 GiB or free disk falls below 100 GiB. Free disk is
checked in bytes before each stage and must stay at or above
107374182400 bytes. Daily limit accounting is cumulative across all
CellBoundary work on that calendar day in Africa Nairobi time. Runtime
accounting includes metadata preparation and sampling and embedding
inference and head training and metrics and audit work. Heavy model
accounting includes scGPT and Geneformer inference time. The resource
resource record is updated before each stage with projected use and after each
stage with actual use. Work halts before a stage that would cross a
limit.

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

A completed R1 supports bounded transfer to sampled new AIDA donors
under this allocation specific protocol only. It does not prove
balanced four country performance or country specific performance or
universal unseen cohort generalization or clinical utility or
ancestry generalization or official preprocessing equivalence or
absence of private pretraining exposure. New donors do not guarantee
new library sets or batches relative to CB015 and CB018 because R1
requires donor disjointness from prior work and library disjointness
inside R1 only. It does not prove a minimum
true effect of 0.01. Full cohort extraction remains NO GO without
a separate protocol amendment. Publication and push remain blocked without
a separate protocol amendment. CB020 FAIL remains unchanged.
