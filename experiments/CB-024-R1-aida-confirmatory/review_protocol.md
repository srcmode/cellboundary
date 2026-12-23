# CB024 R1 independent protocol audit

## Verdict

REQUIRES_REVISION

The core design is sound and the claim downgrade is honest. Sampling should not start until the protocol is amended for the blockers below. No donor was selected in this audit. No cells were sampled. No embeddings were extracted. No model was run. No R1 performance was inspected. No selected donor identifiers are recorded here.

## Sources checked

1. docs/preregistrations/cb024_r1_aida_confirmatory.md
2. experiments/CB-024-R1-aida-confirmatory/power_feasibility.json
3. experiments/CB-024-R1-aida-confirmatory/power_feasibility_report.md
4. experiments/CB-024-R1-aida-confirmatory/experiment_metadata.json
5. experiments/CB-024-R1-aida-confirmatory/resource_use.json
6. Original CB024 preregistration and infeasible audit artifacts
7. CB015 and CB018 prediction artifacts for planning inputs only
8. Resource limits in configs/compute_limits.json

## Recomputed feasibility

Eligible donors sum to 409 from Japan 88 and Korea 155 and Singapore 121 and Thailand 45. Sex counts sum to the eligible total in every country. Population group counts sum to the eligible total in every country. Occupied library sets sum to 47 from Japan 10 and Korea 11 and Singapore 22 and Thailand 4. Maximum library disjoint donors therefore sum to 47 if the artifact occupied set counts are correct and library sets remain mutually disjoint as found in the original infeasible audit.

Eligible donors per occupied set are reported as Japan range 1 to 12 with median 10 and Korea range 12 to 15 with median 14 and Singapore range 2 to 10 with median 5.5 and Thailand range 8 to 14 with median 11.5. Those ranges and medians are arithmetically compatible with the country eligible totals. Donor level metadata and exclusion reasons are not in the R1 artifact so eligible counts cannot be rebuilt from the R1 artifact alone. This audit therefore verifies internal consistency and the library set bound logic. It does not independently prove that every occupied set count came from correct eligibility coding.

Prior donor exclusion count is 20. CB015 and CB018 prediction artifacts each contain 20 donors. Their donor sets intersect in 20 donors and their union is 20 donors. Prior donor country counts are Japan 5 and Korea 5 and Singapore 6 and Thailand 4. No prior donor identifiers are recorded here.

Singapore share is 22 divided by 47 which equals 0.468085 and rounds to 46.8 percent. Equal country weighting effective sample size recomputes to 32.897 and rounds to 32.9. Maximum sampled cells recompute to 47 times 8 times 12 which equals 4512.

## Label gate check

Mapped author labels count to 26. Excluded author labels count to 9. Observed author labels count to 35. Mapped and excluded sets do not overlap. Their union equals the observed set in power_feasibility.json. Unlisted labels are zero and listed absent labels are zero. The complete label map therefore passes set completeness.

The R1 artifact does not contain class cell totals or class donor counts or label counts by country or excluded fractions. The original CB024 artifacts support the class floors with smallest class total 13796 cells and smallest class donor count 439 donors with at least five cells. Excluded fractions in the original audit are Japan 0.083164 and Korea 0.098242 and Singapore 0.068090 and Thailand 0.111653. R1 still needs its own hashed map file and hashed label counts by country and excluded fraction by country and donor before donor selection. The protocol requires that work before sampling so this is a pre sampling gate rather than evidence of failure.

## Planning inputs recomputed

CB018 donor paired scGPT minus logistic mean recomputes to minus 0.0332552738 with donor standard deviation 0.0228375906. CB018 Geneformer minus logistic mean recomputes to minus 0.0471756693 with donor standard deviation 0.0169792193. Correlation recomputes to 0.5751386966. Donors equal 20. Mean cells per donor equal 146.45. These values match the R1 artifact to the precision shown there.

CB015 sensitivity values also match. scGPT mean is minus 0.0341150784 with standard deviation 0.0225571460. Geneformer mean is minus 0.0487966484 with standard deviation 0.0203222274. Correlation is 0.5910744356. Donors equal 20. Mean cells per donor equal 145.

Within donor variance of the donor mean recomputes to 0.0003584170 for scGPT and 0.0004165385 for Geneformer in CB018. Between donor variance after truncation at zero is 0.0001631386 for scGPT and zero for Geneformer. Projected standard deviation at 72 cells per donor is 0.0298296369 for scGPT and 0.0290460352 for Geneformer in the artifact. The projection implies harmonic mean observed cells near 145.976 for scGPT and 145.831 for Geneformer. The protocol does not state harmonic mean use. Using arithmetic mean cells instead gives 0.029869 for scGPT and 0.029108 for Geneformer. The difference is tiny and does not change the power verdict.

The 72 cell projection is a planning approximation. Actual donor totals can range from 40 to 96 under the five cell floor and 12 cell cap in eight classes. Median minimum class counts suggest many donors will exceed 72 sampled cells. Selected donors are one per library set rather than a simple random draw from eligible donors so the realised mean remains unknown before selection. Geneformer between donor variance truncated at zero may understate true donor heterogeneity because it rests on 20 exploratory donors. Country mix and training donor count also differ from CB018. Power is therefore conditional on planning variance and planning means.

## Power replication

Independent bivariate normal simulation with 200000 draws and a different seed reproduced the key scenarios within Monte Carlo error. The audit simulation used the frozen point threshold and a t interval and Holm adjusted t p values as an approximation to the donor bootstrap interval and sign flip test.

At CB018 planning means and projected standard deviations material disadvantage power was 1.000 for scGPT and 1.000 for Geneformer and 1.000 jointly in both the artifact and audit simulation. Values shown as 1.000 mean no failures in 200000 draws and should not be read as mathematical certainty.

At true difference minus 0.02 for both endpoints audit material disadvantage power was 0.988 for scGPT and 0.990 for Geneformer and 0.981 jointly. Artifact values were 0.988 and 0.990 and 0.981.

At true difference minus 0.015 audit material disadvantage power was 0.867 for scGPT and 0.875 for Geneformer and 0.801 jointly. Artifact values were 0.867 and 0.875 and 0.800.

At true difference minus 0.01 audit material disadvantage power was 0.478 for scGPT and 0.485 for Geneformer. Artifact values were 0.480 and 0.484. Nonzero disadvantage power from interval and Holm alone was 0.553 for scGPT and 0.572 for Geneformer in the audit simulation. Artifact values were 0.554 and 0.572. The claim downgrade is correct. R1 cannot reliably prove a minimum true effect of 0.01 under the frozen material rule.

Detectable difference values at 47 donors recompute exactly under the stated Holm worst case alpha formula. At projected variance 80 percent power needs about 0.01341 for scGPT and 0.01306 for Geneformer for nonzero detection. Ninety percent power needs about 0.01533 for scGPT and 0.01493 for Geneformer. Those detectable values concern nonzero detection and do not override the material point threshold problem at a true effect of exactly 0.01.

One discrepancy affects joint power wording. The simulation keeps donor difference correlation at 0.575 while inflating marginal standard deviations for cap 12. Variance decomposition implies lower correlation at 72 cells because within donor covariance scales with cell count. Audit decomposition gives projected correlation near 0.395. With that correlation joint material disadvantage power at minus 0.015 is about 0.789 rather than 0.800. At minus 0.02 it is about 0.981 and remains materially unchanged. Per endpoint power is unaffected. Joint power should be corrected or labelled optimistic if joint success wording is retained.

The null scenario in the artifact uses base standard deviations rather than projected standard deviations. Audit simulation under projected variance and true difference zero gives false material disadvantage near 0.009 for scGPT and 0.008 for Geneformer. Holm control for nonzero claims remains the governing multiplicity protection. The interval in the material rule is a single endpoint 95 percent interval and is not a simultaneous interval for both endpoints. Claim wording must keep that distinction.

## Estimand and country weighting

The allocation specific pooled estimand is clearly stated. Singapore contributes 46.8 percent of donors. The estimand is not balanced across four countries. Country results are descriptive only and no country specific confirmatory claim is allowed. Equal country weighting is descriptive sensitivity only and cannot replace the primary result. India is outside scope and no claim covers all AIDA or ancestry in general. Those boundaries pass.

The primary estimator needs one explicit formula. The estimand section says unweighted mean donor paired accuracy difference. The endpoint section says paired accuracy difference on identical cells. With donor totals from 40 to 96 cells a pooled cell accuracy difference would weight donors by sampled cells and would estimate a different quantity. The amendment should state that the point estimate and bootstrap statistic and sign flip statistic all use the unweighted mean of donor paired differences. It should also state that donor accuracy is accuracy over cap sampled cells with near balanced classes rather than natural cell prevalence accuracy.

Study success also needs explicit wording. Two primary endpoints with Holm correction support per endpoint material claims. The protocol does not define whether overall success needs one endpoint or both endpoints. The amendment should state per endpoint claims only or define a joint success rule before sampling. Secondary results must not upgrade a primary result and that rule already passes.

## Selection and replacement check

Target allocation and donor disjointness and library disjointness within R1 are clear. Replacement only before sampling and only for metadata gate failure and only from the same country and same library set is a strong rule. Allocation must not move to another country or library set. Loss of the single donor Japan library set stops the study for a protocol decision. No replacement after embedding or performance work passes.

Selection order is not yet fully deterministic. Round robin across population group and sex where metadata permits leaves stratum order and stratum exhaustion handling and reserve order construction to the implementer. Singapore has three population groups and two sexes with target 22. Other countries have one population group and two sexes with targets 10 and 11 and 4. Different stratum starting order can change selected composition and reserve order. The amendment should freeze stratum order and cycling rule and library skip handling and reserve list construction and replacement filtering before any donor selection.

Donor loss after sampling is not fully specified. Replacement is barred after sampling by the before sampling rule. The amendment should state whether any post sampling donor loss stops R1 for a protocol decision or triggers a prespecified reduced allocation analysis. Silent analysis at 46 donors would change the allocation specific estimand and Singapore share.

Library novelty wording needs tightening. R1 donors are disjoint from CB015 and CB018 donors. Target use of every occupied library set means selected donors can share a library set with a prior exploratory donor. The claim is new donors under the R1 allocation. It is not new libraries or new batches. The claim boundary should say that plainly.

## Leakage and methods check

Leave one donor out folds pass at protocol level. Test donor sample and library are barred from training scaler and gene selection and temperature fitting and calibration for that fold. Logistic gene selection inside training fold only passes. StandardScaler on training donors only passes. No tuning on test donors passes. Duplicate barcodes stop execution. Identical cells and folds serve every method.

Frozen implementation detail is incomplete for exact replication. Checkpoint hashes are to be recorded before execution but are not yet in the protocol. Preprocessing paths are named by prior experiment rather than frozen config hash. Logistic solver settings and iteration limit and class weighting and random state are not stated for linear heads or baseline. Temperature fitting and calibration are mentioned in leakage control but no calibration method is defined. Secondary endpoint definitions for ECE bins and error detection positive class and selective accuracy ranking and agreement and confidence saturation are not frozen. These details should be frozen before sampling or secondary endpoints should be downgraded to exploratory descriptive outputs with definitions locked before performance inspection.

Sign flip testing needs Monte Carlo detail. Exact sign flipping over 47 donors is not feasible by enumeration in ordinary execution. The protocol should freeze number of sign flip draws and seed and plus one p value rule and handling of ties before sampling. Bootstrap resamples and seed are already frozen at 20000 and 20261222.

## Runtime and resource check

Resource limits in the R1 resource record match configs/compute_limits.json. Daily compute limit is 8 hours. Daily model time limit is 4 hours. Free disk floor is 100 GB. Planning script compute was 26.723 seconds with zero model seconds.

Runtime arithmetic passes for embedding inference only. At 4512 cells scGPT projection is 2.777 hours and Geneformer projection is 0.747 hours. Combined inference is about 3.524 hours. That projection excludes preprocessing and logistic leave one donor out folds and linear heads and bootstrap and artifact writing. Work split across days must still count cumulative daily CellBoundary compute and heavy model time against caps. Splitting must not be used to dodge a cap.

Free disk after planning is recorded as 105.167 GiB in the resource record. Margin above the 100 GB floor is small and units differ between GiB and GB. Execution should recheck free disk in one stated unit before sampling and before embedding and stop below the floor. First 256 cells as runtime gate with no performance inspection passes. Checkpoint every donor or 256 cells passes. Peak memory stop at 4 GiB passes.

## Hash and state check

Preregistration SHA256 recomputes to 51848eaf429ee9c9884c1f4ebd3a7831030cedca3506e9c07605f8926a2b5c33 and matches experiment_metadata.json. Power artifact SHA256 recomputes to ab233cdeb429d916e184908c156c6570c9d41f2d0efa051be476ed52042fac55 and matches experiment_metadata.json. Power script SHA256 recomputes to 9a1a283fb577ec6b85c6d2981bd087416ea02b203a5ba524c0ef176660eb039d and matches experiment_metadata.json. This audit did not need to edit protocol or power artifacts.

Metadata state passes. Donor selection performed is false. Sampling performed is false. Embeddings extracted is false. Models run is false. Performance inspected is false. Original CB024 record preserved is true. CB020 status remains FAIL unchanged. Publication and push remain blocked. Full cohort extraction remains NO GO.

## Required revisions before sampling readiness

1. Freeze the primary estimator formula as unweighted mean donor paired difference for point estimate and bootstrap and sign flip testing. State cap sampled class near balanced donor accuracy as the donor outcome.
2. Freeze per endpoint claim success wording or define joint success before sampling. Correct joint power correlation handling or label joint power optimistic.
3. Freeze deterministic selection stratum order and cycling and library skip handling and reserve order and same set replacement filtering.
4. Freeze donor loss handling after sampling. State stop for a protocol decision or a prespecified reduced allocation rule with revised estimand wording.
5. Complete and hash the R1 label gate artifact before donor selection with map and label counts by country and class totals and class donor counts and excluded fractions by country and donor.
6. Freeze sign flip draw count and seed and plus one rule. State that primary intervals are single endpoint intervals rather than simultaneous intervals.
7. Freeze checkpoint hashes and preprocessing config and logistic settings and calibration method and secondary endpoint definitions before sampling or downgrade undefined secondary outputs before performance inspection.
8. Add claim boundary wording that R1 uses new donors but not necessarily new library sets or batches relative to CB015 and CB018.
9. Add runtime accounting wording for cumulative daily caps across CellBoundary work and one unit disk floor check and time for preprocessing and logistic folds and bootstrap.

## Limitations that remain after revision

Planning means and variances come from 20 exploratory donors with a different country mix and fewer training donors and cap 20 sampling. True R1 effects near 0.01 in magnitude may end inconclusive. Thailand has only four donors and country results remain descriptive. Singapore weighting limits transport beyond the stated allocation. Private pretraining exposure cannot be excluded. Official preprocessing equivalence is not claimed. Bounded transfer to sampled new AIDA donors under this protocol is the strongest supported claim if execution passes all gates.

## Final audit decision

REQUIRES_REVISION

The allocation of 47 is feasible under the stated library rule conditional on occupied set counts. Power supports per endpoint material claims when true paired difference is about 0.015 or larger in magnitude under conservative planning variance. Power does not support reliable proof of a minimum true effect of 0.01. Amend the blockers above and obtain a separate protocol amendment before donor selection or sampling.
