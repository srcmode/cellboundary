# CB024 R1 independent protocol second review

## Verdict

REQUIRES_REVISION

The revision fixes the main design faults found in the first audit. The allocation of 47 donors is feasible under the library rule. The pooled claim and the claim downgrade are honest. Joint power now uses a projected correlation near 0.399 rather than the unprojected correlation of 0.575.

Sampling readiness should still wait for a narrow amendment. The remaining faults are exactness faults. They do not require a new allocation or a new power claim. No donor was selected in this second review. No cells were sampled. No embeddings were extracted. No model was run. No R1 performance was inspected.

## Sources checked

The second review read the revised R1 preregistration and the revised power report and power artifact and power script. It read the first protocol audit in markdown and json form. It read the original CB024 preregistration and infeasible record and label gate and infeasibility audit. It read CB018 planning artifacts and recomputed donor paired differences from CB018 saved predictions. It read the resource limits and the R1 resource record and experiment metadata. It verified checkpoint files on disk by hash. It did not edit the protocol or the power artifacts.

## Nine first audit blockers

### Blocker 1 estimator formula

Fixed. The point estimate is the unweighted mean of donor paired accuracy differences. Donor accuracy is computed across that donor sampled cells. The bootstrap recomputes the unweighted donor mean. The sign flip test recomputes the unweighted donor mean. A pooled cell accuracy difference is expressly excluded. The cap of 12 cells per donor class and the floor of five cells per class make donor accuracy a cap sampled outcome rather than natural prevalence accuracy. The amendment should still say in plain words that classes enter donor accuracy in proportion to sampled cells within the donor. That wording point is minor and does not change the estimator.

### Blocker 2 endpoint success and joint power

Mostly fixed. Success is judged per endpoint. Joint success wording is allowed only when both endpoints meet the same material rule. The power artifact and power script now use projected correlation 0.399009 at 72 cells per donor. Joint material disadvantage power at a true difference of minus 0.015 is 0.787920 in the artifact. That replaces the earlier optimistic joint value near 0.800.

Two text faults remain. The preregistration does not state the projected correlation value or its derivation. The preregistration also carries stale rounded values. It gives joint power 0.981 at minus 0.02 while the revised artifact gives 0.980325. It gives nonzero disadvantage power 0.554 and 0.572 at minus 0.01 while the revised artifact gives 0.556190 and 0.574655. The power report gives joint power 0.980 at minus 0.02 and matches the artifact after rounding. The preregistration numbers should be corrected to the revised artifact or removed in favour of the artifact values.

### Blocker 3 selection and replacement

Mostly fixed but not exact. Strata are population group and sex pairs sorted lexicographically by population group and then sex. Donors keep hash rank order inside a stratum. Selection cycles through strata in fixed order. At a stratum visit donors at the front move to reserve while their library set is already occupied. The new front donor is then selected if one remains. One donor is selected per stratum visit. Replacement is only before sampling and only for a metadata gate failure and only from the same country and same library set. Allocation cannot move.

The cycling logic can reach the target under the verified library structure. A donor is moved to reserve only when its library set is already occupied. Occupied sets stay occupied. A donor in a still unoccupied set therefore remains available in a queue. Each occupied set has at least one eligible donor in the feasibility artifact. The target of one donor per occupied set is reachable.

Exact implementation is still underdefined. The protocol says sort by SHA256 of seed plus donor ID. It does not state the exact input string or separator or text encoding or ascending hex order. Reserve order is stated as hash rank order inside country and library set. It does not state whether reserve means every unselected eligible donor or only donors moved to reserve during cycling. That choice can change replacement availability. A same set donor still waiting in a stratum queue after the target is met must clearly be in reserve or clearly be out of reserve. The protocol also does not define a library set as the full sorted set of library IDs for a donor. It does not require a gate check that library sets are mutually disjoint with no partial overlap. The original audit found no partial overlap in AIDA. The R1 gate should still stop if partial overlap appears because set occupation alone would then allow a shared library. Replacement handling should also state that reserve donors are tried in order until one passes the metadata gate or the same set reserve is exhausted.

### Blocker 4 donor loss after sampling

Partly fixed. Replacement after sampling is barred. A donor with incomplete probabilities for any method is excluded from every primary endpoint. The loss is reported with a blinded technical cause. No donor is excluded for accuracy or label outcome. A final primary count below 44 is downgraded to exploratory. A proven identity corruption after performance inspection leaves the primary result as registered and puts a corrected sensitivity apart from it.

The estimand for 44 to 46 donors is still not frozen. The primary estimand is defined for the full allocation of Japan 10 and Korea 11 and Singapore 22 and Thailand 4. Loss changes country shares and the Singapore share. The protocol does not state the revised estimand wording for a reduced allocation. It sets no country minimum. Thailand could fall well below four donors while the total stays at or above 44. Power at 44 donors remains close to power at 47 donors in the planning simulation. The fault is claim definition rather than power. The amendment should either stop for a protocol decision after any post sampling loss or define the reduced allocation estimand and country floors and claim wording before sampling. It should also define loss during sampling and embedding and cell level incompleteness rather than probability incompleteness alone.

### Blocker 5 label gate artifact

Partly fixed. The protocol now requires label_gate.json before donor selection. It must hold observed and mapped and excluded labels and label counts by country and class totals and excluded fractions by country and donor and the asset hash and the preregistration hash. Its SHA256 must be recorded in the donor selection gate before any donor is selected. Any unlisted label stops the study before sampling. Classes cannot be merged or dropped to rescue feasibility.

The R1 label gate artifact does not yet exist in the R1 experiment folder. That is a pending pre selection gate rather than a failed gate. The required contents still omit class donor counts with at least five cells even though the gate checks at least 30 such donors per class. The denominator and scope for excluded fractions are not defined. The protocol should state whether counts cover normal primary blood cells in the four countries after Lonza control exclusion and whether label counts by country are author label counts or broad class counts or both. The donor selection gate file that records the label gate hash is not named. Sampling readiness should be conditional on this artifact being written and hashed and checked before donor selection.

### Blocker 6 sign flip test and intervals

Fixed in substance. The sign flip test uses 100000 random sign assignments and seed 20261222. The two sided p value is one plus the count of absolute permuted means at least the absolute observed mean divided by 100001. Ties therefore count against the observed result. Holm correction covers the two primary tests. Bootstrap uses 20000 donor resamples and seed 20261222 and percentile 95 percent intervals. Intervals are stated to be marginal and not simultaneous.

Exact Monte Carlo reproduction still depends on the runner. The protocol does not state the random generator algorithm or whether the same sign assignments and bootstrap donor draws serve both endpoints. It does not state the percentile interpolation rule. Those details should be frozen in the runner and execution manifest before sampling. They are reproducibility details and are unlikely to change a material verdict except near a boundary.

### Blocker 7 hashes and methods and secondary endpoints

Partly fixed. Checkpoint hashes are now in the protocol. This second review verified all five stated hashes against files on disk. The scGPT checkpoint and vocab and args hashes match. The Geneformer weights and config hashes match. Any hash mismatch stops execution before sampling. Logistic settings now state StandardScaler on training donors only and LogisticRegression C 1.0 and lbfgs solver and max_iter 1000 and no class weight for linear heads and the logistic baseline. No calibration or temperature fitting is used. Calibration endpoints use raw saved probabilities. Secondary definitions are much fuller than in the first version.

Method exactness is still incomplete. Geneformer dictionary hashes are not in the protocol even though token and median and Ensembl mapping dictionaries affect preprocessing. The dictionaries on disk hash to the values recorded in the json second review. Preprocessing parameters are not frozen in the protocol. The scGPT seed and gene sampling rule and binning and maximum length and Geneformer tokenization and truncation and pooling details are left to prior experiment paths and a future execution manifest. Logistic baseline input preprocessing is not stated. The protocol does not state log normalization or the exact variance definition and tie handling and low detection handling for top 2000 gene selection or the tolerance for logistic fitting. The stated baseline also differs from the CB018 planning baseline. CB018 used log normalized counts without a scaler for the baseline and max_iter 300 with tol 0.001 in the shared code path. R1 states a scaler and max_iter 1000 for the baseline. Planning means and variances therefore come from a slightly different baseline method. The change may be sensible. It is not acknowledged and its effect on paired differences is unknown. The amendment should either restore the CB018 baseline exactly or keep the new baseline and state plainly that planning inputs are approximate for that reason as well.

Secondary definitions still leave small choices open. Log loss clipping does not state renormalization after clipping. Brier score wording suggests a mean across all class entries but should state the denominator in formula form. ECE weighting and empty bin handling are not stated. Error detection does not state AUPRC interpolation or tie handling. Selective accuracy does not state how 80 percent and 90 percent counts are rounded. Agreement and truncation rate and McNemar counts do not state every denominator and pairing. Donor bootstrap intervals for secondary endpoints do not state which endpoints receive them or whether the primary seed and resample count apply. Equal country weighting does not state its formula. These endpoints are descriptive and cannot upgrade a primary result. The choices should still be locked before performance inspection and preferably before sampling.

### Blocker 8 library and batch claim

Fixed. The claim boundary now states that new donors do not guarantee new library sets or batches relative to CB015 and CB018. R1 requires donor disjointness from prior work and library disjointness inside R1 only. The supported claim is bounded transfer to sampled new AIDA donors under the allocation specific protocol. Balanced four country performance and country specific performance and universal unseen cohort generalization and clinical utility and ancestry generalization and official preprocessing equivalence and absence of private pretraining exposure are all excluded. A material result must not be worded as proof that the true effect exceeds 0.01.

### Blocker 9 runtime and cap accounting

Mostly fixed. Recorded resource limits apply. Daily compute is 8 hours. Daily model model time is 4 hours. Free disk floor is 100 GB.

Resource recording is not yet proven. The current resource record records only the revised planning script at 27.087 seconds and zero heavy seconds and zero spend. It records free disk as 105.160 GiB after planning. That equals about 112914472960 bytes and sits about 5.160 GiB above the byte floor. The resource record does not show an opening cumulative balance for other CellBoundary work on the execution day. The protocol gives inference projections but no projected time for preprocessing and logistic folds and heads and bootstrap and artifact writing. At 4512 cells inference projects to 2.777 hours for scGPT and 0.747 hours for Geneformer and 3.524 hours combined. That fits the heavy cap only if other heavy work that day stays below about 0.476 hours or work is split across days. The first 256 cells runtime gate does not state cell order or whether gate embeddings are reused or how projection is extrapolated. Sampling readiness should require an run day resource record opening balance and stage projections and a named runtime gate rule before sampling starts.

## Planning inputs recomputed

CB018 donor paired differences were recomputed from saved predictions. Donors equal 20. Mean cells per donor equal 146.45. The scGPT minus logistic mean is minus 0.0332552738 with donor standard deviation 0.0228375906. The Geneformer minus logistic mean is minus 0.0471756693 with donor standard deviation 0.0169792193. Correlation is 0.5751386966. These values match the revised artifact.

Within donor variance at observed donor sizes is 0.0003584170 for scGPT and 0.0004165385 for Geneformer. Between donor variance after truncation at zero is 0.0001631386 for scGPT and zero for Geneformer. Projected standard deviation at 72 cells per donor is 0.0298296369 for scGPT and 0.0290460352 for Geneformer. Projected standard deviation at 96 cells per donor is 0.0266109014 for scGPT and 0.0251546044 for Geneformer.

Total covariance between donor differences is 0.0002230183. Within donor covariance at observed sizes is 0.0001156862. Between donor covariance is 0.0001073322. Mean cell level covariance is 0.0171635113. Projected covariance at 72 cells is 0.0003457143. Projected correlation at 72 cells is 0.3990088080. Projected correlation at 96 cells is 0.4274341694. The artifact values match this recomputation. The projection remains a planning approximation based on 20 exploratory donors and a different country mix and fewer training donors and cap 20 sampling in CB018.

## Power replication

Independent simulation used 200000 bivariate normal donor samples per scenario and seed 987654321. It used projected standard deviations at 72 cells and projected correlation 0.399009. It applied the point threshold and a t interval and Holm adjusted t p values as an approximation to the donor bootstrap interval and sign flip test. Monte Carlo standard error is about 0.0009 near power 0.79 and about 0.0011 near power 0.48.

At CB018 planning means with 47 donors material disadvantage power was 1.000 for scGPT and 1.000 for Geneformer and 1.000 jointly in both the artifact and this second review. A value of 1.000 means no failures in 200000 draws. It is not mathematical certainty.

At true difference minus 0.02 for both endpoints artifact material disadvantage power is 0.988845 for scGPT and 0.990240 for Geneformer and 0.980325 jointly. Reaudit power is 0.988880 for scGPT and 0.990500 for Geneformer and 0.980740 jointly. Agreement is within Monte Carlo error.

At true difference minus 0.015 artifact material disadvantage power is 0.867695 for scGPT and 0.875975 for Geneformer and 0.787920 jointly. Reaudit power is 0.869940 for scGPT and 0.878725 for Geneformer and 0.791530 jointly. Agreement is within about three Monte Carlo standard errors for the joint value and supports the corrected joint claim near 0.79.

At true difference minus 0.01 artifact material disadvantage power is 0.480480 for scGPT and 0.484600 for Geneformer and 0.311965 jointly. Reaudit power is 0.480965 for scGPT and 0.487960 for Geneformer and 0.312855 jointly. Artifact nonzero disadvantage power is 0.556190 for scGPT and 0.574655 for Geneformer. Reaudit nonzero disadvantage power is 0.557640 for scGPT and 0.577560 for Geneformer. The claim downgrade stands. R1 cannot reliably prove a minimum true effect of 0.01 under the frozen material rule.

The artifact null scenario still uses base standard deviations rather than projected standard deviations. Under projected variance and true difference zero this second review finds false material disadvantage power 0.008785 for scGPT and 0.008170 for Geneformer and 0.000745 jointly and 0.016210 for at least one endpoint. False material advantage values are similar. Holm control and the interval rule remain the governing protection. A projected null scenario should be added or the base null should be labelled as a sensitivity only.

At 44 donors and true difference minus 0.015 second review material disadvantage power is 0.855840 for scGPT and 0.865120 for Geneformer and 0.774265 jointly. At planning means and 44 donors power remains 1.000 in 200000 draws for each endpoint and jointly. The donor loss threshold is therefore not mainly a power fault. The reduced allocation estimand still needs definition.

## Feasibility and label sets

Eligible donors sum to 409 from Japan 88 and Korea 155 and Singapore 121 and Thailand 45. Occupied library sets sum to 47 from Japan 10 and Korea 11 and Singapore 22 and Thailand 4. Singapore share is 22 divided by 47 and equals 0.468085. Equal country weighting effective sample size is 32.897. Maximum sampled cells equal 47 times 8 times 12 and equal 4512. Prior donor exclusion count is 20. One Japan library set has only one eligible donor. Loss of that donor before sampling would reduce the maximum to 46 unless a metadata recheck finds another eligible donor in the same set. The protocol correctly stops for a protocol decision in that case rather than moving allocation.

Mapped author labels count to 26. Excluded author labels count to 9. Observed author labels count to 35. Mapped and excluded sets do not overlap. Their union equals the observed set. Unlisted labels are zero and listed absent labels are zero. Original CB024 artifacts support class floors with smallest class total 13796 cells and smallest class donor count 439 donors with at least five cells. R1 still needs its own label gate artifact before donor selection as described above.

Eligibility coding cannot be rebuilt from the R1 artifact alone because donor level metadata and exclusion reasons are not in the artifact. The power script scope uses normal disease and primary data and the four countries and Lonza control exclusion and consistent donor metadata and present identifiers and at least five cells in every class. The protocol also says healthy and blood and raw integer counts. The execution gate should verify those words against metadata fields and count data rather than assume the feasibility script already proves them.

## Hash and state check

Revised preregistration SHA256 is 19b6fafd45ccb2c9ce9049fc27cb559d13f45d72aa90f5384a9d983180993b56 and matches experiment metadata. Revised power artifact SHA256 is a0fa72c6c091886991f5426ae6cda0bf40cff307e1ca29c46ad1b1a212c9a49f and matches experiment metadata. Revised power script SHA256 is 7b56ab28924af3885e1b00946406bcb036544ee33e0f03d1145e28759bceb6f7 and matches experiment metadata. The five checkpoint hashes in the protocol match files on disk.

Metadata state passes. Donor selection performed is false. Sampling performed is false. Embeddings extracted is false. Models run is false. Performance inspected is false. Original CB024 record preserved is true. CB020 status remains FAIL unchanged. Publication and push remain blocked. Full cohort extraction remains NO GO.

## Remaining blockers before sampling readiness

1. Correct stale preregistration power values and state projected correlation 0.399009 at 72 cells with its derivation or point only to the revised artifact values.
2. Freeze exact selection hash input and encoding and sort order and reserve pool definition and library set definition and partial overlap stop rule and replacement trial order.
3. Freeze donor loss estimand and country floors for 44 to 46 donors or require a protocol decision after any post sampling loss. Define sampling and embedding and cell level loss handling.
4. Complete and hash the R1 label gate artifact before donor selection with class donor counts and defined excluded fraction scope and a named donor selection gate record.
5. Freeze preprocessing parameters and Geneformer dictionary hashes and logistic baseline input and gene selection and tolerance. Resolve the baseline change from CB018 or acknowledge it in the planning claim.
6. Lock remaining secondary endpoint choices and Monte Carlo stream choices in the runner and execution manifest before sampling.
7. Require an execution day cap resource record opening balance and stage projections for all work and a precise first 256 cells runtime gate rule before sampling starts.

## Limitations that remain after amendment

Planning means and variances rest on 20 exploratory donors. True effects near 0.01 in magnitude may end inconclusive. Thailand has four donors in the full allocation and country results remain descriptive. Singapore weighting limits transport beyond the stated allocation. Private pretraining exposure cannot be excluded. Official preprocessing equivalence is not claimed. Bounded transfer to sampled new AIDA donors under this protocol is the strongest supported claim if execution passes all gates.

## Final second review decision

REQUIRES_REVISION

The revised design is close. A narrow amendment and the pre selection label gate and an execution manifest can close the remaining faults without changing the allocation or the claim downgrade. The selection gate must pass before donor selection or sampling.
