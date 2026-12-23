# CB024 R1 final independent protocol audit

## Verdict

PASS_WITH_LIMITATIONS

Donor selection and sampling follow the selection gate.

No donor was selected in this audit. No cells were sampled. No embeddings were extracted. No model was run. No R1 performance was inspected. No protocol artifact was edited. Nothing was pushed or published.

## What was checked

This audit checked the amended preregistration against the seven remaining blockers in the second review. It checked the power artifact and power script and label gate artifact and label gate script and experiment metadata and resource record. It recomputed label gate sums from the artifact itself. It checked frozen checkpoint and dictionary files on disk by hash. It checked the restored logistic baseline against the shared CB018 code path. It checked preprocessing wording against the frozen scGPT and Geneformer code paths.

## Blocker 1 power values and projected correlation

Fixed. The preregistration now states projected correlation 0.399009 at 72 cells per donor. It states that the projection splits observed donor variance and covariance into between donor and within donor parts. The power artifact holds projected correlation 0.39900880798669225. The power script uses that projected correlation in every projected scenario.

Joint material disadvantage power at a true difference of minus 0.02 is now 0.980 in the preregistration and 0.980325 in the artifact. Nonzero disadvantage power at minus 0.01 is now 0.556 and 0.575 in the preregistration and 0.556190 and 0.574655 in the artifact. The preregistration states that exact simulation output is in the power artifact. That sentence governs small rounding differences. At minus 0.015 the text gives 0.867 and 0.875 while the artifact gives 0.867695 and 0.875975. Those text values are truncated and slightly understate power. They do not change the claim. Joint power at minus 0.015 is 0.788 in the text and 0.787920 in the artifact.

The projected null scenario is now in the artifact. At true difference zero with projected standard deviations false material disadvantage power is 0.008790 and 0.007935 per endpoint and 0.000790 jointly and 0.015935 for at least one endpoint. Those values sit close to the independent second review values. The base null remains as a sensitivity only in effect because the projected null now stands beside it.

## Blocker 2 selection exactness

Fixed. Rank key is lowercase hex SHA256 of the UTF-8 string formed by decimal seed 20261222 immediately followed by donor ID with no separator. Sort is ascending by rank key with donor ID ascending as tie break. Library set is the full sorted tuple of distinct library IDs on that donor mapped cells. Distinct library sets must be verified mutually disjoint before selection. Any partial overlap stops the study before selection.

Reserve pool is every unselected eligible donor. Reserve order inside a country and library set is rank key order. Replacement before sampling tries reserve donors in recorded order filtered to the same country and same library set until one passes every metadata gate or that reserve is exhausted. Allocation cannot move. One donor per occupied library set also caps each country at its allocation because occupied sets number Japan 10 and Korea 11 and Singapore 22 and Thailand 4.

## Blocker 3 donor loss floors and estimand

Fixed. Replacement after sampling is barred. Cell loss during sampling or embedding stops execution if barcode identity cannot be preserved. A donor with any missing sampled cell embedding or incomplete probabilities for any method is excluded from every primary endpoint. Loss is reported with its blinded technical cause. No donor is excluded for accuracy or label outcome.

Reduced allocation estimand is the unweighted donor mean across the actual final country counts. Final country counts and shares must be reported beside every pooled claim. Confirmatory wording needs final count at least 44 and country floors Japan 9 and Korea 10 and Singapore 20 and Thailand 3. Below any floor the result is exploratory and a protocol decision is required before any further claim.

## Blocker 4 label gate artifact

Fixed. The R1 label gate artifact now exists before donor selection. Its scope is normal disease primary blood cells from Japan Korea Singapore and Thailand after Lonza control exclusion. The label gate script enforces that scope and fails if any tissue in scope is not blood.

Observed author labels number 35. Mapped labels number 26. Excluded labels number 9. Mapped and excluded sets do not overlap. Their union equals the observed set. Unlisted labels number zero. Listed absent labels number zero. Author label counts by country hold 140 rows with one row per country and label. Broad class counts by country hold 32 rows and match sums built from author label counts through the frozen map. Class totals in the gate match those broad counts. Smallest class total is 13796 cells. Smallest count of donors with at least five cells in a class is 439. Every class passes the floor of 500 cells and 30 such donors.

Excluded fractions use mapped plus excluded cells as denominator. Country cells and excluded cells and fractions recompute exactly from author label counts. Donor rows number 589 and their cell sums match country totals and every donor fraction recomputes exactly. Asset hash and preregistration hash inside the artifact match the current preregistration. The preregistration names donor_selection_gate.json as the record that must hold the label gate SHA256 before any donor is selected. That gate file does not exist yet and must be written at selection time after the selection gate passes.

## Blocker 5 preprocessing and baseline

Fixed. All eight frozen hashes in the preregistration match files on disk. That covers scGPT checkpoint and vocab and args and Geneformer weights and config and token dictionary and median dictionary and Ensembl mapping dictionary. Any hash mismatch stops execution before sampling.

scGPT preprocessing is frozen in words as duplicate symbol summing and vocabulary genes only and total count normalization to 10000 and log1p and per cell quantile binning into 51 bins and CLS prepended and maximum length 1200. Seeded tie spreading and seeded gene sampling above 1199 detected vocabulary genes use NumPy PCG64 seed 20261220 plus source row index. Embedding is CLS output L2 normalized. Geneformer preprocessing maps Ensembl IDs through the frozen dictionaries and drops unmapped or untokenized genes and rank value encodes by count divided by total count times 10000 divided by gene median and truncates to 2048 tokens. Embedding is mean of last hidden states over non pad tokens. Batch size is 16 for both models. This wording matches the frozen code paths. Exact tie and ordering detail lives in that code and its hash must be recorded in the execution manifest before sampling.

The logistic baseline is restored to the CB018 baseline exactly. Baseline input is counts normalized to 10000 per cell then log1p with no scaler. Gene selection inside each training fold ranks genes by population variance of log normalized training values with variance set to minus 1 for genes detected in fewer than three training cells. Ties keep original gene column order through stable descending sort. Top 2000 genes enter LogisticRegression C 1.0 with lbfgs solver and max_iter 300 and tol 0.001 and no class weight. That matches the shared code path used by CB018. Planning inputs therefore rest on the same baseline method. Linear heads keep StandardScaler on training donors only and LogisticRegression C 1.0 and lbfgs and max_iter 1000 and default tol 0.0001 and no class weight.

## Blocker 6 secondary endpoints and Monte Carlo streams

Fixed. Log loss clips each probability at 1e-15 without renormalization. Brier score is sum over cells and classes of squared probability error divided by cell count times eight. ECE uses ten equal width bins with the final bin including 1 and bin cell share weighting and empty bins contributing zero. AUROC gives tied scores average ranks. AUPRC uses step area with tied scores grouped at one threshold. Selective accuracy keeps ceil of 80 percent and ceil of 90 percent of cells with ties broken by selected row index. Per label recall and agreement and truncation rate denominators are stated. McNemar counts compare each foundation method against logistic on identical cells. Equal country weighted paired difference is one quarter of the sum of country donor mean paired differences.

Secondary donor bootstrap intervals use the same donor resample indices and seed and count as primary intervals and cover balanced accuracy and macro F1 and log loss and Brier score and ECE and paired accuracy differences only. Other secondary endpoints are point descriptive. Primary bootstrap uses one NumPy PCG64 stream from seed 20261222 and the same donor indices serve both endpoints and percentile intervals use linear interpolation. Sign flip uses a separate NumPy PCG64 stream with seed 20261222 and the same sign assignments serve both endpoints. The runner must still record its exact sign generation mapping in the execution manifest before sampling so a rerun reproduces the same stream.

## Blocker 7 resource limit check

Fixed as a gate. The preregistration now requires an run day resource record opening with cumulative CellBoundary compute and heavy model and spend balances for that calendar day. Stage projections must cover metadata preparation and sampling and both embedding paths and heads and baseline and metrics and bootstrap and artifact writing and audit. First 256 cells in selected row index order form the runtime gate only. Gate embeddings are reused only when barcode order and preprocessing fingerprint match the full run. Projection scales measured gate seconds per cell to remaining cells and adds fixed stage projections. No performance is inspected at the gate. Work stops if projection exceeds caps or peak memory exceeds 4 GiB or free disk falls below 100 GiB. Free disk is checked in bytes before each stage and must stay at or above 107374182400 bytes.

Current resource record records planning script compute of 30.136 seconds and zero model seconds and zero spend and free disk 104.747 GiB after planning. Resource record caps match the machine readable resource limits. Free disk on disk at audit time was 112189149184 bytes which stays above the byte floor. Projected inference at 4512 cells is 2.777 hours for scGPT and 0.747 hours for Geneformer and 3.524 hours combined. That leaves about 0.476 hours of heavy model headroom in one day so work may need to split across days. The current resource record does not yet hold an execution day opening balance or stage projections. Those must be written before sampling starts and the opening balance must capture all CellBoundary work already done that day rather than assume zero.

## Hash check

Preregistration SHA256 is c184c106e1f57bfd780aede6ce8667cab5299c3c91b18cf494257756903abf68 and matches experiment metadata and the hash inside label_gate.json. Power artifact SHA256 is bec06332738f2dc5df1014ba048f5789594c042582126219c26d312d6891cdc4 and matches metadata. Power script SHA256 is 5defec80b02122a543286d55bbb6c21b34df7e7995edfcec5e062fec3855baa5 and matches metadata. Label gate SHA256 is c75cd1f0dbafd32ace70eef4e7fd1bf29e78187ff961c86f383f4779be4c837b and matches metadata. Label gate script SHA256 is 26a38b33575b3131ae67e53ae917e8a882f83a41f4d9a75e06724f95dd760ad7 and matches metadata.

Metadata state passes. Donor selection performed is false. Sampling performed is false. Embeddings extracted is false. Models run is false. Performance inspected is false. Original CB024 record preserved is true. CB020 status remains FAIL unchanged. Publication and push remain blocked. Full cohort extraction remains NO GO.

## Conditions before selection and sampling

Donor selection and sampling gate comes first. Before any donor is selected the donor selection gate record must hold the label gate SHA256 and the eligibility gate must verify raw integer counts and required metadata and library disjointness on the eligible pool. Before sampling the execution manifest must hold preprocessing code and runner code hashes and the exact Monte Carlo stream mapping. Before sampling the run day resource record must hold opening cumulative balances and stage projections for all work. Hashes and free disk bytes must be rechecked before each stage. Any gate failure stops work under the frozen stop rules.

## Limitations that remain

Planning means and variances rest on 20 exploratory CB018 donors with a different country mix and fewer training donors and cap 20 sampling. True effects near 0.01 in magnitude may end inconclusive. Thailand has four donors in the full allocation and country results stay descriptive. Singapore weighting limits transport beyond the stated allocation. Private pretraining exposure cannot be excluded. Official preprocessing equivalence is not claimed. Bounded transfer to sampled new AIDA donors under this protocol is the strongest supported claim if execution passes all gates.

## Final decision

PASS_WITH_LIMITATIONS

Selection and sampling wait for the pre selection gate.
