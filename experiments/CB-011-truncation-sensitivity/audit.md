# CB011 truncation sensitivity independent review

## Verdict

PASS_WITH_LIMITATIONS

Cohort level CB010 conclusions are stable under every prespecified gene selection arm. Individual truncated cell predictions are not fully stable under the prespecified materiality rule. Full cohort extraction remains NO GO. Bounded unseen cohort pilot remains blocked by runtime benchmark, acquisition time provenance verification, organization audit revision state, and dataset and compute design review.

## Scope

Audited branch research/cb010-validation at commit 532b3de. Read organization specification, backlog, operational status, CB010 validation consolidated report, truncation characterization, official parity v2 audit, CB011 config, runner, truncation module, metadata, manifests, metrics, analysis report, execution logs, saved probabilities, prediction CSV, embedding caches, diagnostics, and historical CB010 artifacts. No new model inference was run. Nothing was pushed, merged, or published.

## Identity, folds, and truncation

All 4667 CB010 pilot cells are present. Kang has 2567 cells, 8 donors, and 47 truncated cells. Wilk has 2100 cells, 6 donors, and 612 truncated cells. Total truncated cells are 659. Barcode, donor, and label order match CB010 exactly in both cohorts. Truncated flag equals detected vocabulary genes greater than 1199 for every cell. Wilk has exactly 2 cells at 1199 detected vocabulary genes and they are correctly not truncated. Kang has none at exactly 1199.

Runner code trains one scaler and logistic head per held out donor, with training donors disjoint from the test donor and an explicit leakage check. Fixed head trains on reference embeddings from training donors and tests on arm embeddings for the held out donor. Retrained head trains and tests within the same arm under identical donor folds. Independent head reproduction from saved embeddings matched saved probabilities exactly, maximum absolute difference 0.0 and prediction agreement 1.0, for Kang reference fixed head, Wilk reference fixed head, Kang top expression retrained head, Wilk random replicate 1 retrained head, and Wilk full length fixed head.

Reference reproduced predictions agree with saved CB010 predictions for 4667 of 4667 cells. Reference accuracy recomputes as Kang 0.861706 and Wilk 0.924286. Reference truncated accuracy recomputes as Kang 0.680851 and Wilk 0.954248.

## Independent metric recomputation

Headline metrics were recomputed from saved full probabilities for reference and all 8 arms, both heads, both cohorts, and all, truncated, and non truncated scopes. Accuracy, balanced accuracy, macro F1, log loss, multiclass Brier score, ECE, and error detection AUROC matched metrics.json exactly at float precision in the audit recomputation. Prediction flips, flip rates, accuracy differences, donor bootstrap intervals for all cells, and donor bootstrap intervals for truncated cells also matched exactly using 2000 donor cluster bootstrap replicates and the recorded seeds.

Prediction CSV has 74672 rows in 32 cohort arm head groups. CSV probabilities match probabilities_full.npz with maximum absolute difference 1.11e-16. All 36 saved probability matrices are finite, lie in range 0 to 1, and have maximum row sum deviation 1.85e-07.

Embedding diagnostics has 5272 rows, equal to 659 truncated cells across 8 arms. Individual arm embedding caches match embeddings_truncated_arms.npz exactly. Cache pilot indices match truncated cell positions and cache detected counts match the prediction file. Capped arms retain exactly 1199 genes for every truncated cell. Full length retains 1200 to 1906 Kang genes and 1200 to 1881 Wilk genes. Arm embeddings are finite and unit norm. Reference truncated embeddings match saved CB010 embeddings exactly. Median cosine to reference ranges from 0.999495 to 0.999830 in Kang and from 0.999226 to 0.999665 in Wilk.

## Materiality audit

Prespecified materiality is absolute cohort accuracy change at least 0.01, truncated prediction flip rate at least 0.02, or donor bootstrap interval excluding zero. Recomputed materiality matches reported materiality for all 32 cohort arm head combinations.

No arm reaches the 0.01 cohort accuracy threshold. Maximum absolute cohort accuracy change is 0.005454 in Kang and 0.006667 in Wilk.

Kang materiality is 16 of 16 head arms, driven by truncated flip rates from 0.0638 to 0.1277 in only 47 truncated cells. Three flips already exceed the 2 percent threshold. This is a real individual prediction instability signal, but the subgroup estimate is imprecise.

Wilk materiality is 6 of 16 head arms. Material arms are top expression fixed head, random replicate 1 retrained head, random replicate 2 retrained head, random replicate 4 retrained head, random replicate 5 fixed head, and random replicate 5 retrained head. Wilk random replicate 1 retrained head is the largest cohort drop, accuracy 0.917619, difference minus 0.006667, donor bootstrap interval minus 0.011353 to minus 0.002810, with 17 truncated flips. Full length exploratory is not material in either cohort or head.

The scientific conclusion in the analysis report is supported. Truncation gene selection does not explain cohort level CB010 conclusions, but individual truncated predictions are not fully stable, especially Kang truncated cells and some retrained Wilk heads.

## Historical integrity and artifact completeness

All 9 historical CB010 artifacts match the SHA256 hashes recorded in CB011 metadata. Git diff from fa317f6 to 532b3de shows no CB010 historical artifact change. Required artifacts are present and nonzero. Experiment metadata, dataset manifest, model manifest, metrics, environment, execution log, and analysis report are complete for the stated design. Full probabilities, prediction CSV, arm embedding caches, combined truncated embeddings, diagnostics, config, runner, truncation module, tests, and interrupted first attempt log are also present.

Full test suite passed 69 tests with PYTHONPATH=src .venv/bin/python -m unittest discover -s tests.

## Limitations and discrepancies

Pilot cells only. Results do not estimate full cohort truncation effects.

Wilk pretraining overlap remains probable and Kang exclusion remains probable. Sensitivity does not establish unseen cohort generalization.

Tier 2 official preprocessing equivalence remains not established. CB011 tests gene selection inside the CB010 pipeline only and must not be described as official end to end inference.

Full length arm exceeds checkpoint maximum sequence length and is exploratory. It is not official protocol, even though the inspected encoder path has no positional embedding and the arm executed within recorded memory.

Kang truncated subgroup has only 47 cells across 8 donors, with donor truncated counts from 1 to 9. Donor bootstrap intervals use only 8 Kang donors and 6 Wilk donors, so interval endpoints are coarse and materiality by interval exclusion should be read cautiously.

Resumed execution reused 10 arm embedding caches from the interrupted first attempt. The runner cache load path does not itself validate cache pilot indices, detected counts, checkpoint hash, or code version before reuse. Auditor verified cache pilot indices, detected counts, retained counts, finite unit norm embeddings, and exact agreement with combined embeddings after execution. Cache provenance therefore rests on preserved interrupted log, execution log, and post hoc artifact checks rather than a cache fingerprint gate in the runner. This is a reproducibility limitation, not a metric discrepancy.

Earlier truncation design also named a fixed parity control set of non truncated and near threshold cells and exact gene list manifests. CB011 did not run new inference for non truncated controls and did not save per cell selected gene lists. Non truncated embeddings were reused exactly and fixed head non truncated probabilities are therefore unchanged by construction, but seed replay of selected gene lists was not independently executed in this audit. Future sensitivity work should save gene selection manifests or cache fingerprints.

Reference raw CLS magnitude remains unavailable because CB010 saved normalized embeddings only. Runtime in metadata is resumed run runtime and excludes first attempt inference already cached, as disclosed.

Backlog and operational status correctly keep full cohort extraction NO GO and unseen pilot blocked. Organization specification current state text is stale on parity and truncation completion, but backlog and operational status carry the current gate state.

## Decision and next gate

PASS_WITH_LIMITATIONS for CB011 truncation sensitivity.

Next gates are CB-012 runtime and memory benchmark and CB-013 acquisition time unseen cohort verification, followed by dataset and compute design review before any bounded unseen cohort pilot. Full cohort Wilk and Kang extraction remains NO GO. 
