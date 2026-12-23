# CB022 independent review

Verdict FAIL as written.

The numeric audit passes. The written interpretation fails the preregistered claim boundary. Historical file preservation was not independently verified because historical files were outside the allowed read scope.

## Scope

Only the CB022 preregistration and the CB022 experiment folder were read. The independent script was kept at build/audit_cb022.py. No commit was made. Saved probabilities were used to recompute scaled probabilities and quantiles and sets and coverage and set sizes and singleton rates and empty rates and per class coverage.

## Numeric findings

1. Scaled probabilities match exactly with maximum absolute difference 0.000000000000. Exact matching needs raw probabilities floored at 0.000000000000001 before logs are taken. Without that floor the maximum absolute difference is 0.000032543689. The floor is not stated in the preregistration or manifests read for this audit.
2. Marginal quantiles match exactly with maximum absolute difference 0.000000000000. Mondrian quantiles match exactly with maximum absolute difference 0.000000000000. The smallest Mondrian calibration count is 36 so the fallback below 20 scores never triggered.
3. Recomputed marginal and Mondrian sets have zero mismatches against saved sets. Saved coverage and mean set size and marginal singleton rate and marginal empty rate and Mondrian per class coverage all match recomputation exactly.
4. Kang Geneformer marginal coverage is 0.9046 with mean set size 1.1944. Kang Geneformer Mondrian coverage is 0.8995 with mean set size 1.5255.
5. Kang logistic marginal coverage is 0.8995 with mean set size 1.0245. Kang logistic Mondrian coverage is 0.9034 with mean set size 1.0904.
6. Wilk Geneformer marginal coverage is 0.9033 with mean set size 1.0629. Wilk Geneformer Mondrian coverage is 0.9052 with mean set size 1.1119.
7. Wilk logistic marginal coverage is 0.8995 with mean set size 1.0062. Wilk logistic Mondrian coverage is 0.9024 with mean set size 1.1952.
8. Mondrian singleton and empty rates are not saved in metrics.json. Recomputed values are recorded in review.json from the saved sets.

## Donor leakage

Outer donors are absent from training donors and inner folds and inner validation arrays. Each inner donor is absent from its own training fold. Fold partitions are complete and fold counts match donor counts and donor label counts. Saved temperatures also match the optimum fitted on inner validation probabilities with the same probability floor. The largest temperature optimum difference is 0.000003183379. No donor leakage was found in the saved artifacts.

## Hashes

All 14 files listed in sha256sums.txt match their listed hashes. The preregistration hash recomputes as 1c40e2ed46c058f45a8bb207d70d35af93a393d3c0c2f6d6d40675c82969af54 and matches the manifests. Historical hash lists are identical across the three manifests that carry them and the historical metrics hash matches historical_comparison.json. Historical files themselves were outside the allowed read scope so historical preservation is not independently verified here.

## Logistic exactness and Geneformer bound

Logistic unchanged accuracy and raw expected calibration error and scaled expected calibration error and temperatures all have zero difference from historical values in historical_comparison.json. That is inside the tolerance of 0.000001. Corrected values were recomputed from saved probabilities and match historical_comparison.json exactly.

Saved Geneformer probabilities use float64. The largest Geneformer unchanged difference is 0.012739591368 in Kang and 0.004232547391 in Wilk. Both are below the preregistered bound of 0.02. Historical values came from historical_comparison.json inside the allowed folder.

Corrected coverage never exceeds historical coverage. Corrected mean set size never exceeds historical mean set size. Coverage reductions range from 0.000000000000 to 0.005064277367. Mean set size reductions range from 0.000476190476 to 0.046666666667.

## Claim boundary failure

The analysis report says pooled near nominal coverage means donor exchangeability holds well enough for marginal guarantees. The preregistration says pooled near nominal coverage does not prove donor exchangeability. Pooled results also hide weak donor level coverage. Kang donor 1039 marginal coverage is 0.7927 for Geneformer and 0.8049 for logistic. The exchangeability statement must be removed or rewritten inside the preregistered claim boundary before the document can pass.

## Limits

Coverage is for the pilot distribution at one alpha level only. Historical CB009 coverage stays flawed and the CB020 FAIL stays part of the record. Geneformer historical differences mix rank correction with the disclosed float64 head path shift and must not be credited to rank correction alone.
