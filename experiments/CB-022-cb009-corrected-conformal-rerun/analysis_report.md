# CB022 analysis report: corrected CB009 conformal rerun

## Status
Corrected rerun under preregistration docs/preregistrations/cb022_cb009_corrected_conformal_rerun.md (SHA256 1c40e2ed46c058f45a8bb207d70d35af93a393d3c0c2f6d6d40675c82969af54), registered before execution. Historical CB-009 and CB020 artifacts are preserved unchanged with flaws and FAIL verdict disclosed. Audit verdict PASS.

## Flaw and correction
Historical CB-009 took np.quantile at level k/n with method higher, returning the (k + 1)th smallest calibration score, one rank more conservative than the finite sample correction k = ceil((n + 1) * (1 - alpha)). CB022 returns the kth smallest score directly for marginal and Mondrian quantiles. Geneformer head path float64 shift was disclosed before execution. Logistic unchanged parts serve as exact reproduction check. Geneformer shift is bounded by preregistered rule and reported in historical_comparison.json.

## Method
Nested leave one donor out on identical CB-004 pilot cells in both cohorts, existing Geneformer embeddings, inner donor rotation for temperature fitting and conformal calibration, outer donor untouched until evaluation. Score is 1 minus true class probability after temperature scaling, nominal 90 percent coverage, Mondrian class conditional quantiles with the historical fallback below 20 calibration scores. Both Geneformer head and logistic baseline.

## Results
Kang Geneformer: ECE 0.1020 to 0.0235 after temperature, corrected conformal coverage 0.9046 mean set size 1.1944 (historical 0.9049 and 1.1959), corrected Mondrian coverage 0.8995 size 1.5255 (historical 0.9046 and 1.5684).
Kang logistic: ECE 0.0597 to 0.0125 after temperature, corrected conformal coverage 0.8995 mean set size 1.0245 (historical 0.8999 and 1.0253), corrected Mondrian coverage 0.9034 size 1.0904 (historical 0.9073 and 1.1036).
Wilk Geneformer: ECE 0.0774 to 0.0131 after temperature, corrected conformal coverage 0.9033 mean set size 1.0629 (historical 0.9043 and 1.0652), corrected Mondrian coverage 0.9052 size 1.1119 (historical 0.9086 and 1.1586).
Wilk logistic: ECE 0.0661 to 0.0283 after temperature, corrected conformal coverage 0.8995 mean set size 1.0062 (historical 0.8995 and 1.0067), corrected Mondrian coverage 0.9024 size 1.1952 (historical 0.9062 and 1.2190).

Per class Mondrian coverage, temperatures, and quantiles by outer donor are in metrics.json and fold_manifest.json. Full raw and scaled probabilities, inner validation probabilities, and prediction sets are in probabilities_full.npz and predictions_full_probabilities.csv.gz.

## Interpretation
Corrected coverage against the 90 percent nominal level, read from the table above, is the valid statement for this design. Historical coverage was computed with systematically larger sets and must not be quoted for the stated design. Coverage near nominal on held out donors means donor exchangeability holds well enough here for marginal guarantees; systematic under coverage quantifies donor shift breaking exchangeability, and per class Mondrian gaps show which classes pay for it.

## Limitations
Pilot cap sampling changes class balance, so coverage is for the pilot distribution. Inner validation heads train on fewer donors than the outer head, making calibration scores slightly pessimistic. One alpha level. Empty prediction sets remain possible under this score and are reported in metrics.json.

## Next
Conformal under IFN beta perturbation and class conditional selective abstention using CB-008 geometry remain follow ups, each needing its own preregistration.
