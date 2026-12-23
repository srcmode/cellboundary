# CB020 audit

Verdict: FAIL

- probability_rows: PASS max row sum error 4.441e-16
- temperature_scaling_recompute: PASS max error 0.000e+00
- quantile_recompute_independent: PASS max error 0.000e+00
- coverage_recompute: PASS max error 0.000e+00
- donor_disjoint_folds: PASS outer donor absent from train and inner folds; inner donor absent from its own train fold
- unchanged_parts_reproduce_historical: FAIL max raw, ECE, temperature difference 1.274e-02
- corrected_sets_not_larger_than_historical: PASS corrected coverage and mean set size no larger than historical in every cohort and method
- historical_preserved: PASS CB-009 artifacts byte identical
- sha256sums_provisional: PASS mismatches []
