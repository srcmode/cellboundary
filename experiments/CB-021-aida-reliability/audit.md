# CB021 audit

Verdict PASS. Post hoc exploratory, not confirmatory.

Checks passed 52 of 52. Failed checks: none.

Independent recomputation from saved CB021 artifacts and CB018 inputs with separate implementations: input and preregistration hashes, row identity, outer raw probabilities equal to CB018 saved values, inner row honesty, temperatures and conformal quantiles refit from saved inner probabilities, scaled probabilities, conformal sets, selective accuracies, breakdowns, geometry scores, first-donor geometry features, and one inner donor pair head refit per method. Donor bootstrap intervals were not recomputed; their seed and replicate count are in metrics.json and every per-cell input to them was verified. sha256sums.txt was verified before audit files were written, then regenerated to cover audit.json and audit.md and verified again.
