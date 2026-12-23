# CB020 audit revision

Written after execution. No CB020 number was changed, no rerun was made,
and the preregistration and executed script are preserved with the
hashes recorded in the manifests.

The audit verdict is FAIL on exactly one check,
unchanged_parts_reproduce_historical, with maximum raw, ECE, and
temperature difference 1.274e-02 against the preregistered 1e-6
tolerance. Every recomputation check passed: probability rows,
temperature scaling, independent quantile recomputation, coverage
recomputation, donor disjoint folds, corrected sets not larger than
historical, historical preservation, and sha256sums.

The failure is confined to the Geneformer method. Logistic raw
accuracy, raw ECE, scaled ECE, and temperatures reproduce historical
values exactly, difference 0.0 in both cohorts, which proves the data,
folds, and logistic path are unchanged. Geneformer raw accuracy differs
by -0.00039 Kang and -0.00238 Wilk, with temperature differences up to
0.0127.

Cause, from code inspection of the fixed script: fit_predict in
scripts/run_cb009.py converts embeddings with
np.asarray(d["emb"], dtype=np.float64) before StandardScaler and
logistic regression, where the historical script passed the saved
float32 embeddings through. The preregistration incorrectly described
the non quantile fixed code changes as validation only with no intended
numeric effect. That description is corrected here. The float64
conversion is part of the fixed code CB020 was required to use, the
environment package versions match the historical environment record,
and the resulting Geneformer probability shift is therefore a disclosed
fixed code effect confounded with the conformal rank correction for the
Geneformer method only. It does not affect the independent quantile and
coverage recomputation, which verifies the corrected conformal
arithmetic on the saved CB020 probabilities exactly.

Claim boundary after this revision: corrected coverage and set size
values in metrics.json are valid for the CB020 probabilities under the
corrected rank rule. Historical against corrected differences for
logistic isolate the rank correction exactly. Historical against
corrected differences for Geneformer combine the rank correction with
the float64 head refit shift and must not be attributed to the rank
correction alone.

Artifact serialization repair, after execution: kang_labels and
wilk_labels in probabilities_full.npz were saved with object dtype and
could not be loaded with allow_pickle=False. Both arrays were
converted to string arrays in place, every other array was verified
byte equal in value before and after, and the file now loads without
pickle. No probability, metric, or number changed. The CB020 script
was fixed to save string arrays for future runs, so its current hash
differs from the executed script hash recorded in the manifests.
sha256sums.txt was regenerated after this repair.
