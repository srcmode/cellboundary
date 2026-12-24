# Provenance reconciliation

Reconciliation date 2026-12-24. This document reconciles saved historical
artifacts against the claims made about them in this repository's
documentation. It edits no historical experiment record. Every number
below was recomputed from the saved prediction or probability files
named beside it, and every hash was recomputed from the file bytes on
disk at reconciliation time. Where recomputation was not possible, the
item says so instead of borrowing the original run's word.

Classifications used here:

- Reproduced. The reported value recomputes from the saved artifact.
- Reconciled. Two records that looked inconsistent are both correct
  once a definition, rule or version difference is stated.
- Partial. Part of the claim reproduces and part does not, or rests on
  an assumption outside the artifact itself.
- Unresolved. The saved artifacts cannot settle the claim either way.
- Contradicted. A saved artifact directly disagrees with the claim as
  written.

## Summary

| Item | Classification | One line result |
|---|---|---|
| CB-021 preregistration hash | Contradicted, cause Unresolved | Recorded frozen hash `c1921b89...` does not match the saved file, which hashes to `f9f850d3...`. Metrics reproduce. |
| CB-017 run log hash | Partial | 9 of 10 checksum entries verify. `run_stdout.log` does not. Predictions file hash verifies. |
| CB-027 input hashes | Partial | 7 of 8 recorded input hashes verify. The CB-024-R1 model manifest hash is stale. |
| CB-024-R1 Brier | Reconciled | Reported values are the mean over 8 classes. Every other AIDA experiment reports the sum. Factor is exactly 8. |
| CB-015 verdicts | Reproduced arithmetic, Contradicted verdicts | Numbers recompute exactly. `PASS_WITH_LIMITATIONS` and `REQUIRES_REVISION` both stand in the record. The revision governs. |
| CB-020, CB-022, CB-023 | Reconciled | Identical probabilities and identical `metrics.json` bytes. FAIL then PASS is an acceptance rule change, not a numbers change. |
| CB-009 | Unresolved numbers, Contradicted interpretation | No saved predictions, so coverage cannot be recomputed. Near nominal pooled coverage does not prove donor exchangeability. |
| CB-010 and validation | Reproduced accuracies, Partial parity, Unresolved overlap | Tier 1 identical tensor parity was later established on 32 cells. Tier 2 end to end equivalence was not. Wilk overlap remains probable, not proven. |
| AIDA headline, CB-024-R1 | Reproduced | Logistic 0.9793, scGPT 0.9554, Geneformer 0.9347 recompute exactly from saved predictions. |
| AIDA folding, mass and uniform | Partial | Mass 0.9625 and uniform 0.9449 recompute exactly, but only by joining probability files that carry no row identity to the frozen CB-024-R1 row order. |

## AIDA recomputation

Source artifact:
`experiments/CB-024-R1-aida-confirmatory/predictions_full_probabilities.csv.gz`,
SHA256 `c2d0ac49f2846a5f37ea974c8010a17777afa1af24e1d99dc737ed79be9ac57b`.
4395 cells, 47 donors, donor countries JP 10, KR 11, SG 22, TH 4.
`metrics.json` SHA256
`17a89da3d35ec2cb1b2fb928f9fa8d86836e7bbfcc882d93442bee1cf7ac61c3`.

Recomputed from broad label against saved prediction, and from the
saved probability columns:

| Method | Correct of 4395 | Pooled accuracy | Donor mean accuracy | Donor mean gap vs logistic | Wins ties losses vs logistic | Log loss | Brier sum over classes | Brier mean over classes |
|---|---|---|---|---|---|---|---|---|
| Logistic | 4304 | 0.9792946530 | 0.9793057175 | 0 | not applicable | 0.0691290010 | 0.0327060417 | 0.0040882552 |
| scGPT | 4199 | 0.9554038680 | 0.9552909805 | minus 0.0240147371 | 7, 2, 38 | 0.1409616861 | 0.0708557354 | 0.0088569669 |
| Geneformer | 4108 | 0.9346985210 | 0.9344990548 | minus 0.0448066628 | 1, 2, 44 | 0.1847871882 | 0.0996956212 | 0.0124619526 |

The rounded headline values 0.9793, 0.9554 and 0.9347, and the donor
mean gaps minus 0.0240 and minus 0.0448, are Reproduced. Saved correct
flags agree with label against prediction for all three methods.
Donor and source row overlap with CB-015 is zero for both. Library
overlap with CB-015 is 37 library identifiers, so new donors does not
mean new libraries, and CB-024-R1 is new donor evidence inside the
same AIDA asset, not an independent cohort.

### Brier definition, Reconciled

`metrics.json` reports Brier 0.0088569669 scGPT, 0.0124619526
Geneformer and 0.0040882552 logistic. Those equal the recomputed sum
over classes divided by 8, the number of classes, to float precision.
CB-015, CB-018 and CB-021 report the sum over classes. Neither
definition is wrong arithmetic. Mixing them in one comparison is
wrong by a factor of 8. Quote CB-024-R1 Brier with its definition, or
multiply by 8 before comparing across experiments. The secondary
donor bootstrap Brier intervals in CB-024-R1 are on the mean scale
too.

### Folding windows, mass and uniform, Partial

Source artifacts under `results/runtime_compiler_2026_12/artifacts/`.
Each file contains one array, `proba`, shape 4395 by 8, with no
labels, donors or row identifiers inside the file. Joining rows to
the CB-024-R1 prediction file in saved order, with the class order
b cells, cd4 t cells, cd8 t cells, nk cells, cd14 monocytes, fcgr3a
monocytes, dendritic cells, platelet or megakaryocyte lineage:

| Artifact | SHA256 | Correct of 4395 | Accuracy | Donor mean gap vs logistic | Wins ties losses vs logistic |
|---|---|---|---|---|---|
| `probabilities_aida_logistic.npz` | `853d716436c6adc87b49afec1bbda3d0b438b9a7ca77a78aa07376d4d29c7f0f` | 4304 | 0.9792946530 | 0 | not applicable |
| `probabilities_aida_scgpt_baseline.npz` | `2d45dcb27b217f24693e28437971e36d2134447a95f26ca588e019def463a8dd` | 4199 | 0.9554038680 | minus 0.0240147371 | 7, 2, 38 |
| `probabilities_aida_geneformer_baseline.npz` | `ffbaf8202e0142e39a7c03276a750d0b58959616d3c0ed3990f9074fec71f5f6` | 4108 | 0.9346985210 | minus 0.0448066628 | 1, 2, 44 |
| `probabilities_aida_scgpt_A1_mass.npz` | `499a7f7162e2cec32758dfe560b75f874d46eefb753d40c38f764d2cee398034` | 4230 | 0.9624573379 | minus 0.0170025843 | 7, 8, 32 |
| `probabilities_aida_scgpt_A1_uniform.npz` | `108700b5b9ece481070a304a387516c26632d32085493f69c6082610f00641d6` | 4153 | 0.9449374289 | minus 0.0346508152 | 1, 4, 42 |

Mass 0.9625 and uniform 0.9449 are Reproduced under that join, and
the three baseline files reproduce the CB-024-R1 headline exactly
under the same join, which is strong evidence the join order is the
intended one. It remains an external assumption because the files do
not carry their own row identity, hence Partial rather than
Reproduced. Recorded ECE in `metrics_summary.csv` is 0.0152356582
for plain scGPT, 0.0116269329 for mass and 0.0196214697 for uniform,
so mass improved ECE and uniform worsened it. Calibration improved
without naming ECE overstates what was measured.

## CB-021 preregistration hash, Contradicted

`experiments/CB-021-aida-reliability/preregistration.sha256` records
`c1921b890f8516eb29521afa9feddce553f1a21c2861488595007d26e0b64ca7`
for `preregistration.md`. The saved file hashes to
`f9f850d30eb5d098795f9331274187324de22a7c225a6f01c224624c47902005`.
The copy at `docs/preregistrations/cb021_aida_reliability.md` hashes
to the same `f9f850d3...` value, so the two saved texts agree with
each other and disagree with the recorded frozen hash. All 22 entries
in the experiment `sha256sums.txt`, itself SHA256
`b042b7dafbdbf486c1eb9644345a7fcfa360500640d0ed0e61f959320e844527`,
verify against current files, including the `f9f850d3...` value for
`preregistration.md`. The experiment `audit.json` nevertheless
records `preregistration_hash_matches: true`. That boolean is
Contradicted by the files it describes. Whether the text changed
after freezing, the hash was taken over a different serialisation, or
the audit compared recorded hashes with each other is Unresolved
from saved artifacts.

The metrics are a separate question and they reproduce. From
`predictions_full_probabilities.csv.gz`, SHA256
`f4d9189fe4a35a7aaeb7eee0bd043b52392bf3e02dda7a0ab7ea8cafd6f8e25f`,
2929 cells and 20 donors: accuracy logistic 0.9737111642, scGPT
0.9405940594, Geneformer 0.9265961079. Conformal 90 coverage logistic
0.9040628201, scGPT 0.9009900990, Geneformer 0.9003072721, mean set
sizes 0.9081597815, 0.9337657904 and 0.9487879822. Conformal 95
coverage 0.9515192899, 0.9518607033 and 0.9525435302. CB-021 is post
hoc exploratory, so no confirmatory claim rests on the preregistration
text. Do not quote the saved text as byte identical to a frozen text.

## CB-017 run log hash, Partial

`experiments/CB-017-leave-cohort-out/sha256sums.txt`, SHA256
`3054d44a3c0977d9c9f4030b8fb5b3149277c20f657c56da42a298b85c263dc6`,
lists 10 entries. Nine verify. `run_stdout.log` is recorded as
`ac023d0037e9767ed5015db37d676bba2d1191ee1a39c37d30a09a1c3ba66369`
and the saved log hashes to
`1117f227c18efd4b00802ea6b061a183e1551131357c1abbf75c1408c6c441df`.
The predictions file entry verifies:
`predictions_full_probabilities.csv.gz` SHA256
`c4b1f0ebd5c02d3bc272b8dbfc66a32dbc2d08f8a9d9423c340c313941b67553`.
Log lines appended after hashing would explain the mismatch. That is
plausible and unproven, so log provenance is Partial and the reason
is Unresolved. Nothing in this mismatch touches the prediction
artifact itself.

## CB-027 input hashes, Partial

`experiments/CB-027-transfer-preflight/validation_results.json`,
SHA256 `f2159650fdb810ee6aa183f52f56b1c13cdeb27999ef618e8c8e102cc7d53a90`,
records 8 input hashes. Seven verify against current files:
CB-011 probabilities, CB-014 runtime embeddings, and CB-024-R1 data
manifest, embeddings, label gate, probabilities and sampling
manifest. One does not. The CB-024-R1 model manifest is recorded as
`f25cb70dbfb93d42ae1ca3f08dd5451101b668b58b219779c2a34891f0bdfc16`
and the current
`experiments/CB-024-R1-aida-confirmatory/model_manifest.json` hashes
to `5f2060c41fe08f47a2c4c0e33cf739cec3cf16aee572ab6caa8d9ae3d3d2eae8`.
The manifest changed after validation, or the recorded hash was taken
over another version. Which fields differ is Unresolved from the
validation record alone. CB-027 dispositions apply to the artifact
versions hashed at validation time, and the model manifest
disposition should not be quoted against the current manifest
without a rerun or an erratum that preserves the stale hash.

## CB-015 verdicts, Reproduced arithmetic and Contradicted verdicts

From `predictions_full_probabilities.csv.gz`, SHA256
`d4f96613c6d73be363c739bace6454ae6b247ef716fd96b3c519ae1e628803f5`,
2900 cells and 20 donors: accuracy logistic 0.9734482759, scGPT
0.9396551724, Geneformer 0.9248275862. The arithmetic reproduces.

The verdicts conflict inside the same directory. `audit.json`, SHA256
`a655eb37964226af4fb807ee11aace46ba4aa57e7728c64881ed76952db6132e`,
records verdict `PASS_WITH_LIMITATIONS`.
`audit_revision_note.md`, SHA256
`55857bd85f20af43f301c9227ad50cbae73704bc374e0a10e65bf1571f4dcf92`,
records independent review verdict `REQUIRES_REVISION` because the
frozen B cell label map omitted `memory_B_IGHMhi` and
`memory_B_IGHMlo`, found after performance inspection. Both records
stay. The revision governs interpretation. CB-015 is exact arithmetic
on a narrowed B cell definition. It is not a clean confirmatory
eight class pilot, and CB-018 corrected map results are post hoc
sensitivity, not confirmation.

## CB-020, CB-022 and CB-023, Reconciled

The three prediction files differ as gzip bytes and are identical as
content. Maximum absolute probability difference between CB-020 and
CB-022 is 0.0, and between CB-020 and CB-023 is 0.0, with zero label
or prediction mismatches. All three `metrics.json` files are byte
identical, SHA256
`a4a2109bfda15e9c80eca8aeb37e8c8bc984537690dc17755bd65136e3da09e4`.

Prediction file hashes: CB-020
`527438d3bd294d27bfd7d981269cc367abcf5b5d0d66668df5e69955701c6340`,
CB-022 `6278a9971b44f81595757e7ea3ff805dca09eb091ae60c45411d0b4c33db7052`,
CB-023 `2c18385696c8fc876d45de5d17de4997d9b263d0acf33de0f5aa2b54b52dcc95`.
Audit verdicts: CB-020 FAIL, CB-022 PASS, CB-023 PASS.

Recomputed from the shared predictions, identical in all three:
Kang Geneformer accuracy 0.8332684067, marginal coverage
0.9045578496, mean set size 1.1943903389. Kang logistic 0.8901441371,
coverage 0.8994935723, set size 1.0245422672. Wilk Geneformer
0.8728571429, coverage 0.9033333333, set size 1.0628571429. Wilk
logistic 0.8961904762, coverage 0.8995238095, set size 1.0061904762.

FAIL to PASS with identical numbers is Reconciled once the rule is
stated. CB-020 failed a historical reproduction gate against CB-009.
CB-022 and CB-023 passed by bounding and disclosing the same
Geneformer shift. CB-022 PASS is not evidence that Geneformer
probabilities reproduce CB-009 exactly. Kang Geneformer accuracy
moved from 0.8336579665 in CB-009 metrics to 0.8332684067 here, and
Wilk from 0.8752380952 to 0.8728571429.

## CB-009, Unresolved numbers and Contradicted interpretation

`experiments/CB-009/` contains reports, manifests, environment, run
logs and `metrics.json`, SHA256
`adb2d152e1d94ca7a30ad5f8a9553d648f600dbf02a489b1ad753a8257f508e0`.
It contains no prediction or probability file, so its metrics cannot
be recomputed from saved predictions. They are Unresolved by this
method, which is not the same as false.

Recorded conformal 90 values in `metrics.json`: Kang Geneformer
coverage 0.9049474094 at mean set size 1.1959485781, Kang logistic
0.8998831321 at 1.0253213868, Wilk Geneformer 0.9042857143 at
1.0652380952, Wilk logistic 0.8995238095 at 1.0066666667. Successors
disclose that CB-009 used a conformal quantile rule that returns a
larger order statistic than the corrected rule, so these are flawed
historical values. The corrected CB-022 values above supersede them.

The interpretation that coverage near 0.90 shows donor
exchangeability holds well enough for marginal guarantees is
Contradicted as reasoning. Pooled coverage near nominal across 6 to 8
held out donors does not prove exchangeability, and donor shift is
exactly the setting where exchangeability is in doubt. Empirical
coverage here is descriptive. No conformal result in this repository
is a coverage guarantee for the next donor, country or site.

## CB-010 and its validation, Reproduced, Partial, Unresolved

Accuracies reproduce from
`experiments/CB-010/predictions_lodo.csv.gz`, SHA256
`117a2e3009c919764d28a9baf88d366c3cb010368982382b4663e49364182f92`.
Kang, 2567 cells and 8 donors: scGPT 0.8617062719, logistic
0.8901441371, Geneformer from CB-004 0.8336579665. Wilk, 2100 cells
and 6 donors: scGPT 0.9242857143, logistic 0.8961904762, Geneformer
0.8752380952. The prediction file carries predictions and confidences
only, so log loss, Brier and ECE for CB-010 are not recomputable from
it.

Parity is Partial, and earlier documentation in this repository
stated it wrongly by omission. The first validation record,
`scientific_audit.json` SHA256
`d8d9196f6c6d830c0a5e6b5130a074328d9d1bb441114373597ea69c17b90ede`,
verdict `REQUIRES_REVISION`, records Tier 1 and Tier 2 official
execution as not executed, because the official package import failed.
A later v2 record in the same directory supersedes that part.
`official_parity_v2_audit.json`, SHA256
`3a4d21d5ee4c60208960fe3c90c528dca62670e440dcfb3ebf360b40b85a65cc`,
verdict `PASS_WITH_LIMITATIONS`, records Tier 1 encoder parity
established, encoder tensors exact 153 of 153, prediction agreement
32 of 32, and Tier 2 end to end equivalence not established, with
prediction agreement 30 of 32 and maximum confidence difference
0.2147440315 against saved. `official_parity_v2_predictions.csv`,
SHA256 `beb944252420bed6525de6dbbb6e9aaae109c0aa0c2988f6ea02dd409001c2d7`,
holds the 32 cell comparison. So identical tensor encoder parity on
32 fixed cells under the pinned commit, package, torch version and
CPU fallback is supported. Official preprocessing end to end
equivalence is not. Any sentence saying official parity was never
run, or saying the local implementation is proven equivalent to the
official pipeline, is wrong in opposite directions.

Pretraining overlap stays Unresolved. Wilk inclusion in scGPT blood
pretraining is probable and not confirmed. Kang exclusion is probable
and not confirmed. The Wilk scGPT advantage, 0.9243 against logistic
0.8962, must not be called clean unseen cohort generalisation.
Truncation correction stands: 612 Wilk cells actually truncated, not
614, with 47 Kang cells truncated.

## Claims audit, documentation fixes made with this reconciliation

Documentation in this copy only. No historical experiment file was
edited.

1. README CB-010 paragraph. It said independent review recomputed the
   metrics and passed with limitations, without saying which review
   or what remained open. It now states the split record: accuracies
   recompute, the scientific audit verdict is `REQUIRES_REVISION`,
   Tier 1 parity later passed with limitations on 32 cells, Tier 2
   equivalence is not established, and Wilk overlap is probable.
2. README Runtime Compiler paragraph. Improved calibration now names
   the measured quantity, ECE 0.0152 to 0.0116, and uniform pooling
   failed is replaced with its number against plain scGPT, 0.9449
   against 0.9554. The row identity assumption behind the folding
   numbers is stated.
3. README AIDA paragraph. It now states donor and source row
   disjointness from the pilot, 37 shared library identifiers, and
   that CB-024-R1 Brier is a mean over classes where other AIDA
   experiments report the sum.
4. Scientific reproducibility audit, CB-010 validation section, table
   row, checkpoint and validity paragraphs, and missing evidence item
   6. These said Tier 1 and Tier 2 did not run and official parity is
   unverified, omitting the v2 record in the same directory. They now
   state Tier 1 established on 32 cells, Tier 2 equivalence not
   established, and the two verdicts side by side.
5. Research program. Confidence identifies annotation errors is now
   bounded to what was measured, agreement with annotation labels.
   The claim that each experiment ships config, code, tests,
   manifests, metrics, predictions, log, environment and a limitations
   report is false for several early experiments and is replaced with
   the actual packaging state. The next experiments list no longer
   proposes the scGPT blood comparison that CB-010 already ran.
6. Documentation index now links this reconciliation beside the
   scientific reproducibility audit.

Claims checked and left standing because the artifacts support them:
the AIDA headline and donor mean gaps, mass and uniform accuracies
under the stated join, CB-015 warning label and ordering, CB-020 FAIL
beside CB-022 and CB-023 PASS, pooled conformal coverage not proving
donor exchangeability, Wilk folding result not being a clean unseen
cohort win, and no evidence of public AIDA availability before the
stated cutoffs with private exposure not excluded.

## What would close the open items

- CB-021: an erratum preserving both hashes and explaining the
  mismatch, without rewriting the preregistration or its recorded
  hash.
- CB-017: an erratum stating whether `run_stdout.log` was appended
  after hashing, preserving the recorded and current hashes.
- CB-027: a validation rerun against the current CB-024-R1 model
  manifest, or an erratum naming the fields that changed, preserving
  the stale recorded hash.
- CB-009: saved predictions, or a permanent statement that it is a
  metrics only historical record superseded by CB-022 and CB-023.
- CB-010: pretraining corpus membership evidence at dataset or donor
  level, or permanent probable and unknown labelling wherever the
  Wilk gain is quoted. Tier 2 preprocessing decomposition if official
  end to end equivalence is ever claimed.
- Runtime Compiler: labels, classes, donors and row identifiers
  inside the probability files, so folding metrics are self contained
  instead of join dependent.
