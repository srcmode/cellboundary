# Scientific reproducibility audit

Baseline commit c1da0c7. Audit date 2026-12-23. This audit reads saved
artifacts only. It does not rerun foundation model inference, download data,
or change any historical experiment. Original numbers are preserved below
even where this audit disagrees with them or cannot verify them.

Companion tooling owned by this audit:

- `scripts/audit_reproducibility.py` scans experiment directories, verifies
  sha256 checksum files, recomputes simple metrics from saved prediction
  files where the schema is clear, and writes JSON and Markdown to paths
  chosen by the caller. It makes no network calls.
- `tests/test_reproducibility_audit.py` covers reproduced metrics, metric
  mismatch, missing predictions, sha256 tamper and missing files, the
  Brier definition flag, and CLI output paths.

Run it with:

```bash
python3 scripts/audit_reproducibility.py \
  --out-json /tmp/repro_audit.json --out-md /tmp/repro_audit.md
python3 -m unittest tests.test_reproducibility_audit
```

The run on this baseline exits 1 because two sha256 entries mismatch, as
documented under discrepancies. Exit 1 is the tool working as designed. It
is not a crash.

## What the words mean here

These five claims are different and this audit keeps them apart.

1. Software correctness. The code computes what it claims to compute on the
   inputs it was given. Unit tests and metric recomputation speak to this.
2. Statistical reproducibility. The reported number can be recomputed from
   the saved predictions, probabilities, donors and seeds. This is the main
   subject of this audit.
3. Biological validity. The labels, cohorts and contrasts mean what the
   interpretation says they mean. Silver standard labels, author labels,
   pilot cap sampling and cohort confounding limit this even when every
   number reproduces exactly.
4. Unseen donor generalisation. The test donor was absent from head
   training, calibration and selection. Leave one donor out designs support
   this for the head. They say nothing about foundation model pretraining.
5. Unseen cohort generalisation. The whole cohort was absent from
   pretraining and from every earlier design decision. This is much
   stronger. Only AIDA approaches it, and private pretraining exposure
   still cannot be excluded there.

A reproduced accuracy therefore never upgrades a biological or unseen
cohort claim by itself.

## Headline result

The script scanned 30 directories under `experiments/`.

- 18 directories recomputed from saved predictions or labelled
  probabilities: CB-001, CB-002, CB-003, CB-004, CB-006, CB-010,
  CB-010-validation, CB-011, CB-015, CB-016, CB-017, CB-018, CB-019,
  CB-020, CB-021, CB-022 rerun, CB-023 and CB-024-R1.
- 12 directories have no saved predictions to recompute from and are
  UNVERIFIED by this method: CB-005, CB-007, CB-008, CB-009, CB-012,
  CB-013, CB-014, CB-022 fresh, CB-024, CB-027, CB-029 and audit-1.
  Several of these are runtime, acquisition, infeasibility or software
  validation records where classification predictions are not expected.
  UNVERIFIED here means not recomputed from saved predictions. It does not
  mean the recorded result is false.
- 1122 recomputed metric values match the closest same named value in the
  experiment `metrics.json` within 5e-7. These cover accuracy, balanced
  accuracy, macro F1, log loss, Brier and ECE across arms, cohorts,
  variants and probability sets, including duplicate CSV and NPZ copies of
  the same probabilities. The count is a coverage count, not 1122
  independent findings.
- 6 values are MISMATCH_OR_UNMAPPED. All six are the same finding counted
  three models by two files. CB-024-R1 reports Brier as the average over
  classes. Every other experiment checked, and
  `cellboundary.metrics.multiclass_brier`, report the sum over classes.
  See discrepancies.
- 30 values have no reported counterpart. All are CB-010-validation parity
  accuracies on 32 cells, where the saved reports state match rates and
  cosines rather than accuracy. They are UNVERIFIED against a reported
  accuracy because none is reported.
- 141 sha256 entries verify OK. 2 mismatch. No listed file is missing.
- One directory is empty: `CB-022-cb009-corrected-conformal-fresh`.
- Saved correct flags agree with label versus prediction in every group
  where the flag exists. Saved prediction equals probability argmax in
  every probability group checked. Maximum probability row sum error is
  about 2.8e-7 in float32 derived foundation model probabilities and at
  float64 rounding level elsewhere.

Closest match caveat. The script compares each recomputed value with the
closest same named leaf in `metrics.json` because arm naming differs by
experiment. A REPRODUCED status proves a matching reported value exists.
For headline arms this audit also checked the mapping by hand against the
analysis reports. For dense arm grids such as CB-011 and CB-017, an
occasional closest path can name a different arm with an equal value. The
value still reproduces. The path label should not be quoted without
checking the arm.

## Discrepancies and preserved originals

Nothing below was edited. Each item states the original artifact, what this
audit found, and what remains UNVERIFIED.

### 1. CB-021 preregistration hash does not match the saved file

`experiments/CB-021-aida-reliability/preregistration.sha256`, its
`metrics.json`, `experiment_metadata.json`, `input_manifest.json`,
`analysis_report.md` and `run.log` all record preregistration SHA256
`c1921b890f8516eb29521afa9feddce553f1a21c2861488595007d26e0b64ca7`.
The saved `preregistration.md` in the experiment directory and the copy at
`docs/preregistrations/cb021_aida_reliability.md` are identical to each
other and hash to
`f9f850d30eb5d098795f9331274187324de22a7c225a6f01c224624c47902005`.
The experiment `sha256sums.txt` lists the f9f8 hash for
`preregistration.md`, so the sums file agrees with the current file. The
recorded frozen hash does not. `audit.json` nevertheless records
`preregistration_hash_matches: true`.

Either the file changed after freezing, the hash was taken over a
different serialisation, or the audit compared recorded hashes with each
other rather than with the file. From saved artifacts alone this audit
cannot tell which. The CB-021 metrics themselves recompute exactly. The
claim that the saved preregistration text is byte identical to the frozen
text is UNVERIFIED. CB-021 is post hoc exploratory either way, so no
confirmatory claim rests on it.

### 2. CB-017 run log hash mismatch

`experiments/CB-017-leave-cohort-out/sha256sums.txt` records
`run_stdout.log` as
`ac023d0037e9767ed5015db37d676bba2d1191ee1a39c37d30a09a1c3ba66369`.
The saved log hashes to
`1117f227c18efd4b00802ea6b061a183e1551131357c1abbf75c1408c6c441df`.
The other 9 entries verify. The log ends with audit and completion lines,
which is consistent with lines appended after the sums file was written.
That explanation is plausible, not proven. All CB-017 metrics recompute
exactly from saved probabilities, so this affects log provenance only.

### 3. CB-027 recorded input hash for CB-024-R1 model manifest is stale

`experiments/CB-027-transfer-preflight/validation_results.json` records
`experiments/CB-024-R1-aida-confirmatory/model_manifest.json` as
`f25cb70dbfb93d42ae1ca3f08dd5451101b668b58b219779c2a34891f0bdfc16`.
The current file hashes to
`5f2060c41fe08f47a2c4c0e33cf739cec3cf16aee572ab6caa8d9ae3d3d2eae8`.
The other 7 recorded input hashes verify OK. The manifest therefore
changed after CB-027 validation, or the recorded hash was taken over a
different version. Which fields changed is UNVERIFIED from the validation
record alone. CB-027 dispositions should be read as applying to the
artifact versions hashed at validation time.

### 4. CB-024-R1 Brier uses a different definition

CB-024-R1 `metrics.json` reports Brier scGPT 0.008857, Geneformer
0.012462 and logistic 0.004088 to six places. Recomputed sum over classes
values are 0.070856, 0.099696 and 0.032706. Each reported value equals the
recomputed value divided by 8 classes, and
`scripts/run_cb024_r1.py` divides by `len(y) * 8`. CB-015, CB-018 and
CB-021 report the sum over classes for the same kind of AIDA comparison,
for example CB-018 scGPT Brier 0.0922. The CB-024-R1 secondary donor
bootstrap Brier intervals are also on the average scale.

The original CB-024-R1 values are arithmetically correct under the average
definition. They are not comparable with Brier values elsewhere in the
repository without multiplying by 8. Rankings within CB-024-R1 are
unaffected. Any cross experiment Brier comparison that mixes the two
definitions is wrong by a factor of 8. The audit script flags this as
`alternative_definition_match` instead of silently accepting it.

### 5. CB-015 audit verdicts conflict

CB-015 `audit.json` and `audit.md` record PASS_WITH_LIMITATIONS with exact
metric recomputation. `audit_revision_note.md` records independent review
verdict REQUIRES_REVISION because the frozen B cell label map omitted
`memory_B_IGHMhi` and `memory_B_IGHMlo`, discovered after performance
inspection. Both records are preserved. The revision note governs
interpretation. CB-015 numbers reproduce exactly as arithmetic on the
narrowed B cell definition. They are not a clean confirmatory eight class
pilot. CB-018 is the corrected map sensitivity and is post hoc.

### 6. CB-020 FAIL, CB-022 and CB-023 PASS, identical headline numbers

CB-020, CB-022 rerun and CB-023 saved predictions recompute to identical
accuracy, log loss, Brier, ECE and conformal coverage in every cohort and
method. CB-020 audit verdict is FAIL because unchanged parts did not
reproduce historical CB-009 within its gate, with maximum raw, ECE and
temperature difference 0.01274. CB-022 and CB-023 record PASS by bounding
and disclosing the same Geneformer float64 shift, while logistic unchanged
parts reproduce exactly. The numbers did not change between FAIL and PASS.
The acceptance rule and claim wording did. Readers must not quote CB-022
PASS as proof that Geneformer probabilities reproduce CB-009 exactly. They
do not. Kang Geneformer accuracy is 0.8333 in the corrected reruns against
0.8337 in CB-004 and CB-009. Wilk Geneformer is 0.8729 against 0.8752.

### 7. CB-009 historical conformal flaw and overstrong interpretation

CB-009 has no saved predictions, so its metrics are UNVERIFIED by direct
recomputation. Its successors disclose that CB-009 took a conformal
quantile at level k/n with method higher, returning a larger order
statistic than the corrected rule. CB-009 reported Kang Geneformer
coverage 0.905 at mean set size 1.20 and Wilk Geneformer 0.904 at 1.07.
Corrected CB-022 values are 0.9046 at 1.1944 and 0.9033 at 1.0629. The
CB-009 report also says coverage near 0.90 means donor exchangeability
holds well enough for marginal guarantees. That does not follow. Pooled
coverage near nominal on 6 to 8 held out donors does not prove donor
exchangeability, and CB-023 claim bounded wording supersedes it. Preserve
CB-009 as flawed historical evidence only.

### 8. CB-007 flaw, CB-019 correction, identical results

CB-007 has no saved predictions and is UNVERIFIED by direct recomputation.
CB-019 discloses that CB-007 kept only the first gene column per marker
symbol, omitting two B cell marker tokens, 31 corrected all marker tokens
against 29 historical. CB-019 saved predictions recompute exactly and its
accuracies and specificity contrasts are numerically identical to CB-007
metrics, because the two restored tokens occur in zero subset sequences.
Identical numbers here are explained, not suspicious. CB-007 remains
flawed evidence. CB-019 is the corrected record. Baseline accuracy 0.9909
is in sample for the head in both, so only paired deletion contrasts are
interpretable.

### 9. CB-010 validation verdicts are split

CB-010 headline accuracies reproduce from saved predictions. The
validation directory holds two records that must be quoted together.
The scientific audit verdict is REQUIRES_REVISION. In that record
official scGPT parity was not established, Tier 1 and Tier 2 official
execution did not run because the official package import failed, and
an earlier truncation count of 614 Wilk cells was corrected to 612
actually truncated cells. A later v2 parity record in the same
directory, verdict PASS_WITH_LIMITATIONS, establishes Tier 1
identical tensor encoder parity on 32 fixed cells, encoder tensors
exact 153 of 153 and prediction agreement 32 of 32, under the pinned
official commit, package, torch version and CPU fallback. The same v2
record states Tier 2 end to end equivalence was not established, with
prediction agreement 30 of 32 against saved. Parity prediction
columns in the first CSV are incomplete. This audit recomputed parity
file accuracies on 32 cells, Kang saved 0.7500 and Wilk saved 0.9375,
but no reported accuracy exists to verify them against. Encoder
parity on 32 cells is supported. Official preprocessing equivalence
is UNVERIFIED. Pretraining overlap is probable for Wilk and probable
exclusion for Kang. Neither is confirmed. The Wilk scGPT gain must
not be called clean unseen cohort generalisation. See
`docs/provenance_reconciliation.md` for hashes.

### 10. Empty, bytecode only and schema limited artifacts

- `CB-022-cb009-corrected-conformal-fresh` is an empty directory. It
  carries no evidence. The rerun directory is the CB-022 record.
- `CB-029-overnight-proof` contains only five `.pyc` bytecode files and no
  source, metrics, predictions or report in the experiment directory. Any
  CB-029 claim is UNVERIFIED from this directory alone.
- `CB-016` `probabilities_full.npz` contains object arrays. The audit
  script refuses pickle loading, so that file is UNVERIFIED by the script.
  The CB-016 prediction CSV recomputes exactly and covers the headline.
  Object array NPZ files are a portability and safety liability.
- `CB-021` `inner_probabilities_full.npz` stores NaN rows for excluded
  outer donors. The script skips non finite arrays with that reason. Inner
  fold honesty is therefore UNVERIFIED by this script, although the
  CB-021 audit record claims recomputation and outer metrics reproduce.
- CB-019, CB-020, CB-022 and CB-023 `probabilities_full.npz` files use
  label and cohort prefixed schemas without `y_idx`. CB-019 now recomputes
  through its labels and classes arrays. The conformal NPZ files remain
  UNVERIFIED by the script. Their prediction CSV files recompute exactly,
  including coverage, so no headline rests on the NPZ schema alone.
- Runtime Compiler probability NPZ files contain only a `proba` matrix
  with no labels, classes or donors. Row identity is UNVERIFIED inside
  those files. This audit verified them by joining to the frozen cohort
  order and class order, under which every reported accuracy reproduces
  exactly and every recorded prediction hash verifies. That join is an
  external assumption documented here, not self contained evidence.

## Dataset, checkpoint, preprocessing and seed inventory

### Cohorts

- PBMC3k, CB-001. 10x Genomics pbmc3k filtered gene barcode matrices,
  Cell Ranger 1.1.0, matched to Louvain labels in the CELLxGENE example
  file. Raw and label file SHA256 values, byte sizes and access date
  2026-12-20 are in `dataset_manifest.json`. One donor. Labels are cluster
  derived silver standard, not independent ground truth.
- Kang, CB-002 onward. Kang et al. 2018, GEO GSE96583 batch 2. Control
  GSM2560248 and IFN beta stimulated GSM2560249. Eight lupus donors pooled
  before capture with demuxlet donor identity. Full control cells 12315.
  Pilot cap gives 2567 cells. Author labels. Disease, pooling and label
  provenance are inseparable from cohort in cross cohort contrasts.
- Wilk, CB-003 onward. Wilk et al. 2020, GEO GSE150728 healthy controls
  H1 to H6, each its own Seq-Well library, through CZ CELLxGENE Discover
  dataset version `b99d7006-3c5f-4c80-bbd9-3bd4b842b782`. Full cells 14974.
  Pilot cap gives 2100 cells. Harmonised labels. Pretraining overlap with
  scGPT blood is probable and unconfirmed.
- AIDA, CB-013 onward. Asian Immune Diversity Atlas Phase 1 Data Freeze
  v2. Pinned CELLxGENE dataset id
  `c838aec3-03ef-4398-b882-0e3912abfff0`, dataset version id
  `f89a12c2-7a3b-415b-ab87-bbc550fe17f4`, asset SHA256
  `9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e`,
  asset bytes 14244656399 in the CB-015 data manifest. CB-013 recorded
  1265624 cells, 619 healthy donors and 6 controls before pinning, with
  exact asset fields then UNVERIFIED. Full cohort extraction remains
  NO GO. Author labels mapped to 8 broad classes. Country is confounded
  with site, population group, batch, age and sex. India is absent from
  CB-015, CB-018, CB-021 and CB-024-R1 allocations.

### Checkpoints

- Geneformer V1-10M. `ctheodoris/Geneformer` revision
  `1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5`, subfolder
  `Geneformer-V1-10M`, weights SHA256
  `a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14`.
  Architecture and dictionary hashes are in the CB-004 model manifest.
  Genecorpus-30M overlap with these cohorts is possible and unresolved.
- scGPT blood. `perturblab/scgpt-blood` revision `f750d986`, best model
  SHA256
  `56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41`,
  vocab SHA256
  `9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c`.
  This is a reupload of bowang-lab weights with a narrow local encoder
  reimplementation. Tier 1 identical tensor encoder parity was later established on 32 cells. Tier 2 end to end equivalence was not, as above.
- Logistic baseline. No checkpoint. Multinomial logistic regression on
  log normalised counts, usually top 2000 genes selected inside training
  donors, with scaler and head fitted on training donors only where the
  design says so. CB-007 and CB-019 are the exception. Their head is
  trained on the full pilot and the baseline is in sample.

### Preprocessing

- Logistic. Library size normalisation to 10000 and log1p. Gene selection
  inside training folds or training donors. Exact selected gene hashes per
  fold are recorded for AIDA experiments.
- Geneformer. V1 rank value tokenisation with gc30M dictionaries, median
  scaling, truncation at 2048 tokens, mean non pad last hidden pooling.
  AIDA truncation is heavy. CB-024-R1 records 2219 of 4395 cells truncated
  for Geneformer. CB-015 median token length is 2045.5.
- scGPT. Duplicate symbols summed, vocabulary genes only, total count
  normalisation to 10000, log1p, per cell quantile binning into 51 bins,
  CLS token, seeded gene sampling above 1199 detected vocabulary genes,
  CLS embedding L2 normalised. AIDA truncation is heavier still. CB-024-R1
  records 3816 of 4395 cells truncated for scGPT. CB-015 records 2580 of
  2900. Row index enters the seeded sampling, so extraction order and
  subsetting can change embeddings for truncated cells. CB-012 and CB-014
  quantify this. Official preprocessing equivalence is not claimed.
- Heads. StandardScaler on training donors plus LogisticRegression C 1.0
  lbfgs for frozen embeddings, unless a manifest states otherwise. Solver
  version changed reproduced confidences in CB-010 validation, with
  SciPy 1.11.4 against 1.17.1 explaining a 0.0308 maximum confidence gap
  on 32 cells. Environment records matter and are present for most
  experiments. CB-010-validation and CB-027 lack a standalone environment
  record in their directories.

### Seeds and splits

Seed 20261220 governs CB-001 to CB-010, CB-016 and the conformal and
marker reruns, including scGPT preprocessing. AIDA sampling seed is
20261221 for CB-015 and CB-018 B resampling. CB-024-R1 sampling and
bootstrap seed is 20261222. CB-017 seed is 20261222. CB-011 replicate seed
is 20261221 and bootstrap seed 20261222. CB-021 bootstrap seed is 20261222
in `config.json`. Donor splits are leave one donor out unless the table
says otherwise. CB-001 is stratified random five fold within one donor and
supports no unseen donor claim. CB-006 trains on control and tests on
stimulated cells from the same donors and supports a perturbation claim,
not an unseen donor claim. CB-017 is leave cohort out head transfer on
saved embeddings with no new foundation inference.


## Experiment table

Accuracy values below are recomputed from saved predictions unless marked
reported only. Donor mean is the unweighted mean of per donor accuracy
recomputed by the script. CI means a donor bootstrap or interval record
exists in `metrics.json`. Existence is not verification. Intervals this
audit replicated exactly are named in the statistics section. All other
intervals are UNVERIFIED by this audit.

| Experiment | Design, donors, cells | Key numbers | Status | Per donor and CI | Missing evidence and limits |
|---|---|---|---|---|---|
| CB-001 | PBMC3k, 1 donor, 2638 cells, random five fold | Logistic accuracy 0.9458, balanced 0.8944, macro F1 0.9128, log loss 0.2347, ECE 0.0376 | REPRODUCED | No donors. Cell bootstrap CI recorded, UNVERIFIED | No limitations file, audit, sha256 file or fold manifest. Silver labels. No unseen donor claim possible |
| CB-002 | Kang, 8 donors, 12315 cells, leave one donor out | Logistic 0.9457, donor mean 0.9418, range 0.8980 to 0.9670. CB-001 transfer 0.8866 | REPRODUCED | Per donor table present. Donor bootstrap CI recorded, UNVERIFIED | No limitations file, audit, sha256 file or fold manifest. Lupus pooled cohort |
| CB-003 | Wilk, 6 donors, 14974 cells, leave one donor out | Logistic 0.9147, donor mean 0.9126, range 0.8601 to 0.9413, ECE 0.0660 | REPRODUCED | Per donor table present. Donor bootstrap CI recorded, UNVERIFIED | No limitations file, audit, sha256 file or fold manifest. Harmonised labels |
| CB-004 | Kang 2567 and Wilk 2100 pilot cells, leave one donor out | Geneformer Kang 0.8337, logistic 0.8901. Geneformer Wilk 0.8752, logistic 0.8962 | REPRODUCED for accuracy family. No full probabilities saved, so log loss, Brier and ECE are UNVERIFIED from predictions | Donor mean Kang Geneformer 0.8316, Wilk 0.8745. Paired donor bootstrap CI recorded, UNVERIFIED | No limitations file, audit, sha256 file, fold manifest or per donor table. Pilot cap. Pretraining overlap unresolved |
| CB-005 | CB-004 embeddings, 7 shared classes, 4482 cells | Reported only. Sequential variance label 0.395, cohort 0.261, donor 0.007. Transfer Kang to Wilk Geneformer 0.8061, logistic 0.8586. Wilk to Kang Geneformer 0.6744, logistic 0.6757 | UNVERIFIED, no saved predictions. Geneformer transfer accuracies match CB-017 recomputed arms, which corroborates those two values only | No CI recorded | No predictions, limitations file, audit, sha256 file or per donor table. Cohort bundle cannot be decomposed with two cohorts. Seven class correlations descriptive only |
| CB-006 | Kang control to IFN beta stim, same 8 donors, 2613 stim cells | Geneformer 0.7792, logistic 0.8454. Donor means 0.7800 and 0.8451 | REPRODUCED for accuracy family. No full probabilities saved | No CI recorded | No limitations file, audit, sha256 file or per donor table. Same donors, so perturbation evidence only |
| CB-007 | Kang subset, 8 donors, 1206 cells, marker deletion | Reported only. Baseline 0.9909, all marker deletion 0.8806, random matched 0.9710. Specificity positive all lineages | UNVERIFIED, no saved predictions. Flawed marker token set. Superseded by CB-019 with identical numbers for the reason stated above | No CI recorded | No predictions, limitations file, audit or sha256 file. In sample head baseline |
| CB-008 | CB-004 pilot errors, failure geometry | Reported only. Error AUROC Kang confidence 0.7830, geometry 0.8468, combined 0.8555. Wilk 0.8609, 0.8828, 0.8988 | UNVERIFIED, geometry tables saved but no prediction file with labels and scores in a schema the script can recompute | No CI recorded | No limitations file, audit, sha256 file or per donor table. Errors defined against annotation labels |
| CB-009 | Nested leave one donor out conformal, Kang and Wilk pilot | Reported only. Coverage about 0.900 to 0.909 across methods. Temperature scaling cuts ECE sharply | UNVERIFIED, no saved predictions. Quantile flaw disclosed by successors. Interpretation overstrong as stated above | No CI recorded | No predictions, limitations file, audit or sha256 file. Superseded by CB-022 and CB-023 |
| CB-010 | Kang 2567 and Wilk 2100 pilot cells, leave one donor out | scGPT Kang 0.8617, logistic 0.8901, Geneformer from CB-004 0.8337. scGPT Wilk 0.9243, logistic 0.8962, Geneformer 0.8752 | REPRODUCED for accuracy family. No full probabilities in the prediction file | Donor mean scGPT Kang 0.8603, Wilk 0.9231. Paired donor bootstrap CI recorded, UNVERIFIED | No limitations file, audit, sha256 file or per donor table. Wilk overlap probable. Tier 1 parity established on 32 cells, Tier 2 equivalence not established |
| CB-010-validation | 32 parity cells plus overlap and truncation records | Recomputed saved accuracy Kang 0.7500, Wilk 0.9375 on 16 cells each. No reported accuracy to match | UNVERIFIED against reported accuracy. Scientific audit REQUIRES_REVISION and v2 parity audit PASS_WITH_LIMITATIONS both preserved | No CI | No metrics, metadata, manifests, environment, analysis report, limitations, audit or sha256 file in directory. Tier 1 parity established on 32 cells, Tier 2 equivalence not established |
| CB-011 | Truncation sensitivity, Kang 2567 and Wilk 2100, 16 arm and head combinations per cohort | Reference scGPT Kang 0.8617, Wilk 0.9243. Arm accuracy range Kang 0.8617 to 0.8672, Wilk 0.9176 to 0.9267 | REPRODUCED, including full probabilities. Audit verdict PASS_WITH_LIMITATIONS in saved record | Donor bootstrap CI recorded per arm, UNVERIFIED by this audit | No limitations file, sha256 file, fold manifest or per donor table. Cohort stability does not imply per cell stability. Truncated cell flips remain material in several arms |
| CB-012 | Runtime benchmark, 96 Wilk pilot cells | Reported only. scGPT 2.732 seconds per cell, Geneformer 0.830. Median cosine to saved embeddings scGPT 0.997446, Geneformer 1.000000 | UNVERIFIED by prediction recomputation. Runtime record only | No CI | No predictions or sha256 file. Seeded binning depends on subset row index |
| CB-013 | AIDA acquisition verification, no download | Reported only. Decision CONDITIONAL_GO_METADATA_ONLY, full extraction NO GO, 1265624 cells, 619 healthy donors, 6 controls | UNVERIFIED fields listed in its own metrics. Later pinning in CB-015 supersedes asset identity | No CI | Exact asset identity was UNVERIFIED at this stage by its own record |
| CB-014 | Runtime reproducibility, Wilk subsets 12, 24, 48 cells, repeats | Reported only. Median seconds per cell scGPT 2.216, Geneformer 0.596. Repeat embeddings hash equal in metrics | UNVERIFIED by prediction recomputation. Saved embeddings exist but repeat identity was not recomputed here beyond CB-027 record | No CI | No predictions or sha256 file. 24 cell repeat scope only |
| CB-015 | AIDA pilot, 20 donors, 2900 cells, cap 20 per donor label, leave one donor out | scGPT 0.9397, Geneformer 0.9248, logistic 0.9734. Donor means 0.9396, 0.9249, 0.9737 | REPRODUCED exactly, including paired bootstrap CI. Interpretation REQUIRES_REVISION for B label map flaw | Per donor evidence in metrics and donor summary. Paired CI replicated exactly, see statistics | Complete inventory by script flags. Private pretraining exposure cannot be excluded. India absent. Allocation JP5 KR5 SG6 TH4 |
| CB-016 | Clean rerun of CB-003, Wilk 6 donors, 14974 cells | Logistic 0.9147, identical headline to CB-003 | REPRODUCED from CSV. NPZ UNVERIFIED due object arrays. All 15 sha256 entries OK | Per donor table present. Donor bootstrap CI recorded, UNVERIFIED | No limitations file or standalone audit file. Exact rerun of same data and design, not new cohort evidence |
| CB-017 | Leave cohort out head transfer, Kang, Wilk, AIDA pilots, 67392 prediction rows | Primary 7 class accuracy Kang to Wilk Geneformer 0.8061, scGPT 0.5110. Wilk to Kang 0.6744 and 0.5035. Kang to AIDA 0.7307 and 0.6376. Wilk to AIDA 0.6720 and 0.7109. AIDA to Kang 0.6503 and 0.4204. AIDA to Wilk 0.7320 and 0.6456 | REPRODUCED all arms including 6 class sensitivity and pooled arms. One sha256 log mismatch | Donor bootstrap CI recorded, UNVERIFIED. Per donor recomputed by script, no saved per donor table | No limitations file or fold manifest. Saved embeddings only, no new inference. AIDA arm uses flawed CB-015 B definition. Cross cohort label and chemistry confounding |
| CB-018 | CB-015 corrected B map sensitivity, same 20 donors, 2929 cells | scGPT 0.9406, Geneformer 0.9266, logistic 0.9737. Donor means 0.9406, 0.9267, 0.9739 | REPRODUCED exactly, including paired bootstrap CI. All 27 sha256 entries OK | Paired CI replicated exactly. No saved per donor table, script recomputes per donor | Post hoc exploratory, not confirmatory and not a replication. Non B cells held fixed, B cells redrawn. Private exposure cannot be excluded |
| CB-019 | Corrected CB-007 marker deletion, Kang 1206 cells, 8 variants | Baseline 0.9909, all markers 0.8806, random matched 0.9710, lineage deletions 0.9527 to 0.9726 | REPRODUCED all variants with full probabilities. All 24 sha256 entries OK | Donor means recomputed. No CI recorded | No limitations file, fold manifest or per donor table. In sample head. One cohort. Random control seed stream changed with disclosed fix |
| CB-020 | Corrected CB-009 conformal, Kang 2567 and Wilk 2100 per method | Geneformer Kang 0.8333, logistic 0.8901. Geneformer Wilk 0.8729, logistic 0.8962. Marginal coverage 0.8995 to 0.9046, Mondrian 0.8995 to 0.9052 | REPRODUCED including coverage and set size exactly. Saved audit verdict FAIL preserved for historical reproduction gate | No CI recorded. Per donor recomputed, no saved table | No limitations file or per donor table. FAIL and PASS successors share identical numbers |
| CB-021 | AIDA reliability on CB-018 artifacts, 20 donors, 2929 cells | Accuracy scGPT 0.9406, Geneformer 0.9266, logistic 0.9737. Conformal 90 coverage 0.9010, 0.9003, 0.9041. Conformal 95 coverage 0.9519, 0.9525, 0.9515 | REPRODUCED outer metrics and coverage exactly. Preregistration hash mismatch as above. Inner NPZ UNVERIFIED by script | Breakdown by donor present. Donor bootstrap intervals recorded with seed 20261222 and 2000 replicates, UNVERIFIED by this audit | No dataset or model manifest in directory, inputs are CB-018 artifacts. Post hoc exploratory. Country confounded with donor and site |
| CB-022 fresh | Empty directory | No numbers | UNVERIFIED. No evidence | None | Everything absent |
| CB-022 rerun | Corrected conformal rerun, same cells as CB-020 | Identical numbers to CB-020 and CB-023 | REPRODUCED including coverage. All 14 sha256 entries OK. Saved audit PASS with Geneformer shift bounded and disclosed | No CI recorded | No limitations file or per donor table. PASS does not erase Geneformer shift from CB-009 |
| CB-023 | Claim bounded conformal rerun, same cells | Identical numbers to CB-020 and CB-022 | REPRODUCED including coverage. All 14 sha256 entries OK | No CI recorded | No limitations file or per donor table. Pooled coverage does not prove donor exchangeability |
| CB-024 | AIDA confirmatory attempt, stopped before sampling | No cells sampled, no model run, no accuracy inspected. Japan allocation reached 10 library disjoint donors against target 18 from eligible pool 88 | UNVERIFIED as a result because there is no result. Infeasibility record only | None | No metrics or predictions, correctly for a stopped design. Must not be counted as a negative result |
| CB-024-R1 | AIDA confirmatory, 47 new donors, 4395 cells, leave one donor out | Logistic 0.9793, scGPT 0.9554, Geneformer 0.9347. Donor means 0.9793, 0.9553, 0.9345. Donor mean gaps scGPT minus logistic minus 0.0240, Geneformer minus logistic minus 0.0448 | REPRODUCED exactly except Brier definition. Primary bootstrap CI replicated exactly. Saved audit PASS_WITH_LIMITATIONS | Donor summary present. Primary and secondary donor bootstrap CI recorded. Primary replicated, secondary UNVERIFIED | No sha256 sums file. Singapore 22 of 47 donors. Pooled allocation specific estimand. Country descriptive only. Private exposure cannot be excluded. Library overlap with prior AIDA work possible per limitations |
| CB-027 | Transfer Preflight validation on saved artifact pairs | Reported dispositions FAIL for CB-011 Kang and Wilk, UNKNOWN for CB-014 Geneformer and scGPT, FAIL identity CB-024-R1 overall despite cell identity PASS, FAIL scGPT versus Geneformer | UNVERIFIED by prediction recomputation. Seven of eight recorded input hashes verify. Model manifest hash stale as above | No CI | No metrics, metadata, manifests, environment, analysis report, limitations or sha256 file in directory root. Software validation, not biological evidence. No truthful overall PASS |
| CB-029 | Overnight proof directory | No readable numbers in directory | UNVERIFIED. Five bytecode files only | None | Source, metrics, predictions, report and manifests absent from directory |
| audit-1 | Clean rerun record for CB-001 and CB-002 | Reported exact reproduction at 10 decimal places. CB-001 accuracy 0.9457922669, CB-002 0.9456760049 | UNVERIFIED by this audit because rerun artifacts are not in the directory. Headline values match recomputed CB-001 and CB-002 originals | No CI | Single report file only. CB-003 rerun was queued in that record and later covered by CB-016 |
| Runtime Compiler, results directory | Ranked folding windows on Kang, Wilk and AIDA frozen subsets | AIDA scGPT A1 mass 0.9625, A1 uniform 0.9449, plain scGPT 0.9554, logistic 0.9793. Wilk A2 uniform and mass 0.9310, plain scGPT 0.9243, logistic 0.8962. Kang baselines only | REPRODUCED accuracy for all 15 completed rows by frozen order join. All 15 prediction hashes verify. Incomplete arms remain INCOMPLETE UNKNOWN with no metric claim | Donor paired stats reported in ablation record, UNVERIFIED by this audit beyond accuracy join | Probability NPZ files carry no labels or donors. AIDA A2 stopped at 32 of 10191 windows. B1 re-extract, B2 proxy and routing did not run. Wilk overlap unverified. Bf16 repaired windows against fp32 frozen embeddings is a disclosed confound |

## AIDA in detail

AIDA is the strongest unseen donor evidence and the closest approach to an
unseen cohort test. It still does not prove unseen cohort generalisation
in the strong sense.

What reproduces. CB-015, CB-018, CB-021 and CB-024-R1 accuracies, balanced
accuracies, macro F1, log loss, ECE and Brier, subject to the CB-024-R1
Brier definition, recompute exactly from saved full probabilities in both
CSV and NPZ copies. Saved correct flags and argmax predictions agree
everywhere. Per donor accuracy, donor mean gaps, win tie loss counts and
paired bootstrap intervals below replicate exactly. CB-024-R1 donors and
source rows are disjoint from CB-015 and CB-018 donors and source rows.
That disjointness was checked directly from saved prediction files. It
supports new donor evidence within the same AIDA asset. It does not make
CB-024-R1 an independent cohort from CB-015.

CB-015 flawed pilot. Twenty donors, JP5 KR5 SG6 TH4, 2900 cells, cap 20
per donor broad label. Pooled gaps scGPT minus logistic minus 0.0338 and
Geneformer minus logistic minus 0.0486. Donor mean gaps minus 0.0341 and
minus 0.0488. Wins ties losses against logistic are 1, 0, 19 for both
foundation models. The B label map omission means these numbers describe
a narrowed B definition. Do not quote CB-015 as the clean pilot result.

CB-018 corrected sensitivity. Same 20 donors, 2929 cells, complete B map,
non B cells held fixed and B cells redrawn. Pooled gaps minus 0.0331 and
minus 0.0471. Donor mean gaps minus 0.0333 and minus 0.0472. Ordering is
unchanged, logistic first, scGPT second, Geneformer third. Because the
correction was found after performance inspection, CB-018 is sensitivity
evidence, not confirmation.

CB-021 reliability. Same cells as CB-018. Temperature scaling improves log
loss and ECE for all three methods on recomputed outer probabilities.
Conformal 90 empirical coverage is 0.9010 scGPT, 0.9003 Geneformer and
0.9041 logistic, with mean set sizes below 1 because empty sets occur.
Coverage near nominal here is descriptive transfer evidence under donor
shift. It is not a coverage guarantee for a new donor, country or site.
The preregistration hash mismatch limits provenance claims for the design
text. It does not change the arithmetic.

CB-024-R1 confirmatory allocation. Forty seven new donors, JP10 KR11 SG22
TH4, 4395 cells. Singapore is 46.8 percent of donors and 2051 of 4395
cells. Pooled accuracy logistic 0.9793, scGPT 0.9554, Geneformer 0.9347.
Donor mean accuracy logistic 0.9793, scGPT 0.9553, Geneformer 0.9345.
Primary estimand is unweighted donor mean paired difference under this
allocation. scGPT minus logistic minus 0.024015 with bootstrap 95 percent
interval minus 0.030642 to minus 0.017367. Geneformer minus logistic
minus 0.044807 with interval minus 0.053087 to minus 0.037115. Wins ties
losses against logistic are scGPT 7, 2, 38 and Geneformer 1, 2, 44. The
saved material disadvantage decision uses point estimate at or below
minus 0.01, interval below zero and Holm adjusted p below 0.05. That rule
does not prove the true effect exceeds 0.01 in magnitude. Country results
are descriptive only. Thailand has 4 donors. No country claim is supported.

What limits AIDA. Author annotations are the labels. Broad label mapping
is a modelling choice, as CB-015 proved. Cap sampling changes class
balance. Frozen embeddings and linear heads only. One checkpoint per
foundation model. Preprocessing is a local reconstruction, not proven
official equivalence. Truncation affects most AIDA cells for scGPT and
about half for Geneformer in CB-024-R1. Country, site, population group,
library, age, sex and depth move together. Private pre-release sharing
before pretraining cutoffs cannot be excluded. The safe claim is no
evidence of public availability before the stated cutoffs, for the pinned
asset, under this allocation and protocol. Anything broader is
UNVERIFIED.

## Statistical reproducibility

Point estimates. Every headline accuracy in the table marked REPRODUCED
was recomputed from saved labels and predictions. Probability metrics were
recomputed where full probabilities are saved. Log loss clipping at
float64 epsilon matches sklearn on float64 probabilities and was required
to reproduce CB-017 log loss exactly in arms with true class probabilities
below 1e-15. ECE uses 10 equal width confidence bins with the repository
edge convention. Balanced accuracy is mean recall over classes present in
true labels. Macro F1 is over the union of true and predicted labels.

Bootstrap intervals replicated exactly. This audit reimplemented the
recorded donor bootstrap from saved correct flags and recorded seed and
resample count for three AIDA comparisons.

- CB-015 pooled donor block bootstrap, seed 20261221, 10000 resamples.
  scGPT interval minus 0.043266 to minus 0.023841 and Geneformer minus
  0.056945 to minus 0.039229 match reported values.
- CB-018 same method and seed. scGPT minus 0.042706 to minus 0.023477 and
  Geneformer minus 0.054424 to minus 0.039737 match reported values.
- CB-024-R1 donor mean bootstrap, seed 20261222, 20000 resamples. scGPT
  minus 0.030642 to minus 0.017367 and Geneformer minus 0.053087 to minus
  0.037115 match reported values.

Note the estimand change. CB-015 and CB-018 intervals bootstrap the pooled
accuracy difference by resampling donor blocks. CB-024-R1 primary
intervals bootstrap the unweighted donor mean difference. They are close
here because donor cell counts are similar. They are not the same
quantity and should not be pooled as if they were.

All other bootstrap intervals are UNVERIFIED by this audit. That includes
CB-001 cell bootstrap, CB-002, CB-003 and CB-016 donor bootstrap, CB-004
and CB-010 paired intervals, CB-011 arm intervals, CB-017 transfer
intervals, CB-021 donor bootstrap intervals and CB-024-R1 secondary
intervals. The script inventories their paths in `metrics.json`. Seeds and
resample counts are recorded for some and not others. Replicating each
needs its exact resampling unit, statistic and random stream order.
UNVERIFIED here is a scope statement. It is not evidence the intervals are
wrong. It does mean interval based claims outside AIDA primary comparisons
rest on the original run and its audit record, not on this audit.

Per donor evidence. The script recomputes per donor n and accuracy for
every grouped prediction result with a donor column and stores it in JSON.
Saved per donor tables exist for CB-002, CB-003, CB-016 and CB-021, plus
donor summaries for AIDA experiments. CB-004, CB-006, CB-010, CB-011,
CB-017, CB-019, CB-020, CB-022 and CB-023 have donor columns in predictions
but no saved per donor table. Their per donor values are recoverable, as
this audit did, so the gap is packaging rather than missing evidence.
Kang and Wilk donor counts are 8 and 6. Donor level uncertainty there is
wide no matter how many cells are pooled. Cell count must not be quoted
as if it were donor count.

Conformal coverage. CB-020, CB-022 and CB-023 coverage and mean set size
recompute exactly from saved covered and set size columns for every cohort
and method. CB-021 coverage and set size also recompute exactly. This
verifies arithmetic on saved sets. It does not verify that quantiles were
fitted without test donor leakage. That rests on fold manifests, inner
probabilities and audit records. CB-021 inner probabilities are UNVERIFIED
by this script due NaN schema. Donor shift breaks exchangeability, so
empirical coverage is descriptive. No conformal result here proves a
guarantee for the next donor.

Multiple comparisons and selection. Many arms, variants, cohorts and
metrics were examined across the programme. Preregistration exists for
later corrected reruns and AIDA work, with the CB-021 hash caveat.
CB-018 and CB-021 are explicitly post hoc. Runtime Compiler evaluated
multiple folding and pooling arms and preserved failures, which reduces
selection concern for its negative headline. It does not remove it.
Materiality thresholds and decision rules are recorded for AIDA primary
comparisons. Elsewhere, treat isolated arm wins as exploratory unless a
preregistration and multiplicity rule are cited.

## Validity by claim type

Software correctness. Metric arithmetic in saved artifacts is in good
shape. Recomputation matches at float precision across most of the
programme, correct flags and argmax agree, probability rows sum to 1, and
checksum files mostly verify. Weak points are provenance, not arithmetic.
Two sha256 mismatches, one stale CB-027 input hash, object array NPZ,
NaN inner probability schema, probability files without row identity, an
empty directory and a bytecode only directory. Tier 1 identical tensor
encoder parity is established on 32 fixed cells, so local encoder
correctness against upstream is supported within that scope. Tier 2
official preprocessing equivalence remains UNVERIFIED.

Statistical reproducibility. Strong where full probabilities, donors,
seeds and manifests are saved, especially AIDA CB-015, CB-018 and
CB-024-R1 and corrected reruns CB-016, CB-019, CB-022 and CB-023. Weak
where only metrics and reports are saved, CB-005, CB-007, CB-008 and
CB-009, and where intervals were not replicated here. Exact reproduction
of a flawed design is still exact reproduction. CB-015 and CB-007 show
why reproducibility and validity must stay separate.

Biological validity. Labels are annotation derived in every cohort.
PBMC3k labels are cluster derived. Kang labels are author labels in lupus
donors. Wilk labels are harmonised. AIDA labels are author labels mapped
to broad classes. Pilot caps distort class balance. Marker deletion is an
in silico intervention with rank re-encoding side effects. Geometry and
centroid results are associational. None of this invalidates the
comparisons on identical cells and folds. It does block clinical,
mechanistic and population claims.

Unseen donor generalisation. Supported for head training in leave one
donor out designs, subject to calibration and selection also excluding the
test donor. Nested designs CB-009 successors and CB-021 state that
exclusion. This audit verified donor disjointness directly only for AIDA
CB-024-R1 against CB-015 and CB-018 donor and source row sets, and relied
on fold manifests and audit records elsewhere. Foundation pretraining may
still have seen the donor, cohort or related cells. Unseen donor for the
head is not unseen donor for the foundation model.

Unseen cohort generalisation. Not proven anywhere in this repository.
Wilk overlap is probable. Kang exclusion is probable. Geneformer corpus
overlap is unresolved. AIDA has no evidence of public availability before
cutoffs for the pinned asset, with private exposure not excluded, and
CB-024-R1 donors are new within the same asset rather than a new cohort.
CB-017 leave cohort out transfer shows large degradation in several
directions, including scGPT AIDA to Kang 0.4204 and Kang to Wilk 0.5110,
which is evidence against assuming cohort transfer. The honest summary is
bounded transfer evidence under stated allocations and protocols, with
logistic regression ahead on AIDA and Kang and scGPT ahead only on Wilk
where overlap is probable.

## Missing evidence that would change this audit

1. Saved predictions or probabilities for CB-005, CB-007, CB-008 and
   CB-009, or a statement that they are intentionally metrics only
   historical records. CB-019 and CB-022 already supersede CB-007 and
   CB-009 for corrected claims.
2. A corrected CB-021 preregistration provenance record explaining the
   hash mismatch without rewriting history. The original recorded hash
   and current file hash should both stay visible.
3. A sha256 sums regeneration record for CB-017 that preserves the
   mismatch, or an erratum stating the log was appended after hashing.
4. A CB-027 validation rerun or erratum for the current CB-024-R1 model
   manifest hash, preserving the stale recorded hash.
5. Brier definition erratum for CB-024-R1 stating average over classes,
   with sum over classes values alongside for cross experiment comparison.
6. Tier 2 official preprocessing decomposition, or a permanent
   statement that local preprocessing results are not official end to
   end implementation results. Tier 1 encoder parity on 32 cells is
   already recorded and does not cover preprocessing.
7. Pretraining corpus membership evidence at dataset or donor level for
   scGPT blood and Geneformer V1, or permanent UNKNOWN labelling wherever
   Wilk and Kang gains are quoted.
8. Interval replication records for non AIDA bootstrap claims, with
   resampling unit, statistic, seed, resample count and random stream
   order sufficient for exact recomputation.
9. Row identity inside Runtime Compiler probability files, labels, classes
   and donors, so those metrics are self contained.
10. Source and metrics for CB-029 in its experiment directory, or removal
    of the directory from evidence counts. The empty CB-022 fresh directory
    should likewise not be counted as an experiment.
11. Non object array replacement or sidecar for CB-016 probabilities, and
    a finite masked schema for CB-021 inner probabilities, without
    altering historical files. Sidecars should be new files with their own
    hashes.

## Bottom line

The arithmetic record is unusually complete for the later experiments and
most headline numbers recompute exactly from saved artifacts. The failures
found are concentrated in provenance and definition consistency, not in
headline accuracy arithmetic. CB-021 preregistration hash, CB-017 log
hash, CB-027 stale input hash and CB-024-R1 Brier definition need errata
that preserve originals. CB-015 and CB-007 reproduce exactly and remain
flawed designs. CB-020 FAIL and CB-022 PASS share identical numbers under
different acceptance rules. AIDA supports a bounded, allocation specific
conclusion that frozen scGPT and Geneformer representations trailed
logistic regression for new donors in the same asset. It does not prove
unseen cohort generalisation. Wilk scGPT advantage remains contaminated by
probable pretraining overlap. Anything marked UNVERIFIED above should be
quoted that way until the missing evidence exists.
