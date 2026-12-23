# CB019 preregistration: corrected CB007 marker deletion rerun

Registered 2026-12-21T23:48Z, before any CB019 execution and before any
corrected CB007 performance inspection, at repository commit
8d20cd1368436da3915cf7cedf91270b4c0a47b9. Historical CB-007 headline
metrics were read only to fix the comparison targets below. Historical
artifacts under experiments/CB-007/ are read only inputs and must not be
overwritten, moved, or edited. All new output goes to
experiments/CB-019-cb007-corrected-marker-deletion/. No commit is made.

## Flaw being corrected

Historical CB-007 built a symbol to Ensembl map with setdefault, keeping
only the first gene column for each marker symbol. Duplicate symbols in
the Kang panel, recorded in the fixed code as including CD79A and
HLA-DRA each having a second Ensembl gene with its own Geneformer token,
therefore had marker tokens omitted from deletion. B cell and all marker
results, and the matched random control whose count and non marker pool
depend on the all marker token set, are flawed as historical evidence.
The fixed marker_token_map in scripts/run_cb007.py (SHA256
8bddb67057ca4a6c48e70a83b0d6202271a69895a5c681359c3990884b6f78a6)
collects the token of every gene column carrying a marker symbol.

Two further disclosed implementation differences from the historical
script ride along with the fixed code and are not hidden. First, the
fixed random_matched_delete selects positions to delete, where the
historical code sampled token values and deleted by value, so the same
seed does not select the same random positions even at equal counts.
Second, the fixed code raises instead of silently returning an undeleted
sequence if an exactly matched random deletion is impossible. Neither
difference changes the design intent. Both are recorded in the CB019
report and historical comparison.

## Question

With every duplicate symbol marker token deleted, does deleting a
lineage marker set still selectively degrade that lineage, and does all
marker deletion still degrade accuracy beyond the matched random
control, on the identical CB-007 cells, head, and protocol?

## Frozen design

- Data: real Kang pilot cells already on disk through the unchanged
  load_pilot("kang") path (cap 50 per donor label, seed 20261220), then
  the identical deterministic CB-007 subset, first 20 per donor label by
  pilot order, sorted. Expected subset n 1206. No download, no new cell
  selection, no synthetic cells. Baseline embeddings are the existing
  CB-004 pilot embeddings, experiments/CB-004/embeddings_pilot.npz
  SHA256 09a1038b66c8896f36579a1e08ae5b733b98935ab522c9ec6c06b7788329ba38.
- Markers, target labels, and seed exactly as historical CB-007 and as
  frozen in scripts/run_cb007.py MARKERS, TARGET_LABELS, and CFG seed
  20261220. Marker found lists are recomputed and compared with
  historical marker_found. A symbol counts as found only if at least one
  of its gene columns maps into the Geneformer vocabulary.
- Correction: marker_token_map from the fixed script. Every gene column
  carrying a marker symbol contributes its token to that lineage token
  set. A per symbol audit records every gene column, Ensembl ID, mapped
  ID, and token, so omitted duplicate tokens are directly inspectable.
- Variants exactly as historical: delete_t_cell, delete_b_cell,
  delete_monocyte, delete_nk, delete_megakaryocyte, delete_all_markers,
  delete_random_matched, in that order, with one default_rng(20261220)
  stream used only by the random matched variant. Random deletion keeps
  all corrected marker tokens and deletes, per cell, exactly as many
  random non marker positions as corrected all marker deletion removes
  from that cell.
- Model: Geneformer V1-10M weights already on disk,
  data/raw/cb004/Geneformer-V1-10M_model.safetensors SHA256
  a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14,
  dictionaries hash recorded in the model manifest, batch size 16,
  mean non pad pooling, unchanged tokenization. Head identical to
  historical: StandardScaler plus logistic regression C 1.0,
  max_iter 1000, trained on the full CB-004 Kang pilot embeddings and
  labels. The subset baseline remains in sample for the head, so only
  paired within cell deletion contrasts are interpreted.
- Embedding reuse rule, fixed now: for each variant the corrected
  transformed token sequences are hashed with the unchanged
  embedding_cache_key. The historical cache file
  data/raw/cb004/embeddings_cb007_<variant>.npz is opened read only. Its
  embeddings are reused only if load_embeddingsedding_cache validates shape,
  finiteness, and exact cache key equality with the corrected
  sequences, which proves the historical sequences for that variant are
  byte identical to the corrected sequences. Any miss, including every
  variant whose token set changed, gets fresh real Geneformer inference
  and is checkpointed inside the CB019 folder. Historical cache files
  are never written. The source, cache key, and file hash of every
  variant embedding set are recorded in the manifests. If a reused
  variant exists, a deterministic batch composition spot check
  re embeds every 38th subset cell of the first reused variant in
  variant order and compares against the saved embeddings. Maximum
  absolute difference above 1e-4 is a reuse failure and must be
  reported as such, with CB019 labelled not clean.
- Metrics identical to historical: classification_metrics from the
  unchanged src/cellboundary/metrics.py for baseline and each variant,
  per label recall, baseline recall, mean displacement, mean movement
  away from own class centroid with centroids from the full pilot, and
  specificity contrasts target minus non target mean recall drop.
  Additional saved quantities are deletion counts per cell and variant,
  marker token counts, and full probabilities. No metric is dropped.

## Artifacts to save

metrics.json with the historical structure plus marker token audit
summary and deletion summaries; historical_comparison.json;
marker_token_audit.json; cell_manifest.csv.gz with subset row, pilot
index, donor, and label; probabilities_full.npz with baseline and every
variant full probability matrix, class order, labels, donors, pilot
indices, and deletion counts; predictions_full_probabilities.csv.gz;
embeddings.npz with baseline and every variant embeddings;
checkpoints for freshly inferred variants; dataset_manifest.json;
model_manifest.json; experiment_metadata.json; analysis_report.md;
audit.json; audit.md; environment.txt; run.log; and
sha256sums.txt covering every saved artifact recursively except itself.
Input, script, preregistration, and historical artifact hashes are
recorded in the manifests. Historical CB-007 metrics SHA256 at
registration is
70ba511679d7b58e9ecc5b2da374f78f2ca7161626fe07eccf6a1cf74a92d602 and
must be identical after execution.

## Comparison and audit rules, fixed before execution

- Historical targets: baseline accuracy 0.9908789386401327; variant
  accuracies t_cell 0.972636815920398, b_cell 0.9643449419568823,
  monocyte 0.9601990049751243, nk 0.9527363184079602,
  megakaryocyte 0.9593698175787728, all_markers 0.8805970149253731,
  random_matched 0.9709784411276948; specificity t_cell
  0.07710953878406705, b_cell 0.03384037577295071, monocyte
  0.09441091688247631, nk 0.2103043575920935, megakaryocyte
  0.33244047619047623. Absolute and signed differences are reported for
  every variant accuracy, mean displacement, and specificity contrast.
- Variants whose corrected sequences are proven identical by cache key
  are expected to reproduce historical accuracy and displacement to
  within 1e-9, allowing only head refit floating point variation.
  A larger difference in such a variant is a failure to preserve and
  report, not to tune away. Changed variants carry no reproduction
  expectation. Their differences are the correction effect, confounded
  for the random control by the disclosed position sampling change.
- No tuning, reseeding, marker editing, or silent rerun to chase any
  headline is permitted. Any diagnostic follow up needs a new
  preregistration amendment recorded before it runs.
- Audit, from saved artifacts reloaded from disk: probability shapes,
  row sums, finiteness; accuracy, per label recall, specificity, and
  mean displacement recomputed from saved probabilities, embeddings,
  and cell manifest and matched to metrics.json within 1e-9; deletion
  counts consistent with the marker audit and with zero corrected
  marker tokens remaining in marker variants and all marker tokens
  retained in the random variant, verified during execution and
  recorded per variant; cell manifest counts by donor and label;
  historical and input hashes unchanged; sha256sums verification.

## Claim boundary

CB019 is a corrected rerun of an in silico deletion intervention on a
frozen model with an in sample head, one cohort, and canonical but
incomplete marker sets. It is not wet lab mechanism proof, not cross
cohort evidence, and it does not rehabilitate the historical CB-007
numbers, which stay preserved with their flaw disclosed. Rank position
shifts after deletion remain part of the model input semantics, and the
random control remains matched on count, not rank position.
