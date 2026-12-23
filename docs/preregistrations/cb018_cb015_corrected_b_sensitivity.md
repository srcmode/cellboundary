# CB018 preregistration: CB015 corrected B-map sensitivity

Registered 2026-12-21T23:18Z, before any CB018 cell selection, before any
CB018 performance inspection, and without reading CB015 metrics, analysis
report, predictions, or probabilities in this session. Repository commit
f37243f1e09cda978144d9bc4bfec4534c466a39. CB015 artifacts are read-only
inputs and must be preserved unchanged. All new output goes to
experiments/CB-018-cb015-corrected-b-sensitivity/. No commit is made.

## Status and question

CB018 is a post hoc, exploratory sensitivity analysis. It is not
confirmatory, not a replication of CB015, and cannot upgrade any CB015
claim. CB015 mapped naive_B, memory_B_unknown, atypical_B, and B_unknown
to B cells but omitted memory_B_IGHMhi and memory_B_IGHMlo, which the
CB015 amendment records as excluded author labels. CB018 asks only
whether completing the B-cell author-label map, holding everything else
as fixed as possible, materially changes donor-held-out annotation
performance on the same 20 donors.

## Frozen design

- Donors: exactly the 20 CB015 selected donors JP_RIK_H111, JP_RIK_H078,
  JP_RIK_H121, JP_RIK_H072, JP_RIK_H010, KR_SGI_H103, KR_SGI_H108,
  KR_SGI_H073, KR_SGI_H156, KR_SGI_H023, SG_HEL_H443, SG_HEL_H365,
  SG_HEL_H323, SG_HEL_H074, SG_HEL_H273, SG_HEL_H220, TH_MAH_H023,
  TH_MAH_H007, TH_MAH_H045, TH_MAH_H039. No donor reselection.
- Data: the pinned AIDA asset already on disk at
  data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad, raw.X integer
  counts, asset SHA256 verified against the CB015 acquisition manifest
  before extraction. No download, no full-cohort extraction.
- Eligibility: identical to CB015. Disease normal, is_primary_data true,
  the six CB015 control donors excluded, same metadata fields.
- Classes: the same 8 broad classes in CB015 order. Complete B map is
  the CB015 author-label map plus exactly two additions,
  memory_B_IGHMhi to B cells and memory_B_IGHMlo to B cells. No other
  label change. Plasma_Cell and all other CB015-excluded author labels
  remain excluded, as they are not part of the 8-class design.
- Non-B cells: exactly the CB015 selected cells whose broad label is not
  B cells, identified by source_row in the CB015 sampling manifest
  (SHA256 eda48cbdcc7d71b15b9bc618a81215b3b2cd434f1ddbd7defd3a195ef0838c9e).
  Holding non-B cells fixed isolates the B-map correction. A full redraw
  of every stratum with the CB015 single-generator sampler would let the
  enlarged B pool shift the generator stream for every later stratum,
  confounding the map correction with resampling noise in all labels,
  and is therefore not the CB018 design. This deviation from a full
  redraw is a stated limitation of the sensitivity.
- B cells: deterministic cap 20 per donor from the complete B pool of
  that donor, using the unchanged src/cellboundary/aida.py sample_cells
  function called on the B-only eligible pool in ascending source_row
  order with cap=20 and seed=20261221, exactly as CB015 sampling used
  cap 20 and seed 20261221. If a donor has fewer than 20 complete-pool
  B cells, all are taken and the shortfall is reported, not filled from
  another donor or label.
- Manifest order: ascending source_row, new selected_row_index 0..N-1.
  Cap check: at most 20 cells per donor per broad label for all labels.
- Identical cells for every method. Leave-one-donor-out over the 20
  donors with the unchanged lodo_probabilities and metric_bundle code in
  src/cellboundary/aida.py (SHA256
  76b647eec6e6f6344018f522f483bc7fd7c932b2e883b7b3fa93bacc4113f216):
  scGPT and Geneformer frozen-embedding heads are StandardScaler plus
  logistic regression C=1.0, max_iter=1000, lbfgs; logistic baseline is
  log-normalized counts, top 2000 variance genes selected on training
  donors only, logistic regression C=1.0, max_iter=300, tol=0.001,
  lbfgs. Full probability matrices are saved for all three methods.
- Additional descriptive breakdown, fixed now: per author-label recall
  within B cells for each method, B-cell broad recall, and the change in
  headline accuracy, balanced accuracy, and macro F1 versus CB015 read
  only after CB018 metrics are computed. Paired donor bootstrap inside
  CB018 comes from metric_bundle unchanged. No significance or
  confirmatory claim is permitted from these comparisons.

## Embedding reuse rule and feasibility gate

scGPT preprocessing in src/cellboundary/scgpt.py seeds its per-cell
generator with seed 20261220 plus the row index passed by the caller, and
that generator drives quantile-bin jitter and gene sampling above 1199
detected vocabulary genes. A CB015 scGPT embedding is therefore reusable
only for the identical cell (same source_row, barcode, donor, author
label, and count row) at the identical preprocessing row index. CB018
assigns preprocessing_row_index as follows, recorded per cell in the
manifest: cells retained from CB015 (all non-B cells plus any B cells
reselected from the complete pool) keep their CB015 selected_row_index;
newly selected B cells receive 2900 plus their rank in ascending
source_row order among new cells, which cannot collide with any CB015
index. Uniqueness is verified. Retained scGPT embeddings are reused from
CB015 embeddings.npz (SHA256
5eea958210e9fbf83552cf582c4d0e6fdea3738b6b5fbd34cabe8e651e78de45) only
after verifying fingerprint, shapes, row identity, and count-row identity
against CB015 selected_counts.npz (SHA256
2c909b2a0bc1527f61128486d362b503556676d0c7ff9e5616040e865de77ff3).

Geneformer tokenization in src/cellboundary/geneformer.py has no random
generator: each cell sequence is a deterministic function of its count
row, its total counts, and the frozen dictionaries, with stable sorting
and truncation at 2048. Retained Geneformer embeddings are reused under
the same identity verification, with dictionary and weights files
hash-checked against the CB015 model manifest values recomputed from
disk. New B cells get fresh inference for both models with the CB015
settings: scGPT batch 16, max_length 1200, seed 20261220, explicit
preprocessing row indices; Geneformer batch 16, mean non-pad pooling.
Inference is checkpointed in chunks of at most 128 new cells inside the
CB018 experiment folder so an interruption can resume without redoing
completed chunks.

Feasibility, from CB015 runtime artifacts only: CB015 first-256 elapsed
was 478.4 s scGPT and 223.8 s Geneformer, projecting 2.83 h combined for
2900 cells, which exceeds the execution window ending 01:20Z. A full
rerun of all cells is therefore infeasible in this window. The reuse
design needs fresh inference for at most 400 new B cells, projecting at
most about 16 min scGPT and 8 min Geneformer at CB015 rates with 25
percent overhead, plus extraction, heads, and audit. Execution proceeds
only if, after selection, the projected completion including audit
buffer is before 01:10Z. If reuse verification fails for either model,
if identity cannot be proven, or if projection exceeds the window,
execution stops, the exact blocker is recorded in the CB018 folder, and
no substitute design is run. CB015 is preserved either way.

Audit, fixed now: an independent recomputation from the saved CB018
manifest and full probabilities must reproduce headline metrics; verify
probability rows sum to 1, donor-disjoint folds, cap 20, donor set,
complete B pool re-derivation and B selection reproduction from asset
metadata, retained-cell identity and preprocessing row indices, embedding
finiteness and scGPT unit norms, checkpoint hashes, and CB015 input
hashes unchanged. As a batch-composition check, a deterministic sample
of 32 retained cells (every 79th retained cell in manifest order, or all
retained if fewer) is re-embedded for each model in CB018 batching and
compared with the reused embeddings; maximum absolute difference above
1e-4 for either model is a reuse failure and is reported as such, with
CB018 results then labelled not clean.

## Artifacts

Preregistration hash record, feasibility record, sampling manifest with
preprocessing_row_index and retained-or-new flag, label map, data and
model manifests, selected counts, embeddings, full probabilities npz and
csv.gz, metrics.json, analysis report labelled post hoc sensitivity,
limitations, audit.json and audit.md, execution log, environment record,
and sha256sums.txt. Other queue files are not edited.
