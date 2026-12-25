# Real evidence check, PBMC3k against scGPT blood

Checked 2026-12-25 on the real public files. No sample, demo or
test fixture is used as proof here. Values that could not be
sourced stay UNKNOWN. Nothing was invented to fill a field.

## Files actually used

- Cohort. Public PBMC3k h5ad, 2,638 cells, 1,838 genes.
  SHA-256 0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38.
  Obs columns in the file are n_genes, percent_mito, n_counts and
  louvain. There is no donor, batch or partition column in it.
- Checkpoint vocabulary. vocab.json from the perturblab/scgpt-blood
  mirror, 36,574 entries, 36,571 gene entries and 3 special tokens.
  SHA-256 9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c.
  That digest matches the vocabulary digest already pinned in the
  checkpoint registry. The mirror is not the publisher. The
  publisher route is the checkpoint folder linked from the scGPT
  repository README.
- Checkpoint config. args.json from the same mirror.
  SHA-256 1e7f50dd1229e9901a330e6ca1b6d1810748bfe37bca396a30407f742f50942c.
  It records 12 layers, 8 heads, embedding 512, 51 bins, maximum
  sequence length 1200 and vocabulary size 36574.

## What the real run showed

Inspect with the vocabulary, the config, louvain as label column,
n_genes as detected genes column and Homo sapiens as organism.

- Vocabulary overlap exact. 1,686 of 1,838 candidate genes match.
  152 candidate genes are outside the checkpoint vocabulary.
- Candidate panel coverage 0.9173. Reference vocabulary coverage
  0.0461, because a 1,838 gene panel cannot cover a 36,571 gene
  vocabulary. Even a perfect panel of this size reaches only
  0.0503 reference coverage. A checkpoint vocabulary is a
  dictionary of genes the model can tokenise, not an input panel
  a cohort is expected to reproduce, so reference coverage is
  now descriptive only for checkpoint_to_cohort. Candidate
  coverage, the absolute matched count of 1,686 genes, namespace
  and the declared unmatched dropping policy govern instead.
  The 152 unmatched genes sit in the candidate panel, so they
  are judged by candidate coverage and are not counted a second
  time under the unresolved mapping cap.
- Rerun on 2026-12-25 with that semantics, the vocabulary, the
  config, louvain as label column, n_genes as detected genes
  column, Homo sapiens as organism and unmatched genes declared
  dropped. Overall UNKNOWN, exit 11. Gate counts are 1 PASS,
  0 FAIL and 12 UNKNOWN. The passing gate is artifact
  compatibility. The gene vocabulary gate is UNKNOWN, not FAIL.
  Its missing fields are expressed coverage, marker coverage,
  panel provenance, panel selection scope and candidate
  vocabulary version. Candidate coverage 0.9173 and 1,686
  matched genes meet the checkpoint thresholds, which are
  operational judgement and not validated constants. Without
  the dropping declaration the same run is also UNKNOWN overall
  with the same gate counts, and the gene gate additionally
  names the missing unmatched policy.
- Two semantic defects were found and fixed in this change.
  Redaction tokenised the organism, so a human cohort failed
  organism mismatch against a human contract. One legacy slash
  symbol in the real vocabulary, THRA1/BTR, made the whole
  checkpoint read incompatible.

## Evidence by item

Checkpoint vocabulary. Found and used above. Exact overlap is now
measured, not UNKNOWN.

Donor. The source dataset is 3k PBMCs from one healthy donor,
freely available from 10x Genomics, per the Scanpy tutorial. The
file carries no donor identifier column, so donor identity,
donor partition and donor leakage stay UNKNOWN. One donor also
means no donor held out outcome can come from this cohort.

Partition. No train or test partition exists in the file or the
source description. None was invented. Partition evidence stays
UNKNOWN.

Label. Louvain cluster labels are in the file, 8 clusters with
counts recorded by the run. They are cluster assignments, not
curated cell type truth. Label definitions, ontology identifiers
and annotation provenance were not found in the file, so label
compatibility and label rejection stay UNKNOWN.

Preprocessing. The Scanpy tutorial recipe that produces the
2,638 by 1,838 shape filters cells and genes, normalizes total
counts to 10,000, applies log1p and selects highly variable genes
with min_mean 0.0125, max_mean 3 and min_disp 0.5. That is the
documented recipe for this shape. It is not proof this exact file
was produced by that exact run, and the file records no input
scale in its metadata, so input scale stays UNKNOWN until the
holder records it from source provenance. The checkpoint side
expects quantile binned log1p input with 51 bins, per args.json.

Pretraining overlap. scGPT blood was pretrained on 10.3 million
blood and bone marrow cells, and the wider scGPT corpus came from
CELLxGENE. No per cell training manifest is published, so overlap
for this cohort cannot be established or excluded. Published
audit work reports extensive pretraining overlap evidence for
PBMC 3k against a related corpus. That is a warning, not a
cohort level verdict. Pretraining overlap stays UNKNOWN.

Stability. No replicate or repeat run evidence exists for this
artifact pair. None was manufactured. Stability stays UNKNOWN.

## Honest state

Real evidence moved the decision. It did not approve reuse.
Legitimate reuse still cannot be approved from this cohort alone,
gate validity is unproven, and PASS is not reachable from the
cohort holder side alone. The next real evidence needed is a
cohort with donor identifiers, a recorded partition, label
provenance, recorded preprocessing and input scale, and a
checkpoint identity record from the publisher copy.
