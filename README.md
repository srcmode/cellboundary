# CellBoundary

**Transfer Preflight tells you whether a saved biological AI artifact can
be reused on a new cohort, or whether the evidence refuses that reuse.
One command builds the manifests from local files and runs the check. No
hand written JSON manifest is needed.**

Inspect one cohort against a known public checkpoint in one command.
No hand written manifest. No raw counts leave your machine.

## Quickstart

```bash
pip install --no-deps -e .
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
```

Sample output from a public pilot run is ready to read without
installing anything. See [samples/inspect_report.md](samples/inspect_report.md)
and [samples/inspect_report.json](samples/inspect_report.json).

Equivalent without installing the console script.

```bash
PYTHONPATH=src python3 -m cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
PYTHONPATH=src python3 scripts/cellboundary_inspect.py cohort.h5ad --checkpoint scgpt-blood
```

Inspect reads h5ad obs and var metadata, safe scalar uns metadata, and
detected genes per cell metadata such as `n_genes_by_counts`. It never
reads X count values. It auto detects donor, label, batch, partition,
and n_genes columns from common names, generates
`candidate_manifest.json`, compares the cohort with a built in
checkpoint contract, and writes the 13 gate PASS FAIL UNKNOWN report as
JSON and Markdown. Exit code is 0 for PASS, 10 for FAIL, and 11 for
UNKNOWN.

Built in checkpoint contracts are `scgpt-blood`, `scgpt-human`,
`geneformer-v1-10m`, and `geneformer-v2-104m`. Only verified contract
fields are recorded. Exact vocabulary overlap needs the local checkpoint
vocabulary file because no verified vocabulary list is bundled.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood \
  --checkpoint-vocab vocab.json --gene-mapping hgnc_alias.csv
```

Without `--checkpoint-vocab`, vocabulary overlap is UNKNOWN. Without
`--gene-mapping`, HGNC alias mismatch is UNKNOWN. Expression scale is
UNKNOWN unless recorded in scalar uns metadata or supplied with
`--input-scale`. It is never inferred from counts. Truncation exposure
comes from n_genes metadata against the checkpoint gene token limit.

For a pair of saved artifacts, build both manifests and run the same
gates in one command.

```bash
PYTHONPATH=src python3 scripts/transfer_preflight_auto.py \
  --reference reference.h5ad \
  --candidate candidate.h5ad \
  --donor-column donor_id \
  --label-column cell_type \
  --batch-column batch \
  --partition-column split \
  --embedding-key X_scGPT \
  --out-dir preflight-out
```

The data boundary is explicit. The tool runs locally with no network and
no telemetry. For h5ad files it reads obs and var metadata only. It never
reads X count values, raw values, layer values, embedding values, or
obsp values. A selected embedding entry contributes shape only. Inspect auto detects common donor, label, batch, partition, and n_genes
column names. The pair builder reads those columns only when you name
them.
Cell, donor, partition, and batch identifiers are hashed with a run key
that is never written to disk, so a pair built in one run stays
comparable without exporting raw identifiers. Add `--redacted` to also
hash gene and label strings and write a redacted report for sharing.

The builder derives cell order, donor partition, label vocabulary, gene
identifiers and namespace, batch by group counts, artifact shape, and
truncation exposure from selected detected genes per cell metadata. It
records exactly what was read and what was not read in
`auto_manifest_build_record.json`. Provenance it cannot derive stays
unknown and blocks PASS. It does not invent checkpoint, preprocessing,
label meaning, stability, or pretraining overlap evidence.

This is more than a gene overlap script. Thirteen gates check manifest
completeness, cell identity, gene vocabulary, input scale, checkpoint
contract, truncation, label definitions, label rejection, donor leakage,
pretraining overlap, batch confounding, stability, and artifact shape.
Every gate returns PASS, FAIL, or UNKNOWN with findings, missing proof,
and corrective actions. Missing proof blocks PASS. There is no trust
score. Exit code is 0 for PASS, 10 for FAIL, and 11 for UNKNOWN, so the
same command can gate CI.

Saved embedding and probability artifacts in NPZ, CSV, and parquet are
also supported. NPZ matrix shape comes from array headers and matrix
values are not loaded. Parquet reads schema, row count, and selected
metadata columns only. Core preflight needs only Python 3.11 or newer
standard library. Automatic h5ad inspection needs optional h5py from
`requirements-manifest-builder.txt`. Parquet needs optional pyarrow.
Existing hand written manifests still work through
`scripts/transfer_preflight.py`. Full details are in
`docs/transfer_preflight/guide.md`.

A companion tool, `scripts/performance_evidence.py`, applies the same
refusal discipline to saved probabilities. It checks a candidate against
a baseline under a decision rule recorded before results, with donor
level intervals and calibration tolerances. Missing evidence gives
UNKNOWN and a post hoc rule blocks PASS.

## Why this exists: the AIDA 47 donor result

CellBoundary is the research project that produced the failure evidence
behind Transfer Preflight. Its headline result is a confirmatory
new-donor study on the Asian Immune Diversity Atlas. CB-024-R1 evaluated
frozen scGPT blood and Geneformer V1-10M representations against logistic
regression on identical cells and identical leave-one-donor-out folds
across 47 new donors and 4395 cells, disjoint from the earlier pilot
donors.

Logistic regression scored 0.9793 accuracy. scGPT scored 0.9554 and
Geneformer scored 0.9347. Donor mean gaps against logistic were minus
0.0240 for scGPT and minus 0.0448 for Geneformer. Both foundation
representations were materially below a simple count baseline on this
allocation, which is 46.8 percent Singapore donors, so country results
are descriptive only and the claim is pooled and allocation specific.

The practical lesson is simple. A foundation model embedding is not
automatically an upgrade, and a saved artifact is not automatically
reusable. The reuse decision needs recorded evidence about genes, labels,
checkpoint, preprocessing, truncation, donor partitions, and pretraining
overlap. Transfer Preflight packages exactly that decision.

## Latest experiment: Runtime Compiler validation

The December 2026 Runtime Compiler study tested whether ranked folding
windows repair scGPT sequence truncation loss without retraining, on the
same frozen Kang, Wilk, and AIDA subsets.

On AIDA, expression-mass pooling over folding windows lifted scGPT from
0.9554 to 0.9625 accuracy and improved calibration. It still trailed
logistic regression at 0.9793, with 7 donor wins, 8 ties, and 32 losses
across 47 donors. Uniform pooling failed at 0.9449. On Wilk, second-stage
folding scored 0.9310 against logistic 0.8962, but unverified pretraining
overlap blocks a clean unseen-cohort claim. A gene-symbol audit found
3686 Kang symbols that deterministic identifier mapping could touch,
versus only 3 on Wilk. Re-embedding after mapping and per-cell routing
were not completed and are reported as incomplete and unknown.

Full numbers are in `results/runtime_compiler_2026_12/summary.md`, with audit notes beside it.

## Evidence base

The work runs from bounded pilots to corrected reruns to the
confirmatory AIDA study. Negative results and flawed analyses are
preserved and labelled, not deleted.

- CB-001 to CB-003 established the baseline protocol on PBMC3k, Kang, and
  Wilk. Confidence identifies annotation errors under random and
  donor-held-out splits. Leave-one-donor-out pooled accuracy was 0.9457
  on Kang and 0.9147 on Wilk, and cross-cohort transfer degraded
  accuracy and calibration.
- CB-004 is a negative result. Frozen Geneformer V1-10M trailed logistic
  regression on identical pilot cells and folds on Kang (0.8337 vs
  0.8901) and Wilk (0.8752 vs 0.8962), with worse calibration in both.
- CB-005 to CB-009 decomposed context shift, tested IFN-beta perturbation
  reliability, marker deletion, failure geometry, and conformal
  prediction. Historical CB-007 marker deletion had a duplicate symbol
  token omission. Historical CB-009 conformal coverage used a wrong
  quantile rule and must not be quoted for the stated design.
- CB-010 gave the mixed scGPT result. Kang 0.8617 vs logistic 0.8901.
  Wilk 0.9243 vs logistic 0.8962 with unverified pretraining overlap.
  Independent review recomputed the metrics from saved predictions and
  passed with limitations.
- CB-011 truncation sensitivity is PASS WITH LIMITS. Cohort accuracy was
  stable below the 0.01 materiality threshold, while individual
  truncated-cell predictions flipped enough to trigger materiality in
  several arms. That distinction between cohort stability and cell level
  instability is a core reuse risk.
- CB-012 to CB-014 are runtime and reproducibility benchmarks that set
  the bounded pilot caps and verify exact repeat embeddings.
- CB-015 is exploratory and its audit verdict is REQUIRES_REVISION. The
  B-cell map omitted the memory B labels `memory_B_IGHMhi` and
  `memory_B_IGHMlo`, narrowing the B-cell definition, and the omission
  was found after performance inspection. The original artifacts are
  preserved with the flaw disclosed. CB-018 corrected the B map as a
  post hoc sensitivity analysis and the ordering held. Logistic above
  scGPT above Geneformer.
- CB-016 is an exact CB-003 rerun. CB-017 leave-cohort-out transfer found
  scGPT materially below Geneformer in five of six directions.
- CB-019 corrected the CB-007 marker deletion flaw under preregistration.
  Specificity stayed positive for all five lineages and independent review
  passed.
- CB-020 corrected conformal rerun remains FAIL on an unchanged
  reproduction check. CB-022 and CB-023 reran the design with claim
  bounded wording. Corrected coverage at 90 percent nominal was close to
  nominal in Kang and Wilk. Pooled coverage does not prove donor
  exchangeability.
- CB-021 AIDA reliability analysis is post hoc and exploratory. It
  reports calibration, conformal, and selective accuracy structure on
  CB-018 artifacts without a confirmatory claim.
- CB-024 tested a 60 donor allocation and stopped before sampling
  because the allocation was mathematically infeasible under the frozen
  library rule. CB-024-R1 is the feasible 47 donor confirmatory study
  reported above.
- CB-027 is Transfer Preflight and the performance evidence companion,
  validated on real saved artifact pairs from CB-011, CB-014, and
  CB-024-R1. No truthful overall PASS has been earned on those pairs.
  Cross model direct embedding comparison fails, calibration stays
  UNKNOWN where tolerances were not frozen before results, and missing
  manifests stay UNKNOWN. The refusal behaviour is the point.

## Engineering layout

The repository is split so the lightweight tool and the heavy research
stack do not block each other.

- `src/cellboundary/` is the library. Data handling, embeddings, metrics,
  reliability analysis, Transfer Preflight, and performance evidence live
  here as importable modules.
- `scripts/` holds command line entry points.
  `transfer_preflight_auto.py` builds manifests and runs preflight in one
  command. `build_preflight_manifest.py` builds one manifest.
  `transfer_preflight.py` runs existing manifests and
  `performance_evidence.py` is the companion tool. The remaining
  scripts download data and run or audit individual experiments.
- `schemas/` holds the versioned JSON schemas for preflight manifests and
  reports and for performance evidence input and reports.
- `tests/` holds the unit and regression suite, including gate by gate
  preflight fixtures and performance evidence regression cases.
- `requirements-preflight.txt` is the lightweight tier. The preflight CLI
  itself needs only the Python standard library. Validating saved
  artifacts additionally needs numpy and pandas. No torch, no GPU.
- `requirements-manifest-builder.txt` adds optional h5py for h5ad metadata
  inspection and numpy for NPZ metadata arrays. Parquet inspection needs
  optional pyarrow and is not forced on h5ad users.
- `requirements.txt` is the core analysis stack. `requirements-foundation.txt`
  adds the heavy CPU torch and transformers stack for foundation model
  inference from CB-004 onward. Teams that only need preflight never
  install it.
- `experiments/` holds one directory per experiment with manifests,
  metrics, predictions or embeddings where size allows, run logs,
  analysis reports, limitations, and independent reviews.
- `docs/preregistrations/` holds registered protocols.
  `docs/research_program.md` summarises the work and identifiability
  discipline. `docs/literature/` and `docs/provenance/` hold the
  literature position and pretraining overlap evidence.
- `results/runtime_compiler_2026_12/` holds the Runtime Compiler
  validation code, metrics, ablation results, summary, and audit notes.
- `configs/` holds experiment configuration and recorded compute limits.

## Reproduce

Run the lightweight tool and its tests first. No heavy stack required.

```bash
PYTHONPATH=src python3 -m unittest tests.test_transfer_preflight tests.test_manifest_builder tests.test_reliability
PYTHONPATH=src python3 scripts/transfer_preflight_auto.py --help
```

For the full research stack and experiment reruns.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install -r requirements-foundation.txt
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests
.venv/bin/python scripts/download_data.py
.venv/bin/python scripts/run_cb001.py
.venv/bin/python scripts/download_cb002.py
.venv/bin/python scripts/run_cb002.py
.venv/bin/python scripts/download_cb003.py
.venv/bin/python scripts/run_cb003.py
.venv/bin/python scripts/run_cb004.py
.venv/bin/python scripts/run_cb010.py
```

Raw data and model weights are not redistributed. Download scripts record
source URLs, pinned revisions, licences, and SHA-256 checksums in the
experiment manifests. Foundation model experiments run on CPU with frozen
weights and linear heads. Expect them to be slow.

## Scientific limitations

- Labels are annotation-derived in every cohort. Agreement measures
  annotation reproducibility under shift, not biological truth, and no
  result here establishes clinical validity.
- Cohort contrasts confound chemistry, disease state, sequencing depth,
  and label provenance. Decomposition results are descriptive unless a
  design isolates one component.
- Foundation model pretraining corpora may overlap evaluation cohorts.
  Frozen representation results are transfer results, not decontaminated
  generalisation, until overlap is audited. AIDA has no evidence of
  public availability before the relevant corpus cutoffs, and private
  pre-release sharing cannot be excluded.
- CB-015 remains REQUIRES_REVISION under its narrowed B-cell definition.
  A corrected rerun on the same donors would be post-performance
  sensitivity only, which is what CB-018 reports.
- Several studies are bounded pilots with per-donor caps. Full-cohort
  extraction is outside the registered scope of those protocols.
- In-silico marker deletion and technical downsampling are model stress
  tests, not biological interventions or wet-lab evidence.
- A Transfer Preflight PASS is limited to recorded fields and the named
  operation. It is not proof of biological validity, correct labels,
  absent batch effects, or absent pretraining overlap beyond recorded
  evidence.
- Some older manifests record hashes of earlier document wording. File
  names and wording have been cleaned up since then, so a document hash
  mismatch alone does not mean the underlying numbers changed.

## Citation

If you use this software, please cite the repository using
`CITATION.cff` and cite the original dataset and model publications
listed in the experiment manifests.

## Licence

MIT. See `LICENSE`. Dataset and model licences are recorded per
experiment and govern the underlying data and weights.
