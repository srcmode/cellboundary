# CellBoundary

CellBoundary asks a practical question. Can you reuse a saved biological model artifact on a new cohort and trust the comparison. Transfer Preflight checks the evidence before you do.

It builds the manifests for you. You do not need to write JSON by hand.

## Quickstart

```bash
pip install --no-deps -e .
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
```

That checks one local cohort against a known checkpoint and writes a report in JSON and Markdown. Want to see the shape first. Read the [sample report](samples/inspect_report.md) or the [sample JSON](samples/inspect_report.json) from a public pilot run.

If you would rather not install the console command, this does the same work.

```bash
PYTHONPATH=src python3 -m cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
```

## What inspect checks

The report covers thirteen gates. They look at manifest completeness, cell identity, gene vocabulary, input scale, checkpoint contract, truncation, label definitions, label rejection, donor leakage, pretraining overlap, batch confounding, stability and artifact shape.

Each gate comes back PASS, FAIL or UNKNOWN. UNKNOWN means the proof is not there. It is not a soft pass. The report says what failed, what is missing and what to fix next. Exit code 0 means PASS. Exit code 10 means FAIL. Exit code 11 means UNKNOWN. That makes the command easy to use in CI.

This goes well past a gene overlap check. Gene overlap is one gate. The harder problems are usually donor leakage, label drift, truncation, preprocessing mismatch and a checkpoint contract nobody wrote down.

## Your data stays local

Inspect runs on your machine. There is no network call and no telemetry.

For an h5ad file it reads obs and var metadata, a few scalar uns values and detected genes per cell metadata such as `n_genes_by_counts`. It never reads X count values. It also leaves raw values, layer values, embedding values and obsp values alone. If you select an embedding entry, only its shape is used.

Donor, label, batch and partition columns are picked up from common names. You can name them yourself when your file uses different labels. Cell and donor identifiers are hashed with a key made for that run. The key is not saved. Add `--redacted` when you want gene and label strings hashed too.

Some things cannot be derived from metadata. Checkpoint provenance is one. Preprocessing history is another. Pretraining overlap for your cohort is a third. Those stay UNKNOWN until you supply evidence. The tool will not guess.

## Checkpoint registry

Four checkpoint contracts are built in. They are `scgpt-blood`, `scgpt-human`, `geneformer-v1-10m` and `geneformer-v2-104m`. Only fields we could verify are recorded.

Exact vocabulary overlap needs the checkpoint vocabulary file from your own copy of the model. No verified vocabulary list is bundled here, so overlap stays UNKNOWN without it.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood \
  --checkpoint-vocab vocab.json --gene-mapping hgnc_alias.csv
```

The gene mapping file is optional. With it, the report counts HGNC alias mismatches. Without it, that part stays UNKNOWN. Input scale works the same way. It comes from recorded metadata or from `--input-scale`. It is never inferred from counts.

Truncation exposure comes from detected genes per cell metadata set against the checkpoint gene token limit. That catches a quiet problem. Cells can lose genes before the model ever sees them, and nothing in a normal embedding file tells you it happened.

## Comparing two saved artifacts

Inspect is for one cohort against a checkpoint. When you have two saved artifacts, pair mode builds both manifests and runs the same gates.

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

Saved embeddings and probabilities in NPZ, CSV and parquet are supported too. NPZ shape comes from array headers. Matrix values are not loaded. Parquet reads schema, row count and the metadata columns you select.

The core check needs only Python 3.11 or newer from the standard library. Reading h5ad metadata needs h5py from `requirements-manifest-builder.txt`. Parquet needs pyarrow. If you already have manifests, `scripts/transfer_preflight.py` still runs them. The full guide is in [docs/transfer_preflight/guide.md](docs/transfer_preflight/guide.md).

There is also a companion tool for saved probabilities. `scripts/performance_evidence.py` compares a candidate with a baseline under a rule recorded before the results were seen. It reports donor level intervals and calibration. A rule chosen after seeing results cannot produce a PASS.

## Why we built it

The short answer is AIDA.

CB-024-R1 tested frozen scGPT blood and Geneformer V1-10M representations against logistic regression on the Asian Immune Diversity Atlas. Same cells. Same donor held out folds. The study used 47 new donors and 4395 cells, separate from the earlier pilot donors.

Logistic regression scored 0.9793 accuracy. scGPT scored 0.9554. Geneformer scored 0.9347. Donor mean gaps against logistic were minus 0.0240 for scGPT and minus 0.0448 for Geneformer.

Read that result with its limits. Singapore donors made up 46.8 percent of the allocation. Country results are descriptive only. The claim is pooled and tied to this allocation.

Still, the lesson is hard to ignore. A foundation model embedding is not automatically better than a simple count baseline. And a saved artifact is not automatically safe to reuse somewhere else. You need the evidence about genes, labels, checkpoint, preprocessing, truncation, donor splits and pretraining overlap. Transfer Preflight is where we put that check.

## Runtime Compiler result

We also tested whether ranked folding windows can repair scGPT truncation loss without retraining. The work used the same frozen Kang, Wilk and AIDA subsets.

On AIDA, expression mass pooling lifted scGPT from 0.9554 to 0.9625 accuracy and improved calibration. It still trailed logistic regression at 0.9793. Across 47 donors the record was 7 wins, 8 ties and 32 losses. Uniform pooling failed at 0.9449.

On Wilk, second stage folding scored 0.9310 against logistic at 0.8962. That looks good until you ask about pretraining overlap. Overlap there is unverified, so we do not call it a clean unseen cohort win.

A gene symbol audit found 3686 Kang symbols that deterministic identifier mapping could touch. Wilk had only 3. Re embedding after mapping and per cell routing were not finished. They are reported as incomplete and unknown in [results/runtime_compiler_2026_12/summary.md](results/runtime_compiler_2026_12/summary.md).

## What the experiments found

The early PBMC work set the protocol. CB-001 used PBMC3k. CB-002 used Kang. CB-003 used Wilk. Confidence helped find annotation errors under random splits and donor held out splits. Donor held out pooled accuracy was 0.9457 on Kang and 0.9147 on Wilk. Moving across cohorts hurt accuracy and calibration.

CB-004 was a clear negative result. Frozen Geneformer V1-10M trailed logistic regression on Kang at 0.8337 against 0.8901 and on Wilk at 0.8752 against 0.8962. Calibration was worse in both.

CB-010 was mixed. scGPT scored 0.8617 on Kang against logistic at 0.8901. On Wilk scGPT scored 0.9243 against logistic at 0.8962, with pretraining overlap unverified. Independent review recomputed the metrics from saved predictions and passed with limitations.

CB-011 looked at truncation. Cohort accuracy stayed stable below the 0.01 materiality threshold. Individual truncated cell predictions still flipped often enough to matter in several arms. That gap between a calm cohort number and unstable cell level calls is exactly the sort of reuse risk this project cares about. The result is PASS WITH LIMITS.

CB-015 needs a warning label. Its audit verdict is REQUIRES_REVISION. The B cell map omitted `memory_B_IGHMhi` and `memory_B_IGHMlo`, which narrowed the B cell definition. We found that after looking at performance. The original artifacts stay in the repo with the flaw stated. CB-018 corrected the map as a later sensitivity check and the ordering held. Logistic first, then scGPT, then Geneformer.

A few other results are worth knowing. CB-019 corrected an earlier marker deletion flaw and specificity stayed positive for all five lineages. CB-020 remains FAIL on an unchanged reproduction check. CB-022 and CB-023 reran the conformal work with tighter claim wording. Coverage at 90 percent nominal landed close to nominal on Kang and Wilk. Pooled coverage still does not prove donor exchangeability.

CB-024 tried a 60 donor allocation and stopped before sampling. The allocation was not feasible under the frozen library rule. CB-024-R1 is the 47 donor study reported above.

CB-027 is Transfer Preflight itself. We ran it on real saved artifact pairs from CB-011, CB-014 and CB-024-R1. None earned a truthful overall PASS. Cross model direct embedding comparison fails. Calibration stays UNKNOWN where tolerances were not set before results. That is the tool working as intended.

Negative results stay in the repo. Flawed analyses stay too, labelled as flawed. Deleting them would make the record look cleaner and mean less.

## Repository layout

`src/cellboundary/` holds the library. Data handling, embeddings, metrics, reliability work, Transfer Preflight and performance evidence live there.

`scripts/` holds the command line entry points and the experiment runners. `schemas/` holds the JSON schemas. `tests/` holds the unit and regression suite.

`experiments/` holds one folder per experiment with manifests, metrics, reports, limitations and reviews. Predictions and embeddings are included where size allows. `docs/preregistrations/` holds registered protocols. `docs/literature/` and `docs/provenance/` hold the literature position and pretraining overlap evidence.

Requirements are split on purpose. `requirements-preflight.txt` is the light tier. `requirements-manifest-builder.txt` adds h5py for h5ad metadata. `requirements.txt` is the core analysis stack. `requirements-foundation.txt` adds the heavy CPU torch and transformers stack. If you only want preflight, you never install that last one.

## Reproduce

Start light.

```bash
PYTHONPATH=src python3 -m unittest tests.test_transfer_preflight tests.test_manifest_builder tests.test_reliability
PYTHONPATH=src python3 scripts/transfer_preflight_auto.py --help
```

For the full research stack, set up the environment and run the suite.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install -r requirements-foundation.txt
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests
```

Experiment runners live in `scripts/`. Raw data and model weights are not redistributed here. Download scripts record source URLs, pinned revisions, licences and SHA-256 checksums in the experiment manifests. Foundation model runs use frozen weights and linear heads on CPU. They are slow. Plan for that.

## Limitations

Labels in every cohort come from annotation. Agreement measures how reproducible that annotation is under shift. It does not prove biological truth and it does not establish clinical validity.

Cohort comparisons mix chemistry, disease state, sequencing depth and label provenance. Unless a design isolates one piece, read those contrasts as descriptive.

Pretraining overlap is the limit we keep coming back to. Foundation model corpora may include evaluation cohorts. Until overlap is audited, frozen representation results are transfer results. They are not decontaminated generalisation. For AIDA we found no evidence of public availability before the relevant corpus cutoffs. Private sharing before release cannot be ruled out.

Several studies are bounded pilots with per donor caps. Full cohort extraction sits outside those registered protocols. Marker deletion and downsampling are model stress tests. They are not biological interventions and they are not wet lab evidence.

A PASS from Transfer Preflight covers the recorded fields and the named operation. It does not prove correct labels. It does not prove there are no batch effects. It does not prove pretraining overlap is absent beyond the evidence supplied.

## Contact

Questions and bug reports are welcome in [GitHub Issues](https://github.com/srcmode/cellboundary/issues). You can also write to guynnglen9@gmail.com.

If the tool flags something odd in your cohort, an issue with the redacted report is the fastest way to get a useful answer. Please do not attach raw patient data.

## Citation and licence

Please cite the repository using `CITATION.cff` and cite the original dataset and model papers listed in the experiment manifests.

The code is MIT licensed. See `LICENSE`. Dataset and model licences are recorded per experiment and govern the underlying data and weights.
