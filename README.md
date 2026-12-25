# CellBoundary

[![CI](https://github.com/srcmode/cellboundary/actions/workflows/ci.yml/badge.svg)](https://github.com/srcmode/cellboundary/actions/workflows/ci.yml)

CellBoundary asks a practical question. Can you reuse a saved biological model artifact on a new cohort and trust the comparison? Transfer Preflight checks the evidence before you do.

It builds the manifests for you. You do not need to write JSON by hand.

## Who this is for and what decision it supports

CellBoundary is a transfer readiness and evidence gate for biomedical
AI and omics artifacts. It helps teams decide whether a saved model,
embedding, classifier or cohort artifact is admissible for reuse on a
named new cohort, and it produces a machine readable evidence record
for that decision. Single cell is the initial technical beachhead. It
does not already cover every biomedical AI domain.

The decision is concrete. Can this saved artifact be reused for this
named operation on this new cohort, and what evidence supports that
decision?

It is built first for CROs delivering cross cohort or model transfer
analyses, mid sized biotech computational biology and platform teams,
translational research teams managing saved checkpoints, embeddings
and cohort comparisons, and biobanks, atlases and research
infrastructures sharing artifacts between groups. Academia is an
adoption and validation audience, not the primary paying market. No
organization is claimed as a user today. There are no external users
yet.

The immediate value is stopping unsupported reuse before downstream
analysis, separating missing evidence from evidence of
incompatibility, producing an audit ready report, making remediation
requirements explicit, running locally with no data sent and no
telemetry, and working as a preflight step in a workflow or CI
pipeline. Worked examples for a CRO deliverable, a platform promotion
gate and a biobank or atlas handoff are in
[docs/use_cases.md](docs/use_cases.md). Those examples are synthetic
and labelled as examples.

UNKNOWN is the work queue. It tells you exactly what evidence must
be supplied before the artifact can be approved for reuse. The proof
is not there. It is not a soft pass.

CellBoundary does not prove biological truth or clinical validity.
It does not prove a model is generally better than a baseline. It
does not automatically resolve missing provenance, establish absence
of pretraining overlap without evidence, or replace expert scientific
review. Gate validity, whether verdicts predict transfer failure, is
still unproven and needs the prospective protocol and external
testers.

## Status

CellBoundary is early research software. It has no external users yet,
no external tester has run the validation kit, and gate validity is
still unproven. A PASS means the recorded evidence supports the named
reuse. It does not prove the labels are biologically true, and it does
not prove a model will perform well. UNKNOWN means proof is missing.

Use it before reusing a saved embedding, checkpoint or probability
artifact on a new cohort. Do not use it as a clinical test, a model
benchmark on its own, or a substitute for reading the cohort metadata.

A report gives one overall result and keeps every gate visible. For
example, the PBMC3k pilot report is FAIL overall, with 0 gates passing,
1 failing and 12 unknown. That is output format only, not validation.

## Five minute first run

You need Python 3.11 or newer and Git. There is no PyPI package yet,
so install from a light checkout. The core package has no third party
dependencies, so this stays fast. You do not need your own cohort,
and you do not need the research archive.

```bash
git clone --depth 1 --filter=blob:none --sparse \
  https://github.com/srcmode/cellboundary.git
cd cellboundary
git sparse-checkout set src docs samples schemas tests scripts configs
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install .
python3 scripts/external_validation_kit.py --out-dir first-run-out
```

On Windows PowerShell, activate the environment with
`.venv\Scripts\Activate.ps1` instead of the `. .venv/bin/activate`
line. Everything after that is the same.

A good first run ends with this line and exit code 0.

```text
Synthetic planted fixtures matched expected: 10/10
```

Open `first-run-out/tester_report.md` to see the ten scenarios.
One clean pair passes. Seven planted defects fail on the gate that
should catch them. Missing genes and tampered evidence come back
UNKNOWN, because proof is missing and UNKNOWN is not a soft pass.

Read that result for what it is. The fixtures are synthetic. Matching
them proves the install works and the gates behave as recorded on
your machine. It is software mechanics only. It is not biological
evidence, it does not prove the verdicts predict transfer failure,
and no external tester has run the kit yet. Your run can be the
first one reported. The [external validation protocol](docs/external_validation.md)
says what to send back, and it is only the report file. Never attach
raw patient data.

Then pick one next step.

- **Learn the report.** Run the [AnnData tutorial](docs/tutorial_anndata.md).
  It works without a cohort and explains the thirteen gates and what
  evidence changes an UNKNOWN.
- **Check your own cohort.** Install the h5ad extra and inspect a
  local file. Your data stays on your machine. See
  [inspect your own cohort](#inspect-your-own-cohort) below.
- **Gate a pipeline.** Use the exit codes in CI, 0 for PASS, 10 for
  FAIL, 11 for UNKNOWN and 2 for invalid input. The tutorial shows
  the CI summary command against a real report file.

If the first run was useful, a star on GitHub helps the next
researcher find it. That is the only time we will mention it.

## Start here

This repository holds two things, a tool you can run today and the
research record that produced it. Pick the path that matches why you
came. You do not need the second to use the first.

- **Use the tool.** [Five minute first run](#five-minute-first-run)
  above, then [what inspect checks](#what-inspect-checks) and the
  [Transfer Preflight guide](docs/transfer_preflight/guide.md). A real PBMC3k pilot
  report, kept only to show the output format, is in
  [samples/inspect_report.md](samples/inspect_report.md).
- **Review the evidence.** [Why we built it](#why-we-built-it),
  [what the experiments found](#what-the-experiments-found), and the
  [experiment index](experiments/README.md). Negative and flawed results
  are kept and labelled, not deleted.
- **Reproduce the research.** [Reproduce](#reproduce),
  [installation](docs/installation.md), and the
  [docs index](docs/README.md). Experiment runners live in `scripts/`.

### Get the tool without the research archive

A full clone carries the experiment artifacts in `experiments/` and
`results/`. If you only want the tool, take a sparse checkout instead.
It is a few megabytes rather than a few hundred. It contains the
tool, docs, samples, schemas, scripts, configs and tests. Some
tests read workflow files under `.github`, so the full test suite
needs a full checkout. Links into `experiments/` and `results/`
work on GitHub but not inside this sparse checkout.

The five minute first run above already uses that light checkout.
To add the research record later, run `git sparse-checkout disable`
in the same checkout. Nothing is lost by starting light.

## Inspect your own cohort

There is no PyPI package yet, so `pip install cellboundary` does
not work today. Run this inside a checkout or an unpacked source
distribution. After PyPI publication the same install will be
`pip install "cellboundary[h5ad]"`.

```bash
python3 -m pip install ".[h5ad]"
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
cellboundary explain cellboundary-inspect-out/report.json
```

The core install, `pip install .`, needs only Python 3.11 or newer and
has no third party dependencies. Reading h5ad metadata needs the `h5ad`
extra above. Parquet, scientific and foundation model work each have
their own extra. See [docs/installation.md](docs/installation.md).

That checks one local cohort against a known checkpoint and writes a report in JSON and Markdown. Want to see the shape first? Read the [PBMC3k pilot report](samples/inspect_report.md) or the [pilot JSON](samples/inspect_report.json) to see the output format. That pilot is not validation of the gates. New to the tool? The [AnnData tutorial](docs/tutorial_anndata.md) walks through inspect, the 13 gates, and what evidence changes an UNKNOWN. Without your own cohort it uses labelled synthetic fixtures for mechanics only.

Inspect writes `candidate_manifest.json`, `checkpoint_contract_manifest.json`, `evidence_integrity.json`, `inspect_record.json`, `report.json` and `report.md` into the output directory.

Expect UNKNOWN gates on a first real cohort. That is normal. It
means the file does not record the proof, not that your cohort is
bad. Run `cellboundary explain` on the report, as above. It groups
each UNKNOWN by evidence type and names the exact field, file or
option that would resolve it. Supply that evidence and run inspect
again. The list should shrink. It will not turn into PASS by
guessing, and neither will we.

If you would rather not install the console command, this does the same work.

```bash
PYTHONPATH=src python3 -m cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
```

## Installed commands

The installed `cellboundary` command covers the main flows below.
Performance evidence, the tutorial, the external validation kit,
the CI summary and the gate validity registry are scripts in a
checkout, not installed commands.

Checkpoint verification keeps missing metadata apart from a real mismatch. Missing comparable values stay UNKNOWN. Recorded values that contradict each other are INCOMPATIBLE. Verification reads local metadata as data. It does not download model code, execute downloaded code, or load checkpoint weights. A checkpoint file you supply is hashed as bytes. A config file you supply is parsed as JSON, and only allowlisted scalar fields are kept.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood
cellboundary preflight --reference reference.json --candidate candidate.json --json-out report.json --markdown-out report.md --evidence-base evidence
cellboundary auto --reference reference.h5ad --candidate candidate.h5ad --out-dir preflight-out  # defaults to bounded pipeline comparison
cellboundary manifest --input artifact.h5ad --out manifest.json --record-out build_record.json
cellboundary explain report.json
cellboundary verify-report report.json --evidence-base evidence
cellboundary migrate-report old-report.json --out migrated-report.json
cellboundary schemas
cellboundary schemas --out-dir schemas-out
cellboundary --version
```

The `verify` and `migrate` short names work as aliases for `verify-report` and `migrate-report`. Some checkout scripts wrap these commands. Others, named above, do work the installed command does not.

## What inspect checks

The report covers thirteen gates. They look at manifest completeness, cell identity, gene vocabulary, input scale, checkpoint contract, truncation, label definitions, label rejection, donor leakage, pretraining overlap, batch confounding, stability and artifact shape.

Each gate comes back PASS, FAIL or UNKNOWN. UNKNOWN means the proof is not there. It is not a soft pass. The report says what failed, what is missing and what to fix next. Exit code 0 means PASS. Exit code 10 means FAIL. Exit code 11 means UNKNOWN. Invalid input is exit code 2. That makes the command easy to use in CI.

Overall PASS needs more than passing gates. Every gate must pass. Checkpoint compatibility must be COMPATIBLE. Evidence integrity must be VERIFIED. That rule covers every manifest schema version. Legacy schema 1.0 manifests still parse, but unverified evidence keeps the overall result at UNKNOWN. It never preserves a PASS.

This goes well past a gene overlap check. Gene overlap is one gate. The harder problems are usually donor leakage, label drift, truncation, preprocessing mismatch and a checkpoint contract nobody wrote down.

## Your data stays local

Inspect runs on your machine. There is no network call and no telemetry.

For an h5ad file it reads obs and var metadata and detected genes per cell metadata such as `n_genes_by_counts`. From uns it reads only allowlisted scalar input scale keys. Those keys are `input_scale`, `expression_scale`, `preprocessing_input_scale` and `scale`, and only when the value is a recognised documented scale. Every other uns entry stays unread. Its value and key name are not copied into outputs. It never reads X count values. It also leaves raw values, layer values, embedding values and obsp values alone. If you select an embedding entry, only its shape is used.

Default inspect output also records the source file name as dataset identity, available obs and var column names, detected columns, and total counts metadata distribution when present. Redacted mode replaces column names, detected column names, gene and label strings, custom partition values, supplied file names and source identity with keyed pseudonym tokens in every generated file. The run key is not saved, so the tokens cannot be dictionary attacked from the bundle. This is pseudonymization, not anonymization. Equal values share a token within one bundle, and counts, shapes and timing can still identify a cohort, so review a redacted bundle before sharing it.

Donor, label, batch and partition columns are picked up from common names. You can name them yourself when your file uses different labels. Cell and donor identifiers are hashed with a key made for that run. The key is not saved. Add `--redacted` when you want that pseudonymization applied across the whole bundle.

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
cellboundary auto \
  --reference reference.h5ad \
  --candidate candidate.h5ad \
  --donor-column donor_id \
  --label-column cell_type \
  --batch-column batch \
  --partition-column split \
  --embedding-key X_scGPT \
  --out-dir preflight-out
```

Saved embeddings and probabilities in NPZ, CSV and parquet are supported too. NPZ reading needs NumPy, from the `science` extra. NPZ shape comes from array headers. Matrix values are not loaded. Parquet reads schema, row count and the metadata columns you select.

The core check needs only Python 3.11 or newer from the standard library. Reading h5ad metadata needs h5py, from the `h5ad` extra or `requirements-manifest-builder.txt`. Parquet needs pyarrow, from the `parquet` extra. If you already have manifests, `cellboundary preflight` runs them against an evidence directory. Manifest schema 1.1 carries complete evidence provenance records. Each record names the evidence file, its SHA-256 digest, creation time, source identity, software name and version, dataset identity and checkpoint identity. The digest is recomputed from the real file under the evidence base before evidence can count as VERIFIED. A matching digest proves the bytes match the recorded digest. It does not prove the contents are true. Use `cellboundary verify-report` later to catch evidence that was modified or removed after a report was issued. The full guide is in [docs/transfer_preflight/guide.md](docs/transfer_preflight/guide.md).

There is also a companion tool for saved probabilities. `scripts/performance_evidence.py` compares a candidate with a baseline under a rule recorded before the results were seen. It reports donor level intervals and calibration. A rule chosen after seeing results cannot produce a PASS.

## Why we built it

The short answer is AIDA.

CB-024-R1 tested frozen scGPT blood and Geneformer V1-10M representations against logistic regression on the Asian Immune Diversity Atlas. Same cells. Same donor held out folds. The study used 47 new donors and 4395 cells, separate from the earlier pilot donors.

Logistic regression scored 0.9793 accuracy. scGPT scored 0.9554. Geneformer scored 0.9347. Donor mean gaps against logistic were minus 0.0240 for scGPT and minus 0.0448 for Geneformer.

Read that result with its limits. Singapore donors made up 46.8 percent of the allocation. Country results are descriptive only. The claim is pooled and tied to this allocation. The 47 donors and their source rows are disjoint from the earlier AIDA pilot, but 37 library identifiers are shared with it, so this is new donor evidence inside the same asset, not an independent cohort. CB-024-R1 reports Brier as a mean over the 8 classes where the other AIDA experiments report the sum, so multiply by 8 before comparing Brier across experiments. See the [provenance reconciliation](docs/provenance_reconciliation.md).

Still, the lesson is hard to ignore. A foundation model embedding is not automatically better than a simple count baseline. And a saved artifact is not automatically safe to reuse somewhere else. You need the evidence about genes, labels, checkpoint, preprocessing, truncation, donor splits and pretraining overlap. Transfer Preflight is where we put that check.

## Runtime Compiler result

We also tested whether ranked folding windows can repair scGPT truncation loss without retraining. The work used the same frozen Kang, Wilk and AIDA subsets.

On AIDA, expression mass pooling lifted scGPT from 0.9554 to 0.9625 accuracy and lowered ECE from 0.0152 to 0.0116. It still trailed logistic regression at 0.9793. Across 47 donors the record was 7 wins, 8 ties and 32 losses. Uniform pooling scored 0.9449, below plain scGPT. The folding probability files carry no row identity, so those numbers recompute by joining them to the frozen CB-024-R1 row order, as recorded in the [provenance reconciliation](docs/provenance_reconciliation.md).

On Wilk, second stage folding scored 0.9310 against logistic at 0.8962. That looks good until you ask about pretraining overlap. Overlap there is unverified, so we do not call it a clean unseen cohort win.

A gene symbol audit found 3686 Kang symbols that deterministic identifier mapping could touch. Wilk had only 3. Re embedding after mapping and per cell routing were not finished. They are reported as incomplete and unknown in [results/runtime_compiler_2026_12/summary.md](results/runtime_compiler_2026_12/summary.md).

## What the experiments found

The early PBMC work set the protocol. CB-001 used PBMC3k. CB-002 used Kang. CB-003 used Wilk. Confidence helped find annotation errors under random splits and donor held out splits. Donor held out pooled accuracy was 0.9457 on Kang and 0.9147 on Wilk. Moving across cohorts hurt accuracy and calibration.

CB-004 was a clear negative result. Frozen Geneformer V1-10M trailed logistic regression on Kang at 0.8337 against 0.8901 and on Wilk at 0.8752 against 0.8962. Calibration was worse in both.

CB-010 was mixed. scGPT scored 0.8617 on Kang against logistic at 0.8901. On Wilk scGPT scored 0.9243 against logistic at 0.8962, with pretraining overlap probable for Wilk and not confirmed either way. The accuracies recompute from saved predictions. The validation record is split. Its scientific audit verdict is REQUIRES_REVISION. A later parity record established Tier 1 identical tensor encoder parity on 32 fixed cells, PASS WITH LIMITATIONS, while Tier 2 official end to end equivalence was not established. The Wilk gain is not clean unseen cohort generalisation.

CB-011 looked at truncation. Cohort accuracy stayed stable below the 0.01 materiality threshold. Individual truncated cell predictions still flipped often enough to matter in several arms. That gap between a calm cohort number and unstable cell level calls is exactly the sort of reuse risk this project cares about. The result is PASS WITH LIMITS.

CB-015 needs a warning label. Its audit verdict is REQUIRES_REVISION. The B cell map omitted `memory_B_IGHMhi` and `memory_B_IGHMlo`, which narrowed the B cell definition. We found that after looking at performance. The original artifacts stay in the repo with the flaw stated. CB-018 corrected the map as a later sensitivity check and the ordering held. Logistic first, then scGPT, then Geneformer.

A few other results are worth knowing. CB-019 corrected an earlier marker deletion flaw and specificity stayed positive for all five lineages. CB-020 remains FAIL on an unchanged reproduction check. CB-022 and CB-023 reran the conformal work with tighter claim wording. Coverage at 90 percent nominal landed close to nominal on Kang and Wilk. Pooled coverage still does not prove donor exchangeability.

CB-024 tried a 60 donor allocation and stopped before sampling. The allocation was not feasible under the frozen library rule. CB-024-R1 is the 47 donor study reported above.

CB-027 is Transfer Preflight itself. We ran it on real saved artifact pairs from CB-011, CB-014 and CB-024-R1. None earned a truthful overall PASS. Cross model direct embedding comparison fails. Calibration stays UNKNOWN where tolerances were not set before results. That is the tool working as intended.

Negative results stay in the repo. Flawed analyses stay too, labelled as flawed. Deleting them would make the record look cleaner and mean less.

## Repository layout

`src/cellboundary/` holds the library. Data handling, embeddings, metrics, reliability work, Transfer Preflight and performance evidence live there.

`scripts/` holds the command line entry points and the experiment runners. `schemas/` holds the JSON schemas. `tests/` holds the unit and regression suite.

`experiments/` holds one folder per experiment with manifests, metrics, reports, limitations and reviews. Predictions and embeddings are included where size allows. Start from the [experiment index](experiments/README.md) rather than browsing folders. `docs/preregistrations/` holds registered protocols. `docs/literature/` and `docs/provenance/` hold the literature position and pretraining overlap evidence. The [docs index](docs/README.md) groups tool documentation separately from research documentation, and [CONTRIBUTING.md](CONTRIBUTING.md) explains where a change belongs.

Dependencies are split on purpose. The core package installs with no third party dependencies at all. Optional extras add h5py for h5ad, pyarrow for parquet, the scientific stack and the foundation model stack. The requirements files pin exact versions together. `requirements-preflight.txt` is the light tier for validating saved artifacts. `requirements.txt` pins the scientific stack plus h5py. `requirements-foundation.txt` pins the heavy CPU torch and transformers stack. If you only want preflight, you never install that last one. The full guide is in [docs/installation.md](docs/installation.md).

## Reproduce

Start light.

```bash
PYTHONPATH=src python3 -m unittest tests.test_transfer_preflight tests.test_manifest_builder
cellboundary --help
cellboundary auto --help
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

External testers are especially welcome. The [external validation protocol](docs/external_validation.md) records the success criteria in advance, and `scripts/external_validation_kit.py` runs ten synthetic planted-defect fixtures with known expected outcomes on your machine, with an optional redacted inspect of your own cohort. The fixtures are software checks, not biological proof, and no external tester has run the kit yet. Your data stays local.

## Citation and licence

Please cite the repository using `CITATION.cff` and cite the original dataset and model papers listed in the experiment manifests.

The code is MIT licensed. See `LICENSE`. Dataset and model licences are recorded per experiment and govern the underlying data and weights.
