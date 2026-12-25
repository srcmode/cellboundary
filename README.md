# CellBoundary

[![CI](https://github.com/srcmode/cellboundary/actions/workflows/ci.yml/badge.svg)](https://github.com/srcmode/cellboundary/actions/workflows/ci.yml)

Can this saved artifact be reused for this named operation on this
new cohort, and what evidence supports that decision?

CellBoundary is a transfer readiness and evidence gate for
biomedical AI and omics artifacts, with single cell as the initial
technical beachhead. It checks a saved model, embedding, classifier
or cohort artifact against a new cohort before downstream analysis
spends time on an unsupported comparison. It builds the manifests
for you. You do not need to write JSON by hand.

Each of thirteen gates comes back PASS, FAIL or UNKNOWN.
UNKNOWN is the work queue. It tells you exactly what evidence must be
supplied, and who owns supplying it, before the artifact can be
approved for reuse. The proof is not there. It is not a soft pass,
and it blocks PASS. Overall PASS also needs checkpoint
compatibility COMPATIBLE and evidence integrity VERIFIED.

## Status, stated once

Early research software, with no external users yet and no
external tester having run the validation kit. Gate validity,
whether verdicts predict transfer failure, is still unproven.
It does not prove biological truth or clinical validity, does
not prove a model beats a baseline, and does not replace expert
review. Inspect
against a built in checkpoint contract will usually end UNKNOWN or
FAIL today, because reference side and pretraining evidence often
does not exist in the cohort file. The PBMC3k pilot report is FAIL
overall, 0 gates passing, 1 failing, 12 unknown. That is the
honest shape of a first real run, not a defect to hide. See the
[sample report](samples/inspect_report.md), output format only,
not gate validation.

## Five minute first run

Python 3.11 or newer and Git. There is no PyPI package yet, so
install from a light checkout. The core has no third party
dependencies. You need no cohort and no research archive.

```bash
git clone --depth 1 --filter=blob:none --sparse \
  https://github.com/srcmode/cellboundary.git
cd cellboundary
git sparse-checkout set src docs samples schemas tests scripts configs
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install .
cellboundary kit --out-dir first-run-out
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`
instead. Everything after that is the same.

A good first run ends with this line and exit code 0.

```text
Synthetic planted fixtures matched expected: 10/10
```

The kit and tutorial are installed commands, so a wheel install
carries the whole first run with no checkout. The checkout scripts
`scripts/external_validation_kit.py` and
`scripts/tutorial_anndata.py` run the same package code.

Read the result for what it is. The fixtures are synthetic.
Matching them is software mechanics only, not biological evidence,
and no external tester has run the kit yet. Your run can be the
first one reported. The
[external validation protocol](docs/external_validation.md) says
what to send back, only the report file. Never attach raw patient
data.

Then pick one next step.

- **Learn the report.** `cellboundary tutorial --out-dir tutorial-out`
  works without a cohort, on labelled synthetic fixtures, and the
  [AnnData tutorial](docs/tutorial_anndata.md) explains the gates.
- **Check your own cohort.** See
  [inspect your own cohort](#inspect-your-own-cohort) below.
- **Gate a pipeline.** Use the exit codes in CI, 0 PASS, 10 FAIL,
  11 UNKNOWN,
  2 invalid input, on inspect and preflight. The tutorial exits 0
  when it completes, because reading the result is the exercise.

## Inspect your own cohort

There is no PyPI package yet, so `pip install cellboundary` does
not work today. Run this inside a checkout or an unpacked source
distribution.

```bash
python3 -m pip install ".[h5ad]"
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood --redacted
cellboundary explain cellboundary-inspect-out/report.json
```

`--redacted` is in the example on purpose. Default output records
the source file name, obs and var column names and detected
columns. Redacted mode pseudonymizes gene, label, column name and
source identity strings with keyed tokens in every output. That is
pseudonymization, not anonymization, so review a bundle before
sharing it. Inspect itself runs locally, reads obs and var
metadata and detected genes per cell metadata only, never reads X
count values, and makes no network call. From uns it reads only
allowlisted scalar input scale keys. Everything else stays unread.

Expect UNKNOWN gates. `explain` groups them by evidence type and
names the owner of each missing field. Candidate side fields are
yours to supply from source records. Reference side fields belong
to the checkpoint publisher or, for a built in contract, the
maintainer, and are not fixable from your cohort file.
Pretraining overlap belongs to whoever holds the training record
and may stay UNKNOWN permanently if no record exists. Supply what
you can source, run inspect again, and the list should shrink. It
will not turn into PASS by guessing, and neither will we.

Four checkpoint contracts are built in, `scgpt-blood`,
`scgpt-human`, `geneformer-v1-10m` and `geneformer-v2-104m`. Only
verified fields are recorded. Exact vocabulary overlap needs the
vocabulary file from your own copy of the model. No vocabulary
list is bundled, so overlap stays UNKNOWN without it.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood \
  --checkpoint-vocab vocab.json --gene-mapping hgnc_alias.csv --redacted
```

If the first run on your own cohort was useful, a star on GitHub
helps the next researcher find it. That is the only time we will
mention it.

## Installed commands

```bash
cellboundary kit --out-dir first-run-out
cellboundary tutorial --out-dir tutorial-out
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood --redacted
cellboundary preflight --reference reference.json --candidate candidate.json --json-out report.json --markdown-out report.md --evidence-base evidence
cellboundary auto --reference reference.h5ad --candidate candidate.h5ad --out-dir preflight-out
cellboundary manifest --input artifact.h5ad --out manifest.json --record-out build_record.json
cellboundary explain report.json
cellboundary verify-report report.json --evidence-base evidence
cellboundary migrate-report old-report.json --out migrated-report.json
cellboundary schemas
cellboundary --version
```

`auto` defaults to bounded pipeline comparison, which checks a
candidate against a reference contract. `preflight` defaults to
direct embedding comparison. `explain` prints the immediate
decision first, then the UNKNOWN queue with owners, and exits with
the report code, so a successful explanation of a FAIL report
exits 10. Performance evidence, the CI summary and the gate
validity registry remain checkout scripts. The
[Transfer Preflight guide](docs/transfer_preflight/guide.md) is
the full reference, and [installation](docs/installation.md)
covers extras. Core needs nothing. `h5ad` adds h5py, `parquet`
adds pyarrow, and the scientific and foundation stacks are
separate extras you only install for research work.

## Who this is for

The first user is a single cell researcher checking their own
cohort against a checkpoint before reuse. The commercial
hypothesis, untested, is narrower than a list of segments. The
party who feels the pain when reuse goes wrong is usually the
receiving side, a client side scientist accepting a deliverable,
a diligence reviewer, or a governance owner who can stop a
promotion. The proposed offer for that buyer is one fixed scope
[independent reuse audit](docs/reuse_audit.md), one artifact, one
cohort, one operation, with a signed disposition. It has no
customers and no published price. Synthetic worked examples for a
CRO deliverable, a platform promotion and a biobank handoff are in
[docs/use_cases.md](docs/use_cases.md), labelled synthetic. No
organization is claimed as a user today. Academia is an
adoption and validation audience, not the primary paying market.

## Start here

This repository holds a tool and the research record that produced
it. You do not need the second to use the first.

- **Use the tool.** The first run above, then the
  [docs index](docs/README.md) and the
  [Transfer Preflight guide](docs/transfer_preflight/guide.md).
- **Review the evidence.** [Why we built it](#why-we-built-it),
  the [experiment index](experiments/README.md), and
  [CONTRIBUTING.md](CONTRIBUTING.md) for where a change belongs.
  Negative and flawed results are kept and labelled.
- **Reproduce the research.** [Reproduce](#reproduce) and
  [installation](docs/installation.md). Experiment runners live in
  `scripts/`.

A full clone carries `experiments/` and `results/`. The sparse
checkout above is a few megabytes rather than a few hundred, and
links into the archive work on GitHub but not inside it. To add
the research record later, run `git sparse-checkout disable`.

## Why we built it

The short answer is AIDA. CB-024-R1 tested frozen scGPT blood and
Geneformer V1-10M representations against logistic regression on
the Asian Immune Diversity Atlas, same cells, same donor held out
folds, 47 new donors and 4395 cells. Logistic regression scored
0.9793 accuracy. scGPT scored 0.9554 and Geneformer 0.9347. Read
that with its limits. Singapore donors were 46.8 percent of the
allocation, country results are descriptive, and 37 library
identifiers are shared with the earlier pilot, so this is new
donor evidence inside the same asset, not an independent cohort.
See the [provenance reconciliation](docs/provenance_reconciliation.md).

The lesson is hard to ignore. A foundation model embedding is not
automatically better than a simple count baseline, and a saved
artifact is not automatically safe to reuse somewhere else. You
need the evidence about genes, labels, checkpoint, preprocessing,
truncation, donor splits and pretraining overlap. Transfer
Preflight is where we put that check. The full experiment record,
including negative, flawed and incomplete results with their
warnings, is in the [experiment index](experiments/README.md) and
the [docs index](docs/README.md). It is not repeated here.

## Repository layout and reproduce

`src/cellboundary/` is the library and installed commands.
`scripts/` holds checkout wrappers and experiment runners.
`schemas/` holds the JSON schemas, also packaged in the wheel.
`tests/` is the unit and regression suite. `experiments/` and
`results/` are the research record. `docs/preregistrations/`
holds registered protocols.

```bash
PYTHONPATH=src python3 -m unittest tests.test_transfer_preflight tests.test_manifest_builder
cellboundary --help
```

For the full research stack, install `requirements.txt` and
`requirements-foundation.txt` in a venv and run
`PYTHONPATH=src .venv/bin/python -m unittest discover -s tests`.
Raw data and model weights are not redistributed. Download
scripts record source URLs, pinned revisions, licences and
SHA-256 checksums in the experiment manifests. Foundation runs
use frozen weights and linear heads on CPU and are slow.

## Limitations

Labels come from annotation. Agreement measures reproducibility
of that annotation under shift, not biological truth or clinical
validity. Cohort comparisons mix chemistry, disease state,
sequencing depth and label provenance unless a design isolates
one piece. Pretraining overlap is the limit we keep coming back
to, because foundation model corpora may include evaluation
cohorts and private sharing cannot be ruled out. A PASS covers
the recorded fields and the named operation only.

## Contact, citation and licence

Questions and bug reports are welcome in
[GitHub Issues](https://github.com/srcmode/cellboundary/issues).
You can also write to guynnglen9@gmail.com. If the tool flags
something odd in your cohort, an issue with the redacted report
is the fastest way to get a useful answer. Please do not attach
raw patient data.

External testers are especially welcome. The
[external validation protocol](docs/external_validation.md)
records the success criteria in advance.

Please cite the repository using `CITATION.cff` and cite the
original dataset and model papers in the experiment manifests.
The code is MIT licensed. See `LICENSE`. Dataset and model
licences govern the underlying data and weights.
