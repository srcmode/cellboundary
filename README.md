# CellBoundary

[![CI](https://github.com/srcmode/cellboundary/actions/workflows/ci.yml/badge.svg)](https://github.com/srcmode/cellboundary/actions/workflows/ci.yml)

Can this saved artifact be reused for this named operation on this
new cohort, and what evidence supports that decision?

CellBoundary is a transfer readiness and evidence gate for single
cell artifacts. That is the coverage today. Four checkpoint
contracts are built in, two scGPT and two Geneformer, and wider
biomedical AI or omics coverage is not claimed. It checks a saved
model, embedding, classifier or cohort artifact against a new
cohort before downstream analysis spends time on an unsupported
comparison. It builds the manifests for you from artifact metadata.
Evidence that is not in the artifact, such as fit scope, panel
coverage and stability records, is supplied through builder options
or a JSON sidecar. Anything not supplied stays UNKNOWN.

Each of thirteen gates comes back PASS, FAIL or UNKNOWN.
UNKNOWN is the work queue. It tells you exactly what evidence must be
supplied, and who owns supplying it, before the artifact can be
approved for reuse. The proof is not there. It is not a soft pass,
and it blocks PASS. Overall PASS also needs checkpoint
compatibility COMPATIBLE and evidence integrity VERIFIED. PASS
covers the recorded fields only. It is not biological safety, and
gate validity is unproven. VERIFIED means evidence files match the
recorded hashes and their parsed measured values match the recorded
claims, with the report unsigned unless a trusted digest matches it.
COMPATIBLE covers recorded metadata only.

## Status, stated once

Early research software, with no external users yet and no
external tester report received. Gate validity,
whether verdicts predict transfer failure, is still unproven.
It does not prove biological truth or clinical validity, does
not prove a model beats a baseline, and does not replace expert
review. Inspect
against a built in checkpoint contract will usually end UNKNOWN or
FAIL today, because reference side and pretraining evidence often
does not exist in the cohort file. The PBMC3k pilot report is
UNKNOWN overall, 1 gate passing, 0 failing, 12 unknown. The one
passing gate is artifact compatibility. An earlier sample
headlined FAIL on a truncation upper bound counted before
vocabulary mapping. That headline was wrong and has been
replaced. UNKNOWN is the honest shape of a first real run, not a
defect to hide. See the
[sample report](samples/inspect_report.md), output format only,
not gate validation, and the
[real cohort run](docs/real_cohort_run.md) for how to rerun it.
There is no PyPI package and no tagged release yet, and CI today
is one Ubuntu Python 3.12 job. A wider CI matrix and the PyPI
publish workflow are prepared for the owner to activate. They
are not active, so other platforms and Pythons are unproven.

## First run on a real cohort

The first run uses a real public cohort file. It is not a
simulation and it does not end in a manufactured PASS. Python
3.12 on Ubuntu is the proven setup today. Other Pythons and
platforms are unproven until the wider CI matrix is active.
There is no PyPI package yet, so install from a light checkout.
The core has no third party dependencies. Inspecting an h5ad
file needs the h5ad extra.

```bash
git clone --depth 1 --filter=blob:none --sparse \
  https://github.com/srcmode/cellboundary.git
cd cellboundary
git sparse-checkout set src docs samples schemas .github
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install ".[h5ad]"
curl -L -o pbmc3k.h5ad https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad
sha256sum pbmc3k.h5ad
cellboundary inspect pbmc3k.h5ad --checkpoint scgpt-blood \
  --redacted --out-dir inspect-out
echo "inspect exit $?"
cellboundary explain inspect-out/report.json
echo "explain exit $?"
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`
instead. The rest is unproven on Windows today, so report what
breaks rather than assuming it works.

Check the download before you run anything. The SHA-256 must be
`0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38`.
That is the exact file behind the
[real cohort run](docs/real_cohort_run.md) and the
[sample report](samples/inspect_report.md). If the checksum
differs, stop. You do not have the recorded file.

A correct first run ends UNKNOWN. Inspect and explain both exit
11. One gate passes, none fail and twelve are UNKNOWN. The
explain output opens with NOT APPROVED and three actions you can
take. It also says plainly that completing those actions will
not by itself approve reuse. Reference side fields on the built
in contract belong to the maintainer and are treated as
permanent until the contract is updated. Pretraining evidence
may stay UNKNOWN permanently if no training record exists. PASS
is not reachable from your side alone on this report. The
deliverable today is the work queue and the risk record, not
approval.

That result is the product evidence we have. It shows what the
tool says on real metadata and what proof it asks for next. It
is not gate validation, not an external user result and not
proof that any verdict predicts transfer failure. No external
tester has reported a run yet. Your run can be the first one
reported. The
[external usability protocol](docs/external_validation.md) says
what to send back. Never attach raw patient data.

Then check your own cohort, as below. That is the run that can
change a decision of yours.

The synthetic kit and the synthetic tutorial fixture still exist
as secondary mechanics checks. They prove the software agrees
with fixtures this project invented. They are not the first run,
not product proof and not biological evidence. They are
described under installed commands below, after the real path.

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
will not turn into PASS by guessing, and neither will we. With a
built in checkpoint contract today, PASS is usually not reachable
from your side alone, because reference side fields are a
maintainer limit with no date promised and pretraining evidence
may not exist. Explain says so at the top of the report. Read the
result as a work queue and a risk record, not as approval that
is one form away.

Four checkpoint contracts are built in, `scgpt-blood`,
`scgpt-human`, `geneformer-v1-10m` and `geneformer-v2-104m`. Only
verified fields are recorded. Exact vocabulary overlap needs the
vocabulary file from your own copy of the model. No vocabulary
list is bundled, so overlap stays UNKNOWN without it.

```bash
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood \
  --checkpoint-vocab vocab.json --gene-mapping hgnc_alias.csv --redacted
```

## Installed commands

```bash
cellboundary kit --out-dir mechanics-out
cellboundary tutorial --cohort pbmc3k.h5ad --checkpoint scgpt-blood --out-dir tutorial-out
cellboundary inspect cohort.h5ad --checkpoint scgpt-blood --redacted
cellboundary preflight --reference reference.json --candidate candidate.json --json-out report.json --markdown-out report.md --evidence-base evidence
cellboundary auto --reference reference.h5ad --candidate candidate.h5ad --out-dir preflight-out
cellboundary manifest --input artifact.h5ad --out manifest.json --record-out build_record.json
cellboundary explain report.json
cellboundary explain report.json --verbose
cellboundary verify-report report.json --evidence-base evidence
cellboundary migrate-report old-report.json --out migrated-report.json
cellboundary schemas
cellboundary --version
```

Reports are unsigned. `verify-report` recomputes evidence digests
against the digests recorded in the report. A forged report with
matching fake evidence passes those internal checks, so consistency
alone is reported as CONSISTENT_UNAUTHENTICATED with exit 12. For a
VERIFIED verdict with exit 0, supply `--expected-report-sha256` with
a trusted digest of the report file obtained out of band. The
`--consistency-only` flag exits 0 on internal consistency alone and
still does not claim the report is authentic.

Operation names are `same_cells`, `checkpoint_to_cohort` and
`cohort_to_cohort`. Inspect uses `checkpoint_to_cohort`.
`preflight` defaults to `same_cells`. `auto` defaults to
`cohort_to_cohort`. Older names still work as legacy aliases.
`direct_embedding_comparison` and `saved_probability_reuse` mean
`same_cells`. `bounded_pipeline_comparison` means
`cohort_to_cohort`. New work should use the current names.
`explain` prints the immediate
decision first, then a compact UNKNOWN queue with each missing
field named once and its owner, and exits with the report code,
so a successful explanation of a FAIL report exits 10. Full per
gate rationale is behind `--verbose` text, markdown format and
JSON format. Performance evidence, the CI summary and the gate
validity registry remain checkout scripts. The
[Transfer Preflight guide](docs/transfer_preflight/guide.md) is
the full reference, and [installation](docs/installation.md)
covers extras. Core needs nothing. `h5ad` adds h5py, `parquet`
adds pyarrow, and the scientific and foundation stacks are
separate extras you only install for research work.

Two installed commands are mechanics checks, not evidence.
`cellboundary kit` runs synthetic planted fixtures and reports
whether the software matches outcomes this project recorded in
advance. `cellboundary tutorial` without `--cohort` runs a
labelled synthetic fixture. With `--cohort` it is a guided
lesson on a real file. Neither synthetic path proves anything
about a real cohort, and neither is the first run above.

## Who this is for

The free tool is for a single cell researcher checking their own
cohort against a checkpoint before reuse. That is a user, not a
buyer, and the distinction matters.

The commercial hypothesis, untested, has one buyer. A client side
scientist accepting a contested CRO deliverable that reuses a saved
artifact on a new cohort. The buyable pilot for that buyer is one
fixed scope [independent reuse audit](docs/reuse_audit.md). One
artifact, one cohort, one operation, a report, the explain output
and a written disposition, for a fixed fee of 2,500 dollars as a
test ask. It has no customers, no revenue and no paid pilot yet.

Independent there means the auditor is not the producer, is not
paid by the producer, and is not paid more for a PASS. Signed means
a named person signs the disposition and stands behind it. It is
not a cryptographic signature, not a certification, and there is no
institution or track record behind it yet. PASS is never sold and
gate validity is still unproven. The audit page states the full
terms and limits.

There is one buyer workflow, not three markets. It is the
receiving side audit above, described in
[docs/use_cases.md](docs/use_cases.md) as a hypothetical
workflow with no invented outcome and no customer claim. No
organization is claimed as a user today.
Academia is an adoption and validation audience, not the primary
paying market.

## Start here

This repository holds a tool and the research record that produced
it. You do not need the second to use the first.

- **Use the tool.** The first run above, then the
  [docs index](docs/README.md) and the
  [Transfer Preflight guide](docs/transfer_preflight/guide.md).
- **Review the evidence.** [Why we built it](#why-we-built-it),
  the [experiment index](https://github.com/srcmode/cellboundary/blob/main/experiments/README.md), and
  [CONTRIBUTING.md](CONTRIBUTING.md) for where a change belongs.
  Negative and flawed results are kept and labelled.
- **Reproduce the research.** [Reproduce](#repository-layout-and-reproduce) and
  [installation](docs/installation.md). Experiment runners live in
  `scripts/`.

A full clone carries `experiments/` and `results/`. The sparse
checkout above skips that archive and also skips tests, scripts
and configs, which the first run does not need. It does include
`.github`, so the issue templates and the active CI workflow are
in the checkout you were told to make. No checkout size is
claimed here because none was measured for this page. Links into
the experiment archive point at GitHub because the archive is
not in the sparse checkout. To add the research record later,
run `git sparse-checkout disable`.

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
warnings, is in the [experiment index](https://github.com/srcmode/cellboundary/blob/main/experiments/README.md) and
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
[external usability protocol](docs/external_validation.md)
records the success criteria in advance. A returned report from
a real cohort run is worth more than any endorsement.

Please cite the repository using `CITATION.cff` and cite the
original dataset and model papers in the experiment manifests.
The code is MIT licensed. See `LICENSE`. Dataset and model
licences govern the underlying data and weights.
