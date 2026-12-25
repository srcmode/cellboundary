# Tutorial: inspect an AnnData cohort before reusing a checkpoint

No network needed after install. Your data stays
local: inspect reads `obs`/`var` metadata only, never reads X count
values, and never loads model weights.

The question this answers: *can I reuse this saved checkpoint or
artifact on my new cohort, and what evidence is missing before I
should?* The answer comes back as 13 gates, each PASS, FAIL or
UNKNOWN. UNKNOWN means the proof is not there. It is not a soft pass.
UNKNOWN is the work queue. It tells you exactly what evidence
must be supplied before the artifact can be approved for reuse.

## 1. Install

```bash
git clone --depth 1 --filter=blob:none --sparse \
  https://github.com/srcmode/cellboundary.git
cd cellboundary
git sparse-checkout set src docs samples schemas tests scripts configs .github
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install ".[h5ad]"
```

New here? Run the five minute first run in the README before this
tutorial. It proves the install with the synthetic validation kit
and needs no cohort. This tutorial is the next step after that.
The README next step installs the h5ad extra before the tutorial,
exactly as the install block above does, so both pages describe
one journey and the first tutorial run touches an h5ad file.

The `h5ad` extra adds h5py, which is how inspect reads h5ad metadata.
AnnData itself is optional: if your cohort already exists as an
`.h5ad` file, you do not need AnnData installed to inspect it. The
core package has no third-party dependencies.

No h5py? The tutorial still runs. It says so clearly and
runs the manifest-pair preflight path on synthetic fixtures
instead. Synthetic means synthetic: mechanics only, not biological
evidence, and not a verdict on any real cohort.

## 2. Run the tutorial

With your own cohort:

```bash
cellboundary tutorial \
  --cohort your-cohort.h5ad \
  --checkpoint scgpt-blood \
  --out-dir tutorial-out
```

Without a cohort, a tiny synthetic h5ad (4 cells, 3 genes, one cell
recording 1500 detected genes so truncation has something to say) is
created and inspected, so the flow runs end to end:

```bash
cellboundary tutorial --out-dir tutorial-out
```

Known checkpoint contracts are `scgpt-blood`, `scgpt-human`,
`geneformer-v1-10m` and `geneformer-v2-104m`. Only verified fields
are recorded in each contract. A missing field is deliberate: it
stays UNKNOWN instead of being filled from memory.

The equivalent direct command, which is what the tutorial runs:

```bash
cellboundary inspect your-cohort.h5ad \
  --checkpoint scgpt-blood \
  --redacted \
  --out-dir tutorial-out/inspect
```

`--redacted` hashes gene, label and source-file identity strings in
the outputs. Donor, label, batch and partition columns are picked up
from common names (`donor_id`, `cell_type`, `batch`, `split`, …). Name yours explicitly with `--donor-column`, `--label-column`,
`--batch-column` and `--partition-column` when they differ. If you
build cohorts with AnnData, the metadata inspect needs is ordinary
`adata.obs` columns plus gene symbols or Ensembl IDs in
`adata.var_names`, saved with `adata.write_h5ad(...)`. Recorded
input scale can come from an allowlisted `uns` key or
`--input-scale`. It is never inferred from counts.

Exit codes: 0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid input. The
tutorial script itself exits 0 when the tutorial completes, whatever
the disposition, including when the synthetic scenario demonstrates
FAIL. Reading the result is the exercise.

Every tutorial path writes the same output contract:
`tutorial-out/report.json`, `tutorial-out/report.md`, and
`tutorial-out/tutorial_summary.md`. Without h5py, the fallback
report is the synthetic planted donor-leakage scenario, labelled
synthetic inside the report itself, and the clean synthetic pair is
in `tutorial-out/synthetic_pair/clean_pair_report.json`. Synthetic
reports show mechanics only. They are not a biological cohort
verdict.

## 3. Read the 13 gates

| Gate | Question it asks |
| --- | --- |
| `manifest_completeness` | Are the required provenance fields present at all? |
| `cell_identity` | Are cell identities recorded and consistent? |
| `gene_vocabulary` | Do cohort genes match the checkpoint vocabulary, in the same namespace? |
| `input_scale` | Was the cohort preprocessed to the scale the checkpoint expects? |
| `checkpoint` | Is the checkpoint identity verified, not assumed? |
| `truncation` | Do cells lose genes past the checkpoint token limit, and do labels flip? |
| `label_compatibility` | Do label vocabulary and definitions match, without drift? |
| `label_rejection` | Can unlisted labels be rejected, by a recorded method? |
| `donor_leakage` | Do donors leak across train/test partitions? |
| `pretraining_overlap` | Is there evidence about pretraining corpus overlap with this cohort? |
| `batch_confounders` | Is batch confounded with group, donor or label? |
| `stability` | Is there replicate/stability evidence for the artifact? |
| `artifact_compatibility` | Is the artifact kind/shape compatible with the named operation? |

Overall PASS needs every gate to pass, checkpoint compatibility
COMPATIBLE, and evidence integrity VERIFIED. One FAIL makes the
overall FAIL. Any UNKNOWN, with no FAIL, makes it UNKNOWN.

Expect UNKNOWNs on a first run, especially these:

- **Gene vocabulary.** No checkpoint vocabulary list is bundled,
  because no redistributable verified copy is in this repository.
  Exact overlap needs the vocabulary file from your own copy of the
  model: `--checkpoint-vocab vocab.json`. Without it, overlap is
  UNKNOWN. That is the correct answer, not a bug, and the tutorial
  never invents a vocabulary.
- **Pretraining overlap.** Cohort-specific evidence is required.
  A checkpoint trained on public atlases may overlap a public PBMC
  cohort. Without evidence either way, UNKNOWN.
- **Label definitions, partitions, stability.** If your h5ad does
  not record them, the tool will not guess them from the counts.

Each non-PASS gate in `report.md` carries findings, the exact
missing information, and a corrective action. Work that list: the
evidence named there, supplied from source records, is what changes
an UNKNOWN. Supplying a value you cannot source changes nothing
honestly. It just moves the unknown into your methods section.

### How to resolve UNKNOWN

Run the guided remediation view on any report:

```bash
cellboundary explain tutorial-out/report.json
cellboundary explain tutorial-out/report.json --format markdown
cellboundary explain tutorial-out/report.json --format json
```

It groups UNKNOWN gates by evidence category (cohort metadata,
checkpoint identity, gene vocabulary, preprocessing and input
scale, labels, donor partitions, batch structure, stability,
pretraining overlap, artifact compatibility). For each gate it
names what is missing, who owns supplying it, why the tool will
not infer it, the exact file, CLI option, or manifest field
needed, and the next action. Reference side and third party items
are not fixable from your cohort file, and explain says so.
UNKNOWN stays blocking. Nothing is auto-filled from counts,
memory, or heuristics. The same section appears in `report.md`
whenever a report has UNKNOWN gates, and `explain` exits with the
report contract code (0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid), so
CI can use it directly.

A FAIL is also information. Truncation FAIL needs measured
truncation after vocabulary mapping above a prespecified bound.
Cells above the token limit counted before vocabulary mapping are
an upper bound on exposure and give UNKNOWN, not FAIL.
Donor-leakage FAIL means the evaluation design, not the model,
needs rebuilding.

## 4. Gate a pipeline on the result

```bash
python3 scripts/preflight_ci_summary.py tutorial-out/report.json
echo $?
```

That summary script is a checkout script, not an installed
command. From an installed package alone, gate on the exit code of
`cellboundary inspect` or `cellboundary preflight` directly, or
run `cellboundary explain tutorial-out/report.json`, which exits
with the report code. The summary script prints one line per
gate, a markdown table for the GitHub Actions step
summary (`$GITHUB_STEP_SUMMARY` when set), and the contract exit
code: 0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid. UNKNOWN blocks with
its own code so CI can distinguish "evidence missing" from
"evidence says no". A report claiming overall PASS while any gate
is not PASS is rejected as invalid, never trusted.

## Limitations, plainly

- Inspect checks recorded evidence and metadata compatibility. A
  PASS does not prove correct labels, absence of batch effects, or
  biological/clinical validity.
- Synthetic tutorial fixtures show mechanics only. They are
  not biological evidence and validate no scientific claim.
- Gate thresholds rest on the project's recorded reasoning and
  adversarial fixtures. Prospective proof that gate verdicts predict
  downstream transfer failure is separate, ongoing work. Treat a
  PASS as "admissible to compare", not "guaranteed to transfer".
- If most gates return UNKNOWN on your cohort, that is a finding
  about recorded provenance, not a tool failure. The corrective
  actions are the checklist for fixing the record.

Questions, or a gate result you believe is wrong? Open an issue with
the redacted report and the evidence that supports a different
result. Please do not attach raw patient data.
