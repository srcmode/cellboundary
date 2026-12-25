# Contributing

CellBoundary is a tool with a research record attached. Most changes
belong to one side or the other, and saying which side in your pull
request makes review much faster.

## Where a change belongs

- **Tool:** `src/cellboundary/`, `schemas/`, `samples/`, and the tool
  documentation linked from [docs/README.md](docs/README.md). The core
  package uses only the Python standard library. Keep it that way.
  Heavier dependencies belong in an optional extra in `pyproject.toml`.
- **Research:** `experiments/`, `results/`, `configs/`, the experiment
  runners in `scripts/`, and the research documentation. Start from the
  [experiment index](https://github.com/srcmode/cellboundary/blob/main/experiments/README.md).
  That archive is repository only. It is not in the source
  distribution.
- **Both:** a change to a gate, schema or report format usually needs a
  tool change, a test, and a note in the relevant validation document.

## Get a light checkout

You do not need the experiment archive to work on the tool.

```bash
git clone --depth 1 --filter=blob:none --sparse \
  https://github.com/srcmode/cellboundary.git
cd cellboundary
git sparse-checkout set src docs samples schemas tests scripts configs .github
```

Run `git sparse-checkout disable` in the same checkout if you later
need `experiments/` or `results/`.

## Run the tests

The light suite needs no third-party packages:

```bash
PYTHONPATH=src python3 -m unittest \
  tests.test_transfer_preflight \
  tests.test_manifest_builder \
  tests.test_onboarding_docs
```

The full suite needs the scientific stack. See
[docs/installation.md](docs/installation.md), then run this.

```bash
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests
```

## Rules that protect the record

- **Do not attach raw patient data** to an issue or pull request. A
  redacted report (`--redacted`) is the fastest way to get a useful
  answer about a cohort the tool flagged.
- **Do not delete or quietly rewrite a flawed or negative result.**
  Label it, and add the corrected rerun as its own experiment, the way
  CB-018 corrects CB-015. The record is worth more than a clean history.
- **UNKNOWN is not a soft pass.** A change that turns missing evidence
  into a PASS needs evidence, a test that would have caught the old
  behaviour, and a clear statement of what proof is now required.
- **Metadata only stays metadata only.** Inspect must not start reading
  expression values, embedding values or unallowlisted `uns` entries to
  make a gate easier to pass.
- **Keep the indexes complete.** A new experiment folder needs a line
  in the experiment index linked above. A new document
  needs a line in [docs/README.md](docs/README.md). Tests check this.

## Pull requests

Say what changed, which side of the repository it belongs to, what
evidence supports it, and which tests you ran. If a claim in the README
or an experiment report changes, say what the old claim was and why the
new one is better supported.
