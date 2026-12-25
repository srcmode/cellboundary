# Installation

CellBoundary needs Python 3.11 or newer. The core install has no
third-party dependencies. Transfer Preflight and the `cellboundary`
command line tool run on the standard library alone. Everything heavier
is an optional extra, so you only install what your work needs.

## Where to install from

There is no PyPI package yet, so `pip install cellboundary` does
not work today. Install from a GitHub checkout or an unpacked
source distribution, as below. After the owner completes the PyPI
Trusted Publisher setup and publishes a GitHub Release (see
[release_checklist.md](release_checklist.md)), the normal install
will be:

```bash
pip install cellboundary          # core, after PyPI publication
pip install "cellboundary[h5ad]"  # inspect an h5ad cohort
```

Until that publication exists and is verified, treat any PyPI,
Bioconda, or scverse listing claim as not yet real.

## Extras

| Extra | Adds | Needed for |
| --- | --- | --- |
| none | nothing | Preflight on existing manifests, CLI help |
| `h5ad` | h5py | Reading h5ad metadata in `cellboundary inspect` |
| `parquet` | pyarrow | Reading parquet artifact metadata |
| `science` | h5py, numpy, scipy, pandas, scikit-learn, matplotlib | Experiment modules and runners |
| `foundation` | numpy, scipy, torch, transformers, safetensors | Foundation model inference |
| `all` | every extra above except `dev` | Full research stack |
| `dev` | build, setuptools, wheel | Building distributions |

```bash
python3 -m venv .venv
.venv/bin/pip install .              # core, standard library only
.venv/bin/pip install ".[h5ad]"      # inspect an h5ad cohort
.venv/bin/pip install ".[science]"        # includes h5py
.venv/bin/pip install ".[all]"
```

The `science` extra already includes h5py. Foundation runners need
`science` and `foundation` together.

The `foundation` extra resolves torch from PyPI. On Linux that build can
pull large CUDA dependencies. For the pinned CPU-only torch build used by
the experiments, install `requirements-foundation.txt` instead. It points
pip at the PyTorch CPU index.

## Pinned requirements files

Extras carry compatibility ranges. The requirements files carry the exact
versions proven together on CPython 3.12, for reproducing experiment runs.

```bash
.venv/bin/pip install -r requirements.txt               # science plus h5ad
.venv/bin/pip install -r requirements-foundation.txt    # CPU torch stack
.venv/bin/pip install -r requirements-manifest-builder.txt
.venv/bin/pip install -r requirements-parquet.txt
.venv/bin/pip install -r requirements-dev.txt
```

`requirements-preflight.txt` is the light set for validating saved
artifacts with numpy and pandas. It is not needed for a core install.
The `parquet` extra and `requirements-parquet.txt` carry the same
lower bound, `pyarrow>=14`. Parquet privacy was verified locally on
2026-12-25 with pyarrow 27.0.0 on Python 3.12.3. That is a tested
version, not a pin, and GitHub CI confirmation waits on the wider
workflow file.

## Building distributions

```bash
.venv/bin/pip install -r requirements-dev.txt
.venv/bin/python -m build
```

That writes a wheel and a source distribution to `dist/`. The wheel holds
the `cellboundary` package, including the `kit` and `tutorial`
commands and the packaged schemas, so the first run works from a
wheel install with no checkout. The source distribution also holds the
README, licence, citation file, requirements files, this guide, schemas,
samples and tests. Experiment outputs, results and raw data stay out.

With setuptools and wheel already installed, both distributions build
with no network access.

```bash
python3 -m pip wheel . --no-deps --no-build-isolation -w dist
python3 -c "from setuptools import setup; setup()" sdist --dist-dir dist
```

## Checking an install

The fastest proof is the validation kit. It needs only the core
install and finishes in seconds.

```bash
cellboundary kit --out-dir first-run-out
```

A good run ends with `Synthetic planted fixtures matched expected: 10/10`
and exit code 0. Those fixtures are synthetic software checks. They
prove the install and gate behaviour on your machine, not any
biological claim. The full first run, with the three next steps
after it, is in the README five minute first run section.

```bash
cellboundary --help
cellboundary kit --help
cellboundary tutorial --help
cellboundary inspect --help
cellboundary explain report.json
```

All three work on a core install. Actually inspecting an h5ad cohort needs the
`h5ad` extra, because reading h5ad metadata needs h5py. Inspect fails
with a clear message when h5py is missing rather than guessing.
