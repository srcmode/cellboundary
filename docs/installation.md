# Installation

CellBoundary declares Python 3.11 or newer. Only Python 3.12 on
Ubuntu is proven by CI today, and the package classifiers name
only 3.12 for that reason. The core install has no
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

## Compatibility, stated exactly

Declared, locally tested and CI-verified are three different
claims. They are kept separate here so none borrows strength
from another.

| Combination | State |
| --- | --- |
| Python 3.11 or newer, core install | Declared in `requires-python`. A floor, not a test result |
| Ubuntu, Python 3.12, science stack | CI-verified. The one active CI job |
| Ubuntu, Python 3.12, core wheel, h5ad, parquet | Tested locally on 2026-12-25 in clean virtual environments. Not CI-verified |
| Ubuntu and macOS, Python 3.11 and 3.13, core | Unverified. Prepared in docs/workflows, not active |
| macOS, any Python | Unverified. No macOS run exists |
| Windows, any Python | Not claimed and not tested |

The prepared matrix workflow in docs/workflows covers the
unverified rows. It proves nothing until the repository owner
copies it into .github/workflows and a run passes. The date of
that first green matrix run belongs here when it exists. It is
blank today because no such run exists. Only then do the
Python 3.11 and 3.13 classifiers return to pyproject.toml.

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
range, `pyarrow>=14,<28`. Parquet privacy was verified locally on
2026-12-25 with pyarrow 27.0.0 on Python 3.12.3. The cap stops at
the newest major actually run. Raise it only after the parquet
path passes on the new major. GitHub CI confirmation waits on the
wider workflow file.

Known skew in the optional stacks, stated plainly. The
`foundation` extra resolves torch from PyPI, while
`requirements-foundation.txt` pins the CPU build from the PyTorch
CPU index. Same name, two different torch builds, so record which
route a run used. The `science` extra repeats the h5py pin from
the `h5ad` extra on purpose, so science alone can read h5ad. The
`all` extra is a self reference that combines the other extras.
The pinned requirements files record versions used together on
CPython 3.12. They were not re-verified in a clean environment
for every release, so treat a resolution failure there as a
finding to report, not as a surprise to hide. CI today is one
Ubuntu Python 3.12 job. The package classifiers name only Python
3.12, the version active CI proves. `requires-python` allows 3.11
or newer as a compatibility floor, which is not a CI claim.
Python 3.11 and 3.13 may work. Nothing here proves it yet. The
3.11 and 3.13 classifiers return only after the owner activates
the matrix workflow in docs/workflows and a run passes on those versions
and on macOS.

## Building distributions

```bash
.venv/bin/pip install -r requirements-dev.txt
.venv/bin/python -m build
```

That writes a wheel and a source distribution to `dist/`. The wheel holds
the `cellboundary` package, including the `kit` and `tutorial`
commands and the packaged schemas. It does not hold the docs,
the sample report, the real cohort run page, the audit page or
the external usability protocol. A wheel only user gets commands
and help text, not the guided first run. That guidance stays in
the repository. This is readiness only. No wheel is published
yet, so today the wheel exists only if you build it. The source
distribution also holds the README, licence, citation file,
requirements files, this guide, schemas, samples, configs, tests,
the gate-validity protocol with both templates, and both
gate-validity scripts, so the shipped protocol can be run from an
unpacked sdist. The outcome script needs numpy and scipy, from
the `science` extra. Experiment outputs, results and raw data
stay out.

Building from a checkout normally uses pip build isolation,
which downloads setuptools 77 or newer and wheel 0.42 or newer
as declared in `pyproject.toml`. That download needs network
access even though the core package has no runtime dependencies.
With setuptools 77 or newer and wheel already installed, both
distributions build with no network access. An older setuptools
will fail the offline build. That is the declared floor, not a
broken package. Check it with `python3 -c "import setuptools;
print(setuptools.__version__)"` before blaming the build.

```bash
python3 -m pip wheel . --no-deps --no-build-isolation -w dist
python3 -c "from setuptools import setup; setup()" sdist --dist-dir dist
```

## Checking an install

Check the command runs, then run it on a real cohort file. The
README first run downloads the public PBMC3k file, checks its
SHA-256, inspects it and explains the result. That is the check
that matters. It ends UNKNOWN with exit 11, and that is the
correct result on that file today.

```bash
cellboundary --version
cellboundary --help
cellboundary inspect --help
cellboundary explain --help
```

Inspecting an h5ad cohort needs the `h5ad` extra, because
reading h5ad metadata needs h5py. Inspect fails with a clear
message when h5py is missing rather than guessing.

The synthetic kit is a secondary mechanics check only. It proves
the software matches fixtures this project invented. It is not
the first run and it is not biological evidence.

```bash
cellboundary kit --out-dir mechanics-out
```

A good mechanics run ends with
`Synthetic planted fixtures matched expected: 18/18` and exit
code 0. No time is claimed for any of this. No external tester
has timed an install yet.
