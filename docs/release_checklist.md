# Release checklist

For the repository owner. Nothing here publishes automatically.
The wider CI workflow sits at
`docs/workflows/ci.yml`. It is not active. It still needs
the repository owner to copy it to `.github/workflows/ci.yml`,
replacing the current file, because workflow files cannot be
pushed through the GitHub App. Until then CI is one Ubuntu job on
Python 3.12, with no macOS matrix and no parquet job, and
no CI matrix is claimed. D15 is resolved locally with pyarrow present.
CI confirmation of D15 is still pending. The PyPI publish workflow
sits at `docs/workflows/publish.yml` and still
needs the repository owner to copy it to
`.github/workflows/publish.yml`.
Once added, it runs only when a GitHub Release is published, verifies the release
tag matches the package version, builds before publishing, and
uses OIDC Trusted Publishing with no stored PyPI token. It cannot
publish anything until the owner setup below is done and a release
is created. No PyPI package exists yet.

## CI coverage record

Fill this in from a real run, never from the prepared file.

- Declared: Python 3.11 or newer in `requires-python`.
- Locally tested: Ubuntu Python 3.12 core wheel, h5ad and
  parquet jobs on 2026-12-25, in clean virtual environments.
  Local runs are not CI confirmation.
- CI-verified today: Ubuntu Python 3.12 science stack only,
  the one active job.
- Unverified: macOS, Python 3.11, Python 3.13, Windows.
  Windows is not claimed.
- First green wider matrix run: date and run link to be
  recorded here by the owner after copying the workflow file.
  Blank until that run exists.

## Before the first PyPI release (owner-only setup)

These steps need the owner's PyPI and GitHub accounts. They cannot
be done from a checkout, and no token should ever be pasted into
the repository, an issue, or a chat.

1. Copy `docs/workflows/publish.yml` to
   `.github/workflows/publish.yml` and
   `docs/workflows/ci.yml` to `.github/workflows/ci.yml`,
   replacing the current CI file. Add
   `.github/workflows/publish.yml` to the `MANIFEST.in` workflow
   include line, which today names the active CI file and both
   copies in docs/workflows but not the active publish file. Keep the
   copies in docs/workflows in step with the active files until the tests
   that read them are updated, or the two will drift apart.
   Recheck the action versions in both files on the day they are
   copied. Files age while they wait, and the versions
   named today were checked on 2026-12-25. Confirm the first
   matrix run is green before claiming CI coverage on any Python
   or OS. Green has to include the import assertion steps in the
   science, h5ad and parquet jobs. Without those steps a missing
   optional dependency turns its tests into skips and the job
   still passes with nothing proven.
   Only then restore the Python 3.11 and 3.13 classifiers in
   `pyproject.toml`, which today name only the CI-proven 3.12.
2. Create a PyPI account if needed and enable two-factor
   authentication.
3. Check that the project name `cellboundary` is available on PyPI.
   If it is taken, stop and choose a distribution name deliberately,
   the import package and CLI name do not have to change, but
   `pyproject.toml`, this checklist and the publish workflow
   environment URL must agree before any release.
4. Add a **pending publisher** on PyPI (Account settings, then
   Publishing, then Add a pending publisher) with exactly:
   - PyPI project name: `cellboundary`
   - Owner: `srcmode`
   - Repository name: `cellboundary`
   - Workflow name: `publish.yml`
   - Environment name: `pypi`
5. In GitHub repository settings, create an environment named
   `pypi`. Optionally add required reviewers so a human approves
   each publication after the release is created.
6. Confirm no PyPI API token is stored in repository secrets.
   Trusted Publishing uses OIDC (`id-token: write` on the publish
   job only), a stored token is unnecessary attack surface.

A pending publisher creates the PyPI project on first successful
publication. If step 1 is not done, no publish workflow exists and
publishing a GitHub Release uploads nothing and builds nothing.
If step 1 is done but step 4 is not, publishing a release builds
the distributions and then fails at the publish step. That failure
is safe. Nothing is uploaded.

## Cutting a release

1. Decide the version. Semantic Versioning: breaking report,
   schema or CLI changes bump major once past 1.0, new gates,
   commands or checkpoint contracts bump minor, fixes bump patch.
2. Bump the version in all three places, which must agree:
   `pyproject.toml` (`project.version`),
   `src/cellboundary/__init__.py` (`__version__`), and
   `CITATION.cff` (`version`, and add `date-released` only when
   the release actually exists. It is absent today because no
   release has been cut).
   `tests/test_release_readiness.py` fails if they drift.
3. Move the `Unreleased` entries in `CHANGELOG.md` under a new
   heading with the version and date, and update the compare
   links. Entries describe what shipped, not what is planned.
4. Run the full test suite and confirm CI is green. Today that is
   the single Ubuntu Python 3.12 job, with no macOS matrix and no
   parquet job. D15 is resolved locally, CI confirmation pending.
   After the owner adds the wider workflow files, this step also
   covers the core matrix (Ubuntu and macOS, Python 3.11 to 3.13),
   the science job, the h5ad job and the parquet job. Read what
   each job proves before claiming it. The core matrix builds the
   wheel, installs it alone and runs the kit, the tutorial and a
   named unit subset on each Python and OS. It does not run the
   whole suite on each cell. The science, h5ad and parquet jobs
   run on Ubuntu with Python 3.12 only. The science job installs
   no pyarrow and no foundation stack, so it proves neither the
   parquet path nor the torch encoder path. When the parquet job
   passes with its pyarrow import assertion in the log, record
   that run in `docs/defect_register.md` and only then call D15
   CI confirmed. Do not claim CI coverage before the run is
   green.
5. Build locally and inspect the artifacts before tagging:

   ```bash
   python -m pip install build
   python -m build
   ls dist/
   ```

   The wheel holds the `cellboundary` package, including the
   `kit` and `tutorial` commands and the packaged schemas. It
   does not hold the docs, sample report or audit page, so do
   not describe a wheel install as carrying the guided first
   run. The sdist
   also holds README, licence, citation, changelog,
   requirements files, installation and release docs, schemas,
   samples and tests. Experiments, results and raw data stay out
   (`MANIFEST.in` prunes them). Install the wheel into a fresh
   virtual environment and run `cellboundary --help`,
   `cellboundary kit --out-dir mechanics-out`,
   `cellboundary tutorial --out-dir tutorial-out` and
   `cellboundary schemas` from outside the checkout, with no
   `scripts/` directory available. The kit is a synthetic mechanics check and must end 18/18. It is not the first run.
6. Commit the version bump, tag it `vX.Y.Z` exactly matching the
   package version, and push the tag. `publish.yml` verifies the tag against `pyproject.toml`
   and fails on mismatch. Do not tag a PyPI release before the owner setup above is done.
7. Create a GitHub Release from that tag, with notes taken from
   the changelog entry. A draft for the first release is at
   `docs/release_notes_0.1.0.md`. It is a draft, not a release.
   Update its status lines on the day, and remove any line that
   the finished setup has made untrue, before posting it.
   Publishing the release is the action that triggers PyPI
   publication. The publish workflow first checks the tag
   against the package version and runs the release readiness
   and packaging tests. A red check there stops the build and
   nothing is uploaded.
   Approve the `pypi` environment deployment if required
   reviewers are configured.
8. After publication, verify from a clean environment:
   `pip install cellboundary`, `cellboundary --version`,
   `cellboundary kit --out-dir mechanics-out` and
   `cellboundary tutorial --out-dir tutorial-out`, from outside
   any checkout. Only then update the README and installation
   docs, which today say there is no PyPI package yet. Record
   the PyPI version and date in the changelog if anything
   differed from the plan.

Never re-upload a version that already exists on PyPI, and never
delete and recreate a tag that a release was published from. Fix
forward with a new patch version.

## Bioconda listing prerequisites

Bioconda comes after PyPI, because the recipe needs a stable
source URL and checksum.

- A published PyPI sdist for the exact version, with its SHA-256.
- A recipe (`meta.yaml`) in a pull request to
  `bioconda/bioconda-recipes`: package name, version, source URL
  and `sha256`, `noarch: python` (the core is pure Python, do not
  bundle foundation-model dependencies), licence MIT, and a test
  section that imports `cellboundary` and runs
  `cellboundary --help`.
- Runtime requirements limited to Python >=3.11 for the core
  recipe. Optional extras (h5py, pyarrow, scientific stack) are
  not conda requirements of the core package, document them
  instead of forcing them on every installer.
- Respond to BiocondaBot lint and review comments on the recipe
  PR. Listing is maintained by version-bump PRs per release.

## scverse ecosystem listing prerequisites

The scverse ecosystem list is discovery, not endorsement. Known
requirements to satisfy before opening the listing pull request:

- OSI licence (MIT: done), versioned releases (this checklist),
  installable from PyPI and/or Bioconda (above), automated tests
  and CI (one Ubuntu Python 3.12 job today, no macOS matrix
  until the owner adds the wider workflow file and a run passes).
- API documentation a new user can follow without reading source.
- Uses AnnData/MuData/SpatialData where appropriate, or a clear
  explanation in the listing pull request. CellBoundary reads h5ad
  metadata only and never expression values, the AnnData-facing
  example and that explanation are the honest way to meet this
  criterion. Do not re-platform the package just for the listing.
- A code of conduct and maintainer consent for the listing.
- The listing itself is a `meta.yaml` pull request to the
  scverse ecosystem-packages repository.

## What not to do

- Do not store a PyPI token in GitHub secrets, Trusted Publishing
  exists precisely to avoid that.
- Do not publish from a branch, a pull request, or a manual
  workflow run. Release-only is deliberate.
- Do not claim Bioconda or scverse listing before the respective
  pull requests merge, and do not describe listing as endorsement
  or validation.
- Do not claim D15 is CI confirmed until the parquet CI job has
  actually run green with pyarrow installed. Local resolution is
  already recorded in `docs/defect_register.md`.
