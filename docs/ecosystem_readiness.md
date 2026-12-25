# Ecosystem readiness drafts

Status on 2026-12-25. Nothing on this page has been submitted.
There is no PyPI package yet, no Bioconda recipe has been opened
and no scverse listing request has been made. This page holds
the draft text for those steps so the wording is settled before
any of them is real, and so nobody mistakes a draft for a
listing. The order of operations and the owner gates are in
[release_checklist.md](release_checklist.md). Bioconda and
scverse both come after a verified PyPI release, because both
need a stable published source to point at.

## Conda recipe draft, not submitted

The core package is pure Python with no third party runtime
dependencies, so the recipe is a noarch Python recipe. The
optional extras stay out of the recipe. A conda user who needs
to inspect h5ad files installs h5py separately, the same way a
pip user installs the h5ad extra. Forcing the scientific stack
on every installer would misstate what the core needs.

Two fields cannot be written yet and are deliberately absent
from the draft below. The source URL and its SHA-256 come from
the published PyPI source distribution for the exact version
being packaged, and no such distribution exists today. Writing
an invented checksum would be worse than leaving the gap named.
Both fields are filled from the real sdist at submission time,
and the version is set to that same release.

```yaml
package:
  name: cellboundary
  version: "0.1.0"

source:
  # url and sha256 are taken from the published PyPI sdist at
  # submission time. No PyPI release exists yet.

build:
  noarch: python
  number: 0
  script: "{{ PYTHON }} -m pip install . --no-deps --no-build-isolation -vv"

requirements:
  host:
    - python >=3.11
    - pip
    - setuptools >=77
    - wheel >=0.42
  run:
    - python >=3.11

test:
  imports:
    - cellboundary
  commands:
    - cellboundary --help

about:
  home: https://github.com/srcmode/cellboundary
  license: MIT
  license_file: LICENSE
  summary: Metadata-only preflight checks before reusing computational biology artifacts on a new cohort
  description: |
    CellBoundary checks whether a saved single-cell computational artifact
    can be reused on a new cohort before the comparison is run.
    It reads recorded metadata and evidence only, never
    expression values, and returns PASS, FAIL or UNKNOWN across
    thirteen gates. UNKNOWN means the proof is missing. It is
    not a soft pass. Gate validity is unproven and no external
    users have reported yet.
  doc_url: https://github.com/srcmode/cellboundary/blob/main/docs/README.md
  dev_url: https://github.com/srcmode/cellboundary

extra:
  recipe-maintainers:
    - srcmode
```

Before this recipe is opened as a pull request to
bioconda-recipes, the PyPI sdist for the version must exist and
be verified from a clean environment, the source URL and
checksum must be filled from that sdist, and the recipe must
pass BiocondaBot lint. Listing is then maintained by version
bump pull requests per release. Until the pull request merges,
no conda install command may be documented as working.

## scverse listing text draft, not submitted

The scverse ecosystem list is discovery, not endorsement, and
the listing text must not read as either endorsement or
validation. Draft entry text, written to be accurate on the day
it is submitted and no earlier.

Name. CellBoundary.

One line description. Metadata-only preflight checks before
reusing a saved single-cell computational artifact on a new cohort,
returning PASS, FAIL or UNKNOWN with the missing evidence
named.

Longer description. CellBoundary is a transfer readiness and
evidence gate for single cell artifact reuse. Given a saved
artifact and a new cohort, it checks thirteen gates covering
gene vocabulary, input scale, truncation, donor leakage,
pretraining overlap, label compatibility and related recorded
evidence, and it blocks with UNKNOWN where proof is missing
rather than guessing. It reads h5ad metadata only and never
expression values, so it sits beside AnnData based workflows
rather than inside them. It does not train models, embed cells
or judge biological truth. Gate validity is unproven, there are
no external users yet, and the prospective protocol that would
test whether verdicts predict transfer failure is prepared but
not registered.

Why it is not built on AnnData objects. The tool inspects
recorded metadata and evidence packs for artifacts that may
have been produced outside any AnnData workflow, including
saved probabilities and bounded pipeline outputs. Reading h5ad
metadata directly keeps the core install dependency free and
avoids loading expression data the checks never use. The
AnnData tutorial in this repository is the worked example for
AnnData users.

Known gaps against the listing requirements today. There is no
PyPI or Bioconda install yet, which the drafts above wait on.
Automated tests run in one Ubuntu Python 3.12 CI job, with no
macOS matrix until the owner activates the workflow in docs/workflows
and a run passes. There is no code of conduct file in the
repository yet. Maintainer consent for the listing has not been
recorded. Each gap closes before a listing pull request is
opened, and the description above is rechecked against reality
at that point rather than reused on trust.

## What not to claim

Do not claim a PyPI, Bioconda or scverse listing before the
respective release or pull request is merged and verified. Do
not describe a listing as endorsement, validation or evidence
that the gates predict transfer failure. If any sentence on
this page stops being true, fix the sentence in the same change
that made it false.
