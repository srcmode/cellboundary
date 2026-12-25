# CellBoundary 0.1.0 release notes draft

This is a draft. No release has been cut, no tag exists and no
PyPI package exists yet. The owner updates the status lines in
this file on the day a release is made and removes anything the
finished setup has made untrue before posting it. Nothing here
may be posted as if the release already exists.

## What this is

CellBoundary checks whether a saved single cell artifact can be
reused for a named operation on a new cohort, and it shows the
evidence behind that decision. It builds the manifests from
artifact metadata and reads metadata only. It does not read
expression values.

Thirteen gates each come back PASS, FAIL or UNKNOWN. UNKNOWN
means the proof is not there. It is not a soft pass and it
blocks PASS. Every FAIL and UNKNOWN gate names what to fix or
what evidence would change the result.

PASS covers the recorded fields only. It is not biological
safety and it is not clinical validity. VERIFIED means the
evidence files match their recorded hashes and their parsed
measured values match the recorded claims. COMPATIBLE covers
recorded checkpoint metadata only.

## Alpha status, stated plainly

This is early research software. The package classifiers name
it Alpha and that is the right word.

There are no external users yet and no external tester report
has been received. Gate validity is unproven. Nobody has yet
shown that these verdicts predict transfer failure on real
pairs, and this release does not claim otherwise.

Four checkpoint contracts are built in, two scGPT and two
Geneformer. Wider biomedical AI or omics coverage is not
claimed. Inspecting a cohort against a built in contract will
usually end UNKNOWN or FAIL today, because reference side and
pretraining evidence often does not exist in the cohort file.
That UNKNOWN is the work queue, not a defect to hide.

The real public PBMC3k pilot report is UNKNOWN overall, with
1 gate passing, 0 failing and 12 unknown. The validation kit
is a synthetic mechanics check with planted scenarios. It ends
18 of 18 when the software behaves as recorded. It says
nothing biological and it is not the first run. The first run
in the README uses a real public cohort file.

## What is proven today

Python 3.12 on Ubuntu is the proven setup. Active CI is one
Ubuntu Python 3.12 job. A wider matrix covering Ubuntu and
macOS with Python 3.11 to 3.13, plus science, h5ad and parquet
jobs, is prepared in docs/prepared_workflows. It is not active
until the owner copies it into place and a run passes. Other
platforms and Pythons are unproven until then, and Windows is
unproven today.

The core has no third party dependencies. Reading h5ad
metadata needs the h5ad extra. Reading parquet metadata needs
the parquet extra. The defect register records sixteen
defects found by adversarial privacy and acceptance testing.
All sixteen are fixed and verified locally, including the
parquet privacy test with pyarrow present. CI confirmation of
the parquet result still waits on the owner activating the
prepared workflow. Ten further behaviours are recorded in the
register as documented observations rather than defects. They
are listed there so a future decision can revisit them with
eyes open.

## Install

Until a PyPI package is published and verified from a clean
environment, install from a checkout as the README describes.
Do not present pip install cellboundary as working before
that verification exists. After publication, this section
should name the exact version that was verified and the date
it was checked.

## What feedback would help

Run the README first run on a real cohort file you are allowed
to use. Report where the UNKNOWN queue was wrong, unclear or
impossible to clear, and attach a redacted report rather than
raw data. A report that a gate passed something it should have
blocked is the most useful report this project can receive.
