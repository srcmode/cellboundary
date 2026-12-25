# External validation

CellBoundary's internal validation is extensive: adversarial gate
fixtures, privacy export tests, and Transfer Preflight run on real
saved artifacts from CB-011, CB-014 and CB-024-R1, none of which
earned a truthful overall PASS. That is internal validation. It does
not show that an external researcher can install the tool, run it on
their own cohort, and correctly interpret the result.

This document is the protocol for closing that gap. Success criteria
are recorded here before testers are recruited, so the result cannot
be redefined afterwards to match whatever happens.

Status on 2026-12-25. External evaluation is prepared, not done.
No external tester has run the kit yet. Internal runs, including
the synthetic fixtures matching eighteen of eighteen, are not external
validation and must not be described as such.

## Who we need

Three to five external testers who work with single-cell data or saved
biological model artifacts, ideally including:

- at least one person with their own h5ad cohort they can inspect
  locally,
- at least one person who has reused a foundation-model checkpoint or
  saved embedding across cohorts,
- at least one person who did not already know the project.

Testers keep their data. The kit makes no network call, and the
report it produces contains no gene, label, donor or file identity
strings from a real cohort.

## The task

1. Install CellBoundary from a checkout and note how long it took and
   where you got stuck. Python 3.11 or later. There is no PyPI
   package yet, so install from the checkout. The planted kit needs
   no third party package. Own cohort inspection needs the h5ad
   extra.

   ```bash
   git clone --depth 1 --filter=blob:none --sparse \
     https://github.com/srcmode/cellboundary.git
   cd cellboundary
   git sparse-checkout set src docs samples schemas tests scripts configs .github
   python3 -m venv .venv
   . .venv/bin/activate
   python3 -m pip install .
   cellboundary --help
   ```

   That core install has no third party dependencies. It is all the
   planted kit needs. Add the h5ad extra in step 3 only if you run
   your own cohort.
2. Run the planted-defect kit:

   ```bash
   cellboundary kit --out-dir external-validation-out
   ```

   A good run ends with
   `Synthetic planted fixtures matched expected: 18/18` and exit
   code 0. Eighteen synthetic manifest fixture pairs carry known
   expected outcomes. Matching them is not biological proof. The
   kit is a determinism and gate-behaviour check only. It covers a
   planted FAIL for each of the 13 gates, one clean PASS, one benign
   identical pair, one graded-severity truncation scenario, missing
   genes (UNKNOWN), and tampered evidence (UNKNOWN, because overall
   PASS requires VERIFIED evidence). Expectations were verified
   against the engine before shipping, so a full match says the
   software behaves as recorded on your machine. It says nothing
   about sensitivity, specificity, or whether gate verdicts predict
   transfer failure. That needs the prospective gate-validity
   protocol, which is prepared and not registered.
3. If you have a cohort, install the h5ad extra and run the kit
   again with it:

   ```bash
   python3 -m pip install ".[h5ad]"
   ```

   ```bash
   cellboundary kit --out-dir external-validation-own \
     --cohort your-cohort.h5ad \
     --checkpoint scgpt-blood
   ```

   This runs `cellboundary inspect --redacted` locally and records
   only the exit code, overall disposition and per-gate results.
4. Answer the five feedback questions in `tester_report.md` and return
   the report through the external-validation issue template at
   https://github.com/srcmode/cellboundary/issues/new?template=external-validation.yml
   The sparse checkout above includes `.github`, so the template
   is also in your checkout. Do not attach raw patient data.
   Feedback is only for returning testers. If you ran the kit to
   learn the tool, skip it and run your own cohort instead.

## Success criteria, recorded in advance

External validation will be reported as it comes out, including
failures. The predeclared bar for claiming external usability is:

- at least three testers complete the kit without maintainer help,
- every planted scenario matches its expected outcome on every tester
  machine, or each mismatch is filed as a defect with the tester
  report attached,
- at least two testers run their own cohort and can state, in their
  own words, what each non-PASS gate means and what evidence would
  change it,
- no tester reads UNKNOWN as a soft pass after reading their report,
- median install-plus-kit time is under 30 minutes.

Anything short of that is reported as short of that, with the
limiting step named. A tester finding a false PASS is a successful
validation exercise and a defect to fix, not a failed tester.

## What this does not establish

The planted scenarios are synthetic software checks, not biological
evidence. Passing them on an external machine validates installation,
determinism and gate behaviour, not a scientific claim. Own-cohort
runs validate usability and interpretation on data the project did
not select. Scientific external validation also needs a
cohort and checkpoint the project did not choose, analysed under a
preregistered protocol. That remains separate work.

## Attribution and consent

Tester reports are quoted only with permission, with attribution or
anonymously as the tester chooses in the feedback answers. Returned
reports may be committed to the repository only in the redacted form
the kit produces.


## Tester checklist

Before starting, note the time. Record your operating system,
Python version, and whether you needed maintainer help. Help is
allowed, it just changes what the run proves, so record it plainly.

On Windows, activate the virtual environment with
`.venv\Scripts\Activate.ps1` in PowerShell instead of the POSIX
command above. The kit itself is plain Python and makes no network
call.

Return only `tester_report.md` with the five feedback answers
filled in, through the external validation issue template. Do not
attach your cohort, raw patient data, or the scenarios directory.
If a planted scenario mismatches, return the report exactly as
produced and say which step you were on. A mismatch is useful
evidence, not a tester failure.
