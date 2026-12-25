# External usability protocol

CellBoundary has internal validation. It has no external users
yet and no external tester report has been received. Internal
runs do not show that an external researcher can install the
tool, run it on a real cohort and correctly interpret the
result. This protocol tests that. It is a usability protocol,
not gate validation. Whether verdicts predict transfer failure
is a separate prospective question and remains unproven.

Success criteria are recorded here before testers are recruited,
so the result cannot be redefined afterwards to match whatever
happens.

Status on 2026-12-25. Prepared, not done. No external tester
report has been received. Synthetic fixture matching is not
external validation and must not be described as such.

## Who we need

Three to five external testers who work with single cell data or
saved biological model artifacts, ideally including at least
one person with their own h5ad cohort they can inspect locally,
at least one person who has reused a foundation model
checkpoint or saved embedding across cohorts, and at least one
person who did not already know the project.

Testers keep their data. Inspect runs locally and makes no
network call. Redacted mode pseudonymizes gene, label, column
name and source identity strings with keyed tokens. That is
pseudonymization, not anonymization. Review any report before
sharing it, and do not forward it on the strength of a privacy
guarantee this page does not make.

## The task

1. Install CellBoundary from a checkout and note how long it
   took and where you got stuck. Python 3.12 on Ubuntu is the
   proven setup. There is no PyPI package yet.

   ```bash
   git clone --depth 1 --filter=blob:none --sparse \
     https://github.com/srcmode/cellboundary.git
   cd cellboundary
   git sparse-checkout set src docs samples schemas .github
   python3 -m venv .venv
   . .venv/bin/activate
   python3 -m pip install ".[h5ad]"
   cellboundary --help
   ```

   On Windows PowerShell, activate with
   `.venv\Scripts\Activate.ps1` instead. Windows is unproven.
   Say so in your report if that is where you ran it.

2. Run the real cohort first. Download the exact public PBMC3k
   file, check the checksum, inspect it and explain it.

   ```bash
   curl -L -o pbmc3k.h5ad https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad
   sha256sum pbmc3k.h5ad
   cellboundary inspect pbmc3k.h5ad --checkpoint scgpt-blood \
     --redacted --out-dir inspect-out
   echo "inspect exit $?"
   cellboundary explain inspect-out/report.json
   echo "explain exit $?"
   ```

   The SHA-256 must be
   `0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38`.
   Inspect and explain should both exit 11. Overall UNKNOWN, one
   gate passing, none failing, twelve unknown. Explain should
   open with NOT APPROVED and should say that PASS is not
   reachable from your side alone on this report. If your run
   differs, that difference is the finding. Report it exactly.

3. If you have your own cohort, inspect it the same way, in
   redacted mode, and explain the report. This is the run that
   matters most, because the project did not select your cohort.
   Say in your own words what each non PASS gate means, who owns
   supplying the missing evidence, and whether the result would
   change a decision of yours. If it would not, say that plainly.
   That answer is as useful as a yes.

4. Optional, after the real runs. The synthetic kit is a
   mechanics sanity check only.

   ```bash
   cellboundary kit --out-dir mechanics-out
   ```

   A good mechanics run ends with
   `Synthetic planted fixtures matched expected: 18/18` and exit
   code 0. Matching fixtures this project invented, with expected
   outcomes recorded against the same engine, proves the software
   behaves as recorded on your machine. It proves nothing about
   your cohort. It is not biological evidence and says
   nothing about gate
   validity. A mismatch is a defect to file, not a tester
   failure.

5. Return your report through the external validation issue
   template at
   https://github.com/srcmode/cellboundary/issues/new?template=external-validation.yml
   Include your operating system, Python version, install time,
   where you got stuck, whether you needed maintainer help, the
   PBMC3k exit codes and gate counts you saw, and your own cohort
   interpretation if you ran one. Attach only a redacted report
   you have reviewed. Do not attach raw patient data, your
   cohort file or anything under a confidentiality agreement.

## Success criteria, recorded in advance

Results will be reported as they come out, including failures.
The predeclared bar for claiming external usability is:

- at least three testers complete the PBMC3k inspect and explain
  run without maintainer help, and their exit codes and gate
  counts match this page or every mismatch is filed as a defect,
- at least two testers run their own cohort and can state, in
  their own words, what each non PASS gate means, who owns the
  missing evidence and whether PASS was reachable from their
  side alone,
- no tester reads UNKNOWN as a soft pass after reading their
  report,
- at least one tester states whether the result would change a
  real decision, yes or no, with a reason,
- median install plus PBMC3k run time is under 30 minutes. No
  shorter time is claimed before a tester measures it.

Synthetic kit matching is not in the bar. It is a mechanics
check that can only find defects. Anything short of the bar is
reported as short of that, with the limiting step named. A
tester finding a false PASS is a successful exercise and a
defect to fix, not a failed tester.

## What this does not establish

Own cohort runs validate usability and interpretation on data
the project did not select. They do not validate the gates.
Scientific external validation also needs a cohort and
checkpoint the project did not choose, analysed under a
preregistered protocol with verdicts frozen before outcomes are
measured. That remains separate work and no result is claimed
for it here.

## Attribution and consent

Tester reports are quoted only with permission, with
attribution or anonymously as the tester chooses. Returned
reports may be committed to the repository only in the redacted
form the tester reviewed and sent.

## Tester checklist

Before starting, note the time. Record your operating system,
Python version and whether you needed maintainer help. Help is
allowed. It changes what the run proves, so record it plainly.

Return only the answers above and, if you choose, a reviewed
redacted report. Do not attach your cohort or raw patient data.
If a step fails, return what you saw exactly as produced and
say which step you were on. A failure is useful evidence, not a
tester failure.
