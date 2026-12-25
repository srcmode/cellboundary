#!/usr/bin/env python3
"""Regenerate samples/inspect_report.md from the recorded JSON.

The JSON is the recorded PBMC3k pilot inspect output and is not
rewritten. The Markdown is rendered with current code so the sample
a stranger opens first matches what the tool prints today, decision
first, with UNKNOWN owners named. Run after any report rendering
change. tests/test_remediation.py fails if the sample goes stale.
"""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary import __version__  # noqa: E402
from cellboundary.transfer_preflight import render_markdown  # noqa: E402

HEADER = """# Sample inspect output

Generated locally from the public PBMC3k pilot file in this project
with redacted mode. Command was cellboundary inspect on the pilot
h5ad against scgpt-blood. Metadata only. No raw counts and no raw
cell or donor identifiers are included.

The JSON beside this file, samples/inspect_report.json, is the
recorded report, schema 1.2. This Markdown was regenerated from
that JSON with the current report renderer in package version
{version}, so it matches what explain and report markdown print
today. Regenerate it with scripts/regenerate_sample_report.py
after any rendering change. The recorded verdicts did not change.
Overall FAIL, 0 gates passing, 1 failing, 12 unknown. That is
output format only, not gate validation, and no external user
result is claimed.

Operation bounded_pipeline_comparison means the cohort was checked
as a candidate against the built in scgpt-blood checkpoint
contract, which is the reference side below. Reference side
missing fields are therefore the checkpoint publisher or
maintainer side of the queue, not fields the cohort holder can
supply from their file. The explain section names the owner of
every missing field.

Read the truncation FAIL with its caveat. Gene vocabulary overlap
is UNKNOWN here because no checkpoint vocabulary file was
supplied, so the 240 cells above the token limit are counted on
detected genes. That is an upper bound on truncation exposure,
not proof that 240 cells lose vocabulary genes. Supplying the
vocabulary file from your own copy of the model is what bounds
it exactly.

"""


def main() -> int:
    report = json.loads(
        (ROOT / "samples" / "inspect_report.json").read_text())
    text = HEADER.format(version=__version__) + render_markdown(report)
    out = ROOT / "samples" / "inspect_report.md"
    out.write_text(text)
    print(f"Wrote {out} from recorded JSON with current renderer, "
          f"package version {__version__}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
