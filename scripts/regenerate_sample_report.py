#!/usr/bin/env python3
"""Regenerate the PBMC3k sample report with the current engine.

With --cohort, this reruns inspect on the public PBMC3k file in
redacted mode and replaces samples/inspect_report.json with the
fresh report, schema and verdicts included. Without --cohort it
only re-renders the Markdown from the recorded JSON, which is the
right step after a rendering change and the wrong step after a
verdict change. The header counts are read from the report itself
so the header cannot drift from the verdicts below it.

The cohort file is not in this repository. docs/real_cohort_run.md
gives the download command and the SHA-256 to check before use.
"""

import argparse
import json
import sys
import tempfile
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
recorded report, schema {schema}. It was produced by the current
engine in package version {version}, not re-rendered from an older
verdict. Overall {overall}, {passing} gates passing, {failing}
failing, {unknown} unknown. That is output format only, not gate
validation, and no external user result is claimed. Regenerate the
verdicts with scripts/regenerate_sample_report.py --cohort
pbmc3k.h5ad after any engine change, and the Markdown alone with
no arguments after a rendering change.

This sample supports explain only. The evidence manifests the
report references are not shipped in samples/, so verify-report
on this JSON alone reports that evidence as missing. That is a
limit of the sample bundle, not corruption. Verify needs a fresh
inspect run with its evidence directory. The real cohort run
page gives that sequence. Inside the report, evidence integrity
reads VERIFIED, meaning the evidence files present at run time
matched the digests recorded in the report. Verify-report on an
unsigned report says CONSISTENT_UNAUTHENTICATED with exit 12,
because consistency inside an unsigned report does not
authenticate the report itself. Both are true on their own
basis.

Operation checkpoint_to_cohort means the cohort was checked
against the built in scgpt-blood checkpoint contract, which is
the reference side below. The older sample used
bounded_pipeline_comparison, which meant cohort to cohort and
asked the checkpoint contract for cohort evidence it cannot have.
Reference side missing fields are therefore the checkpoint
publisher or maintainer side of the queue, not fields the cohort
holder can supply from their file. The explain section names the
owner of every missing field.

Read the truncation UNKNOWN with its caveat. Gene vocabulary
overlap is UNKNOWN here because no checkpoint vocabulary file was
supplied, so the 240 cells above the token limit are counted on
detected genes before vocabulary mapping. That is an upper bound
on truncation exposure, not proof that 240 cells lose vocabulary
genes, and an upper bound cannot support FAIL. Supplying the
vocabulary file from your own copy of the model is what bounds
it exactly. An earlier sample headlined FAIL on that upper bound.
That headline was wrong and this sample replaces it.

"""


def header(report):
    gates = report["gates"]
    counts = {result: sum(1 for gate in gates
                           if gate["result"] == result)
              for result in ("PASS", "FAIL", "UNKNOWN")}
    return HEADER.format(
        schema=report["schema_version"], version=__version__,
        overall=report["overall_disposition"],
        passing=counts["PASS"], failing=counts["FAIL"],
        unknown=counts["UNKNOWN"])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cohort", type=Path,
        help="Public PBMC3k h5ad file. Reruns inspect and "
             "replaces the recorded JSON verdicts.")
    args = parser.parse_args()
    json_path = ROOT / "samples" / "inspect_report.json"
    if args.cohort is not None:
        from cellboundary.inspect import inspect_cohort
        with tempfile.TemporaryDirectory() as tmp:
            report, _record, _out = inspect_cohort(
                args.cohort, "scgpt-blood", Path(tmp) / "inspect",
                redacted=True)
        json_path.write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n")
        print(f"Wrote {json_path} from a fresh inspect run.")
    report = json.loads(json_path.read_text())
    text = header(report) + render_markdown(report)
    out = ROOT / "samples" / "inspect_report.md"
    out.write_text(text)
    print(f"Wrote {out} from recorded JSON, package version "
          f"{__version__}, overall {report['overall_disposition']}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
