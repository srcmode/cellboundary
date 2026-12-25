#!/usr/bin/env python3
"""Summarise a CellBoundary report for CI and gate the pipeline on it.

Reads a Transfer Preflight or inspect report.json, prints one line
per gate, writes GitHub Actions step-summary markdown, and exits with
the CellBoundary contract: 0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid
input. UNKNOWN blocks the pipeline exactly like FAIL does for exit
purposes, but with its own code so CI can tell "evidence missing"
apart from "evidence says no". UNKNOWN is not a soft pass.

No network call. The report is read, never modified. The report
must pass the same strict report contract that explain and
verify-report enforce, loaded through the cellboundary package.
Run it from a checkout or with cellboundary installed. A tampered
report, one with gate results edited, extra fields added, or an
overall PASS its gates do not support, is invalid input here too,
never printed as a gate table a reader might trust.

Usage in GitHub Actions:

    - name: CellBoundary preflight
      run: |
        cellboundary preflight --reference ref.json --candidate cand.json \\
          --json-out report.json --markdown-out report.md \\
          --evidence-base evidence || true
        python3 scripts/preflight_ci_summary.py report.json

The summary script appends to $GITHUB_STEP_SUMMARY when that
environment variable is set, or to --github-summary PATH when given.
Otherwise the markdown is printed to stdout after the text summary.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

EXIT_CODES = {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}


class InvalidReport(ValueError):
    """The report cannot be trusted as a CellBoundary report."""


def load_report(path: Path) -> dict:
    """Load a report under the full report contract.

    This is the same loader explain and verify-report use, with
    its size cap, strict JSON parsing, and validate_report checks
    on every gate, reason code, and top level field. Anything
    less let a tampered report print an all PASS gate table in
    CI while the product itself rejected the same file.
    """
    # A checkout run finds the package under src beside this
    # script. An installed package is found the usual way. If
    # neither is available the summary fails closed rather than
    # falling back to a weaker check of its own.
    src = Path(__file__).resolve().parents[1] / "src"
    if src.is_dir() and str(src) not in sys.path:
        sys.path.insert(0, str(src))
    try:
        from cellboundary.transfer_preflight import (
            load_report as _load_report)
    except ImportError as error:
        raise InvalidReport(
            "the cellboundary package is not available, so the "
            "report cannot be validated. Run this script from a "
            "checkout or install cellboundary first.") from error
    try:
        return _load_report(path)
    except (OSError, ValueError) as error:
        message = str(error)
        if message.startswith("invalid report: "):
            message = message.removeprefix("invalid report: ")
        raise InvalidReport(message) from error


def _next_step(gate: dict) -> str:
    if gate["result"] == "PASS":
        return ""
    actions = gate.get("corrective_actions") or []
    if actions and isinstance(actions[0], str):
        return actions[0]
    missing = gate.get("missing_information") or []
    if missing:
        return f"missing evidence: {', '.join(str(item) for item in missing[:3])}"
    findings = gate.get("findings") or []
    if findings and isinstance(findings[0], str):
        return findings[0]
    return ""


def render_text(report: dict) -> str:
    lines = [f"overall: {report['overall_disposition']}"]
    for gate in report["gates"]:
        line = f"{gate['gate']}: {gate['result']}"
        step = _next_step(gate)
        if step:
            line += f" -- {step}"
        lines.append(line)
    return "\n".join(lines)


def render_markdown(report: dict) -> str:
    overall = report["overall_disposition"]
    lines = [
        "## CellBoundary preflight",
        "",
        f"**Overall: {overall}**",
        "",
    ]
    if overall == "UNKNOWN":
        lines += [
            "UNKNOWN means the proof is not there. It is not a soft pass.",
            "",
        ]
    lines += [
        "| Gate | Result | What to do next |",
        "| --- | --- | --- |",
    ]
    for gate in report["gates"]:
        step = _next_step(gate).replace("|", "\\|").replace("\n", " ")
        lines.append(f"| {gate['gate']} | {gate['result']} | {step} |")
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Summarise a CellBoundary report and gate CI on it.")
    parser.add_argument("report", type=Path, help="Path to report.json")
    parser.add_argument(
        "--github-summary", type=Path, default=None,
        help="Append step-summary markdown to this file. Defaults to "
             "$GITHUB_STEP_SUMMARY when set.")
    args = parser.parse_args(argv)

    try:
        report = load_report(args.report)
    except InvalidReport as exc:
        print(f"invalid report: {exc}", file=sys.stderr)
        return 2

    print(render_text(report))
    markdown = render_markdown(report)
    summary_path = args.github_summary
    if summary_path is None and os.environ.get("GITHUB_STEP_SUMMARY"):
        summary_path = Path(os.environ["GITHUB_STEP_SUMMARY"])
    if summary_path is not None:
        try:
            with summary_path.open("a") as handle:
                handle.write(markdown)
        except OSError as error:
            reason = error.strerror or "the file could not be written"
            print(f"summary file could not be written. {reason}.",
                  file=sys.stderr)
            return 2
    else:
        print()
        print(markdown)
    return EXIT_CODES[report["overall_disposition"]]


if __name__ == "__main__":
    raise SystemExit(main())
