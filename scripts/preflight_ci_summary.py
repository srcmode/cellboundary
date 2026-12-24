#!/usr/bin/env python3
"""Summarise a CellBoundary report for CI and gate the pipeline on it.

Reads a Transfer Preflight or inspect report.json, prints one line
per gate, writes GitHub Actions step-summary markdown, and exits with
the CellBoundary contract: 0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid
input. UNKNOWN blocks the pipeline exactly like FAIL does for exit
purposes, but with its own code so CI can tell "evidence missing"
apart from "evidence says no". UNKNOWN is not a soft pass.

Standard library only. No network call. The report is read, never
modified. A report claiming overall PASS while any gate is FAIL or
UNKNOWN is treated as invalid input, not trusted.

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
import json
import os
import sys
from pathlib import Path

RESULTS = ("PASS", "FAIL", "UNKNOWN")
EXIT_CODES = {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}
GATE_NAMES = ("manifest_completeness", "cell_identity", "gene_vocabulary", "input_scale", "checkpoint", "truncation", "label_compatibility", "label_rejection", "donor_leakage", "pretraining_overlap", "batch_confounders", "stability", "artifact_compatibility")


class InvalidReport(ValueError):
    """The report cannot be trusted as a CellBoundary report."""


def load_report(path: Path) -> dict:
    try:
        text = path.read_text()
    except OSError as exc:
        raise InvalidReport(f"cannot read report: {exc}") from exc
    try:
        report = json.loads(text)
    except json.JSONDecodeError as exc:
        raise InvalidReport(f"report is not valid JSON: {exc}") from exc
    if not isinstance(report, dict):
        raise InvalidReport("report must be a JSON object")
    overall = report.get("overall_disposition")
    if overall not in RESULTS:
        raise InvalidReport(
            f"overall_disposition must be one of {RESULTS}, got {overall!r}")
    gates = report.get("gates")
    if not isinstance(gates, list) or not gates:
        raise InvalidReport("gates must be a non-empty list")
    for gate in gates:
        if not isinstance(gate, dict):
            raise InvalidReport("each gate must be an object")
        if not isinstance(gate.get("gate"), str) or not gate["gate"]:
            raise InvalidReport("each gate needs a gate name")
        if gate.get("result") not in RESULTS:
            raise InvalidReport(
                f"gate {gate.get('gate')!r} result must be one of {RESULTS}")
    if overall == "PASS":
        # Fail closed: an internally inconsistent PASS is never trusted.
        if any(g["result"] != "PASS" for g in gates):
            raise InvalidReport(
                "overall_disposition is PASS but at least one gate is not PASS")
        if tuple(g["gate"] for g in gates) != GATE_NAMES:
            raise InvalidReport("PASS report must list the thirteen gates once each")
        evidence = report.get("evidence_integrity")
        if isinstance(evidence, dict) and evidence.get("status") != "VERIFIED":
            raise InvalidReport("PASS report evidence is not VERIFIED")
        checkpoint = report.get("checkpoint_compatibility")
        status = checkpoint.get("status") if isinstance(checkpoint, dict) else checkpoint
        if checkpoint is not None and status != "COMPATIBLE":
            raise InvalidReport("PASS report checkpoint is not COMPATIBLE")
    return report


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
        with summary_path.open("a") as handle:
            handle.write(markdown)
    else:
        print()
        print(markdown)
    return EXIT_CODES[report["overall_disposition"]]


if __name__ == "__main__":
    raise SystemExit(main())
