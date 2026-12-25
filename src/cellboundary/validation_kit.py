#!/usr/bin/env python3
"""External validation kit for CellBoundary.

Installed as `cellboundary kit`. The checkout wrapper
`scripts/external_validation_kit.py` runs this same module.

Run this locally. It never uploads anything and makes no network call.

Part 1 runs planted-defect scenarios: synthetic manifest pairs with a
known expected outcome (clean PASS, one defect per scenario, missing
evidence, tampered evidence). If the tool disagrees with the expected
outcome on your machine, that is a defect signal worth reporting
exactly as recorded.

Part 2 is optional. With --cohort it runs `cellboundary inspect
--redacted` on your own h5ad file and records only the exit code, the
overall disposition and the per-gate results. Gene, label, donor and
file identity strings from your cohort are not copied into the tester
report.

The output is tester_report.json and tester_report.md in --out-dir.
Return the Markdown report (or paste it into the external-validation
issue template) plus your answers to the feedback questions in it.
Do not attach raw patient data.

Synthetic scenarios are software checks. They are not biological
evidence, and passing them is not external validation of a scientific
claim. They exist so an external run is scoreable in minutes.

Exit codes follow the CellBoundary contract: 0 means every planted
scenario matched its expected outcome, 10 means at least one did not,
2 means invalid input, including an own-cohort inspect
rejected as invalid input.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

from .transfer_preflight import GATE_NAMES, run_preflight, validate_report

KIT_VERSION = "1.0"

EVIDENCE_TEXT = "external validation kit fixture evidence\n"
GATE_EVIDENCE_REF = "kit-gate-evidence.txt"
GATE_EVIDENCE_SHA = hashlib.sha256(EVIDENCE_TEXT.encode()).hexdigest()
PRETRAINING_EVIDENCE_REF = "kit-pretraining-evidence.txt"
PRETRAINING_EVIDENCE_SHA = GATE_EVIDENCE_SHA


def _provenance(ref: str, sha256: str) -> dict:
    return {
        "schema_version": "1.0",
        "ref": ref,
        "sha256": sha256,
        "created_at": "2020-01-01T00:00:00Z",
        "source_identity": "external validation kit fixture",
        "software_name": "external validation kit",
        "software_version": KIT_VERSION,
        "dataset_id": "kit-fixture",
        "checkpoint_id": "kit-fixture-model",
        "digest_origin": "supplied_by_source",
    }


def complete_manifest() -> dict:
    """A synthetic schema 1.1 manifest pair member that can earn PASS.

    PASS still requires the evidence files written by write_evidence
    to exist unchanged under the evidence base.
    """
    return {
        "schema_version": "1.1",
        "artifact_id": "kit-fixture-a",
        "dataset": {"id": "kit-fixture", "version": "1",
                    "organism": "human",
                    "provenance": "external validation kit fixture",
                    "assay": "scRNA-seq", "chemistry": "3prime",
                    "tissue": "blood"},
        "cells": {
            "ids": ["c1", "c2", "c3", "c4"],
            "donor_ids": ["d1", "d1", "d2", "d2"],
            "partitions": {
                "train": {"cell_ids": ["c1", "c2"], "donor_ids": ["d1"]},
                "test": {"cell_ids": ["c3", "c4"], "donor_ids": ["d2"]},
            },
            "fit_scope": {name: "train_only" for name in (
                "preprocessing", "feature_selection", "integration",
                "clustering", "labels", "head", "calibration", "thresholds")},
            "donor_identity_basis": "recorded donor identifier column",
        },
        "genes": {"namespace": "ensembl", "vocabulary_version": "kit-v1",
                  "ids": ["ENSG1", "ENSG2"], "unresolved_mappings": [],
                  "panel_provenance": "fixture panel record",
                  "panel_selection_scope": "frozen_external",
                  "marker_coverage_fraction": 1.0,
                  "expressed_coverage_fraction": 1.0,
                  "min_candidate_coverage_fraction": 0.9,
                  "min_reference_coverage_fraction": 0.5,
                  "unmatched_policy": "drop unmatched genes and record count"},
        "labels": {
            "vocabulary": ["A", "B"],
            "definitions": {"A": "fixture A", "B": "fixture B"},
            "mapping_version": "kit-v1",
            "excluded": [],
            "unlisted": [],
            "ontology_ids": {"A": "CL:0000001", "B": "CL:0000002"},
            "annotation_provenance": "fixture marker gating record",
            "counts": {"A": 2, "B": 2},
            "rejection": {"supported": True, "method": "fixture threshold",
                          "threshold": 0.5, "coverage_fraction": 0.95,
                          "accepted_error_rate": 0.01,
                          "prespecified_max_error_rate": 0.05,
                          "prespecified_min_coverage_fraction": 0.9},
        },
        "preprocessing": {"input_scale": "raw_counts",
                          "steps": ["fixture raw counts"]},
        "model": {
            "id": "kit-fixture-model", "version": "1",
            "architecture": "fixture",
            "checkpoint_sha256": "a" * 64,
            "training_vocabulary": "kit-v1",
            "input_dimension": 2,
        },
        "truncation": {"sequence_limit": 10, "rule": "top expressed genes by rank",
                       "truncated_cells": 0, "total_cells": 4,
                       "label_flip_cells": 0,
                       "measurement_basis": "measured_after_vocabulary_mapping",
                       "prespecified_max_truncated_fraction": 0.05,
                       "prespecified_max_label_flip_fraction": 0.01},
        "pretraining_overlap": {
            "status": "evidence_no_overlap",
            "corpus_name": "fixture corpus", "corpus_version": "1",
            "accessions_checked": ["FIXTURE-ACC-1"],
            "cutoff_date": "2020-01-01", "checked_by": "fixture checker",
            "method": "accession list comparison", "overlap_level": "none",
            "evidence_refs": [{"ref": PRETRAINING_EVIDENCE_REF,
                               "sha256": PRETRAINING_EVIDENCE_SHA}],
        },
        "batch": {"batch_by_group": {"b1": {"g1": 1, "g2": 1},
                                     "b2": {"g1": 1, "g2": 1}},
                  "batch_field": "batch", "group_field": "group", "claim_scope": "cross_batch"},
        "stability": {"exact_equal": True,
                      "maximum_absolute_difference": 0.0,
                      "label_flip_cells": 0, "replicates": 2,
                      "perturbation": "gene_dropout_resampling",
                      "prespecified_max_flip_rate": 0.01},
        "artifact": {"kind": "embedding", "shape": [4, 2]},
        "provenance": {"source_refs": ["kit-fixture-source"]},
        "evidence_refs": [GATE_EVIDENCE_REF],
        "gate_evidence": {name: [GATE_EVIDENCE_REF] for name in GATE_NAMES},
        "evidence_provenance": [
            _provenance(GATE_EVIDENCE_REF, GATE_EVIDENCE_SHA),
            _provenance(PRETRAINING_EVIDENCE_REF, PRETRAINING_EVIDENCE_SHA),
        ],
    }


def write_evidence(base: Path) -> None:
    (base / GATE_EVIDENCE_REF).write_text(EVIDENCE_TEXT)
    (base / PRETRAINING_EVIDENCE_REF).write_text(EVIDENCE_TEXT)


# Each scenario: name, what was planted, expected overall disposition,
# and the exact set of gates expected to be non-PASS. Expectations were
# verified against the engine before the kit shipped; a mismatch on a
# tester machine is a finding, not a kit error to edit away.
SCENARIOS = [
    ("clean_pair", "No defect. Identical complete manifests with verified evidence.",
     "PASS", {}),
    ("input_scale_mismatch", "Candidate input scale changed to log1p_normalized.",
     "FAIL", {"input_scale": "FAIL"}),
    ("gene_vocabulary_mismatch", "One candidate gene identifier replaced.",
     "FAIL", {"gene_vocabulary": "FAIL"}),
    ("donor_leakage", "Candidate test partition reuses a train donor.",
     "FAIL", {"donor_leakage": "FAIL"}),
    ("label_definition_drift", "Candidate definition of label B changed.",
     "FAIL", {"label_compatibility": "FAIL"}),
    ("truncation_label_flips", "Candidate records truncated cells with label flips.",
     "FAIL", {"truncation": "FAIL"}),
    ("checkpoint_mismatch", "Candidate checkpoint hash differs.",
     "FAIL", {"checkpoint": "FAIL"}),
    ("batch_confounding", "Candidate batches each contain a single group.",
     "FAIL", {"batch_confounders": "FAIL"}),
    ("missing_genes", "Candidate gene vocabulary removed entirely.",
     "UNKNOWN", {"manifest_completeness": "UNKNOWN",
                 "gene_vocabulary": "UNKNOWN"}),
    ("tampered_evidence", "Gate evidence file modified after manifests recorded its digest.",
     "UNKNOWN", {}),
]


def _mutate(name: str, reference: dict, candidate: dict) -> None:
    if name == "input_scale_mismatch":
        candidate["preprocessing"]["input_scale"] = "log1p_normalized"
    elif name == "gene_vocabulary_mismatch":
        candidate["genes"]["ids"] = ["ENSG1", "ENSG3"]
    elif name == "donor_leakage":
        candidate["cells"]["partitions"]["test"]["donor_ids"] = ["d1"]
    elif name == "label_definition_drift":
        candidate["labels"]["definitions"]["B"] = "a different B"
    elif name == "truncation_label_flips":
        candidate["truncation"].update(truncated_cells=2, label_flip_cells=1)
    elif name == "checkpoint_mismatch":
        candidate["model"]["checkpoint_sha256"] = "b" * 64
    elif name == "batch_confounding":
        candidate["batch"]["batch_by_group"] = {"b1": {"g1": 2},
                                                "b2": {"g2": 2}}
    elif name == "missing_genes":
        candidate.pop("genes")


def run_scenarios(out_dir: Path) -> list[dict]:
    results = []
    for name, planted, expected_overall, expected_nonpass in SCENARIOS:
        scenario_dir = out_dir / "scenarios" / name
        scenario_dir.mkdir(parents=True)
        write_evidence(scenario_dir)
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "kit-fixture-b"
        _mutate(name, reference, candidate)
        if name == "tampered_evidence":
            (scenario_dir / GATE_EVIDENCE_REF).write_text("tampered\n")
        started = time.perf_counter()
        report = run_preflight(
            reference, candidate,
            operation="direct_embedding_comparison",
            evidence_base=scenario_dir,
        )
        elapsed = time.perf_counter() - started
        (scenario_dir / "report.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n")
        nonpass = {gate["gate"]: gate["result"] for gate in report["gates"]
                   if gate["result"] != "PASS"}
        matched = (
            report["overall_disposition"] == expected_overall
            and nonpass == expected_nonpass
            and validate_report(report) == []
        )
        results.append({
            "scenario": name,
            "planted": planted,
            "expected_overall": expected_overall,
            "observed_overall": report["overall_disposition"],
            "expected_nonpass_gates": expected_nonpass,
            "observed_nonpass_gates": nonpass,
            "evidence_integrity": report["evidence_integrity"]["status"],
            "matched_expected": matched,
            "seconds": round(elapsed, 3),
        })
    return results


def run_own_cohort(out_dir: Path, cohort: Path, checkpoint: str) -> dict:
    """Inspect the tester's own cohort, recording gate results only."""
    inspect_dir = out_dir / "own_cohort"
    command = [
        sys.executable, "-m", "cellboundary", "inspect", str(cohort),
        "--checkpoint", checkpoint, "--redacted",
        "--out-dir", str(inspect_dir),
    ]
    started = time.perf_counter()
    # Inherit the environment so an installed package, or a checkout
    # run with PYTHONPATH=src, is found the same way this process was.
    # The package parent is `src` in a checkout and site-packages
    # when installed. Either way the subprocess finds this package.
    package_parent = str(Path(__file__).resolve().parents[1])
    env = {**os.environ,
           "PYTHONPATH": package_parent + os.pathsep
           + os.environ.get("PYTHONPATH", "")}
    proc = subprocess.run(command, capture_output=True, text=True,
                          env=env, check=False, timeout=1800)
    result = {
        "status": "ran",
        "checkpoint": checkpoint,
        "exit_code": proc.returncode,
        "seconds": round(time.perf_counter() - started, 3),
        "overall_disposition": None,
        "gate_results": None,
        "note": (
            "Gate results only. No gene, label, donor or file identity "
            "strings from the cohort are copied into this report. The "
            "full redacted inspect report stays in own_cohort/ on the "
            "tester machine unless the tester chooses to share it."
        ),
    }
    report_path = inspect_dir / "report.json"
    if report_path.exists():
        report = json.loads(report_path.read_text())
        result["overall_disposition"] = report.get("overall_disposition")
        result["gate_results"] = {
            gate["gate"]: gate["result"] for gate in report.get("gates", [])
        }
    elif proc.returncode == 2:
        result["status"] = "invalid_input"
        result["hint"] = (
            "Inspect rejected the input. Common causes: the h5ad extra "
            "is not installed (pip install '.[h5ad]'), the checkpoint "
            "name is not a known checkpoint, or the cohort metadata is "
            "missing a required column. Re-run cellboundary inspect "
            "directly to see the exact message; it is not copied here "
            "because it may name cohort columns."
        )
    return result


def _package_version() -> str:
    try:
        from importlib.metadata import version
        return version("cellboundary")
    except Exception:
        return "source checkout (not installed)"


FEEDBACK_QUESTIONS = [
    "How long did install plus this kit take, and where did you get stuck?",
    "Was any gate result surprising or wrong for your cohort? Which gate, and what evidence supports a different result?",
    "Did UNKNOWN read as 'proof missing' or as a soft pass?",
    "What would you need before running this in a real pipeline (adapter, checkpoint, documentation)?",
    "May we quote your report, with attribution or anonymously?",
]


def render_markdown(report: dict) -> str:
    lines = [
        "# CellBoundary external validation kit report",
        "",
        "Planted scenarios below are synthetic software fixtures.",
        "Matching them checks installation and gate behaviour only.",
        "It is not biological evidence and not proof that gate",
        "verdicts predict transfer failure. Own cohort results,",
        "when present, are reported separately below.",
        "",
        f"- Kit version: {report['kit_version']}",
        f"- CellBoundary: {report['cellboundary_version']}",
        f"- Python: {report['environment']['python']}",
        f"- Platform: {report['environment']['platform']}",
        f"- Planted scenarios matched expected: "
        f"{report['scenarios_matched']}/{len(report['scenarios'])}",
        "",
        "## Synthetic planted-defect fixtures",
        "",
        "| Scenario | Expected | Observed | Non-PASS gates | Evidence | Match |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for item in report["scenarios"]:
        gates = ", ".join(
            f"{gate}={result}"
            for gate, result in item["observed_nonpass_gates"].items()
        ) or "none"
        lines.append(
            f"| {item['scenario']} | {item['expected_overall']} | "
            f"{item['observed_overall']} | {gates} | "
            f"{item['evidence_integrity']} | "
            f"{'yes' if item['matched_expected'] else 'NO'} |"
        )
    lines += [
        "",
        "Note the tampered-evidence row: every gate can pass and the "
        "overall result still stays UNKNOWN, because overall PASS "
        "requires VERIFIED evidence. UNKNOWN is not a soft pass.",
    ]
    own = report["own_cohort"]
    lines += ["", "## Own cohort (optional)", ""]
    if own["status"] == "not_run":
        lines.append("Not run. Re-run with `--cohort your.h5ad "
                     "--checkpoint <known-checkpoint>` to include it.")
    else:
        lines.append(f"- Checkpoint: {own['checkpoint']}")
        lines.append(f"- Exit code: {own['exit_code']}")
        lines.append(f"- Overall: {own['overall_disposition']}")
        if own["gate_results"]:
            gates = ", ".join(f"{gate}={result}" for gate, result
                              in own["gate_results"].items())
            lines.append(f"- Gates: {gates}")
        lines.append(f"- {own['note']}")
        if own.get("hint"):
            lines.append(f"- Hint: {own['hint']}")
    lines += ["", "## Feedback", ""]
    for question in FEEDBACK_QUESTIONS:
        lines += [f"**{question}**", "", "_(your answer)_", ""]
    lines += [
        "Do not attach raw patient data. This report contains no gene,",
        "label, donor or file identity strings from any real cohort.",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run the CellBoundary external validation kit locally.")
    parser.add_argument("--out-dir", type=Path,
                        default=Path("external-validation-out"))
    parser.add_argument("--cohort", type=Path,
                        help="Optional local h5ad cohort to inspect, redacted.")
    parser.add_argument("--checkpoint",
                        help="Known checkpoint for --cohort, for example "
                             "scgpt-blood. Required with --cohort.")
    args = parser.parse_args(argv)

    if args.cohort is not None and not args.checkpoint:
        parser.error("--checkpoint is required with --cohort")
    if args.cohort is not None and not args.cohort.is_file():
        parser.error(f"cohort file not found: {args.cohort}")
    if (args.out_dir / "tester_report.json").exists() or (
            args.out_dir / "scenarios").exists():
        parser.error(
            f"{args.out_dir} already holds a previous or partial kit run; "
            "choose a new --out-dir so it is not overwritten")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    scenarios = run_scenarios(args.out_dir)
    own_cohort = (
        run_own_cohort(args.out_dir, args.cohort, args.checkpoint)
        if args.cohort is not None
        else {"status": "not_run"}
    )
    report = {
        "kit_version": KIT_VERSION,
        "cellboundary_version": _package_version(),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "scenarios": scenarios,
        "scenarios_matched": sum(1 for item in scenarios
                                 if item["matched_expected"]),
        "own_cohort": own_cohort,
        "feedback_questions": FEEDBACK_QUESTIONS,
        "privacy": (
            "No network call was made. No raw cohort data is in this "
            "report. Synthetic scenarios are software checks, not "
            "biological evidence."
        ),
    }
    (args.out_dir / "tester_report.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    (args.out_dir / "tester_report.md").write_text(render_markdown(report))
    print(f"Synthetic planted fixtures matched expected: "
          f"{report['scenarios_matched']}/{len(scenarios)}")
    print(f"Wrote {args.out_dir}/tester_report.md")
    print("Please return that report with the feedback answers. "
          "Do not attach raw patient data.")
    if own_cohort.get("status") == "invalid_input":
        return 2
    return 0 if report["scenarios_matched"] == len(scenarios) else 10


if __name__ == "__main__":
    raise SystemExit(main())
