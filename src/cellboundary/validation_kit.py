#!/usr/bin/env python3
"""External validation kit for CellBoundary.

Installed as `cellboundary kit`. The checkout wrapper
`scripts/external_validation_kit.py` runs this same module.

Run this locally. It never uploads anything and makes no network call.

Part 1 runs planted-defect scenarios: synthetic manifest pairs with a
known expected outcome (clean PASS, one defect per scenario, missing
evidence, tampered evidence). The clean pair is an invented 1000 cell
fixture, sized so the recorded rates have denominators that can
certify them on mechanics. A PASS there is synthetic mechanics only, recorded fields
only, not biological safety and not evidence about any real cohort.
If the tool disagrees with the expected outcome on your machine, that
is a defect signal worth reporting exactly as recorded.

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
claim. They exist so an external run is scoreable in minutes. The
kit is a determinism and gate-behaviour check across all 13 gates,
with benign and graded-severity scenarios. Expectations were
verified against the engine, so matching them carries no
sensitivity or specificity meaning.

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

from ._safe_output import check_output_paths, ensure_output_dir, safe_write_text
from .checkpoint_registry import CHECKPOINTS
from .evidence_integrity import COMPATIBLE_SCOPE, PASS_SCOPE, VERIFIED_SCOPE
from .transfer_preflight import GATE_NAMES, run_preflight, validate_report

def _h5ad_install_guidance() -> str:
    """Install guidance that works where the user actually is.

    Inside a CellBoundary checkout, installing the h5ad extra from
    the current directory works. From an installed wheel it fails,
    because there is no project in the current directory, and
    there is no PyPI package yet to install the extra from. Say
    which case the user is in instead of printing a command that
    errors. Keep in step with the same helper in the other
    first-run command.
    """
    pyproject = Path.cwd() / "pyproject.toml"
    try:
        in_checkout = pyproject.is_file() and \
            'name = "cellboundary"' in pyproject.read_text(
                encoding="utf-8", errors="ignore")
    except OSError:
        in_checkout = False
    if in_checkout:
        return ('Install the h5ad extra with '
                'python3 -m pip install ".[h5ad]".')
    return ("Install the h5ad extra from the same CellBoundary "
            "source or wheel you installed from. There is no PyPI "
            "package yet, so that extra cannot be fetched by name "
            "today, and a current-directory install only works "
            "inside a checkout.")


KIT_VERSION = "1.1"

# Structured evidence records. The measured values match the
# invented fixture manifest, so content parsing and cross checks
# pass on mechanics. That still says nothing biological.
EVIDENCE_TEXT = json.dumps({
    "kind": "gate_evidence",
    "subject_id": "kit-fixture",
    "measured": {
        "vocabulary_size": 100,
        "donor_count": 10,
        "cell_count": 1000,
        "label_set": ["A", "B"],
        "accession_ids": ["FIXTURE-ACC-1"],
        "checkpoint_sha256": "a" * 64,
    },
}, indent=2, sort_keys=True) + "\n"
PRETRAINING_EVIDENCE_TEXT = json.dumps({
    "kind": "pretraining_overlap",
    "subject_id": "kit-fixture",
    "measured": {
        "accession_ids": ["FIXTURE-ACC-1"],
        "overlap_level": "none",
        "checkpoint_sha256": "a" * 64,
    },
}, indent=2, sort_keys=True) + "\n"
GATE_EVIDENCE_REF = "kit-gate-evidence.json"
GATE_EVIDENCE_SHA = hashlib.sha256(EVIDENCE_TEXT.encode()).hexdigest()
PRETRAINING_EVIDENCE_REF = "kit-pretraining-evidence.json"
PRETRAINING_EVIDENCE_SHA = hashlib.sha256(
    PRETRAINING_EVIDENCE_TEXT.encode()).hexdigest()


def _provenance(ref: str, sha256: str, kind: str,
                claims: dict) -> dict:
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
        "evidence_id": ref,
        "kind": kind,
        "subject_id": "kit-fixture",
        "claims": claims,
        # Each record names only the field it sourced. Naming both
        # fields on both records makes the two records point at
        # each other, which proves nothing.
        "field_sources": (
            {"genes.ids": GATE_EVIDENCE_REF} if kind == "gate_evidence"
            else {"pretraining_overlap.accessions_checked": PRETRAINING_EVIDENCE_REF}),
    }


def complete_manifest() -> dict:
    """Invented 1000 cell synthetic manifest that can earn PASS.

    Realistic denominators, so the recorded rates can be certified
    on mechanics. It is still invented. PASS here is synthetic
    mechanics only, recorded fields only, not biological evidence.
    PASS also requires the evidence files to exist unchanged under
    the evidence base.
    """
    return {
        "schema_version": "1.1",
        "artifact_id": "kit-fixture-a",
        "dataset": {"id": "kit-fixture", "version": "1",
                    "organism": "human",
                    "provenance": "external validation kit fixture",
                    "assay": "scRNA-seq", "chemistry": "3prime",
                    "tissue": "blood", "accession": "FIXTURE-ACC-1",
                    "taxon_id": "NCBITaxon:9606", "genome_build": "GRCh38",
                    "median_genes_per_cell": 2000,
                    "median_genes_per_cell_basis": "transcriptome_detected_genes",
                    "release_date": "2019-06-01"},
        "cells": {
            "ids": [f"c{i}" for i in range(1, 1001)],
            "donor_ids": [f"d{i // 100 + 1}" for i in range(1000)],
            "partitions": {
                "train": {"cell_ids": [f"c{i}" for i in range(1, 501)],
                          "donor_ids": [f"d{i}" for i in range(1, 6)]},
                "test": {"cell_ids": [f"c{i}" for i in range(501, 1001)],
                         "donor_ids": [f"d{i}" for i in range(6, 11)]},
            },
            "fit_scope": {name: "train_only" for name in (
                "preprocessing", "feature_selection", "integration",
                "clustering", "labels", "head", "calibration", "thresholds")},
            "donor_identity_basis": "recorded donor identifier column",
            "donor_identity_namespace": "fixture-donor-namespace",
            "partition_by_label": {
                "train": {"A": 250, "B": 250},
                "test": {"A": 250, "B": 250}},
        },
        "genes": {"namespace": "ensembl", "vocabulary_version": "kit-v1",
                  "ids": [f"ENSG{i}" for i in range(1, 101)],
                  "unresolved_mappings": [],
                  "panel_provenance": "fixture panel record",
                  "panel_selection_scope": "frozen_external",
                  "marker_coverage_fraction": 85 / 90,
                  "marker_coverage_numerator": 85,
                  "marker_coverage_denominator": 90,
                  "marker_universe_size": 90,
                  "expressed_coverage_fraction": 0.9,
                  "expressed_coverage_numerator": 90,
                  "expressed_coverage_denominator": 100,
                  "expressed_universe_size": 100,
                  "min_candidate_coverage_fraction": 0.9,
                  "min_reference_coverage_fraction": 0.8,
                  "min_marker_coverage_fraction": 0.8,
                  "min_expressed_coverage_fraction": 0.8,
                  "unmatched_policy": "drop unmatched genes and record count"},
        "labels": {
            "vocabulary": ["A", "B"],
            "definitions": {"A": "fixture A", "B": "fixture B"},
            "mapping_version": "kit-v1",
            "excluded": [],
            "unlisted": [],
            "ontology_ids": {"A": "CL:0000001", "B": "CL:0000002"},
            "annotation_provenance": "marker_gating",
            "counts": {"A": 500, "B": 500},
            "rejection": {"supported": True, "method": "threshold",
                          "threshold": 0.5, "coverage_fraction": 0.95,
                          "coverage_numerator": 950,
                          "coverage_denominator": 1000,
                          "accepted_error_rate": 9 / 950,
                          "accepted_error_numerator": 9,
                          "accepted_error_denominator": 950,
                          "accepted_error_counts_by_label": {"A": 5, "B": 4},
                          "accepted_counts_by_label": {"A": 475, "B": 475},
                          "accepted_error_counts_by_donor": {"d1": 5, "d2": 4},
                          "accepted_counts_by_donor": {f"d{i}": 95 for i in range(1, 11)},
                          "accepted_error_counts_by_batch": {"b1": 5, "b2": 4},
                          "accepted_counts_by_batch": {"b1": 475, "b2": 475},
                          "prespecified_max_error_rate": 0.05,
                          "prespecified_min_coverage_fraction": 0.9},
        },
        "preprocessing": {"input_scale": "raw_counts",
                          "steps": ["fixture raw counts"],
                          "parameters": {"normalisation": "none", "feature_selection": "all_genes"}},
        "model": {
            "id": "kit-fixture-model", "version": "1",
            "architecture": "fixture",
            "checkpoint_sha256": "a" * 64,
            "training_vocabulary": "kit-v1",
            "input_dimension": 2, "label_vocabulary": ["A", "B"],
        },
        "truncation": {"sequence_limit": 2048,
                       "rule": "top expressed genes by rank",
                       "truncated_cells": 0, "total_cells": 1000,
                       "label_flip_cells": 0, "excess_genes_median": 0,
                       "excess_genes_p95": 0, "total_counts": 2000000,
                       "measurement_basis": "measured_after_vocabulary_mapping",
                       "prespecified_max_truncated_fraction": 0.05,
                       "prespecified_max_label_flip_fraction": 0.01,
                       "count_mass_lost_fraction": 0.0,
                       "count_mass_lost_numerator": 0,
                       "count_mass_lost_denominator": 2000000,
                       "prespecified_max_count_mass_lost_fraction": 0.05,
                       "marker_genes_lost_fraction": 0.0,
                       "marker_genes_lost_numerator": 0,
                       "marker_genes_lost_denominator": 90,
                       "prespecified_max_marker_genes_lost_fraction": 0.05},
        "pretraining_overlap": {
            "status": "evidence_no_overlap",
            "corpus_name": "fixture corpus", "corpus_version": "1",
            "corpus_release_id": "fixture-corpus-2019.1",
            "corpus_release_date": "2019-01-01",
            "accessions_checked": ["FIXTURE-ACC-1"],
            "cutoff_date": "2020-01-01", "checked_by": "fixture checker",
            "method": "accession list comparison", "overlap_level": "none",
            "donor_comparison": {
                "candidate_donors_checked": 10,
                "corpus_donors_checked": 1000,
                "overlapping_donors": 0,
                "donor_identity_namespace": "fixture-donor-namespace"},
            "evidence_refs": [{"ref": PRETRAINING_EVIDENCE_REF,
                               "sha256": PRETRAINING_EVIDENCE_SHA}],
        },
        "batch": {"batch_by_group": {"b1": {"g1": 250, "g2": 250},
                                     "b2": {"g1": 250, "g2": 250}},
                  "batch_by_label": {"b1": {"A": 250, "B": 250},
                                     "b2": {"A": 250, "B": 250}},
                  "batch_by_donor": {
                      "b1": {f"d{i}": 100 for i in range(1, 6)},
                      "b2": {f"d{i}": 100 for i in range(6, 11)}},
                  "batch_by_label_by_group": {
                      "b1": {"A": {"g1": 125, "g2": 125},
                             "B": {"g1": 125, "g2": 125}},
                      "b2": {"A": {"g1": 125, "g2": 125},
                             "B": {"g1": 125, "g2": 125}}},
                  "batch_field": "batch", "group_field": "group",
                  "claim_scope": "cross_batch"},
        "stability": {"exact_equal": True,
                      "maximum_absolute_difference": 0.0,
                      "embedding_scale": 1.0,
                      "label_flip_cells": 0, "replicates": 2,
                      "perturbation": "cell_order_permutation",
                      "perturbation_magnitude": 0.0,
                      "prespecified_max_flip_rate": 0.01},
        "artifact": {"kind": "embedding", "shape": [1000, 2]},
        "provenance": {"source_refs": ["kit-fixture-source"]},
        "evidence_refs": [GATE_EVIDENCE_REF],
        "gate_evidence": {name: [GATE_EVIDENCE_REF] for name in GATE_NAMES},
        "evidence_provenance": [
            _provenance(GATE_EVIDENCE_REF, GATE_EVIDENCE_SHA,
                        "gate_evidence",
                        {"vocabulary_size": 100, "donor_count": 10,
                         "cell_count": 1000, "label_set": ["A", "B"],
                         "accession_ids": ["FIXTURE-ACC-1"],
                         "checkpoint_sha256": "a" * 64}),
            _provenance(PRETRAINING_EVIDENCE_REF,
                        PRETRAINING_EVIDENCE_SHA,
                        "pretraining_overlap",
                        {"accession_ids": ["FIXTURE-ACC-1"],
                         "overlap_level": "none",
                         "checkpoint_sha256": "a" * 64}),
        ],
    }


def write_evidence(base: Path, inputs=()) -> None:
    safe_write_text(base / GATE_EVIDENCE_REF, EVIDENCE_TEXT, inputs=inputs)
    safe_write_text(
        base / PRETRAINING_EVIDENCE_REF, PRETRAINING_EVIDENCE_TEXT,
        inputs=inputs)


# Each scenario: name, what was planted, expected overall disposition,
# and the exact set of gates expected to be non-PASS. Expectations were
# verified against the engine before the kit shipped; a mismatch on a
# tester machine is a finding, not a kit error to edit away.
SCENARIOS = [
    ("clean_pair", "No defect. Identical invented 1000 cell fixture manifests with structured verified evidence. PASS here is synthetic mechanics only, not biological.",
     "PASS", {}),
    ("input_scale_mismatch", "Candidate input scale changed to log1p_normalized.",
     "FAIL", {"input_scale": "FAIL"}),
    ("gene_vocabulary_mismatch", "One candidate gene identifier replaced.",
     "FAIL", {"gene_vocabulary": "FAIL"}),
    ("donor_leakage", "Candidate test partition reuses a train donor.",
     "FAIL", {"donor_leakage": "FAIL"}),
    ("label_definition_drift", "Candidate definition of label B changed.",
     "FAIL", {"label_compatibility": "FAIL"}),
    ("truncation_label_flips", "Candidate records 100 truncated cells and 20 label flips of 1000.",
     "FAIL", {"truncation": "FAIL"}),
    ("checkpoint_mismatch", "Candidate checkpoint hash differs.",
     "FAIL", {"checkpoint": "FAIL"}),
    ("batch_confounding", "Candidate batches each contain a single group.",
     "FAIL", {"batch_confounders": "FAIL"}),
    ("manifest_organism_mismatch", "Candidate organism recorded as mouse.",
     "FAIL", {"manifest_completeness": "FAIL"}),
    ("cell_identity_donor_mapping",
     "Same cells carry swapped donor identifiers in the candidate.",
     "FAIL", {"cell_identity": "FAIL", "donor_leakage": "FAIL"}),
    ("pretraining_overlap_confirmed",
     "Candidate records confirmed pretraining overlap at donor level.",
     "FAIL", {"pretraining_overlap": "FAIL"}),
    ("stability_label_flips",
     "Candidate replicates flip labels on 100 of 1000 cells.",
     "FAIL", {"stability": "FAIL"}),
    ("artifact_shape_mismatch",
     "Candidate embedding width differs from the model dimension.",
     "FAIL", {"artifact_compatibility": "FAIL"}),
    ("label_rejection_unsupported",
     "Candidate forces classification with no rejection path.",
     "FAIL", {"label_rejection": "FAIL"}),
    ("benign_identical_pair",
     "Benign variation. Candidate differs only in artifact identifier. PASS here is synthetic mechanics only, not biological.",
     "PASS", {}),
    ("graded_truncation_small",
     "Graded severity. Sixty truncated cells and no label flips, "
     "against the larger truncation scenario above.",
     "FAIL", {"truncation": "FAIL"}),
    ("missing_genes",
     "Candidate gene vocabulary removed entirely. The marker loss "
     "denominator also loses its recorded universe, so truncation "
     "cannot pass either.",
     "UNKNOWN", {"manifest_completeness": "UNKNOWN",
                 "gene_vocabulary": "UNKNOWN",
                 "truncation": "UNKNOWN"}),
    ("tampered_evidence", "Gate evidence file modified after manifests recorded its digest.",
     "UNKNOWN", {}),
]


def _mutate(name: str, reference: dict, candidate: dict) -> None:
    if name == "input_scale_mismatch":
        candidate["preprocessing"]["input_scale"] = "log1p_normalized"
    elif name == "gene_vocabulary_mismatch":
        candidate["genes"]["ids"] = candidate["genes"]["ids"][:-1] + ["ENSG101"]
    elif name == "donor_leakage":
        candidate["cells"]["partitions"]["test"]["donor_ids"] = ["d1", "d7", "d8", "d9", "d10"]
    elif name == "label_definition_drift":
        candidate["labels"]["definitions"]["B"] = "a different B"
    elif name == "truncation_label_flips":
        candidate["truncation"].update(
            truncated_cells=100, label_flip_cells=20,
            excess_genes_median=10,
            truncated_counts_by_label={"A": 50, "B": 50},
            flip_counts_by_label={"A": 10, "B": 10})
    elif name == "checkpoint_mismatch":
        candidate["model"]["checkpoint_sha256"] = "b" * 64
    elif name == "batch_confounding":
        candidate["batch"]["batch_by_group"] = {"b1": {"g1": 500},
                                                "b2": {"g2": 500}}
    elif name == "manifest_organism_mismatch":
        candidate["dataset"]["organism"] = "mouse"
    elif name == "cell_identity_donor_mapping":
        candidate["cells"]["donor_ids"] = [f"d{(i // 100 + 5) % 10 + 1}" for i in range(1000)]
    elif name == "pretraining_overlap_confirmed":
        candidate["pretraining_overlap"].update(
            status="confirmed_overlap", overlap_level="same_donor")
    elif name == "stability_label_flips":
        candidate["stability"].update(
            exact_equal=False, maximum_absolute_difference=0.2,
            tolerance=0.25, tolerance_basis="fixture basis",
            prespecified_max_tolerance=0.25,
            label_flip_cells=100,
            flip_counts_by_label={"A": 50, "B": 50})
    elif name == "artifact_shape_mismatch":
        candidate["artifact"]["shape"] = [1000, 3]
    elif name == "label_rejection_unsupported":
        candidate["labels"]["rejection"]["supported"] = False
    elif name == "graded_truncation_small":
        candidate["truncation"].update(
            truncated_cells=60, label_flip_cells=0,
            excess_genes_median=10,
            truncated_counts_by_label={"A": 30, "B": 30})
    elif name == "missing_genes":
        candidate.pop("genes")


def run_scenarios(out_dir: Path, inputs=()) -> list[dict]:
    results = []
    for name, planted, expected_overall, expected_nonpass in SCENARIOS:
        scenario_dir = out_dir / "scenarios" / name
        ensure_output_dir(scenario_dir)
        write_evidence(scenario_dir, inputs=inputs)
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "kit-fixture-b"
        _mutate(name, reference, candidate)
        if name == "tampered_evidence":
            safe_write_text(
                scenario_dir / GATE_EVIDENCE_REF, "tampered\n",
                inputs=inputs)
        started = time.perf_counter()
        report = run_preflight(
            reference, candidate,
            operation="direct_embedding_comparison",
            evidence_base=scenario_dir,
        )
        elapsed = time.perf_counter() - started
        if isinstance(report.get("checkpoint_compatibility"), dict):
            report["checkpoint_compatibility"].setdefault(
                "compatible_scope", COMPATIBLE_SCOPE)
        safe_write_text(
            scenario_dir / "report.json",
            json.dumps(report, indent=2, sort_keys=True) + "\n",
            inputs=inputs)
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
    if inspect_dir.is_symlink() or (inspect_dir / "report.json").is_symlink():
        raise ValueError("refusing symlinked own cohort output")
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
    if report_path.is_file() and not report_path.is_symlink():
        with report_path.open("rb") as handle:
            raw_report = handle.read(128 * 1024 * 1024 + 1)
        if len(raw_report) > 128 * 1024 * 1024:
            raise ValueError("own cohort report exceeds the size cap")
        report = json.loads(raw_report.decode("utf-8"))
        result["overall_disposition"] = report.get("overall_disposition")
        result["gate_results"] = {
            gate["gate"]: gate["result"] for gate in report.get("gates", [])
        }
    elif proc.returncode == 2:
        result["status"] = "invalid_input"
        result["hint"] = (
            "Inspect rejected the input. Common causes: the h5ad extra "
            "is not installed, the checkpoint "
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
        "The clean pair is an invented 1000 cell fixture. PASS there",
        "is synthetic mechanics only, not biological. It is not",
        "biological evidence and not proof that gate verdicts",
        "predict transfer failure. Own cohort results, when",
        "present, are reported separately below.",
        "",
        PASS_SCOPE,
        VERIFIED_SCOPE,
        COMPATIBLE_SCOPE,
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
        "requires VERIFIED evidence. UNKNOWN is not a soft pass. "
        "A PASS in this kit is synthetic mechanics only, not "
        "biological.",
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
    lines += ["", "## Feedback, only if returning this as an external tester", "",
              "If you ran the kit only to learn the tool, skip this "
              "section. Your next step is your own cohort, not a "
              "feedback form. The questions below are for people "
              "returning this report as an external tester.", ""]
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
    if args.checkpoint and args.checkpoint not in CHECKPOINTS:
        # Validate before any fixture runs. A bad checkpoint name
        # used to print the synthetic PASS summary first and only
        # then error, so the first thing on screen was a PASS
        # banner for a run that did nothing with the cohort.
        parser.error(
            f"unknown checkpoint {args.checkpoint}. Known "
            "checkpoints: " + ", ".join(sorted(CHECKPOINTS)))
    if args.cohort is not None and not args.cohort.is_file():
        parser.error(f"cohort file not found: {args.cohort}")
    # Refuse planted symlinks, including dangling ones that exists()
    # reports as absent, before any scenario or subprocess work.
    inputs = [args.cohort] if args.cohort is not None else []
    try:
        if args.out_dir.is_symlink():
            raise ValueError("refusing symlinked output directory")
        check_output_paths(
            [args.out_dir / "tester_report.json",
             args.out_dir / "tester_report.md"], inputs)
        if (args.out_dir / "scenarios").is_symlink() or (
                args.out_dir / "own_cohort").is_symlink():
            raise ValueError("refusing symlinked kit output directory")
    except ValueError as error:
        parser.error(str(error))
    if (args.out_dir / "tester_report.json").exists() or (
            args.out_dir / "scenarios").exists():
        parser.error(
            f"{args.out_dir} already holds a previous or partial kit run; "
            "choose a new --out-dir so it is not overwritten")
    try:
        ensure_output_dir(args.out_dir)
        scenarios = run_scenarios(args.out_dir, inputs=inputs)
    except ValueError as error:
        print(f"kit failed. {error}", file=sys.stderr)
        return 2
    try:
        own_cohort = (
            run_own_cohort(args.out_dir, args.cohort, args.checkpoint)
            if args.cohort is not None
            else {"status": "not_run"}
        )
    except (ValueError, RecursionError) as error:
        print(f"kit failed. {error}", file=sys.stderr)
        return 2
    report = {
        "kit_version": KIT_VERSION,
        "synthetic_mechanics_only": True,
        "pass_scope": PASS_SCOPE,
        "verified_scope": VERIFIED_SCOPE,
        "compatible_scope": COMPATIBLE_SCOPE,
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
    try:
        safe_write_text(
            args.out_dir / "tester_report.json",
            json.dumps(report, indent=2, sort_keys=True) + "\n",
            inputs=inputs)
        safe_write_text(
            args.out_dir / "tester_report.md", render_markdown(report),
            inputs=inputs)
    except ValueError as error:
        print(f"kit failed. {error}", file=sys.stderr)
        return 2
    print(f"Synthetic planted fixtures matched expected: "
          f"{report['scenarios_matched']}/{len(scenarios)}")
    print("PASS in this kit is synthetic mechanics only, not biological.")
    print(PASS_SCOPE)
    print(f"Wrote {args.out_dir}/tester_report.md and "
          f"{args.out_dir}/tester_report.json. The scenarios folder "
          "beside them holds one report per synthetic fixture, so "
          "you can open any single scenario in full.")
    if own_cohort.get("status") == "ran":
        print("Next, read what your own cohort report asks for:")
        print(f"  cellboundary explain {args.out_dir}/own_cohort/report.json")
        print("Explain prints the immediate decision first, then "
              "the UNKNOWN queue with owners. Its exit code follows "
              "the report, 0 PASS, 10 FAIL, 11 UNKNOWN.")
    else:
        print("That proves the install, not your cohort. The next "
              "step that creates value is your own cohort:")
        print(f"  {_h5ad_install_guidance()}")
        print(f"  cellboundary kit --out-dir {args.out_dir}-own "
              "--cohort your-cohort.h5ad --checkpoint scgpt-blood")
        print("Or inspect directly, then explain the result:")
        print("  cellboundary inspect your-cohort.h5ad "
              "--checkpoint scgpt-blood --redacted")
        print("  cellboundary explain cellboundary-inspect-out/report.json")
    print("Returning this as an external tester is optional. If "
          "you do, paste tester_report.md, with the feedback "
          "answers at the end of it, into the external validation "
          "issue template at "
          "https://github.com/srcmode/cellboundary/issues/new"
          "?template=external-validation.yml")
    print("Do not attach raw patient data.")
    if own_cohort.get("status") == "invalid_input":
        return 2
    return 0 if report["scenarios_matched"] == len(scenarios) else 10


if __name__ == "__main__":
    raise SystemExit(main())
