#!/usr/bin/env python3
"""AnnData tutorial: inspect a cohort, read the gates, act on UNKNOWN.

Run from a checkout, no network needed:

    python3 scripts/tutorial_anndata.py --cohort pbmc3k.h5ad \
        --checkpoint scgpt-blood --out-dir tutorial-out
    python3 scripts/tutorial_anndata.py --cohort your.h5ad \\
        --checkpoint scgpt-blood --out-dir tutorial-out

What happens, in order:

1. Pass --cohort with a real h5ad file, your own cohort or the
   public PBMC3k file from docs/real_cohort_run.md. That is the
   tutorial. Without --cohort, and with h5py installed, a labelled
   synthetic mechanics fixture is created instead. It is a
   secondary software check, not the lesson and not biological
   evidence.
2. `cellboundary inspect --redacted` runs against a known checkpoint
   contract. Inspect reads obs/var metadata only. X count values are
   never read, weights are never loaded, and no checkpoint vocabulary
   is invented: without a vocabulary file you supply from your own
   copy of the model, exact gene overlap stays UNKNOWN. That is the
   correct answer, not a bug.
3. The 13 gates are printed with corrective actions, plus what
   evidence would change each UNKNOWN.
4. If h5py is unavailable, the script says so clearly and instead
   shows the manifest-pair preflight path on synthetic
   fixtures: one clean pair that earns PASS with verified evidence,
   and one planted donor-leakage pair that FAILs.

This tutorial exits 0 when the tutorial completes, even when the
inspect disposition is FAIL or UNKNOWN. Learning to read that result
is the point. Gate a pipeline on `cellboundary inspect` or
`cellboundary preflight` directly. They preserve the 0/10/11/2
exit-code contract.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

from ._safe_output import check_output_paths, ensure_output_dir, safe_write_text
from .transfer_preflight import GATE_NAMES, render_markdown, run_preflight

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


CHECKPOINTS = ("scgpt-blood", "scgpt-human",
               "geneformer-v1-10m", "geneformer-v2-104m")

# What evidence changes an UNKNOWN, per gate. The report's own
# corrective_actions are printed first, this is the plain-language
# companion. Nothing here guesses a value the evidence does not carry.
EVIDENCE_HINTS = {
    "manifest_completeness":
        "Supply the missing manifest fields from source records.",
    "cell_identity":
        "Record cell identifiers (hashed is fine) for both artifacts.",
    "gene_vocabulary":
        "Supply the checkpoint vocabulary file from your own copy of "
        "the model (--checkpoint-vocab) for exact overlap. No "
        "vocabulary list is bundled, so overlap is UNKNOWN without it.",
    "input_scale":
        "Document the cohort input scale from preprocessing records "
        "(--input-scale). It is never inferred from counts.",
    "checkpoint":
        "Supply checkpoint config/vocabulary/file evidence from your "
        "own copy of the model so identity can be verified, not assumed.",
    "truncation":
        "Record detected genes per cell against the checkpoint gene "
        "token limit, truncated cells and label flips bound reuse.",
    "label_compatibility":
        "Record label vocabulary, definitions and mapping version for "
        "both sides so drift can be checked, not harmonized away.",
    "label_rejection":
        "Record whether rejection of unlisted labels is supported, "
        "and by what method.",
    "donor_leakage":
        "Record donor identifiers and train/test partitions so donor "
        "overlap can be checked directly.",
    "pretraining_overlap":
        "Supply cohort-specific evidence about pretraining corpus "
        "overlap. Without it, overlap stays UNKNOWN.",
    "batch_confounders":
        "Record batch and group structure so confounding can be "
        "checked before any correction obscures it.",
    "stability":
        "Record replicate/stability evidence for the saved artifact.",
    "artifact_compatibility":
        "Record artifact kind, shape and operation so compatibility "
        "for the named operation can be checked.",
}


def print_gates(report: dict) -> None:
    print(f"\nOverall disposition: {report['overall_disposition']}")
    print("PASS means evidence supports reuse for the named operation. "
          "FAIL means evidence says no. UNKNOWN means the proof is "
          "not there, it is not a soft pass.\n")
    for gate in report["gates"]:
        print(f"  {gate['gate']}: {gate['result']}")
        if gate["result"] != "PASS":
            for action in gate.get("corrective_actions") or []:
                print(f"      fix: {action}")
            missing = gate.get("missing_information") or []
            if missing:
                shown = ", ".join(str(item) for item in missing[:4])
                extra = f" (+{len(missing) - 4} more)" if len(missing) > 4 else ""
                print(f"      missing: {shown}{extra}")
            hint = EVIDENCE_HINTS.get(gate["gate"])
            if gate["result"] == "UNKNOWN" and hint:
                print(f"      evidence that would change this: {hint}")


def write_synthetic_h5ad(path: Path) -> None:
    """Tiny synthetic cohort metadata. Not biological evidence.

    Secondary mechanics fixture only. It is not the tutorial path
    and it is not biological evidence. The panel holds 2000 genes
    so the recorded detected gene counts are possible inside it.
    One cell records 1500 detected genes, above the scgpt-blood
    1199 gene-token limit and below the 2000 gene panel size. X is
    zeros and is never read by inspect.
    """
    import h5py
    import numpy as np

    if Path(path).is_symlink():
        raise ValueError("refusing to write synthetic cohort through a symlink")
    with h5py.File(path, "w") as root:
        obs = root.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset(
            "_index",
            data=np.array(["cell-1", "cell-2", "cell-3", "cell-4"], dtype="S"))
        obs.create_dataset(
            "donor_id",
            data=np.array(["donor-a", "donor-a", "donor-b", "donor-b"],
                          dtype="S"))
        labels = obs.create_group("cell_type")
        labels.create_dataset("codes", data=np.array([0, 0, 1, 1]))
        labels.create_dataset(
            "categories", data=np.array(["T cell", "B cell"], dtype="S"))
        obs.create_dataset(
            "batch",
            data=np.array(["batch-1", "batch-2", "batch-1", "batch-2"],
                          dtype="S"))
        obs.create_dataset(
            "split",
            data=np.array(["train", "train", "test", "test"], dtype="S"))
        obs.create_dataset(
            "n_genes_by_counts", data=np.array([100, 1500, 200, 300]))
        var = root.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset(
            "_index",
            data=np.array([f"GENE{i}" for i in range(1, 2001)],
                          dtype="S"))
        uns = root.create_group("uns")
        uns.create_dataset(
            "input_scale",
            data=np.array("quantile_binned_log1p", dtype="S"))
        root.create_dataset("X", data=np.zeros((4, 2000)))
    os.chmod(path, 0o600)


def run_inspect(cohort: Path, checkpoint: str, out_dir: Path) -> dict | None:
    inspect_dir = out_dir / "inspect"
    if inspect_dir.is_symlink() or (inspect_dir / "report.json").is_symlink():
        raise ValueError("refusing symlinked inspect output")
    command = [
        sys.executable, "-m", "cellboundary", "inspect", str(cohort),
        "--checkpoint", checkpoint, "--redacted",
        "--out-dir", str(inspect_dir),
    ]
    print(f"\nRunning: cellboundary inspect {cohort.name} "
          f"--checkpoint {checkpoint} --redacted")
    # The package parent is `src` in a checkout and site-packages
    # when installed. Either way the subprocess finds this package.
    package_parent = str(Path(__file__).resolve().parents[1])
    env = {**os.environ,
           "PYTHONPATH": package_parent + os.pathsep
           + os.environ.get("PYTHONPATH", "")}
    proc = subprocess.run(command, capture_output=True, text=True,
                          env=env, check=False, timeout=1800)
    print(proc.stdout.strip())
    report_path = inspect_dir / "report.json"
    if not report_path.exists():
        print("Inspect did not produce a report. Its message was:",
              file=sys.stderr)
        print(proc.stderr.strip(), file=sys.stderr)
        return None
    print(f"Inspect exit code {proc.returncode} "
          "(0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid). "
          "The tutorial continues either way, reading this result "
          "is the exercise.")
    if report_path.is_symlink():
        raise ValueError("refusing symlinked inspect report")
    with report_path.open("rb") as handle:
        raw_report = handle.read(128 * 1024 * 1024 + 1)
    if len(raw_report) > 128 * 1024 * 1024:
        raise ValueError("inspect report exceeds the size cap")
    return json.loads(raw_report.decode("utf-8"))


# Synthetic manifest pair fallback, for machines without h5py.
# The clean pair is an invented 1000 cell fixture, sized so the
# recorded rates have denominators that can certify them.
# Fixtures are synthetic software fixture checks, not biological
# evidence. The clean pair earns PASS only because the evidence files
# exist unchanged under the evidence base.

# Structured evidence records. The measured values match the
# invented 1000 cell fixture manifest, so content parsing and
# cross checks pass on mechanics. That still says nothing
# biological.
_EVIDENCE_TEXT = json.dumps({
    "kind": "gate_evidence",
    "subject_id": "tutorial-fixture",
    "measured": {
        "vocabulary_size": 100,
        "donor_count": 10,
        "cell_count": 1000,
        "label_set": ["A", "B"],
        "accession_ids": ["FIXTURE-ACC-1"],
        "checkpoint_sha256": "a" * 64,
    },
}, indent=2, sort_keys=True) + "\n"
_PRETRAINING_EVIDENCE_TEXT = json.dumps({
    "kind": "pretraining_overlap",
    "subject_id": "tutorial-fixture",
    "measured": {
        "accession_ids": ["FIXTURE-ACC-1"],
        "overlap_level": "none",
        "checkpoint_sha256": "a" * 64,
    },
}, indent=2, sort_keys=True) + "\n"
_GATE_REF = "tutorial-gate-evidence.json"
_PRETRAINING_REF = "tutorial-pretraining-evidence.json"
_EVIDENCE_SHA = hashlib.sha256(_EVIDENCE_TEXT.encode()).hexdigest()
_PRETRAINING_SHA = hashlib.sha256(
    _PRETRAINING_EVIDENCE_TEXT.encode()).hexdigest()


def _provenance(ref: str, sha256: str, kind: str, claims: dict) -> dict:
    return {
        "schema_version": "1.0", "ref": ref, "sha256": sha256,
        "created_at": "2020-01-01T00:00:00Z",
        "source_identity": "tutorial fixture",
        "software_name": "tutorial", "software_version": "1.0",
        "dataset_id": "tutorial-fixture",
        "checkpoint_id": "tutorial-fixture-model",
        "digest_origin": "supplied_by_source",
        "evidence_id": ref,
        "kind": kind,
        "subject_id": "tutorial-fixture",
        "claims": claims,
        # Each record names only the field it sourced. Naming both
        # fields on both records makes the two records point at
        # each other, which proves nothing.
        "field_sources": (
            {"genes.ids": _GATE_REF} if kind == "gate_evidence"
            else {"pretraining_overlap.accessions_checked": _PRETRAINING_REF}),
    }


def _complete_manifest() -> dict:
    """Invented 1000 cell synthetic manifest that can earn PASS.

    Realistic denominators, so the recorded rates can be certified
    on mechanics. It is still invented. PASS here is synthetic
    mechanics only, recorded fields only, not biological evidence.
    PASS also requires the evidence files to exist unchanged under
    the evidence base.
    """
    return {
        "schema_version": "1.1",
        "artifact_id": "tutorial-fixture-a",
        "dataset": {"id": "tutorial-fixture", "version": "1",
                    "organism": "human",
                    "provenance": "tutorial fixture",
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
        "genes": {"namespace": "ensembl", "vocabulary_version": "tutorial-v1",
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
            "mapping_version": "tutorial-v1",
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
            "id": "tutorial-fixture-model", "version": "1",
            "architecture": "fixture",
            "checkpoint_sha256": "a" * 64,
            "training_vocabulary": "tutorial-v1",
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
            "evidence_refs": [{"ref": _PRETRAINING_REF,
                               "sha256": _PRETRAINING_SHA}],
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
        "provenance": {"source_refs": ["tutorial-fixture-source"]},
        "evidence_refs": [_GATE_REF],
        "gate_evidence": {name: [_GATE_REF] for name in GATE_NAMES},
        "evidence_provenance": [
            _provenance(_GATE_REF, _EVIDENCE_SHA, "gate_evidence",
                        {"vocabulary_size": 100, "donor_count": 10,
                         "cell_count": 1000, "label_set": ["A", "B"],
                         "accession_ids": ["FIXTURE-ACC-1"],
                         "checkpoint_sha256": "a" * 64}),
            _provenance(_PRETRAINING_REF, _PRETRAINING_SHA,
                        "pretraining_overlap",
                        {"accession_ids": ["FIXTURE-ACC-1"],
                         "overlap_level": "none",
                         "checkpoint_sha256": "a" * 64}),
        ],
    }


SYNTHETIC_WARNING = (
    "Synthetic tutorial fixture. Mechanics only. This report is "
    "not a biological cohort verdict and is not biological evidence."
)


def mark_synthetic(report: dict) -> dict:
    """Label a synthetic report inside the report contract.

    The warning travels in the warnings list (and its report_quality
    mirror) so the file stays a valid report and cannot be mistaken
    for a cohort verdict when shared alone.
    """
    marked = copy.deepcopy(report)
    for holder in (marked, marked.get("report_quality") or {}):
        warnings = holder.get("warnings")
        if isinstance(warnings, list) and SYNTHETIC_WARNING not in warnings:
            warnings.append(SYNTHETIC_WARNING)
    return marked


def write_root_report(out_dir: Path, report: dict, synthetic: bool, inputs=()) -> Path:
    """Write the documented report.json and report.md at out_dir root."""
    payload = mark_synthetic(report) if synthetic else report
    json_path = out_dir / "report.json"
    safe_write_text(
        json_path, json.dumps(payload, indent=2, sort_keys=True) + "\n",
        inputs=inputs)
    markdown = render_markdown(payload)
    if synthetic:
        markdown = ("# Synthetic tutorial report. Mechanics only, "
                    "not a biological cohort verdict.\n\n" + markdown)
    safe_write_text(out_dir / "report.md", markdown, inputs=inputs)
    return json_path


def run_synthetic_pair_fixtures(out_dir: Path, inputs=()) -> list[dict]:
    print("\nSynthetic manifest-pair fixture check (labelled synthetic, "
          "software mechanics only, not biological evidence).")
    fixture_dir = out_dir / "synthetic_pair"
    ensure_output_dir(fixture_dir)
    safe_write_text(fixture_dir / _GATE_REF, _EVIDENCE_TEXT, inputs=inputs)
    safe_write_text(
        fixture_dir / _PRETRAINING_REF, _PRETRAINING_EVIDENCE_TEXT,
        inputs=inputs)
    reports = []
    for name, mutate in (
        ("clean pair", None),
        ("planted donor leakage",
         lambda cand: cand["cells"]["partitions"]["test"]
         .update(donor_ids=["d1", "d7", "d8", "d9", "d10"])),
    ):
        reference = _complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "tutorial-fixture-b"
        if mutate:
            mutate(candidate)
        report = run_preflight(
            reference, candidate,
            operation="same_cells",
            evidence_base=fixture_dir)
        print(f"\n--- Synthetic scenario: {name} ---")
        print_gates(report)
        reports.append(report)
    names = ("clean_pair_report", "planted_donor_leakage_report")
    for name, item in zip(names, reports):
        marked = mark_synthetic(item)
        safe_write_text(
            fixture_dir / f"{name}.json",
            json.dumps(marked, indent=2, sort_keys=True) + "\n",
            inputs=inputs)
        safe_write_text(
            fixture_dir / f"{name}.md",
            "# Synthetic tutorial report. Mechanics only, not a "
            "biological cohort verdict.\n\n" + render_markdown(marked),
            inputs=inputs)
    return reports


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="AnnData tutorial for CellBoundary inspect.")
    parser.add_argument("--out-dir", type=Path, default=Path("tutorial-out"))
    parser.add_argument("--cohort", type=Path,
                        help="Your local h5ad cohort. Omit to use a tiny "
                             "synthetic cohort when h5py is available.")
    parser.add_argument("--checkpoint", default="scgpt-blood",
                        choices=CHECKPOINTS,
                        help="Known checkpoint contract to inspect against.")
    parser.add_argument("--force", action="store_true",
                        help="Reuse --out-dir even if a tutorial summary "
                             "already exists there.")
    args = parser.parse_args(argv)
    try:
        return _run(parser, args)
    except (ValueError, RecursionError) as error:
        print(f"tutorial failed. {error}", file=sys.stderr)
        return 2


def _run(parser, args) -> int:

    if args.cohort is not None and not args.cohort.is_file():
        parser.error(f"cohort file not found: {args.cohort}")
    summary_path = args.out_dir / "tutorial_summary.md"
    inputs = [args.cohort] if args.cohort is not None else []
    # Refuse planted symlinks, including dangling ones, before any
    # inspect subprocess or file writing.
    try:
        if args.out_dir.is_symlink():
            raise ValueError("refusing symlinked output directory")
        check_output_paths(
            [summary_path, args.out_dir / "report.json",
             args.out_dir / "report.md",
             args.out_dir / "synthetic_cohort.h5ad"], inputs)
        for name in ("inspect", "synthetic_pair"):
            if (args.out_dir / name).is_symlink():
                raise ValueError("refusing symlinked tutorial output directory")
    except ValueError as error:
        parser.error(str(error))
    if summary_path.exists() and not args.force:
        parser.error(f"{summary_path} already exists, choose a new "
                     "--out-dir or pass --force")
    try:
        ensure_output_dir(args.out_dir)
    except ValueError as error:
        parser.error(str(error))

    have_h5py = importlib.util.find_spec("h5py") is not None
    have_anndata = importlib.util.find_spec("anndata") is not None
    print("CellBoundary AnnData tutorial")
    if have_h5py:
        print("h5py is installed, so this run touches a real h5ad "
              "file. AnnData itself is optional because inspect "
              "reads h5ad metadata through h5py.")
    else:
        print("h5py is not installed yet, so this run cannot touch "
              "an h5ad file. For the AnnData lesson the tutorial "
              "page describes, install the h5ad extra first. "
              + _h5ad_install_guidance()
              + " Then run the tutorial again. AnnData itself is "
              "optional because "
              "inspect reads h5ad metadata through h5py. The "
              "synthetic fallback below still teaches the report "
              "shape.")

    mode = None
    report = None
    summary_overall = None
    if args.cohort is not None and have_h5py:
        mode = "own cohort inspect (redacted)"
        report = run_inspect(args.cohort, args.checkpoint, args.out_dir)
    elif args.cohort is None and have_h5py:
        cohort = args.out_dir / "synthetic_cohort.h5ad"
        write_synthetic_h5ad(cohort)
        print("\nCreated a synthetic mechanics cohort (4 cells, "
              "2000 genes). "
              "Synthetic data shows mechanics only, it is not "
              "biological evidence.")
        mode = "synthetic cohort inspect (redacted)"
        report = run_inspect(cohort, args.checkpoint, args.out_dir)
    else:
        if args.cohort is not None:
            print("\nYou supplied a cohort, but h5py is not installed, so "
                  "inspect cannot read h5ad metadata here. "
                  + _h5ad_install_guidance()
                  + " Then re-run. Your cohort was not read.")
        else:
            print("\nh5py is not installed, so the h5ad inspect path "
                  "cannot run here. " + _h5ad_install_guidance())
        print("Falling back to the manifest-pair preflight path, which "
              "needs only the standard library.")
        mode = "synthetic manifest-pair fallback (h5py unavailable)"
        reports = run_synthetic_pair_fixtures(args.out_dir, inputs=inputs)
        report = reports[-1]
        summary_overall = (
            "synthetic clean pair PASS, synthetic planted donor "
            "leakage FAIL (expected outcomes, not a cohort verdict)")

    if report is not None and mode.endswith("inspect (redacted)"):
        print_gates(report)
    root_report = None
    if report is not None:
        synthetic = mode.startswith("synthetic")
        root_report = write_root_report(args.out_dir, report, synthetic, inputs=inputs)
        print(f"\nWrote {root_report} and {args.out_dir / 'report.md'}"
              + (" (synthetic, mechanics only)." if synthetic else "."))

    unknown_count = 0
    if report is not None:
        unknown_count = sum(
            1 for gate in report.get("gates", [])
            if gate.get("result") == "UNKNOWN")
    if mode.startswith("synthetic manifest-pair"):
        next_step = (
            "Next, compare the two synthetic outcomes. The clean "
            "PASS pair is in "
            "`tutorial-out/synthetic_pair/clean_pair_report.md` "
            "and the planted donor leakage FAIL is the headline "
            "`tutorial-out/report.md`. That FAIL report has no "
            "UNKNOWN queue, so explaining it teaches little about "
            "UNKNOWN. To learn the UNKNOWN queue, run "
            "`cellboundary explain samples/inspect_report.json` "
            "from a checkout, or inspect your own cohort after "
            "installing the h5ad extra and explain that report. "
            "Explain exits with the report code, 0 PASS, 10 FAIL, "
            "11 UNKNOWN, 2 invalid, so gate a pipeline on inspect "
            "or preflight directly, not on the tutorial. The "
            "tutorial itself exits 0 when it completes.")
    elif unknown_count:
        next_step = (
            "Next, explain the UNKNOWN gates in this report with "
            "`cellboundary explain tutorial-out/report.json`. It "
            "prints the immediate decision first, then who owns "
            "each missing field. Its exit code follows the "
            "report, 0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid, so "
            "gate a pipeline on inspect or preflight directly, "
            "not on the tutorial. The tutorial itself exits 0 "
            "when it completes, even when the report disposition "
            "is FAIL or UNKNOWN.")
    else:
        next_step = (
            "Next, inspect your own cohort and explain that "
            "report, because this report has no UNKNOWN queue to "
            "learn from. Explain exits with the report code, "
            "0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid. The tutorial "
            "itself exits 0 when it completes.")
    lines = [
        "# CellBoundary tutorial summary",
        "",
        f"- Mode: {mode}",
        f"- Checkpoint: {args.checkpoint}",
        f"- Overall disposition: "
        f"{summary_overall or (report['overall_disposition'] if report else 'no report')}",
        "",
        "UNKNOWN means the proof is not there. It is not a soft pass. "
        "Each UNKNOWN gate in the report names the missing information "
        "and a corrective action, supplying that evidence from source "
        "records is what changes it. No checkpoint vocabulary is "
        "bundled or invented: exact gene overlap needs the vocabulary "
        "file from your own copy of the model.",
        "",
        "Synthetic fixtures in this tutorial are software "
        "fixture checks, not biological evidence. Inspect reads "
        "metadata only, X count values are never read and weights are "
        "never loaded.",
        "",
        next_step,
        "",
    ]
    safe_write_text(summary_path, "\n".join(lines), inputs=inputs)
    print(f"\nWrote {summary_path}")
    print("Tutorial complete. The disposition above is the lesson, "
          "whatever it says.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
