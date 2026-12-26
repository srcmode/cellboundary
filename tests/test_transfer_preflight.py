"""Software fixture tests only. These are not biological evidence."""

import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.transfer_preflight import (
    load_manifest,
    render_markdown,
    run_preflight,
    validate_manifest,
    validate_report,
)


GATE_EVIDENCE_REF = "fixture-evidence.json"
GATE_EVIDENCE_TEXT = json.dumps({
    "kind": "gate_evidence", "subject_id": "fixture",
    "measured": {"vocabulary_size": 100, "donor_count": 10,
                 "cell_count": 1000, "label_set": ["A", "B"],
                 "accession_ids": ["FIXTURE-ACC-1"],
                 "checkpoint_sha256": "a" * 64},
}, indent=2, sort_keys=True) + "\n"
PRETRAINING_EVIDENCE_REF = "pretraining-evidence.json"
PRETRAINING_EVIDENCE_TEXT = json.dumps({
    "kind": "pretraining_overlap", "subject_id": "fixture",
    "measured": {"accession_ids": ["FIXTURE-ACC-1"],
                 "overlap_level": "none",
                 "checkpoint_sha256": "a" * 64},
}, indent=2, sort_keys=True) + "\n"


def _sha(text):
    return hashlib.sha256(text.encode()).hexdigest()


def provenance_record(ref, text):
    """Complete provenance for a real fixture evidence file."""
    return {
        "schema_version": "1.0",
        "ref": ref,
        "sha256": _sha(text),
        "created_at": "2020-01-01T00:00:00Z",
        "source_identity": "fixture source",
        "software_name": "fixture software",
        "software_version": "1.0",
        "dataset_id": "fixture",
        "checkpoint_id": "fixture-model",
        "digest_origin": "supplied_by_source",
        "evidence_id": ref,
        "kind": ("pretraining_overlap"
                 if ref == PRETRAINING_EVIDENCE_REF else "gate_evidence"),
        "subject_id": "fixture",
        "claims": ({"accession_ids": ["FIXTURE-ACC-1"],
                    "overlap_level": "none",
                    "checkpoint_sha256": "a" * 64}
                   if ref == PRETRAINING_EVIDENCE_REF else
                   {"vocabulary_size": 100, "donor_count": 10,
                    "cell_count": 1000, "label_set": ["A", "B"],
                    "accession_ids": ["FIXTURE-ACC-1"],
                    "checkpoint_sha256": "a" * 64}),
        "field_sources": {"genes.ids": GATE_EVIDENCE_REF},
    }


def write_evidence_files(base):
    """Write the real evidence files the complete fixture references."""
    base = Path(base)
    (base / GATE_EVIDENCE_REF).write_text(GATE_EVIDENCE_TEXT)
    (base / PRETRAINING_EVIDENCE_REF).write_text(PRETRAINING_EVIDENCE_TEXT)


def complete_manifest():
    """Schema 1.1 fixture. PASS needs the evidence files under the base."""
    # Realistic denominators. A 12 cell fixture cannot certify the
    # recorded rates, so the PASS fixture carries 1000 cells, 100
    # genes and recorded numerators and denominators throughout.
    return {
        "schema_version": "1.1",
        "artifact_id": "fixture-a",
        "dataset": {"id": "fixture", "version": "1", "organism": "human",
                    "provenance": "fixture source", "assay": "scRNA-seq",
                    "chemistry": "3prime", "tissue": "blood",
                    "accession": "FIXTURE-ACC-1", "taxon_id": "NCBITaxon:9606",
                    "genome_build": "GRCh38", "median_genes_per_cell": 2000,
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
        "genes": {"namespace": "ensembl", "vocabulary_version": "fixture-v1",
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
            "mapping_version": "fixture-v1",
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
            "id": "fixture-model", "version": "1", "architecture": "fixture",
            "checkpoint_sha256": "a" * 64, "training_vocabulary": "fixture-v1",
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
                               "sha256": _sha(PRETRAINING_EVIDENCE_TEXT)}],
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
        "stability": {"exact_equal": True, "maximum_absolute_difference": 0.0,
                      "label_flip_cells": 0, "replicates": 2,
                      "perturbation": "cell_order_permutation",
                      "perturbation_magnitude": 0.0,
                      "prespecified_max_flip_rate": 0.01},
        "artifact": {"kind": "embedding", "shape": [1000, 2]},
        "provenance": {"source_refs": ["fixture-source"]},
        "evidence_refs": [GATE_EVIDENCE_REF],
        "gate_evidence": {name: [GATE_EVIDENCE_REF] for name in ("manifest_completeness", "cell_identity", "gene_vocabulary", "input_scale", "checkpoint", "truncation", "label_compatibility", "label_rejection", "donor_leakage", "pretraining_overlap", "batch_confounders", "stability", "artifact_compatibility")},
        "evidence_provenance": [
            provenance_record(GATE_EVIDENCE_REF, GATE_EVIDENCE_TEXT),
            provenance_record(PRETRAINING_EVIDENCE_REF, PRETRAINING_EVIDENCE_TEXT),
        ],
    }


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


class TransferPreflightTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def pair(self, mutate=None):
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        if mutate:
            mutate(reference, candidate)
        return run_preflight(reference, candidate, evidence_base=self.base)

    def test_complete_fixture_passes_and_report_contract(self):
        report = self.pair()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        # Legacy schema 1.0 without provenance stays UNKNOWN overall.
        def legacy(reference, candidate):
            for manifest in (reference, candidate):
                manifest["schema_version"] = "1.0"
                manifest.pop("evidence_provenance")
        legacy_report = self.pair(legacy)
        self.assertTrue(all(item["result"] == "PASS" for item in legacy_report["gates"]))
        self.assertEqual(legacy_report["evidence_integrity"]["status"], "UNVERIFIED")
        self.assertEqual(legacy_report["overall_disposition"], "UNKNOWN")
        self.assertEqual(validate_report(legacy_report), [])
        self.assertEqual(validate_report(report), [])
        self.assertNotIn("trust_score", json.dumps(report))
        markdown = render_markdown(report)
        for heading in ("Executive summary", "Failed checks", "Unknown checks", "Final disposition"):
            self.assertIn(heading, markdown)
        # PASS never travels without its scope qualifier. The top
        # level report keys are a fixed contract, so pass_scope
        # rides inside evidence_integrity, not at the top level.
        self.assertIn("## Scope of PASS, VERIFIED, and COMPATIBLE", markdown)
        self.assertIn("recorded fields only", markdown)
        self.assertIn("gate validity is unproven", markdown)
        self.assertNotIn("pass_scope", report)
        self.assertIn("recorded fields only",
                      report["evidence_integrity"]["pass_scope"])

    def test_missing_metadata_is_unknown_not_pass(self):
        report = self.pair(lambda r, c: c.pop("genes"))
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "UNKNOWN")
        self.assertEqual(report["overall_disposition"], "UNKNOWN")

    def test_duplicate_cell_identity_fails(self):
        report = self.pair(lambda r, c: c["cells"].update(ids=["c1", "c1"] + [f"c{i}" for i in range(3, 1001)]))
        self.assertEqual(gate(report, "cell_identity")["result"], "FAIL")

    def test_duplicate_ids_fail_even_without_donor_ids(self):
        # A measured defect is not hidden behind missing evidence:
        # duplicated barcodes fail identity even when donor
        # identifiers were never recorded.
        def mutate(r, c):
            c["cells"].update(ids=["c1", "c1"] + [f"c{i}" for i in range(3, 1001)])
            c["cells"].pop("donor_ids", None)
        report = self.pair(mutate)
        result = gate(report, "cell_identity")
        self.assertEqual(result["result"], "FAIL")
        self.assertEqual(result["details"]["candidate_duplicate_ids"], 1)

    def test_vocabulary_namespace_and_order_mismatch_fail(self):
        def mutate(r, c):
            c["genes"]["namespace"] = "symbol"
            c["genes"]["ids"] = ["ENSG2", "ENSG1"]
        report = self.pair(mutate)
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")

    def test_input_scale_mismatch_and_unknown_scale(self):
        report = self.pair(lambda r, c: c["preprocessing"].update(input_scale="log1p_normalized"))
        self.assertEqual(gate(report, "input_scale")["result"], "FAIL")
        report = self.pair(lambda r, c: c["preprocessing"].update(input_scale="mystery"))
        self.assertEqual(gate(report, "input_scale")["result"], "UNKNOWN")

    def test_checkpoint_mismatch_fails_direct_comparison(self):
        report = self.pair(lambda r, c: c["model"].update(checkpoint_sha256="b" * 64))
        self.assertEqual(gate(report, "checkpoint")["result"], "FAIL")

    def test_truncation_and_label_flips_fail(self):
        def mutate(r, c):
            c["truncation"].update(
                truncated_cells=100, label_flip_cells=20,
                excess_genes_median=10,
                truncated_counts_by_label={"A": 50, "B": 50},
                flip_counts_by_label={"A": 10, "B": 10})
        report = self.pair(mutate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_truncation_lower_bound_above_cap_fails(self):
        # Cells still above the limit after removing every
        # unmatched panel gene must be truncated. That minimum
        # burden is measured, not exposure, and FAILs above the cap.
        def mutate(r, c):
            c["truncation"] = {
                "sequence_limit": 1199,
                "rule": "detected genes per cell above sequence limit",
                "truncated_cells": 400, "total_cells": 1000,
                "truncated_cells_lower_bound": 200,
                "unmatched_panel_genes": 0,
                "measurement_basis": "upper_bound_pre_vocabulary",
            }
        report = self.pair(mutate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_label_definition_exclusion_and_rejection(self):
        def mutate(r, c):
            c["labels"]["definitions"]["A"] = "different meaning"
            c["labels"]["excluded"] = ["rare state"]
            c["labels"]["rejection"] = {"supported": False}
        report = self.pair(mutate)
        self.assertEqual(gate(report, "label_compatibility")["result"], "FAIL")
        self.assertEqual(gate(report, "label_rejection")["result"], "FAIL")

    def test_donor_overlap_fails_and_missing_partitions_unknown(self):
        report = self.pair(lambda r, c: c["cells"]["partitions"]["test"].update(donor_ids=["d1"]))
        self.assertEqual(gate(report, "donor_leakage")["result"], "FAIL")
        report = self.pair(lambda r, c: c["cells"].pop("partitions"))
        self.assertEqual(gate(report, "donor_leakage")["result"], "UNKNOWN")

    def test_pretraining_overlap_states(self):
        report = self.pair(lambda r, c: c.update(pretraining_overlap={"status": "confirmed_overlap", "evidence_refs": [{"ref": "x", "sha256": "d" * 64}]}))
        self.assertEqual(gate(report, "pretraining_overlap")["result"], "FAIL")
        report = self.pair(lambda r, c: c.update(pretraining_overlap={"status": "unknown"}))
        self.assertEqual(gate(report, "pretraining_overlap")["result"], "UNKNOWN")
        report = self.pair(lambda r, c: c.update(pretraining_overlap={"status": "evidence_no_overlap"}))
        self.assertEqual(gate(report, "pretraining_overlap")["result"], "UNKNOWN")

    def test_batch_confounding_fails(self):
        report = self.pair(lambda r, c: c.update(batch={"batch_by_group": {"b1": {"g1": 2}, "b2": {"g2": 2}}}))
        self.assertEqual(gate(report, "batch_confounders")["result"], "FAIL")

    def test_stability_flip_fails_and_difference_without_tolerance_unknown(self):
        report = self.pair(lambda r, c: c["stability"].update(label_flip_cells=1))
        self.assertEqual(gate(report, "stability")["result"], "FAIL")
        def mutate(r, c):
            c["stability"] = {"exact_equal": False, "maximum_absolute_difference": 0.01, "label_flip_cells": 0, "replicates": 2}
        report = self.pair(mutate)
        self.assertEqual(gate(report, "stability")["result"], "UNKNOWN")

    def test_deterministic_run_id(self):
        self.assertEqual(self.pair()["run_id"], self.pair()["run_id"])

    def test_manifest_validation_and_schemas_exist(self):
        self.assertEqual(validate_manifest(complete_manifest()), [])
        root = Path(__file__).resolve().parents[1]
        expected = {
            "transfer_preflight_manifest_v1.schema.json": "1.0",
            "transfer_preflight_manifest_v1_1.schema.json": "1.1",
            "transfer_preflight_report_v1_2.schema.json": "1.2",
            "transfer_preflight_report_v1_3.schema.json": "1.3",
            "evidence_provenance_v1.schema.json": "1.0",
        }
        for name, version in expected.items():
            schema = json.loads((root / "schemas" / name).read_text())
            self.assertEqual(schema["properties"]["schema_version"]["const"], version)
            packaged = json.loads((root / "src" / "cellboundary" / "schemas" / name).read_text())
            self.assertEqual(packaged, schema)

    def test_load_manifest_rejects_wrong_version(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad-manifest.json"
            path.write_text(json.dumps({"schema_version": "9", "artifact_id": "x"}))
            with self.assertRaises(ValueError):
                load_manifest(path)

    def test_malformed_manifests_raise_clean_errors(self):
        mutations = [
            lambda c: c["genes"].update(ids="ENSG1"),
            lambda c: c["preprocessing"].update(input_scale=["raw_counts"]),
            lambda c: c["cells"].update(donor_ids=["d1"]),
            lambda c: c["labels"]["rejection"].update(supported=1),
            lambda c: c["stability"].update(maximum_absolute_difference=float("nan")),
            lambda c: c["truncation"].update(truncated_cells=-1),
            lambda c: c["artifact"].update(shape="4x2"),
            lambda c: c["batch"].update(batch_by_group={"b1": {"g1": "many"}}),
        ]
        for mutate in mutations:
            reference = complete_manifest(); candidate = complete_manifest(); mutate(candidate)
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate)

    def test_donor_partition_coverage_and_cross_overlap(self):
        report = self.pair(lambda r, c: c["cells"].update(partitions={}))
        self.assertEqual(gate(report, "donor_leakage")["result"], "UNKNOWN")
        def unrelated(r, c):
            c["cells"]["partitions"] = {"train": {"cell_ids": ["x"], "donor_ids": ["z"]}, "test": {"cell_ids": ["y"], "donor_ids": ["w"]}}
        self.assertEqual(gate(self.pair(unrelated), "donor_leakage")["result"], "FAIL")
        def cross(r, c):
            c["cells"]["partitions"] = {"train": {"cell_ids": ["c3", "c4"], "donor_ids": ["d2"]}, "test": {"cell_ids": ["c1", "c2"], "donor_ids": ["d1"]}}
        self.assertEqual(gate(self.pair(cross), "donor_leakage")["result"], "FAIL")

    def test_unknown_operation_rejected_and_report_consistency(self):
        with self.assertRaises(ValueError):
            run_preflight(complete_manifest(), complete_manifest(), operation="direct-embedding-comparison")
        report = self.pair(); report["gates"][0]["result"] = "FAIL"
        self.assertTrue(validate_report(report))

    def test_known_gene_difference_fails_even_when_ids_missing(self):
        def mutate(r, c):
            c["genes"] = {"namespace": "symbol"}
        self.assertEqual(gate(self.pair(mutate), "gene_vocabulary")["result"], "FAIL")

    def test_one_batch_both_groups_is_unknown_not_perfect_association(self):
        def mutate(r, c):
            for manifest in (r, c):
                manifest["batch"]["batch_by_group"] = {"b1": {"g1": 500, "g2": 500}}
                manifest["batch"]["batch_by_label"] = {"b1": {"A": 500, "B": 500}}
                manifest["batch"]["batch_by_donor"] = {
                    "b1": {f"d{i}": 100 for i in range(1, 11)}}
                manifest["batch"]["batch_by_label_by_group"] = {
                    "b1": {"A": {"g1": 250, "g2": 250},
                           "B": {"g1": 250, "g2": 250}}}
                manifest["labels"]["rejection"].update(
                    accepted_error_counts_by_batch={"b1": 9},
                    accepted_counts_by_batch={"b1": 950})
        self.assertEqual(gate(self.pair(mutate), "batch_confounders")["result"], "UNKNOWN")


    def test_label_order_and_probability_width(self):
        def mutate(r, c):
            c["labels"]["vocabulary"] = ["B", "A"]
        self.assertEqual(gate(self.pair(mutate), "label_compatibility")["result"], "FAIL")
        reference = complete_manifest(); candidate = complete_manifest()
        for manifest in (reference, candidate):
            manifest["artifact"] = {"kind": "probabilities", "shape": [1000, 99]}
        with self.assertRaises(ValueError):
            run_preflight(reference, candidate, operation="saved_probability_reuse")

    def test_donor_remapping_same_cells_fails(self):
        def mutate(r, c):
            c["cells"]["donor_ids"] = [f"x{i // 100 + 1}" for i in range(1000)]
            c["cells"]["partitions"] = {
                "train": {"cell_ids": [f"c{i}" for i in range(1, 501)],
                          "donor_ids": [f"x{i}" for i in range(1, 6)]},
                "test": {"cell_ids": [f"c{i}" for i in range(501, 1001)],
                         "donor_ids": [f"x{i}" for i in range(6, 11)]}}
            c["batch"]["batch_by_donor"] = {
                "b1": {f"x{i}": 100 for i in range(1, 6)},
                "b2": {f"x{i}": 100 for i in range(6, 11)}}
        report = self.pair(mutate)
        self.assertEqual(gate(report, "cell_identity")["result"], "FAIL")

    def test_unknown_fields_and_wrong_string_types_rejected(self):
        for mutate in (lambda c: c.update(extra=1), lambda c: c["model"].update(id=3), lambda c: c["provenance"].update(source_refs="x")):
            reference = complete_manifest(); candidate = complete_manifest(); mutate(candidate)
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate)

    def test_joined_decision_regressions(self):
        # Organism mismatch blocks PASS. Checkpoint hash case does not.
        report = self.pair(lambda r, c: c["dataset"].update(organism="mouse"))
        self.assertEqual(gate(report, "manifest_completeness")["result"], "FAIL")
        report = self.pair(lambda r, c: c["model"].update(checkpoint_sha256=c["model"]["checkpoint_sha256"].upper()))
        self.assertEqual(report["overall_disposition"], "PASS")
        # Flip rate alone is instability evidence.
        def flip_rate(r, c):
            for manifest in (r, c):
                manifest["stability"].pop("label_flip_cells")
                manifest["stability"]["any_replicate_flip_rate"] = 0.5
        self.assertEqual(gate(self.pair(flip_rate), "stability")["result"], "FAIL")
        # Absence is not empty. Missing evidence blocks PASS.
        report = self.pair(lambda r, c: c["genes"].pop("unresolved_mappings"))
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "UNKNOWN")
        report = self.pair(lambda r, c: (r["gate_evidence"].pop("stability"), c["gate_evidence"].pop("stability")))
        self.assertEqual(gate(report, "stability")["result"], "UNKNOWN")
        # Empty definitions and whitespace rejection method are invalid manifests.
        for mutate in (lambda c: c["labels"].update(definitions={"A": "", "B": "fixture B"}),
                       lambda c: c["labels"].update(rejection={"supported": True, "method": " "})):
            reference = complete_manifest(); candidate = complete_manifest(); mutate(candidate)
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate)
        # Fabricated PASS report without findings or evidence is invalid.
        report = self.pair()
        for item in report["gates"]:
            item["findings"] = []; item["evidence_refs"] = []
        self.assertTrue(validate_report(report))

    def test_gate_evidence_required_from_each_artifact(self):
        # One sided deletion or emptying blocks PASS and keeps attribution.
        for mutate in (
            lambda r, c: c["gate_evidence"].pop("stability"),
            lambda r, c: c["gate_evidence"].update(stability=[]),
            lambda r, c: r.update(gate_evidence={}),
            lambda r, c: c.pop("gate_evidence"),
        ):
            report = self.pair(mutate)
            self.assertNotEqual(report["overall_disposition"], "PASS")
            self.assertEqual(validate_report(report), [])
        report = self.pair(lambda r, c: c["gate_evidence"].pop("stability"))
        stability = gate(report, "stability")
        self.assertEqual(stability["result"], "UNKNOWN")
        self.assertEqual(stability["evidence_refs_by_side"]["reference"], [GATE_EVIDENCE_REF])
        self.assertEqual(stability["evidence_refs_by_side"]["candidate"], [])
        self.assertIn("candidate.gate_evidence.stability", stability["missing_information"])
        self.assertIn(f"Evidence reference {GATE_EVIDENCE_REF}", render_markdown(report))
        # A report claiming PASS with one sided evidence is invalid.
        report = self.pair()
        stability = gate(report, "stability")
        stability["evidence_refs_by_side"]["candidate"] = []
        self.assertTrue(validate_report(report))

    def test_batch_definition_compared_across_artifacts(self):
        for mutate in (
            lambda r, c: c["batch"].update(batch_field="other_batch"),
            lambda r, c: c["batch"].update(group_field="other_group"),
            lambda r, c: c["batch"].update(
                batch_by_group={"b1": {"h1": 250, "h2": 250},
                                "b2": {"h1": 250, "h2": 250}},
                batch_by_label_by_group={
                    batch: {label: {"h1": 125, "h2": 125}
                            for label in ("A", "B")}
                    for batch in ("b1", "b2")}),
        ):
            report = self.pair(mutate)
            self.assertEqual(gate(report, "batch_confounders")["result"], "UNKNOWN")
            self.assertNotEqual(report["overall_disposition"], "PASS")
        report = self.pair(lambda r, c: (r["batch"].pop("group_field"), c["batch"].pop("group_field")))
        self.assertEqual(gate(report, "batch_confounders")["result"], "UNKNOWN")
        self.assertTrue(gate(report, "batch_confounders")["findings"])
        self.assertEqual(validate_report(report), [])

    def test_empty_preprocessing_steps_rejected(self):
        for steps in ([""], [" "], ["fixture raw counts", ""]):
            def mutate(r, c, steps=steps):
                r["preprocessing"]["steps"] = list(steps)
                c["preprocessing"]["steps"] = list(steps)
            with self.assertRaises(ValueError):
                self.pair(mutate)

    def test_manifest_loader_rejects_duplicate_keys_and_constants(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = Path(directory.name) / "strict-manifest.json"
        for text in (
            '{"schema_version": "0.0", "schema_version": "1.0", "artifact_id": "x"}',
            '{"schema_version": "1.0", "artifact_id": "x", "dataset": {"id": "a", "id": "b"}}',
            '{"schema_version": "1.0", "artifact_id": "x", "stability": {"maximum_absolute_difference": NaN}}',
            '{"schema_version": "1.0", "artifact_id": "x", "stability": {"tolerance": Infinity}}',
            '{"schema_version": "1.0", "artifact_id": "x", "stability": {"tolerance": -Infinity}}',
        ):
            path.write_text(text)
            with self.assertRaises(ValueError):
                load_manifest(path)

    def test_empty_train_or_test_partition_is_unknown_not_pass(self):
        def partitions(train_cells, train_donors, test_cells, test_donors, extra=None):
            def mutate(r, c):
                for manifest in (r, c):
                    manifest["cells"]["partitions"] = {
                        "train": {"cell_ids": list(train_cells), "donor_ids": list(train_donors)},
                        "test": {"cell_ids": list(test_cells), "donor_ids": list(test_donors)},
                    }
                    if extra:
                        manifest["cells"]["partitions"].update(copy.deepcopy(extra))
                    manifest["cells"]["partition_by_label"] = {
                        name: {"A": len(part["cell_ids"]) // 2,
                               "B": len(part["cell_ids"])
                               - len(part["cell_ids"]) // 2}
                        for name, part in
                        manifest["cells"]["partitions"].items()}
            return mutate
        cases = (
            # I55. Empty train and test, all cells in validation.
            partitions([], [], [], [], {"validation": {"cell_ids": [f"c{i}" for i in range(1, 1001)], "donor_ids": [f"d{i}" for i in range(1, 11)]}}),
            # I56. Empty test, all cells in train.
            partitions([f"c{i}" for i in range(1, 1001)], [f"d{i}" for i in range(1, 11)], [], []),
            # Empty train, all cells in test.
            partitions([], [], [f"c{i}" for i in range(1, 1001)], [f"d{i}" for i in range(1, 11)]),
        )
        for mutate in cases:
            report = self.pair(mutate)
            donor_gate = gate(report, "donor_leakage")
            self.assertEqual(donor_gate["result"], "UNKNOWN")
            self.assertNotEqual(report["overall_disposition"], "PASS")
            self.assertTrue(any(item.endswith(".non_empty_cell_and_donor_ids")
                                for item in donor_gate["missing_information"]))
            self.assertEqual(validate_report(report), [])

    def test_organism_human_homo_sapiens_alias_is_unknown_not_fail_or_pass(self):
        for reference_organism, candidate_organism in (
            ("human", "Homo sapiens"),
            ("Homo sapiens", "human"),
            (" HUMAN ", " Homo sapiens "),
        ):
            def mutate(r, c, left=reference_organism, right=candidate_organism):
                r["dataset"]["organism"] = left
                c["dataset"]["organism"] = right
                r["dataset"].pop("taxon_id")
                c["dataset"].pop("taxon_id")
            report = self.pair(mutate)
            manifest_gate = gate(report, "manifest_completeness")
            self.assertEqual(manifest_gate["result"], "UNKNOWN")
            self.assertEqual(report["overall_disposition"], "UNKNOWN")
            self.assertIn("dataset.organism_alias_compatibility",
                          manifest_gate["missing_information"])
            self.assertEqual(validate_report(report), [])
        # A shared taxon identifier resolves the alias.
        report = self.pair(lambda r, c: c["dataset"].update(organism="Homo sapiens"))
        self.assertEqual(gate(report, "manifest_completeness")["result"], "PASS")
        # The alias rule is narrow. A different organism still fails and
        # identical recorded names still pass.
        report = self.pair(lambda r, c: c["dataset"].update(organism="mouse"))
        self.assertEqual(gate(report, "manifest_completeness")["result"], "FAIL")
        def same(r, c):
            r["dataset"]["organism"] = "Homo sapiens"
            c["dataset"]["organism"] = "Homo sapiens"
        self.assertEqual(self.pair(same)["overall_disposition"], "PASS")

    def test_markdown_escapes_user_strings(self):
        def mutate(r, c):
            c["artifact_id"] = "evil\n# Injected heading"
            for manifest in (r, c):
                manifest["gate_evidence"]["stability"] = ["ref\n## Injected [x](https://example.invalid) <b>bold</b>"]
        markdown = render_markdown(self.pair(mutate))
        self.assertNotIn("\n# Injected heading", markdown)
        self.assertNotIn("\n## Injected", markdown)
        self.assertIn("\\[x\\]", markdown)
        self.assertIn("\\<b\\>", markdown)

    def test_input_scale_fail_precedence_and_stability_contradictions(self):
        def scale(r,c):
            r["preprocessing"]["scale_detail"]="a"; c["preprocessing"].update(input_scale="log1p_normalized",scale_detail="b")
        self.assertEqual(gate(self.pair(scale),"input_scale")["result"],"FAIL")
        for stability in (
            {"exact_equal":False,"maximum_absolute_difference":0.0,"label_flip_cells":0,"replicates":2},
            {"maximum_absolute_difference":0.0,"median_cosine":0.0,"minimum_cosine":0.0,"label_flip_cells":0,"replicates":2},
            {"exact_equal":False,"maximum_absolute_difference":0.001,"tolerance":0.01,"median_cosine":0.0,"minimum_cosine":0.0,"label_flip_cells":0,"replicates":2},
        ):
            report=self.pair(lambda r,c,st=stability:(r.update(stability=dict(st)),c.update(stability=dict(st))))
            self.assertEqual(gate(report,"stability")["result"],"FAIL")
    def test_batch_zero_vocabulary_and_markdown_details(self):
        # An all zero group is phantom structure. It is dropped
        # before judging, so it cannot dilute or block the verdict.
        report=self.pair(lambda r,c:c["batch"]["batch_by_group"]["b1"].update(g3=0))
        self.assertEqual(gate(report,"batch_confounders")["result"],"PASS")
        report=self.pair(lambda r,c:c["batch"].update(batch_field="[x](https://example.invalid) <b>bold</b>"))
        md=render_markdown(report); self.assertIn("\\[x\\]",md); self.assertNotIn("[x](https://example.invalid)",md)
    def test_evidence_base_and_report_whitespace(self):
        reference=complete_manifest();candidate=copy.deepcopy(reference);candidate["artifact_id"]="fixture-b"
        self.assertEqual(gate(run_preflight(reference,candidate),"pretraining_overlap")["result"],"UNKNOWN")
        report=self.pair(); report["gates"][0]["findings"]=[" "]
        self.assertTrue(validate_report(report))
        report=self.pair(); del report["gates"][0]["evidence_refs_by_side"]
        self.assertTrue(validate_report(report))
    def test_dataset_identity_mismatch_blocks_pass(self):
        report=self.pair(lambda r,c:c["dataset"].update(id="other",version="2"))
        self.assertEqual(gate(report,"manifest_completeness")["result"],"UNKNOWN")
        self.assertEqual(report["overall_disposition"],"UNKNOWN")
    def test_stability_low_cosine_and_unbounded_tolerance_block_pass(self):
        for stability in (
            {"exact_equal":False,"maximum_absolute_difference":0.001,"tolerance":0.01,"tolerance_basis":"fixture","median_cosine":0.1,"minimum_cosine":0.1,"label_flip_cells":0,"replicates":2},
            {"exact_equal":False,"maximum_absolute_difference":1e8,"tolerance":1e9,"label_flip_cells":0,"replicates":2},
        ):
            report=self.pair(lambda r,c,st=stability:(r.update(stability=dict(st)),c.update(stability=dict(st))))
            self.assertEqual(gate(report,"stability")["result"],"UNKNOWN")
    def test_run_id_independent_of_evidence_base_path(self):
        import tempfile
        from pathlib import Path
        reports=[]
        for _ in range(2):
            with tempfile.TemporaryDirectory() as tmp:
                write_evidence_files(tmp)
                reference=complete_manifest();candidate=copy.deepcopy(reference);candidate["artifact_id"]="fixture-b"
                reports.append(run_preflight(reference,candidate,evidence_base=tmp))
        self.assertEqual(reports[0]["run_id"],reports[1]["run_id"])
        self.assertEqual(reports[0]["overall_disposition"],"PASS")
        self.assertEqual(reports[0]["evidence_integrity"]["status"],"VERIFIED")


if __name__ == "__main__":
    unittest.main()
