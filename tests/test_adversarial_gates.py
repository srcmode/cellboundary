"""Adversarial Transfer Preflight gate tests.

Software fixtures only. These are not biological evidence.

Every scenario names the target gate, the expected outcome, the evidence
reference that must be carried, the corrective action where the engine
records one, and the unrelated gates that must stay PASS. Scenarios that
legitimately touch a second gate name that gate explicitly. UNKNOWN is
preserved. Missing proof must never become PASS.

Tests marked as desired behaviour encode the contract an external user
relies on. Where current code does not meet it the test fails on purpose
and docs/defect_register.md records the defect. Do not weaken those
assertions to make the suite green. Fix the implementation instead.
"""

import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.transfer_preflight import (
    GATE_NAMES,
    load_manifest,
    render_markdown,
    run_preflight,
    validate_manifest,
    validate_report,
)

EVIDENCE_TEXT = json.dumps({
    "kind": "pretraining_overlap", "subject_id": "fixture",
    "measured": {"accession_ids": ["FIXTURE-ACC-1"],
                 "overlap_level": "none",
                 "checkpoint_sha256": "a" * 64},
}, indent=2, sort_keys=True) + "\n"
EVIDENCE_SHA = hashlib.sha256(EVIDENCE_TEXT.encode()).hexdigest()
GATE_EVIDENCE_REF = "fixture-gate-evidence.json"
GATE_EVIDENCE_TEXT = json.dumps({
    "kind": "gate_evidence", "subject_id": "fixture",
    "measured": {"vocabulary_size": 100, "donor_count": 10,
                 "cell_count": 1000, "label_set": ["A", "B"],
                 "accession_ids": ["FIXTURE-ACC-1"],
                 "checkpoint_sha256": "a" * 64},
}, indent=2, sort_keys=True) + "\n"
GATE_EVIDENCE_SHA = hashlib.sha256(GATE_EVIDENCE_TEXT.encode()).hexdigest()
PRETRAINING_EVIDENCE_REF = "pretraining-evidence.json"


def provenance_record(ref, sha256):
    """Complete provenance for a real fixture evidence file."""
    return {
        "schema_version": "1.0",
        "ref": ref,
        "sha256": sha256,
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
    (base / PRETRAINING_EVIDENCE_REF).write_text(EVIDENCE_TEXT)
    (base / GATE_EVIDENCE_REF).write_text(GATE_EVIDENCE_TEXT)


def complete_manifest():
    """A schema 1.1 manifest that earns PASS only with verified evidence.

    The evidence files must exist under the evidence base. Use
    write_evidence_files to create them. Without those files, or with
    the provenance records removed, overall PASS is blocked.
    """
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
                               "sha256": EVIDENCE_SHA}],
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
        "gate_evidence": {name: [GATE_EVIDENCE_REF] for name in GATE_NAMES},
        "evidence_provenance": [
            provenance_record(GATE_EVIDENCE_REF, GATE_EVIDENCE_SHA),
            provenance_record(PRETRAINING_EVIDENCE_REF, EVIDENCE_SHA),
        ],
    }


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


class AdversarialGateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def pair(self, mutate=None, operation="direct_embedding_comparison",
             evidence_base="default"):
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        if mutate:
            mutate(reference, candidate)
        base = self.base if evidence_base == "default" else evidence_base
        return run_preflight(reference, candidate, operation=operation,
                             evidence_base=base)

    def assert_scenario(self, report, target, expected, also_nonpass=(),
                        action_substring=None, missing_substring=None):
        """Check outcome, evidence, action and unrelated gates."""
        self.assertEqual([g["gate"] for g in report["gates"]],
                         list(GATE_NAMES))
        self.assertEqual(len(report["gates"]), 13)
        target_gate = gate(report, target)
        self.assertEqual(target_gate["result"], expected,
                         f"{target} findings {target_gate['findings']}")
        self.assertTrue(target_gate["findings"], target)
        # Evidence reference is carried and attributed by side.
        self.assertIn(GATE_EVIDENCE_REF, target_gate["evidence_refs"])
        self.assertEqual(
            target_gate["evidence_refs_by_side"]["reference"],
            [GATE_EVIDENCE_REF])
        self.assertEqual(
            target_gate["evidence_refs_by_side"]["candidate"],
            [GATE_EVIDENCE_REF])
        if action_substring is not None:
            self.assertTrue(
                any(action_substring in action
                    for action in target_gate["corrective_actions"]),
                f"{target} actions {target_gate['corrective_actions']}")
        if missing_substring is not None:
            self.assertTrue(
                any(missing_substring in item
                    for item in target_gate["missing_information"]),
                f"{target} missing {target_gate['missing_information']}")
        if expected == "PASS":
            self.assertEqual(target_gate["missing_information"], [])
        allowed = {target, *also_nonpass}
        for item in report["gates"]:
            if item["gate"] not in allowed:
                self.assertEqual(
                    item["result"], "PASS",
                    f"unrelated gate {item['gate']} changed in {target} "
                    f"scenario. Findings {item['findings']}")
        expected_overall = (
            "FAIL" if any(g["result"] == "FAIL" for g in report["gates"])
            else "UNKNOWN" if any(g["result"] == "UNKNOWN"
                                  for g in report["gates"])
            else "PASS")
        self.assertEqual(report["overall_disposition"], expected_overall)
        if expected_overall == "PASS":
            # Overall PASS requires verified evidence and a compatible
            # checkpoint. Gate results alone never earn it.
            self.assertEqual(report["evidence_integrity"]["status"],
                             "VERIFIED")
            self.assertEqual(
                report["checkpoint_compatibility"]["status"], "COMPATIBLE")
        self.assertEqual(validate_report(report), [])
        return target_gate

    # Baseline and UNKNOWN preservation

    def test_baseline_all_thirteen_pass(self):
        report = self.pair()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        for name in GATE_NAMES:
            self.assert_scenario(report, name, "PASS")
        self.assertNotIn("trust_score", json.dumps(report))
        # The same pair as legacy schema 1.0 without provenance is
        # unverified. Every gate can pass and overall stays UNKNOWN.
        def legacy(reference, candidate):
            for manifest in (reference, candidate):
                manifest["schema_version"] = "1.0"
                manifest.pop("evidence_provenance")
        legacy_report = self.pair(legacy)
        self.assertTrue(all(item["result"] == "PASS"
                            for item in legacy_report["gates"]))
        self.assertEqual(legacy_report["evidence_integrity"]["status"],
                         "UNVERIFIED")
        self.assertEqual(legacy_report["overall_disposition"], "UNKNOWN")
        self.assertIn("PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED",
                      legacy_report["reason_codes"])
        self.assertEqual(validate_report(legacy_report), [])

    def test_minimal_manifests_are_unknown_never_pass(self):
        minimal = {"schema_version": "1.0", "artifact_id": "bare"}
        other = {"schema_version": "1.0", "artifact_id": "bare-b"}
        report = run_preflight(minimal, other, evidence_base=self.base)
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertEqual([g["result"] for g in report["gates"]],
                         ["UNKNOWN"] * 13)
        self.assertEqual(validate_report(report), [])
        self.assertIn("UNKNOWN", render_markdown(report))

    def test_each_required_field_removal_blocks_pass(self):
        required = [
            ("dataset", "id"), ("dataset", "version"),
            ("dataset", "organism"), ("dataset", "provenance"),
            ("genes", "namespace"), ("genes", "vocabulary_version"),
            ("genes", "ids"), ("labels", "vocabulary"),
            ("labels", "definitions"), ("preprocessing", "input_scale"),
            ("preprocessing", "steps"), ("model", "id"),
            ("model", "version"), ("model", "architecture"),
            ("model", "checkpoint_sha256"),
            ("model", "training_vocabulary"),
            ("model", "input_dimension"), ("artifact", "kind"),
            ("artifact", "shape"), ("provenance", "source_refs"),
        ]
        for section, field in required:
            with self.subTest(field=f"{section}.{field}"):
                report = self.pair(
                    lambda r, c, s=section, f=field: c[s].pop(f))
                self.assertNotEqual(report["overall_disposition"], "PASS")
                self.assertIn(gate(report, "manifest_completeness")["result"],
                              ("UNKNOWN", "FAIL"))
                self.assertTrue(any(
                    f"candidate.{section}.{field}" in item
                    for item in gate(report, "manifest_completeness")
                    ["missing_information"]))

    # Gate 1 manifest completeness

    def test_manifest_missing_provenance_unknown(self):
        report = self.pair(lambda r, c: c["dataset"].pop("provenance"))
        self.assert_scenario(report, "manifest_completeness", "UNKNOWN",
                             missing_substring="candidate.dataset.provenance",
                             action_substring="Supply the missing fields")

    def test_manifest_organism_mismatch_fails_alias_unknown(self):
        report = self.pair(lambda r, c: c["dataset"].update(organism="mouse"))
        self.assert_scenario(report, "manifest_completeness", "FAIL",
                             action_substring="Correct invalid")
        def alias(r, c):
            c["dataset"].update(organism="Homo sapiens")
            r["dataset"].pop("taxon_id")
            c["dataset"].pop("taxon_id")
        report = self.pair(alias)
        self.assert_scenario(report, "manifest_completeness", "UNKNOWN",
                             missing_substring="organism_alias")

    def test_manifest_dataset_identity_difference_unknown(self):
        report = self.pair(lambda r, c: c["dataset"].update(version="2"))
        self.assert_scenario(report, "manifest_completeness", "UNKNOWN",
                             missing_substring="dataset.version_compatibility")

    def test_manifest_non_hex_checkpoint_hash_fails(self):
        report = self.pair(
            lambda r, c: c["model"].update(checkpoint_sha256="z" * 64))
        self.assert_scenario(report, "manifest_completeness", "FAIL",
                             also_nonpass=("checkpoint",),
                             action_substring="Correct invalid")

    def test_manifest_incomplete_provenance_empty_refs_unknown(self):
        report = self.pair(
            lambda r, c: c["provenance"].update(source_refs=[]))
        self.assert_scenario(report, "manifest_completeness", "UNKNOWN",
                             missing_substring="candidate.provenance")

    # Gate 2 cell identity

    def test_cell_duplicate_ids_fail(self):
        def mutate(r, c):
            c["cells"]["ids"] = ["c1", "c1"] + [f"c{i}" for i in range(3, 1001)]
        report = self.pair(mutate)
        self.assert_scenario(report, "cell_identity", "FAIL",
                             also_nonpass=("donor_leakage",),
                             action_substring="Align artifacts")

    def test_cell_reorder_only_fails_identity_not_donor(self):
        def mutate(r, c):
            ids = [f"c{i}" for i in range(1, 1001)]
            ids[0], ids[1] = ids[1], ids[0]
            c["cells"]["ids"] = ids
        report = self.pair(mutate)
        self.assert_scenario(report, "cell_identity", "FAIL",
                             action_substring="Align artifacts")

    def test_cell_donor_remapping_fails(self):
        def mutate(r, c):
            c["cells"]["donor_ids"] = [f"x{i // 100 + 1}" for i in range(1000)]
            c["cells"]["partitions"] = {
                "train": {"cell_ids": [f"c{i}" for i in range(1, 501)],
                          "donor_ids": [f"x{i}" for i in range(1, 6)]},
                "test": {"cell_ids": [f"c{i}" for i in range(501, 1001)],
                         "donor_ids": [f"x{i}" for i in range(6, 11)]},
            }
            c["batch"]["batch_by_donor"] = {
                "b1": {f"x{i}": 100 for i in range(1, 6)},
                "b2": {f"x{i}": 100 for i in range(6, 11)}}
            c["labels"]["rejection"].update(
                accepted_error_counts_by_donor={"x1": 5, "x2": 4},
                accepted_counts_by_donor={
                    f"x{i}": 95 for i in range(1, 11)})
        report = self.pair(mutate)
        self.assert_scenario(report, "cell_identity", "FAIL")

    def test_cell_missing_donor_ids_unknown(self):
        report = self.pair(lambda r, c: c["cells"].pop("donor_ids"))
        self.assert_scenario(
            report, "cell_identity", "UNKNOWN",
            also_nonpass=("manifest_completeness", "donor_leakage"),
            missing_substring="candidate.cells.donor_ids")

    def test_cell_set_difference_fails(self):
        def mutate(r, c):
            c["cells"]["ids"] = [f"c{i}" for i in range(1, 1000)] + ["c9999"]
            c["cells"]["partitions"]["test"] = {
                "cell_ids": [f"c{i}" for i in range(501, 1000)] + ["c9999"],
                "donor_ids": [f"d{i}" for i in range(6, 11)]}
        report = self.pair(mutate)
        self.assert_scenario(report, "cell_identity", "FAIL",
                             also_nonpass=("donor_leakage",))

    # Gate 3 gene vocabulary

    def test_gene_namespace_mismatch_fails(self):
        report = self.pair(lambda r, c: c["genes"].update(namespace="symbol"))
        self.assert_scenario(report, "gene_vocabulary", "FAIL",
                             action_substring="Resolve identifiers")

    def test_gene_vocabulary_version_mismatch_fails(self):
        report = self.pair(
            lambda r, c: c["genes"].update(vocabulary_version="fixture-v2"))
        self.assert_scenario(report, "gene_vocabulary", "FAIL")

    def test_gene_duplicates_missing_and_order_fail(self):
        cases = [
            ["ENSG1", "ENSG1"],
            ["ENSG1"],
            ["ENSG1", "ENSG2", "ENSG3"],
            ["ENSG2", "ENSG1"],
            ["ensg1", "ensg2"],
        ]
        for ids in cases:
            with self.subTest(ids=ids):
                report = self.pair(
                    lambda r, c, ids=ids: c["genes"].update(ids=list(ids)))
                self.assert_scenario(report, "gene_vocabulary", "FAIL")

    def test_gene_unresolved_mappings_fail_absent_field_unknown(self):
        report = self.pair(lambda r, c: c["genes"].update(
            unresolved_mappings=["ENSG9"]))
        self.assert_scenario(report, "gene_vocabulary", "FAIL")
        report = self.pair(lambda r, c: c["genes"].pop("unresolved_mappings"))
        self.assert_scenario(report, "gene_vocabulary", "UNKNOWN",
                             missing_substring="unresolved_mappings",
                             action_substring="Record namespace")

    def test_gene_missing_ids_unknown(self):
        report = self.pair(lambda r, c: c["genes"].pop("ids"))
        self.assert_scenario(report, "gene_vocabulary", "UNKNOWN",
                             also_nonpass=("manifest_completeness",))

    # Gate 4 input scale

    def test_scale_mismatch_fails_unknown_scale_unknown(self):
        report = self.pair(lambda r, c: c["preprocessing"].update(
            input_scale="log1p_normalized"))
        self.assert_scenario(report, "input_scale", "FAIL",
                             action_substring="Do not reuse")
        report = self.pair(lambda r, c: c["preprocessing"].update(
            input_scale="counts-ish"))
        self.assert_scenario(report, "input_scale", "UNKNOWN",
                             missing_substring="input_scale=counts-ish",
                             action_substring="Record the exact input scale")

    def test_scale_missing_unknown(self):
        report = self.pair(lambda r, c: c["preprocessing"].pop("input_scale"))
        self.assert_scenario(report, "input_scale", "UNKNOWN",
                             also_nonpass=("manifest_completeness",))

    def test_scale_other_documented_needs_identical_detail(self):
        def mutate(r, c):
            r["preprocessing"].update(input_scale="other_documented",
                                      scale_detail="detail a")
            c["preprocessing"].update(input_scale="other_documented",
                                      scale_detail="detail b")
        self.assert_scenario(self.pair(mutate), "input_scale", "UNKNOWN",
                             missing_substring="scale_detail")

    def test_scale_detail_conflict_unknown(self):
        def mutate(r, c):
            r["preprocessing"]["scale_detail"] = "detail a"
            c["preprocessing"]["scale_detail"] = "detail b"
        self.assert_scenario(self.pair(mutate), "input_scale", "UNKNOWN")

    # Gate 5 checkpoint

    def test_checkpoint_hash_difference_by_operation(self):
        mutate = lambda r, c: c["model"].update(checkpoint_sha256="b" * 64)
        self.assert_scenario(self.pair(mutate), "checkpoint", "FAIL",
                             action_substring="same verified checkpoint")
        # Bounded pipeline comparison is cohort to cohort semantics.
        # This fixture pair shares cells and donors, so it is not a
        # donor disjoint new cohort and donor leakage also fails.
        self.assert_scenario(
            self.pair(mutate, operation="bounded_pipeline_comparison"),
            "checkpoint", "UNKNOWN", also_nonpass=("donor_leakage",))
        self.assert_scenario(
            self.pair(mutate, operation="saved_probability_reuse"),
            "checkpoint", "UNKNOWN", also_nonpass=("artifact_compatibility",))

    def test_checkpoint_contract_field_differences_fail_direct(self):
        cases = [
            ("model", "id", "other-model"),
            ("model", "version", "2"),
            ("model", "architecture", "other"),
            ("model", "training_vocabulary", "fixture-v2"),
            ("model", "input_dimension", 3),
        ]
        for section, field, value in cases:
            with self.subTest(field=field):
                report = self.pair(
                    lambda r, c, s=section, f=field, v=value:
                    c[s].update({f: v}))
                self.assert_scenario(
                    report, "checkpoint", "FAIL",
                    also_nonpass=("gene_vocabulary",)
                    if field == "training_vocabulary" else ())

    def test_checkpoint_preprocessing_steps_difference_fails(self):
        report = self.pair(lambda r, c: c["preprocessing"].update(
            steps=["different steps"]))
        self.assert_scenario(report, "checkpoint", "FAIL")

    def test_checkpoint_missing_hash_unknown(self):
        report = self.pair(lambda r, c: c["model"].pop("checkpoint_sha256"))
        self.assert_scenario(report, "checkpoint", "UNKNOWN",
                             also_nonpass=("manifest_completeness",),
                             missing_substring="candidate.model.checkpoint")

    def test_checkpoint_hash_case_only_still_passes(self):
        report = self.pair(lambda r, c: c["model"].update(
            checkpoint_sha256="A" * 64))
        self.assertEqual(report["overall_disposition"], "PASS")

    # Gate 6 truncation

    def test_truncation_burden_and_flips_fail(self):
        report = self.pair(lambda r, c: c["truncation"].update(
            truncated_cells=100, excess_genes_median=10,
            truncated_counts_by_label={"A": 50, "B": 50}))
        self.assert_scenario(report, "truncation", "FAIL",
                             action_substring="Report truncation burden")
        report = self.pair(lambda r, c: c["truncation"].update(
            label_flip_cells=1))
        self.assert_scenario(report, "truncation", "FAIL")

    def test_truncation_missing_section_unknown(self):
        report = self.pair(lambda r, c: c.pop("truncation"))
        self.assert_scenario(report, "truncation", "UNKNOWN",
                             missing_substring="candidate.truncation")

    def test_truncation_conflicting_totals_rejected(self):
        for mutate in (
                lambda c: c["truncation"].update(total_cells=99),
                lambda c: c["truncation"].update(truncated_cells=1001),
                lambda c: c["truncation"].update(label_flip_cells=1001),
                lambda c: c["truncation"].update(sequence_limit=0),
        ):
            reference, candidate = complete_manifest(), complete_manifest()
            mutate(candidate)
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate, evidence_base=self.base)

    # Gate 7 label compatibility

    def test_label_definition_and_mapping_differences_fail(self):
        report = self.pair(lambda r, c: c["labels"]["definitions"].update(
            A="different meaning"))
        self.assert_scenario(report, "label_compatibility", "FAIL",
                             action_substring="versioned complete label map")
        report = self.pair(lambda r, c: c["labels"].update(
            mapping_version="fixture-v2"))
        self.assert_scenario(report, "label_compatibility", "FAIL")

    def test_label_order_excluded_unlisted_duplicate_fail(self):
        cases = [
            lambda c: c["labels"].update(vocabulary=["B", "A"]),
            lambda c: c["labels"].update(unlisted=["novel state"]),
            lambda c: c["labels"].update(
                vocabulary=["A", "A"], definitions={"A": "fixture A"}),
            lambda c: c["labels"].update(
                definitions={"A": "fixture A", "C": "fixture C"}),
        ]
        for index, mutate in enumerate(cases):
            report = self.pair(lambda r, c, m=mutate: m(c))
            # The duplicate vocabulary case also breaks the rejection
            # breakdown, whose keys must be vocabulary labels.
            also = ("label_rejection",) if index == 2 else ()
            self.assert_scenario(report, "label_compatibility", "FAIL",
                                 also_nonpass=also)
        # An excluded label caps at UNKNOWN with or without a stated
        # scope. The bound does not travel into a PASS disposition.
        report = self.pair(lambda r, c: c["labels"].update(
            excluded=["rare state"]))
        self.assert_scenario(report, "label_compatibility", "UNKNOWN",
                             missing_substring="excluded_scope")
        report = self.pair(lambda r, c: c["labels"].update(
            excluded=["rare state"],
            excluded_scope="rare state out of scope for this comparison"))
        self.assert_scenario(report, "label_compatibility", "UNKNOWN",
                             missing_substring="excluded_claim")

    def test_label_missing_definitions_unknown(self):
        report = self.pair(lambda r, c: c["labels"].pop("definitions"))
        self.assert_scenario(report, "label_compatibility", "UNKNOWN",
                             also_nonpass=("manifest_completeness",),
                             missing_substring="candidate.labels.definitions")

    # Gate 8 label rejection

    def test_rejection_unsupported_fails_missing_unknown(self):
        report = self.pair(lambda r, c: c["labels"].update(
            rejection={"supported": False}))
        self.assert_scenario(report, "label_rejection", "FAIL",
                             action_substring="validated rejection path")
        report = self.pair(lambda r, c: c["labels"].pop("rejection"))
        self.assert_scenario(report, "label_rejection", "UNKNOWN",
                             missing_substring="rejection.supported")
        report = self.pair(lambda r, c: c["labels"].update(
            rejection={"supported": True}))
        self.assert_scenario(report, "label_rejection", "UNKNOWN",
                             missing_substring="rejection.method")

    # Gate 9 donor leakage

    def test_donor_overlap_within_artifact_fails(self):
        def mutate(r, c):
            c["cells"]["donor_ids"] = ["d1"] * 501 + [
                f"d{i // 100 + 6}" for i in range(1, 500)]
            c["cells"]["partitions"] = {
                "train": {"cell_ids": [f"c{i}" for i in range(1, 501)],
                          "donor_ids": ["d1"]},
                "test": {"cell_ids": [f"c{i}" for i in range(501, 1001)],
                         "donor_ids": ["d1", "d6", "d7", "d8", "d9", "d10"]},
            }
            c["batch"]["batch_by_donor"] = {
                "b1": {"d1": 500},
                "b2": {"d1": 1, "d6": 99, "d7": 100, "d8": 100,
                       "d9": 100, "d10": 100}}
            c["labels"]["rejection"].update(
                accepted_error_counts_by_donor={"d1": 5, "d6": 4},
                accepted_counts_by_donor={
                    "d1": 475, "d6": 95, "d7": 95, "d8": 95,
                    "d9": 95, "d10": 95})
        report = self.pair(mutate)
        self.assert_scenario(report, "donor_leakage", "FAIL",
                             also_nonpass=("cell_identity",),
                             action_substring="donor separation")

    def test_donor_cross_artifact_swap_fails(self):
        def mutate(r, c):
            c["cells"]["partitions"] = {
                "train": {"cell_ids": ["c3", "c4"], "donor_ids": ["d2"]},
                "test": {"cell_ids": ["c1", "c2"], "donor_ids": ["d1"]},
            }
        self.assert_scenario(self.pair(mutate), "donor_leakage", "FAIL")

    def test_donor_missing_or_empty_partitions_unknown(self):
        report = self.pair(lambda r, c: c["cells"].pop("partitions"))
        self.assert_scenario(report, "donor_leakage", "UNKNOWN",
                             missing_substring="partitions.train_and_test")
        def empty_test(r, c):
            for manifest in (r, c):
                manifest["cells"]["partitions"] = {
                    "train": {"cell_ids": [f"c{i}" for i in range(1, 1001)],
                              "donor_ids": [f"d{i}" for i in range(1, 11)]},
                    "test": {"cell_ids": [], "donor_ids": []},
                }
                manifest["cells"]["partition_by_label"] = {
                    "train": {"A": 500, "B": 500}, "test": {}}
        self.assert_scenario(self.pair(empty_test), "donor_leakage",
                             "UNKNOWN", missing_substring="non_empty")

    def test_donor_partition_conflicts_fail(self):
        cases = [
            # Partition names a cell absent from recorded identity.
            {"train": {"cell_ids": ["c1", "c2"], "donor_ids": ["d1"]},
             "test": {"cell_ids": ["c3", "ghost"], "donor_ids": ["d2"]}},
            # Partition donor list contradicts its own cells.
            {"train": {"cell_ids": ["c1", "c2"], "donor_ids": ["d1"]},
             "test": {"cell_ids": ["c3", "c4"], "donor_ids": ["d9"]}},
            # Partitions do not cover every recorded cell.
            {"train": {"cell_ids": ["c1"], "donor_ids": ["d1"]},
             "test": {"cell_ids": ["c3", "c4"], "donor_ids": ["d2"]}},
        ]
        for partitions in cases:
            report = self.pair(
                lambda r, c, p=partitions: c["cells"].update(
                    partitions=copy.deepcopy(p)))
            self.assert_scenario(report, "donor_leakage", "FAIL")

    # Gate 10 pretraining overlap

    def test_pretraining_confirmed_fails_unknown_states_unknown(self):
        report = self.pair(lambda r, c: c.update(pretraining_overlap={
            "status": "confirmed_overlap",
            "evidence_refs": [{"ref": PRETRAINING_EVIDENCE_REF,
                               "sha256": EVIDENCE_SHA}]}))
        self.assert_scenario(report, "pretraining_overlap", "FAIL",
                             action_substring="clean unseen")
        for status in ("unknown", "potential_overlap"):
            report = self.pair(lambda r, c, s=status: c.update(
                pretraining_overlap={"status": s}))
            self.assert_scenario(report, "pretraining_overlap", "UNKNOWN",
                                 missing_substring="pretraining_overlap")
        report = self.pair(lambda r, c: c.update(pretraining_overlap={
            "status": "evidence_no_overlap"}))
        self.assert_scenario(report, "pretraining_overlap", "UNKNOWN",
                             missing_substring="evidence_refs")

    def test_pretraining_missing_evidence_file_unknown(self):
        report = self.pair(lambda r, c: c.update(pretraining_overlap={
            "status": "evidence_no_overlap",
            "evidence_refs": [{"ref": "absent-evidence.txt",
                               "sha256": EVIDENCE_SHA}]}))
        self.assert_scenario(report, "pretraining_overlap", "UNKNOWN",
                             missing_substring="local_file")

    def test_pretraining_modified_evidence_fails(self):
        # Evidence bytes change after the digest was recorded.
        (self.base / "pretraining-evidence.json").write_text("tampered\n")
        report = self.pair()
        self.assert_scenario(report, "pretraining_overlap", "FAIL",
                             action_substring="clean unseen")

    def test_pretraining_no_evidence_base_unknown(self):
        report = self.pair(evidence_base=None)
        self.assert_scenario(report, "pretraining_overlap", "UNKNOWN",
                             missing_substring="evidence_base")

    def test_pretraining_evidence_path_escape_must_not_pass(self):
        # Desired behaviour. Evidence outside the evidence base must not
        # support PASS even when its digest matches.
        outside = self.base.parent / "outside-evidence.txt"
        outside.write_text(EVIDENCE_TEXT)
        self.addCleanup(lambda: outside.exists() and outside.unlink())
        for ref in ("../outside-evidence.txt", str(outside)):
            with self.subTest(ref=ref):
                report = self.pair(lambda r, c, ref=ref: [
                    m.update(pretraining_overlap={
                        "status": "evidence_no_overlap",
                        "evidence_refs": [{"ref": ref,
                                           "sha256": EVIDENCE_SHA}]})
                    for m in (r, c)])
                self.assertNotEqual(
                    gate(report, "pretraining_overlap")["result"], "PASS",
                    "evidence outside the evidence base supported PASS")
                self.assertNotEqual(report["overall_disposition"], "PASS")

    # Gate 11 batch confounders

    def test_batch_perfect_confounding_fails(self):
        def mutate(r, c):
            c["batch"]["batch_by_group"] = {"b1": {"g1": 6}, "b2": {"g2": 6}}
        self.assert_scenario(self.pair(mutate), "batch_confounders", "FAIL",
                             action_substring="crossed batches")

    def test_batch_counts_not_reconciling_fail(self):
        def mutate(r, c):
            c["batch"]["batch_by_group"]["b1"]["g1"] = 5
        self.assert_scenario(self.pair(mutate), "batch_confounders", "FAIL")

    def test_batch_missing_or_uncrossed_unknown(self):
        report = self.pair(lambda r, c: c.pop("batch"))
        self.assert_scenario(report, "batch_confounders", "UNKNOWN",
                             missing_substring="candidate.batch")
        def one_batch(r, c):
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
        self.assert_scenario(self.pair(one_batch), "batch_confounders",
                             "UNKNOWN")

    def test_batch_definition_difference_unknown(self):
        cases = [
            lambda c: c["batch"].update(batch_field="other_batch"),
            lambda c: c["batch"].update(group_field="other_group"),
            lambda c: c["batch"].update(
                batch_by_group={
                    "b1": {"h1": 250, "h2": 250},
                    "b2": {"h1": 250, "h2": 250}},
                batch_by_label_by_group={
                    batch: {label: {"h1": 125, "h2": 125}
                            for label in ("A", "B")}
                    for batch in ("b1", "b2")}),
            lambda c: c["batch"].update(
                batch_by_group={
                    "x1": {"g1": 250, "g2": 250},
                    "x2": {"g1": 250, "g2": 250}},
                batch_by_label={
                    "x1": {"A": 250, "B": 250},
                    "x2": {"A": 250, "B": 250}},
                batch_by_donor={
                    "x1": {f"d{i}": 100 for i in range(1, 6)},
                    "x2": {f"d{i}": 100 for i in range(6, 11)}},
                batch_by_label_by_group={
                    batch: {label: {"g1": 125, "g2": 125}
                            for label in ("A", "B")}
                    for batch in ("x1", "x2")})
            or c["labels"]["rejection"].update(
                accepted_error_counts_by_batch={"x1": 5, "x2": 4},
                accepted_counts_by_batch={"x1": 475, "x2": 475}),
        ]
        for mutate in cases:
            report = self.pair(lambda r, c, m=mutate: m(c))
            self.assert_scenario(report, "batch_confounders", "UNKNOWN",
                                 missing_substring="compatibility")

    # Gate 12 stability

    def test_stability_flips_and_rate_fail(self):
        report = self.pair(lambda r, c: c["stability"].update(
            label_flip_cells=1, any_replicate_flip_rate=0.25))
        self.assert_scenario(report, "stability", "FAIL",
                             action_substring="Report instability")
        def rate_only(r, c):
            for manifest in (r, c):
                manifest["stability"].pop("label_flip_cells")
                manifest["stability"]["any_replicate_flip_rate"] = 0.5
        self.assert_scenario(self.pair(rate_only), "stability", "FAIL")

    def test_stability_conflicting_evidence_fails_or_rejected(self):
        def exact_false_zero(r, c):
            for manifest in (r, c):
                manifest["stability"] = {
                    "exact_equal": False, "maximum_absolute_difference": 0.0,
                    "label_flip_cells": 0, "replicates": 2}
        self.assert_scenario(self.pair(exact_false_zero), "stability",
                             "FAIL")
        # Exact claim with nonzero difference is a malformed manifest.
        reference, candidate = complete_manifest(), complete_manifest()
        candidate["stability"]["maximum_absolute_difference"] = 0.5
        with self.assertRaises(ValueError):
            run_preflight(reference, candidate, evidence_base=self.base)
        # Flip count and flip rate contradicting each other is malformed.
        candidate = complete_manifest()
        candidate["stability"].update(label_flip_cells=0,
                                      any_replicate_flip_rate=0.5)
        with self.assertRaises(ValueError):
            run_preflight(reference, candidate, evidence_base=self.base)

    def test_stability_tolerance_rules(self):
        def within_no_basis(r, c):
            for manifest in (r, c):
                manifest["stability"] = {
                    "exact_equal": False,
                    "maximum_absolute_difference": 0.001,
                    "tolerance": 0.01, "label_flip_cells": 0,
                    "replicates": 2}
        self.assert_scenario(self.pair(within_no_basis), "stability",
                             "UNKNOWN", missing_substring="tolerance_basis")
        def exceeds(r, c):
            for manifest in (r, c):
                manifest["stability"] = {
                    "exact_equal": False,
                    "maximum_absolute_difference": 0.5,
                    "tolerance": 0.01, "tolerance_basis": "fixture",
                    "label_flip_cells": 0, "replicates": 2}
        self.assert_scenario(self.pair(exceeds), "stability", "FAIL")
        def cosine_below(r, c):
            for manifest in (r, c):
                manifest["stability"] = {
                    "exact_equal": False,
                    "maximum_absolute_difference": 0.001,
                    "tolerance": 0.01, "tolerance_basis": "fixture",
                    "cosine_threshold": 0.99, "median_cosine": 0.9,
                    "minimum_cosine": 0.8, "label_flip_cells": 0,
                    "replicates": 2}
        self.assert_scenario(self.pair(cosine_below), "stability", "FAIL")

    def test_stability_missing_or_single_replicate_unknown(self):
        report = self.pair(lambda r, c: c.pop("stability"))
        self.assert_scenario(report, "stability", "UNKNOWN",
                             missing_substring="candidate.stability")
        report = self.pair(lambda r, c: c["stability"].update(replicates=1))
        self.assert_scenario(report, "stability", "UNKNOWN",
                             missing_substring="replicates_at_least_2")

    # Gate 13 artifact compatibility and dimensions

    def test_artifact_shape_and_kind_by_operation(self):
        report = self.pair(lambda r, c: c["artifact"].update(shape=[1000, 3]))
        self.assert_scenario(report, "artifact_compatibility", "FAIL")
        report = self.pair(lambda r, c: c["artifact"].update(
            kind="probabilities"))
        self.assert_scenario(report, "artifact_compatibility", "FAIL")
        report = self.pair(lambda r, c: c["artifact"].update(kind="tensor"))
        self.assert_scenario(report, "artifact_compatibility", "FAIL")

    def test_artifact_missing_unknown(self):
        report = self.pair(lambda r, c: c.pop("artifact"))
        self.assert_scenario(report, "artifact_compatibility", "UNKNOWN",
                             also_nonpass=("manifest_completeness",),
                             missing_substring="candidate.artifact")

    def test_artifact_probability_reuse_requires_probabilities(self):
        def mutate(r, c):
            r["artifact"] = {"kind": "probabilities", "shape": [1000, 2]}
        report = self.pair(mutate, operation="saved_probability_reuse")
        self.assert_scenario(report, "artifact_compatibility", "FAIL")

    def test_artifact_probability_width_conflicts_label_vocabulary(self):
        reference, candidate = complete_manifest(), complete_manifest()
        for manifest in (reference, candidate):
            manifest["artifact"] = {"kind": "probabilities", "shape": [1000, 99]}
        with self.assertRaises(ValueError):
            run_preflight(reference, candidate,
                          operation="saved_probability_reuse",
                          evidence_base=self.base)

    def test_dimension_input_dimension_conflicts_embedding_width(self):
        # Desired behaviour. Both manifests record an embedding width of 2
        # and a model input dimension of 999. Recorded evidence
        # contradicts itself, so no gate may call this compatible.
        def mutate(r, c):
            for manifest in (r, c):
                manifest["model"]["input_dimension"] = 999
        report = self.pair(mutate)
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertTrue(
            gate(report, "artifact_compatibility")["result"] != "PASS"
            or gate(report, "checkpoint")["result"] != "PASS",
            "dimension contradiction passed every gate")

    def test_dimension_artifact_rows_conflict_cell_count_rejected(self):
        reference, candidate = complete_manifest(), complete_manifest()
        candidate["artifact"]["shape"] = [99, 2]
        with self.assertRaises(ValueError):
            run_preflight(reference, candidate, evidence_base=self.base)

    # Unexpected fields and corrupted manifests

    def test_unexpected_fields_rejected(self):
        cases = [
            lambda c: c.update(surprise=1),
            lambda c: c["model"].update(surprise=1),
            lambda c: c["cells"].update(surprise=1),
            lambda c: c["labels"]["rejection"].update(surprise=1),
            lambda c: c["cells"]["partitions"]["train"].update(surprise=1),
            lambda c: c["gate_evidence"].update(not_a_gate=["x"]),
            lambda c: c["pretraining_overlap"].update(surprise=1),
        ]
        for mutate in cases:
            reference, candidate = complete_manifest(), complete_manifest()
            mutate(candidate)
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate, evidence_base=self.base)

    def test_unexpected_dataset_and_provenance_fields_rejected(self):
        # Desired behaviour, consistent with every other section.
        for section in ("dataset", "provenance"):
            reference, candidate = complete_manifest(), complete_manifest()
            candidate[section]["surprise"] = "x"
            self.assertTrue(
                validate_manifest(candidate),
                f"unknown {section} field accepted silently")
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate, evidence_base=self.base)

    def test_corrupted_manifest_files_rejected_cleanly(self):
        path = self.base / "manifest.json"
        texts = [
            "{not json",
            '{"schema_version": "1.0", "schema_version": "1.0",'
            ' "artifact_id": "x"}',
            '{"schema_version": "1.0", "artifact_id": "x",'
            ' "stability": {"tolerance": NaN}}',
            '{"schema_version": "1.0", "artifact_id": "x",'
            ' "stability": {"tolerance": Infinity}}',
            '["not", "an", "object"]',
            '{"schema_version": "9.9", "artifact_id": "x"}',
            '{"schema_version": "1.0", "artifact_id": "  "}',
        ]
        for text in texts:
            with self.subTest(text=text[:40]):
                path.write_text(text)
                with self.assertRaises(ValueError):
                    load_manifest(path)
        with self.assertRaises(OSError):
            load_manifest(self.base / "absent-manifest.json")

    def test_malformed_types_rejected_not_coerced(self):
        cases = [
            lambda c: c["genes"].update(ids="ENSG1"),
            lambda c: c["cells"].update(ids=[True, "c2", "c3", "c4"]),
            lambda c: c["model"].update(input_dimension=True),
            lambda c: c["model"].update(input_dimension=2.5),
            lambda c: c["batch"]["batch_by_group"]["b1"].update(g1=True),
            lambda c: c["batch"]["batch_by_group"]["b1"].update(g1=-1),
            lambda c: c["stability"].update(tolerance=float("inf")),
            lambda c: c["labels"]["rejection"].update(supported=1),
            lambda c: c["artifact"].update(shape=[4, "2"]),
            lambda c: c["cells"].update(donor_ids=["d1"]),
            lambda c: c["preprocessing"].update(steps=[""]),
            lambda c: c["labels"].update(definitions={"A": "", "B": "x"}),
        ]
        for mutate in cases:
            reference, candidate = complete_manifest(), complete_manifest()
            mutate(candidate)
            with self.assertRaises(ValueError):
                run_preflight(reference, candidate, evidence_base=self.base)

    def test_unknown_operation_rejected(self):
        with self.assertRaises(ValueError):
            self.pair(operation="compare_everything")

    # Evidence integrity and report contract

    def test_fabricated_gate_evidence_must_not_pass(self):
        # Desired behaviour. Bare references to files that do not exist
        # are unverified assertions. They must block PASS.
        def mutate(r, c):
            for manifest in (r, c):
                manifest["gate_evidence"] = {
                    name: ["does/not/exist-xyz.pdf"] for name in GATE_NAMES}
        report = self.pair(mutate)
        self.assertNotEqual(
            report["overall_disposition"], "PASS",
            "fabricated gate evidence references earned PASS")

    def test_one_sided_gate_evidence_blocks_pass(self):
        report = self.pair(lambda r, c: c["gate_evidence"].pop("stability"))
        stability = gate(report, "stability")
        self.assertEqual(stability["result"], "UNKNOWN")
        self.assertEqual(stability["evidence_refs_by_side"]["candidate"], [])
        self.assertIn("candidate.gate_evidence.stability",
                      stability["missing_information"])
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_every_nonpass_gate_carries_corrective_action(self):
        # Desired behaviour. The guide promises corrective actions so a
        # user knows what to fix next, for UNKNOWN as well as FAIL.
        minimal = {"schema_version": "1.0", "artifact_id": "bare"}
        other = {"schema_version": "1.0", "artifact_id": "bare-b"}
        report = run_preflight(minimal, other, evidence_base=self.base)
        lacking = [g["gate"] for g in report["gates"]
                   if g["result"] != "PASS" and not g["corrective_actions"]]
        self.assertEqual(lacking, [],
                         f"non PASS gates without corrective action {lacking}")

    def test_report_carries_reason_codes_and_schema_version(self):
        # Desired behaviour. Machine consumers need stable reason codes,
        # not only prose findings, plus the report schema version.
        report = self.pair(lambda r, c: c["preprocessing"].update(
            input_scale="log1p_normalized"))
        self.assertTrue(report.get("schema_version"))
        for item in report["gates"]:
            codes = item.get("reason_codes") or item.get("reason_code")
            self.assertTrue(
                codes, f"gate {item['gate']} has no reason code field")
            if isinstance(codes, (list, tuple)):
                self.assertTrue(all(isinstance(code, str) and code.strip()
                                    for code in codes))

    def test_report_tampering_detected_by_validator(self):
        report = self.pair()
        # Tampering starts from a genuine verified PASS report.
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        self.assertEqual(validate_report(report), [])
        tampered = []
        changed = copy.deepcopy(report)
        changed["gates"][0]["result"] = "FAIL"
        tampered.append(changed)
        changed = copy.deepcopy(report)
        changed["overall_disposition"] = "UNKNOWN"
        tampered.append(changed)
        changed = copy.deepcopy(report)
        changed["gates"] = changed["gates"][:-1]
        tampered.append(changed)
        changed = copy.deepcopy(report)
        changed["trust_score"] = 0.99
        tampered.append(changed)
        changed = copy.deepcopy(report)
        changed["gates"][0]["missing_information"] = ["something"]
        tampered.append(changed)
        changed = copy.deepcopy(report)
        changed["gates"][0]["evidence_refs"] = []
        changed["gates"][0]["evidence_refs_by_side"] = {
            "reference": [], "candidate": []}
        tampered.append(changed)
        changed = copy.deepcopy(report)
        changed["schema_version"] = "9.9"
        tampered.append(changed)
        for item in tampered:
            self.assertTrue(validate_report(item))

    def test_run_id_deterministic_and_tamper_sensitive(self):
        first, second = self.pair(), self.pair()
        self.assertEqual(first["run_id"], second["run_id"])
        changed = self.pair(lambda r, c: c["dataset"].update(version="2"))
        self.assertNotEqual(first["run_id"], changed["run_id"])
        self.assertEqual(changed["overall_disposition"], "UNKNOWN")

    def test_markdown_escapes_untrusted_strings(self):
        def mutate(r, c):
            c["artifact_id"] = "evil\n# Injected heading"
            for manifest in (r, c):
                manifest["gate_evidence"]["stability"] = [
                    "ref\n## Injected [x](https://example.invalid) <b>bold</b>"]
        markdown = render_markdown(self.pair(mutate))
        self.assertNotIn("\n# Injected heading", markdown)
        self.assertNotIn("\n## Injected", markdown)
        self.assertIn("\\[x\\]", markdown)
        for name in GATE_NAMES:
            self.assertIn(name, markdown)


class EvidenceIntegrityModuleTests(unittest.TestCase):
    """Direct tests of the expected evidence integrity module."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name) / "evidence"
        self.base.mkdir()
        (self.base / "a.json").write_text(json.dumps({
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"vocabulary_size": 2}}) + "\n")
        try:
            from cellboundary import evidence_integrity
        except ImportError as error:
            self.fail(f"evidence_integrity module is absent. {error}")
        self.mod = evidence_integrity

    def record(self, ref="a.json", data=None, **overrides):
        if data is None:
            data = (json.dumps({
                "kind": "gate_evidence", "subject_id": "fixture",
                "measured": {"vocabulary_size": 2}}) + "\n").encode()
        values = dict(created_at="2026-01-01T00:00:00Z",
                      source_identity="fixture source",
                      software_name="fixture", software_version="1",
                      dataset_id="fixture", checkpoint_id="fixture-ckpt",
                      kind="gate_evidence", subject_id="fixture",
                      claims={"vocabulary_size": 2})
        values.update(overrides)
        return self.mod.make_provenance_record(ref, data=data, **values)

    def assess(self, records=(), refs=(), base="default"):
        return self.mod.assess_evidence(
            records, refs=refs,
            evidence_base=self.base if base == "default" else base,
            now="2026-06-01T00:00:00Z")

    def test_verified_only_after_independent_recomputation(self):
        result = self.assess([self.record()])
        self.assertEqual(result["status"], "VERIFIED")
        self.assertTrue(result["independently_verified"])
        self.assertEqual(result["verification_basis"],
                         "independent_recomputation")
        self.assertTrue(result["reason_codes"])
        self.assertTrue(result["schema_version"])

    def test_self_reported_and_bare_refs_never_verified(self):
        result = self.assess([self.record()], base=None)
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertFalse(result["independently_verified"])
        result = self.assess(refs=["a.json"])
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertIn("EVIDENCE_REF_WITHOUT_PROVENANCE",
                      result["reason_codes"])
        self.assertTrue(result["corrective_actions"])

    def test_modified_missing_and_conflicting_evidence(self):
        (self.base / "a.json").write_text("tampered\n")
        result = self.assess([self.record()])
        self.assertEqual(result["status"], "INVALID")
        self.assertTrue(any("DIGEST_MISMATCH" in code
                            for code in result["reason_codes"]))
        result = self.assess([self.record(ref="absent.txt")])
        self.assertEqual(result["status"], "MISSING")
        conflicting = [self.record(), self.record(data=b"other bytes")]
        result = self.assess(conflicting)
        self.assertEqual(result["status"], "INVALID")

    def test_path_escape_and_symlink_escape_invalid(self):
        outside = Path(self.tmp.name) / "outside.txt"
        outside.write_text((self.base / "a.json").read_text())
        link = self.base / "link.txt"
        try:
            link.symlink_to(outside)
        except OSError:
            link = None
        refs = ["../outside.txt", str(outside)]
        if link is not None:
            refs.append("link.txt")
        for ref in refs:
            with self.subTest(ref=ref):
                result = self.assess([self.record(ref=ref)])
                self.assertEqual(result["status"], "INVALID")
                self.assertTrue(any("UNSAFE" in code
                                    for code in result["reason_codes"]))

    def test_incomplete_or_malformed_provenance_never_verified(self):
        incomplete = self.record(source_identity=None, dataset_id=None)
        result = self.assess([incomplete])
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertTrue(result["items"][0]["missing_provenance_fields"])
        for overrides in ({"created_at": "2999-01-01T00:00:00Z"},
                          {"created_at": "2026-01-01T00:00:00"},
                          {"created_at": "not a time"}):
            result = self.assess([self.record(**overrides)])
            self.assertEqual(result["status"], "INVALID", overrides)
        malformed = self.record()
        malformed["surprise"] = "x"
        self.assertEqual(self.assess([malformed])["status"], "INVALID")
        self.assertEqual(self.assess([])["status"], "MISSING")

    def test_verify_saved_report_detects_later_tamper(self):
        # A legacy report with bare gate references can never verify.
        legacy = {"run_id": "a" * 64, "schema_version": "1.2",
                  "gates": [{"gate": "stability",
                             "evidence_refs": ["a.json"]}]}
        result = self.mod.verify_report_evidence(legacy, self.base)
        self.assertNotEqual(result["status"], "VERIFIED")
        # A report carrying provenance detects bytes changed afterwards.
        report = {"run_id": "b" * 64, "schema_version": "1.2",
                  "evidence_integrity": {"items": [
                      {"ref": "a.json", "provenance": self.record()}]}}
        self.assertEqual(
            self.mod.verify_report_evidence(report, self.base)["status"],
            "VERIFIED")
        (self.base / "a.json").write_text("changed after report\n")
        self.assertEqual(
            self.mod.verify_report_evidence(report, self.base)["status"],
            "INVALID")


class CheckpointVerificationModuleTests(unittest.TestCase):
    """Direct tests of the expected checkpoint verification module.

    A recorded checkpoint hash is an assertion until file bytes are
    recomputed. Metadata existing alone is UNKNOWN. Contradictions are
    INCOMPATIBLE. Every check carries reason codes and corrective
    actions where it does not pass.
    """

    def setUp(self):
        try:
            from cellboundary import checkpoint_verification
        except ImportError as error:
            self.fail(
                "checkpoint_verification module is absent, so a tampered "
                f"checkpoint file cannot be detected. {error}")
        self.mod = checkpoint_verification
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.checkpoint_file = self.dir / "checkpoint.bin"
        self.checkpoint_file.write_bytes(b"fixture checkpoint bytes")
        self.digest = hashlib.sha256(
            b"fixture checkpoint bytes").hexdigest()
        self.contract = {
            "id": "fixture-ckpt", "model_version": "1",
            "architecture": "fixture arch",
            "checkpoint_sha256": self.digest,
            "gene_namespace": "ensembl", "vocabulary_version": "v1",
            "vocabulary_sha256": "c" * 64,
            "vocabulary_size": 3, "embedding_dimension": 2,
            "expected_input_scale": "raw_counts",
            "preprocessing_steps": ["fixture raw counts"],
            "organism": "human",
        }
        self.candidate = {
            "gene_ids": ["ENSG1", "ENSG2"], "gene_namespace": "ensembl",
            "organism": "human", "input_scale": "raw_counts",
            "preprocessing_steps": ["fixture raw counts"],
            "embedding_dimension": 2, "architecture": "fixture arch",
            "model_version": "1", "checkpoint_sha256": self.digest,
        }
        self.observed = {
            "checkpoint_sha256": self.digest,
            "checkpoint_sha256_basis": "observed_file_hash",
            "model_version": "1", "architecture": "fixture arch",
            "config": {"fields": {"hidden_size": 2, "vocab_size": 3}},
        }

    def verify(self, contract=None, candidate=None, observed=None,
               vocabulary=("<pad>", "ENSG1", "ENSG2"), **kwargs):
        return self.mod.verify_checkpoint_compatibility(
            contract or copy.deepcopy(self.contract),
            candidate or copy.deepcopy(self.candidate),
            vocabulary=list(vocabulary) if vocabulary is not None else None,
            vocabulary_version="v1", vocabulary_complete=True,
            vocabulary_metadata={"file_sha256": "c" * 64},
            observed=observed or copy.deepcopy(self.observed), **kwargs)

    def check(self, result, name):
        return next(item for item in result["checks"]
                    if item["check"] == name)

    def test_fully_observed_compatible(self):
        result = self.verify()
        self.assertEqual(result["outcome"], "COMPATIBLE", result["checks"])
        self.assertTrue(result["reason_codes"])
        self.assertTrue(result["metadata_only"])
        self.assertFalse(result["weights_loaded"])
        self.assertFalse(result["downloads_used"])
        for item in result["checks"]:
            self.assertTrue(item["reason_codes"], item)

    def test_metadata_existing_alone_is_unknown(self):
        result = self.mod.verify_checkpoint_compatibility(
            self.contract, self.candidate)
        self.assertEqual(result["outcome"], "UNKNOWN")
        self.assertTrue(result["missing_information"])
        self.assertTrue(result["corrective_actions"])

    def test_tampered_checkpoint_file_hash_incompatible(self):
        hashed = self.mod.hash_checkpoint_file(self.checkpoint_file)
        self.assertEqual(hashed["file_sha256"], self.digest)
        self.checkpoint_file.write_bytes(b"tampered checkpoint bytes")
        observed = copy.deepcopy(self.observed)
        observed["checkpoint_sha256"] = self.mod.hash_checkpoint_file(
            self.checkpoint_file)["file_sha256"]
        result = self.verify(observed=observed)
        self.assertEqual(result["outcome"], "INCOMPATIBLE")
        self.assertEqual(
            self.check(result, "checkpoint_identity")["outcome"],
            "INCOMPATIBLE")
        self.assertIn("CHECKPOINT_SHA256_MISMATCH", result["reason_codes"])
        with self.assertRaises(ValueError):
            self.mod.hash_checkpoint_file(self.dir / "absent.bin")

    def test_self_reported_digest_is_unknown_not_verified(self):
        observed = copy.deepcopy(self.observed)
        observed.pop("checkpoint_sha256")
        observed.pop("checkpoint_sha256_basis")
        result = self.verify(observed=observed)
        self.assertEqual(result["outcome"], "UNKNOWN")
        self.assertIn("CHECKPOINT_DIGEST_SELF_REPORTED_NOT_RECOMPUTED",
                      result["reason_codes"])

    def test_namespace_dimension_and_scale_mismatches(self):
        candidate = copy.deepcopy(self.candidate)
        candidate["gene_namespace"] = "symbol"
        candidate["gene_ids"] = ["CD3D", "MS4A1"]
        result = self.verify(candidate=candidate)
        self.assertEqual(self.check(result, "gene_namespace")["outcome"],
                         "INCOMPATIBLE")
        candidate = copy.deepcopy(self.candidate)
        candidate["embedding_dimension"] = 999
        observed = copy.deepcopy(self.observed)
        observed["config"]["fields"]["hidden_size"] = 999
        result = self.verify(candidate=candidate, observed=observed)
        self.assertEqual(self.check(result, "dimensionality")["outcome"],
                         "INCOMPATIBLE")
        candidate = copy.deepcopy(self.candidate)
        candidate["input_scale"] = "log1p_normalized"
        result = self.verify(candidate=candidate)
        self.assertEqual(self.check(result, "preprocessing")["outcome"],
                         "INCOMPATIBLE")

    def test_duplicate_genes_after_normalization_incompatible(self):
        candidate = copy.deepcopy(self.candidate)
        candidate["gene_ids"] = ["ENSG1.1", "ENSG1"]
        result = self.verify(candidate=candidate)
        self.assertEqual(
            self.check(result, "vocabulary_duplicates")["outcome"],
            "INCOMPATIBLE")
        inspection = self.mod.inspect_vocabulary(
            ["cd3d", "CD3D"], namespace="symbol", organism="human")
        self.assertEqual(inspection["duplicate_normalized_count"], 1)

    def test_unmatched_genes_unknown_without_dropping_policy(self):
        candidate = copy.deepcopy(self.candidate)
        candidate["gene_ids"] = ["ENSG1", "ENSG99"]
        result = self.verify(candidate=candidate)
        self.assertEqual(result["outcome"], "UNKNOWN")
        self.assertIn("unmatched_gene_dropping_policy",
                      result["missing_information"])
        result = self.verify(candidate=candidate,
                             require_full_candidate_coverage=True)
        self.assertEqual(result["outcome"], "INCOMPATIBLE")

    def test_vocabulary_and_config_metadata_loaders_are_strict(self):
        vocab = self.dir / "vocab.json"
        vocab.write_text(json.dumps({"<pad>": 0, "ENSG1": 1, "ENSG2": 2}))
        metadata = self.mod.load_vocabulary_metadata(vocab)
        self.assertEqual(metadata["genes"], ["<pad>", "ENSG1", "ENSG2"])
        self.assertTrue(metadata["file_sha256"])
        duplicate = self.dir / "duplicate.json"
        duplicate.write_text('{"ENSG1": 1, "ENSG1": 2}')
        duplicate_metadata = self.mod.load_vocabulary_metadata(duplicate)
        self.assertEqual(duplicate_metadata["duplicate_json_keys"],
                         ["ENSG1"])
        result = self.verify(vocabulary=duplicate_metadata["genes"])
        self.assertEqual(
            self.check(result, "vocabulary_duplicates")["outcome"],
            "INCOMPATIBLE")
        config = self.dir / "config.json"
        config.write_text(json.dumps(
            {"architectures": ["FixtureArch"], "hidden_size": 2,
             "nested_secret": {"token": "must not be retained"}}))
        loaded = self.mod.load_checkpoint_config_metadata(config)
        self.assertNotIn("must not be retained", json.dumps(loaded))
        corrupt = self.dir / "corrupt.json"
        corrupt.write_text("{not json")
        with self.assertRaises(ValueError):
            self.mod.load_checkpoint_config_metadata(corrupt)


if __name__ == "__main__":
    unittest.main()
