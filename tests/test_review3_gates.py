"""Regression tests for the third review gate math findings.

Software fixtures only. These are not biological evidence. Each test
names the hole it closes. UNKNOWN stays blocking throughout.
"""

import copy
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from cellboundary.transfer_preflight import (
    _cramers_v,
    _truncation_gate,
    _wilson_interval,
    run_preflight,
    validate_manifest,
    validate_report,
)
from cellboundary.validation_kit import complete_manifest as kit_manifest

try:
    from test_adversarial_gates import complete_manifest, write_evidence_files
    from test_operation_semantics import new_cohort_candidate
except ModuleNotFoundError:
    from tests.test_adversarial_gates import (
        complete_manifest, write_evidence_files)
    from tests.test_operation_semantics import new_cohort_candidate


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


class Review3GateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def cohort(self, mutate=None):
        reference = complete_manifest()
        candidate = new_cohort_candidate()
        if mutate:
            mutate(reference, candidate)
        return run_preflight(reference, candidate,
                             operation="cohort_to_cohort",
                             evidence_base=self.base)

    def same(self, mutate=None):
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        if mutate:
            mutate(reference, candidate)
        return run_preflight(reference, candidate,
                             operation="direct_embedding_comparison",
                             evidence_base=self.base)

    def set_label_support(self, reference, candidate, counts):
        """Give both sides the same label counts with reconciled tables."""
        for manifest, batches in (
                (reference, ("b1", "b2")), (candidate, ("b3", "b4"))):
            manifest["labels"]["counts"] = dict(counts)
            half = {label: count // 2 for label, count in counts.items()}
            rest = {label: count - half[label]
                    for label, count in counts.items()}
            manifest["batch"]["batch_by_label"] = {
                batches[0]: half, batches[1]: rest}
            manifest["cells"]["partition_by_label"] = {
                "train": dict(half), "test": dict(rest)}
            manifest["batch"]["batch_by_label_by_group"] = {
                batch: {
                    label: {"g1": count // 2,
                            "g2": count - count // 2}
                    for label, count in row.items()}
                for batch, row in (
                    (batches[0], half), (batches[1], rest))}

    # Finding 1. Cramer's V dilution, exclusivity and margins.

    def test_cramers_v_ignores_empty_rows_and_columns(self):
        table = {"b1": {"g1": 90, "g2": 10}, "b2": {"g1": 10, "g2": 90}}
        self.assertAlmostEqual(_cramers_v(table), 0.8, places=6)
        padded = dict(table)
        for index in range(3, 11):
            padded[f"b{index}"] = {"g1": 0, "g2": 0}
        padded["b1"] = {**table["b1"], **{f"g{i}": 0 for i in range(3, 11)}}
        padded["b2"] = {**table["b2"], **{f"g{i}": 0 for i in range(3, 11)}}
        self.assertAlmostEqual(_cramers_v(padded), 0.8, places=6)

    def test_phantom_batch_structure_does_not_change_verdict(self):
        def mutate(reference, candidate):
            for index in range(5, 13):
                candidate["batch"]["batch_by_group"][f"b{index}"] = {
                    "g1": 0, "g2": 0, "g3": 0}
            candidate["batch"]["batch_by_group"]["b3"]["g3"] = 0
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "batch_confounders")["result"], "PASS")
        self.assertEqual(report["overall_disposition"], "PASS")

    def test_small_group_exclusivity_is_unknown(self):
        # 8 of 9 cells of one group in one batch. Aggregate
        # association is tiny, so only exclusivity can catch this.
        def mutate(reference, candidate):
            reference["batch"]["batch_by_group"] = {
                "b1": {"g1": 245, "g2": 247, "g3": 8},
                "b2": {"g1": 245, "g2": 254, "g3": 1}}
            candidate["batch"]["batch_by_group"] = {
                "b3": {"g1": 245, "g2": 247, "g3": 8},
                "b4": {"g1": 245, "g2": 254, "g3": 1}}
            for manifest, batches in (
                    (reference, ("b1", "b2")), (candidate, ("b3", "b4"))):
                manifest["batch"]["batch_by_label_by_group"] = {
                    batches[0]: {
                        "A": {"g1": 123, "g2": 123, "g3": 4},
                        "B": {"g1": 122, "g2": 124, "g3": 4}},
                    batches[1]: {
                        "A": {"g1": 123, "g2": 127},
                        "B": {"g1": 122, "g2": 127, "g3": 1}}}
        report = self.cohort(mutate)
        batch = gate(report, "batch_confounders")
        self.assertEqual(batch["result"], "UNKNOWN")
        self.assertTrue(any("group_exclusivity" in item
                            for item in batch["missing_information"]))

    def test_batch_by_label_exclusivity_is_judged(self):
        def mutate(reference, candidate):
            for manifest, batches in (
                    (reference, ("b1", "b2")), (candidate, ("b3", "b4"))):
                manifest["labels"].update(
                    vocabulary=["A", "B", "C"],
                    definitions={"A": "fixture A", "B": "fixture B",
                                 "C": "fixture C"},
                    ontology_ids={"A": "CL:0000001", "B": "CL:0000002",
                                  "C": "CL:0000003"},
                    counts={"A": 495, "B": 496, "C": 9})
                manifest["model"]["label_vocabulary"] = ["A", "B", "C"]
                manifest["batch"]["batch_by_label"] = {
                    batches[0]: {"A": 248, "B": 244, "C": 8},
                    batches[1]: {"A": 247, "B": 252, "C": 1}}
                manifest["cells"]["partition_by_label"] = {
                    "train": {"A": 248, "B": 248, "C": 4},
                    "test": {"A": 247, "B": 248, "C": 5}}
                manifest["batch"]["batch_by_label_by_group"] = {
                    batches[0]: {
                        "A": {"g1": 124, "g2": 124},
                        "B": {"g1": 122, "g2": 122},
                        "C": {"g1": 4, "g2": 4}},
                    batches[1]: {
                        "A": {"g1": 124, "g2": 123},
                        "B": {"g1": 126, "g2": 126},
                        "C": {"g2": 1}}}
        report = self.cohort(mutate)
        batch = gate(report, "batch_confounders")
        self.assertEqual(batch["result"], "UNKNOWN")
        self.assertTrue(any("batch_by_label_exclusivity" in item
                            for item in batch["missing_information"]))

    def test_batch_margins_must_reconcile(self):
        cases = [
            # Label column totals contradict the label counts.
            lambda c: c["batch"].update(batch_by_label={
                "b3": {"A": 300, "B": 200}, "b4": {"A": 300, "B": 200}}),
            # Donor column totals contradict the donor identifiers.
            lambda c: c["batch"]["batch_by_donor"]["b3"].update(d11=101),
            # Row totals contradict the other batch tables.
            lambda c: c["batch"].update(batch_by_group={
                "b3": {"g1": 251, "g2": 250},
                "b4": {"g1": 249, "g2": 250}}),
        ]
        for mutate in cases:
            report = self.cohort(lambda r, c, m=mutate: m(c))
            self.assertEqual(
                gate(report, "batch_confounders")["result"], "FAIL")

    # Finding 2. Conditional harm and the joint budget.

    def test_truncation_subgroup_harm(self):
        def setup(reference, candidate):
            self.set_label_support(reference, candidate,
                                   {"A": 900, "B": 100})
            candidate["truncation"].update(
                truncated_cells=100, excess_genes_median=10,
                truncated_counts_by_label={"A": 50, "B": 50},
                label_flip_cells=30,
                flip_counts_by_label={"A": 0, "B": 30})
        report = self.cohort(setup)
        # Half of label B truncated and 30 percent flipped. The
        # marginal flip fraction is above its cap too, so use the
        # subgroup finding as the named reason.
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

        def unknown_case(reference, candidate):
            self.set_label_support(reference, candidate,
                                   {"A": 900, "B": 100})
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=40, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 10, "B": 30},
                label_flip_cells=0)
        report = self.cohort(unknown_case)
        truncation = gate(report, "truncation")
        self.assertEqual(truncation["result"], "UNKNOWN")
        self.assertTrue(any("subgroup_harm" in item
                            for item in truncation["missing_information"]))

    def test_stability_rare_label_wipeout(self):
        def mutate(reference, candidate):
            self.set_label_support(reference, candidate,
                                   {"A": 980, "B": 20})
            for manifest in (reference, candidate):
                manifest["labels"]["rejection"].update(
                    accepted_counts_by_label={"A": 931, "B": 19})
            candidate["stability"] = {
                "exact_equal": False,
                "maximum_absolute_difference": 0.001,
                "tolerance": 0.01, "tolerance_basis": "fixture basis",
                "embedding_scale": 1.0,
                "prespecified_max_tolerance": 0.01,
                "label_flip_cells": 11, "replicates": 2,
                "perturbation": "gene_dropout_resampling",
                "prespecified_max_flip_rate": 0.05,
                "flip_counts_by_label": {"A": 0, "B": 11}}
        report = self.cohort(mutate)
        # 11 of 20 cells of label B flipped is a wipeout, although
        # the marginal rate is only 0.011.
        self.assertEqual(gate(report, "stability")["result"], "FAIL")

    def test_breakdowns_required_when_harm_recorded(self):
        def truncated_only(reference, candidate):
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=10, excess_genes_median=10,
                excess_genes_p95=10)
        report = self.cohort(truncated_only)
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        def flips_without_breakdown(reference, candidate):
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=10, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 5, "B": 5},
                label_flip_cells=5)
        report = self.cohort(flips_without_breakdown)
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        report = self.cohort(lambda r, c: c["labels"]["rejection"].pop(
            "accepted_error_counts_by_label"))
        self.assertEqual(gate(report, "label_rejection")["result"],
                         "UNKNOWN")

    def test_rejection_subgroup_wipeout_fails(self):
        def mutate(reference, candidate):
            candidate["labels"]["rejection"].update(
                accepted_error_counts_by_label={"A": 0, "B": 9},
                accepted_counts_by_label={"A": 941, "B": 9})
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "label_rejection")["result"], "FAIL")

    def test_joint_harm_budget_caps_overall(self):
        def three_harms(reference, candidate):
            # A large panel so each harm denominator is inside its
            # recorded universe and each gate passes alone. The
            # conjunction is what caps the overall result.
            reference["genes"]["ids"] = [
                f"ENSG{i}" for i in range(1, 2001)]
            candidate["genes"].update(
                ids=[f"ENSG{i}" for i in range(1, 1801)],
                marker_coverage_fraction=0.95,
                marker_coverage_numerator=950,
                marker_coverage_denominator=1000,
                marker_universe_size=10000,
                expressed_coverage_fraction=0.95,
                expressed_coverage_numerator=1710,
                expressed_coverage_denominator=1800,
                expressed_universe_size=1800,
                unresolved_mappings=[
                    f"UNRESOLVED{i}" for i in range(86)])
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            # The gate evidence measured a 100 gene vocabulary.
            # A panel larger than that contradicts it, so the
            # evidence file and its provenance claims move with
            # the panel. Without this the overall result caps on
            # evidence mismatch, not on the joint harm budget.
            import hashlib
            import json
            text = json.dumps({
                "kind": "gate_evidence", "subject_id": "fixture",
                "measured": {"vocabulary_size": 2000, "donor_count": 10,
                             "cell_count": 1000, "label_set": ["A", "B"],
                             "accession_ids": ["FIXTURE-ACC-1"],
                             "checkpoint_sha256": "a" * 64},
            }, indent=2, sort_keys=True) + "\n"
            (self.base / "fixture-gate-evidence.json").write_text(text)
            digest = hashlib.sha256(text.encode()).hexdigest()
            for manifest in (reference, candidate):
                for record in manifest["evidence_provenance"]:
                    if record["ref"] == "fixture-gate-evidence.json":
                        record["sha256"] = digest
                        record["claims"]["vocabulary_size"] = 2000
            candidate["truncation"].update(
                truncated_cells=1, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 1, "B": 0},
                truncated_counts_by_donor={"d11": 1},
                truncated_counts_by_batch={"b3": 1},
                count_mass_lost_fraction=0.041,
                count_mass_lost_numerator=82000,
                marker_genes_lost_fraction=0.041,
                marker_genes_lost_numerator=410,
                marker_genes_lost_denominator=10000)
        report = self.cohort(three_harms)
        self.assertTrue(all(item["result"] == "PASS"
                            for item in report["gates"]))
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertIn("PASS_BLOCKED_BY_JOINT_HARM_BUDGET",
                      report["reason_codes"])
        self.assertTrue(any("Joint harm budget" in warning
                            for warning in report["warnings"]))
        self.assertEqual(validate_report(report), [])

        def two_harms(reference, candidate):
            three_harms(reference, candidate)
            candidate["truncation"].update(
                marker_genes_lost_fraction=0.0,
                marker_genes_lost_numerator=0)
        report = self.cohort(two_harms)
        self.assertEqual(report["overall_disposition"], "PASS")

    # Finding 2 and 3. Sample size, denominators and bounds.

    def test_tiny_fixture_cannot_pass(self):
        # The kit fixture is an invented 1000 cell pair so its
        # recorded rates can be certified on mechanics. Shrink it
        # back to 12 cells and the same recorded bounds can no
        # longer support PASS.
        reference = kit_manifest()
        reference["cells"]["ids"] = [f"c{i}" for i in range(1, 13)]
        reference["cells"]["donor_ids"] = ["d1"] * 6 + ["d2"] * 6
        reference["cells"]["partitions"] = {
            "train": {"cell_ids": [f"c{i}" for i in range(1, 7)],
                      "donor_ids": ["d1"]},
            "test": {"cell_ids": [f"c{i}" for i in range(7, 13)],
                     "donor_ids": ["d2"]},
        }
        reference["labels"]["counts"] = {"A": 6, "B": 6}
        reference["labels"]["rejection"].update(
            coverage_fraction=11 / 12, coverage_numerator=11,
            coverage_denominator=12, accepted_error_rate=0.0,
            accepted_error_numerator=0,
            accepted_error_denominator=11,
            accepted_error_counts_by_label={"A": 0, "B": 0},
            accepted_counts_by_label={"A": 6, "B": 5})
        reference["truncation"]["total_cells"] = 12
        reference["cells"]["partition_by_label"] = {
            "train": {"A": 3, "B": 3}, "test": {"A": 3, "B": 3}}
        reference["batch"] = {
            "batch_by_group": {"b1": {"g1": 3, "g2": 3},
                               "b2": {"g1": 3, "g2": 3}},
            "batch_by_label": {"b1": {"A": 3, "B": 3},
                               "b2": {"A": 3, "B": 3}},
            "batch_by_donor": {"b1": {"d1": 6}, "b2": {"d2": 6}},
            "batch_by_label_by_group": {
                "b1": {"A": {"g1": 2, "g2": 1},
                       "B": {"g1": 1, "g2": 2}},
                "b2": {"A": {"g1": 2, "g2": 1},
                       "B": {"g1": 1, "g2": 2}}},
            "batch_field": "batch", "group_field": "group",
            "claim_scope": "cross_batch"}
        reference["artifact"]["shape"] = [12, 2]
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "kit-fixture-b"
        report = run_preflight(reference, candidate,
                               operation="direct_embedding_comparison")
        for name in ("truncation", "label_rejection", "donor_leakage",
                     "stability"):
            self.assertEqual(gate(report, name)["result"], "UNKNOWN", name)
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_wilson_upper_bound_blocks_small_sample_pass(self):
        self.assertGreater(_wilson_interval(0, 12)[1], 0.01)
        self.assertLess(_wilson_interval(0, 1000)[1], 0.01)

        def mutate(reference, candidate):
            candidate["labels"]["rejection"].update(
                coverage_fraction=100 / 105,
                coverage_numerator=100, coverage_denominator=105,
                accepted_error_rate=0.0,
                accepted_error_numerator=0,
                accepted_error_denominator=100,
                prespecified_max_error_rate=0.01)
            candidate["labels"]["rejection"].pop(
                "accepted_error_counts_by_label")
            candidate["labels"]["rejection"].pop(
                "accepted_counts_by_label")
        report = self.cohort(mutate)
        rejection = gate(report, "label_rejection")
        self.assertEqual(rejection["result"], "UNKNOWN")
        self.assertTrue(any("sample_uncertainty" in item
                            for item in rejection["missing_information"]))

    def test_marker_denominator_and_bound_required(self):
        report = self.cohort(lambda r, c: (
            c["genes"].pop("marker_coverage_numerator"),
            c["genes"].pop("marker_coverage_denominator")))
        self.assertEqual(gate(report, "gene_vocabulary")["result"],
                         "UNKNOWN")
        report = self.cohort(
            lambda r, c: c["genes"].pop("min_marker_coverage_fraction"))
        self.assertEqual(gate(report, "gene_vocabulary")["result"],
                         "UNKNOWN")
        report = self.cohort(lambda r, c: c["genes"].update(
            marker_coverage_fraction=0.8,
            marker_coverage_numerator=4,
            marker_coverage_denominator=5))
        gene = gate(report, "gene_vocabulary")
        self.assertEqual(gene["result"], "UNKNOWN")
        self.assertTrue(any("denominator_at_least_20" in item
                            for item in gene["missing_information"]))

    def test_absent_denominators_cap_gates(self):
        report = self.cohort(lambda r, c: (
            c["labels"]["rejection"].pop("coverage_numerator"),
            c["labels"]["rejection"].pop("coverage_denominator")))
        self.assertEqual(gate(report, "label_rejection")["result"],
                         "UNKNOWN")
        report = self.cohort(lambda r, c: (
            c["truncation"].pop("count_mass_lost_numerator"),
            c["truncation"].pop("count_mass_lost_denominator")))
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        # Older manifests without the new fields stay readable.
        manifest = complete_manifest()
        manifest["genes"].pop("marker_coverage_numerator")
        self.assertEqual(validate_manifest(manifest), [])

    def test_bound_omission_at_zero_is_unknown(self):
        report = self.cohort(lambda r, c: c["truncation"].pop(
            "prespecified_max_label_flip_fraction"))
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        report = self.cohort(lambda r, c: c["truncation"].pop(
            "prespecified_max_count_mass_lost_fraction"))
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        report = self.cohort(lambda r, c: c["truncation"].update(
            prespecified_max_label_flip_fraction=1.0))
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")

    def test_reference_coverage_floor_is_point_eight(self):
        report = self.cohort(lambda r, c: c["genes"].update(
            ids=[f"ENSG{i}" for i in range(1, 51)],
            min_reference_coverage_fraction=0.5))
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")

    def test_unresolved_dedupe_and_absolute_cap(self):
        report = self.cohort(lambda r, c: c["genes"].update(
            unresolved_mappings=[f"UNRESOLVED{i % 4}" for i in range(20)]))
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "PASS")

        def padded(reference, candidate):
            for manifest in (reference, candidate):
                manifest["genes"]["ids"] = [
                    f"ENSG{i}" for i in range(1, 10001)]
            candidate["genes"]["unresolved_mappings"] = [
                f"UNRESOLVED{i}" for i in range(501)]
        report = self.cohort(padded)
        gene = gate(report, "gene_vocabulary")
        self.assertEqual(gene["result"], "UNKNOWN")
        self.assertTrue(any("absolute_count" in item
                            for item in gene["missing_information"]))

    # Finding 3 and 4. Vocabularies, thresholds and contradictions.

    def test_rejection_method_and_threshold(self):
        report = self.cohort(lambda r, c: c["labels"]["rejection"].update(
            method="no threshold is used"))
        self.assertEqual(gate(report, "label_rejection")["result"],
                         "UNKNOWN")
        report = self.cohort(lambda r, c: c["labels"]["rejection"].update(
            method="anti-conformal novelty-free"))
        self.assertEqual(gate(report, "label_rejection")["result"],
                         "UNKNOWN")
        report = self.cohort(lambda r, c: c["labels"]["rejection"].update(
            method=" Threshold "))
        self.assertEqual(gate(report, "label_rejection")["result"], "PASS")
        for threshold in (1e9, -1e9):
            report = self.cohort(
                lambda r, c, t=threshold: c["labels"]["rejection"].update(
                    threshold=t))
            self.assertEqual(gate(report, "label_rejection")["result"],
                             "FAIL")
        report = self.cohort(lambda r, c: c["labels"]["rejection"].update(
            method="energy_score", threshold=999.0))
        self.assertEqual(gate(report, "label_rejection")["result"], "PASS")

    def test_truncation_contradictions(self):
        report = self.cohort(lambda r, c: c["truncation"].update(
            truncated_cells=0, label_flip_cells=5,
            flip_counts_by_label={"A": 3, "B": 2}))
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")
        def no_excess(reference, candidate):
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=10,
                truncated_counts_by_label={"A": 5, "B": 5})
            candidate["truncation"].pop("excess_genes_median")
        report = self.cohort(no_excess)
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        # Median excess far above the recorded panel contradicts
        # the record. It is a FAIL, not merely material severity.
        report = self.cohort(lambda r, c: c["truncation"].update(
            truncated_cells=10,
            truncated_counts_by_label={"A": 5, "B": 5},
            excess_genes_median=100000))
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")
        report = self.cohort(lambda r, c: c["truncation"].update(
            rule="none ", truncated_cells=10, excess_genes_median=10,
            truncated_counts_by_label={"A": 5, "B": 5}))
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")
        report = self.cohort(lambda r, c: c["truncation"].update(
            rule="delete_all_markers_first"))
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        report = self.cohort(lambda r, c: c["truncation"].update(
            rule=" TOP EXPRESSED GENES BY RANK "))
        self.assertEqual(gate(report, "truncation")["result"], "PASS")

    def test_truncation_zero_denominator_is_unknown(self):
        reference = complete_manifest()
        candidate = complete_manifest()
        for manifest in (reference, candidate):
            manifest["truncation"].update(
                truncated_cells=0, total_cells=0, label_flip_cells=0)
        result = _truncation_gate(reference, candidate)
        self.assertEqual(result["result"], "UNKNOWN")

    def test_stability_contradictions(self):
        report = self.cohort(lambda r, c: c["stability"].update(
            label_flip_cells=10,
            flip_counts_by_label={"A": 5, "B": 5}))
        # Exact equality with recorded flips contradicts itself.
        self.assertEqual(gate(report, "stability")["result"], "FAIL")
        report = self.cohort(lambda r, c: c["stability"].update(
            exact_equal=False, maximum_absolute_difference=0.001,
            label_flip_cells=10,
            flip_counts_by_label={"Z": 10},
            perturbation="gene_dropout_resampling"))
        self.assertEqual(gate(report, "stability")["result"], "FAIL")

    def test_stability_cosine_and_tolerance_scale(self):
        base = {
            "exact_equal": False, "maximum_absolute_difference": 0.001,
            "tolerance": 0.01, "tolerance_basis": "fixture basis",
            "prespecified_max_tolerance": 0.01,
            "label_flip_cells": 0, "replicates": 2,
            "perturbation": "gene_dropout_resampling",
            "perturbation_magnitude": 0.1,
            "prespecified_max_flip_rate": 0.01,
            "median_cosine": 0.99, "cosine_threshold": 0.9}
        report = self.cohort(
            lambda r, c: c.update(stability=dict(base)))
        stability = gate(report, "stability")
        self.assertEqual(stability["result"], "UNKNOWN")
        self.assertTrue(any("minimum_cosine" in item
                            for item in stability["missing_information"]))
        self.assertTrue(any("embedding_scale" in item
                            for item in stability["missing_information"]))
        complete = {**base, "minimum_cosine": 0.98,
                    "embedding_scale": 1.0,
                    "embedding_scale_basis": "measured_embedding_norm"}
        report = self.cohort(
            lambda r, c: c.update(stability=dict(complete)))
        self.assertEqual(gate(report, "stability")["result"], "PASS")
        oversized = {**complete, "tolerance": 2.0,
                     "prespecified_max_tolerance": 2.0}
        report = self.cohort(
            lambda r, c: c.update(stability=dict(oversized)))
        self.assertEqual(gate(report, "stability")["result"], "UNKNOWN")
        manifest = complete_manifest()
        manifest["stability"]["tolerance_basis"] = 42
        self.assertTrue(any("tolerance_basis" in error
                            for error in validate_manifest(manifest)))

    def test_donor_partition_cell_floor(self):
        def mutate(reference, candidate):
            for manifest, start in ((reference, 1), (candidate, 11)):
                ids = manifest["cells"]["ids"]
                manifest["cells"]["donor_ids"] = (
                    [f"d{start}"] * 40
                    + [f"d{start + 1 + i // 107}" for i in range(960)])
                manifest["cells"]["partitions"] = {
                    "train": {"cell_ids": ids[:40],
                              "donor_ids": [f"d{start}"]},
                    "test": {"cell_ids": ids[40:],
                             "donor_ids": [f"d{i}" for i in
                                           range(start + 1, start + 10)]}}
                batches = ("b1", "b2") if start == 1 else ("b3", "b4")
                donors = manifest["cells"]["donor_ids"]
                manifest["batch"]["batch_by_donor"] = {
                    batches[0]: dict(Counter(donors[:500])),
                    batches[1]: dict(Counter(donors[500:]))}
                manifest["cells"]["partition_by_label"] = {
                    "train": {"A": 20, "B": 20},
                    "test": {"A": 480, "B": 480}}
        report = self.cohort(mutate)
        donor = gate(report, "donor_leakage")
        self.assertEqual(donor["result"], "UNKNOWN")
        self.assertTrue(any("cell_support_at_least_50" in item
                            for item in donor["missing_information"]))

    def test_prevalence_total_variation(self):
        def setup(candidate_counts):
            def mutate(reference, candidate):
                labels = ["A", "B", "C", "D"]
                for manifest, batches in (
                        (reference, ("b1", "b2")),
                        (candidate, ("b3", "b4"))):
                    manifest["labels"].update(
                        vocabulary=labels,
                        definitions={label: f"fixture {label}"
                                     for label in labels},
                        ontology_ids={label: f"CL:000000{i + 1}"
                                      for i, label in enumerate(labels)})
                    manifest["model"]["label_vocabulary"] = labels
                self.set_label_support(
                    reference, candidate,
                    {"A": 250, "B": 250, "C": 250, "D": 250})
                candidate["labels"]["counts"] = dict(candidate_counts)
                half = {label: count // 2
                        for label, count in candidate_counts.items()}
                rest = {label: count - half[label]
                        for label, count in candidate_counts.items()}
                candidate["batch"]["batch_by_label"] = {
                    "b3": half, "b4": rest}
            return mutate
        # Largest shift is exactly 0.25, but total variation is 0.48.
        report = self.cohort(setup(
            {"A": 500, "B": 480, "C": 10, "D": 10}))
        label = gate(report, "label_compatibility")
        self.assertEqual(label["result"], "UNKNOWN")
        self.assertAlmostEqual(
            label["details"]["prevalence_total_variation_distance"],
            0.48, places=6)
        report = self.cohort(setup(
            {"A": 800, "B": 100, "C": 50, "D": 50}))
        self.assertEqual(gate(report, "label_compatibility")["result"],
                         "FAIL")


if __name__ == "__main__":
    unittest.main()
