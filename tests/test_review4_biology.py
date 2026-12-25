"""Regression tests for the fourth review biology and gate math findings.

Software fixtures only. These are not biological evidence. Each test
names the hole it closes. UNKNOWN stays blocking throughout, and
thresholds named here are judgement calls with no cohort outcome
data behind them.
"""

import copy
import tempfile
import unittest
from pathlib import Path

from cellboundary.transfer_preflight import (
    _cramers_v,
    _cramers_v_bias_corrected,
    run_preflight,
    validate_report,
)

try:
    from test_adversarial_gates import complete_manifest, write_evidence_files
    from test_operation_semantics import new_cohort_candidate
except ModuleNotFoundError:
    from tests.test_adversarial_gates import (
        complete_manifest, write_evidence_files)
    from tests.test_operation_semantics import new_cohort_candidate


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


def set_label_counts(manifest, counts, batches):
    """Set label counts with batch, partition and three way tables."""
    manifest["labels"]["counts"] = dict(counts)
    half = {label: count // 2 for label, count in counts.items()}
    rest = {label: count - half[label] for label, count in counts.items()}
    manifest["batch"]["batch_by_label"] = {
        batches[0]: half, batches[1]: rest}
    manifest["cells"]["partition_by_label"] = {
        "train": dict(half), "test": dict(rest)}
    three_way = {}
    for batch, row in ((batches[0], half), (batches[1], rest)):
        remaining = sum(row.values()) // 2
        label_rows = {}
        for label, count in row.items():
            group_one = min(count, max(0, remaining))
            remaining -= group_one
            label_rows[label] = {
                name: value for name, value in (
                    ("g1", group_one), ("g2", count - group_one))
                if value}
        three_way[batch] = label_rows
    manifest["batch"]["batch_by_label_by_group"] = three_way


class Review4BiologyTests(unittest.TestCase):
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
        return run_preflight(
            reference, candidate,
            operation="direct_embedding_comparison",
            evidence_base=self.base)

    def test_baseline_still_passes(self):
        report = self.cohort()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(report), [])

    # Finding 1. Denominators bound to their universes.

    def test_inflated_rejection_denominators_fail(self):
        def mutate(reference, candidate):
            candidate["labels"]["rejection"].update(
                coverage_fraction=0.95,
                coverage_numerator=95000,
                coverage_denominator=100000,
                accepted_error_rate=950 / 95000,
                accepted_error_numerator=950,
                accepted_error_denominator=95000,
                accepted_counts_by_label={"A": 47500, "B": 47500},
                accepted_error_counts_by_label={"A": 475, "B": 475})
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "label_rejection")["result"], "FAIL")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_inflated_gene_and_loss_denominators_fail(self):
        def gene_mutate(reference, candidate):
            candidate["genes"].update(
                marker_coverage_fraction=0.81,
                marker_coverage_numerator=81000,
                marker_coverage_denominator=100000,
                expressed_coverage_fraction=0.81,
                expressed_coverage_numerator=81000,
                expressed_coverage_denominator=100000)
        report = self.cohort(gene_mutate)
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")

        def loss_mutate(reference, candidate):
            candidate["truncation"].update(
                count_mass_lost_fraction=0.049,
                count_mass_lost_numerator=490000,
                count_mass_lost_denominator=10000000,
                marker_genes_lost_fraction=0.049,
                marker_genes_lost_numerator=4900,
                marker_genes_lost_denominator=100000)
        report = self.cohort(loss_mutate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_missing_universe_caps_at_unknown(self):
        report = self.cohort(
            lambda r, c: c["genes"].pop("marker_universe_size"))
        self.assertEqual(gate(report, "gene_vocabulary")["result"],
                         "UNKNOWN")
        report = self.cohort(
            lambda r, c: c["truncation"].pop("total_counts"))
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")

    # Finding 2. Label mapping semantics.

    def test_label_mapping_semantic_swap_does_not_pass(self):
        def mutate(reference, candidate):
            candidate["labels"].update(
                definitions={"A": "malignant blast",
                             "B": "healthy T cell"},
                ontology_ids={"A": "CL:0000002", "B": "CL:0000001"},
                label_mapping={"A": "B", "B": "A"})
        report = self.cohort(mutate)
        self.assertEqual(
            gate(report, "label_compatibility")["result"], "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_label_mapping_collapse_does_not_pass(self):
        def mutate(reference, candidate):
            candidate["labels"].update(
                vocabulary=["A1", "A2", "B1"],
                definitions={"A1": "healthy T cell",
                             "A2": "malignant blast",
                             "B1": "fixture B"},
                ontology_ids={"A1": "CL:0000001",
                              "A2": "CL:0000099",
                              "B1": "CL:0000002"},
                label_mapping={"A1": "A", "A2": "A", "B1": "B"})
            set_label_counts(
                candidate, {"A1": 250, "A2": 250, "B1": 500},
                ("b3", "b4"))
            candidate["labels"]["rejection"].update(
                accepted_counts_by_label={
                    "A1": 238, "A2": 237, "B1": 475},
                accepted_error_counts_by_label={
                    "A1": 3, "A2": 2, "B1": 4})
        report = self.cohort(mutate)
        self.assertEqual(
            gate(report, "label_compatibility")["result"], "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    # Finding 3. Rare label wipeout and per label rejection.

    def test_rare_label_wipeout_does_not_pass(self):
        def mutate(reference, candidate):
            for manifest, batches in (
                    (reference, ("b1", "b2")), (candidate, ("b3", "b4"))):
                manifest["labels"].update(
                    vocabulary=["A", "B", "C"],
                    definitions={"A": "fixture A", "B": "fixture B",
                                 "C": "fixture C"},
                    ontology_ids={"A": "CL:0000001",
                                  "B": "CL:0000002",
                                  "C": "CL:0000003"})
                manifest["model"]["label_vocabulary"] = ["A", "B", "C"]
                set_label_counts(
                    manifest, {"A": 496, "B": 500, "C": 4}, batches)
                manifest["labels"]["rejection"].update(
                    accepted_counts_by_label={
                        "A": 471, "B": 475, "C": 4},
                    accepted_error_counts_by_label={
                        "A": 5, "B": 4, "C": 0})
                manifest["truncation"]["sequence_limit"] = 50
            # Candidate label C is wiped out on every axis and sits
            # in one batch.
            candidate["batch"]["batch_by_label"] = {
                "b3": {"A": 248, "B": 248, "C": 4},
                "b4": {"A": 248, "B": 252}}
            candidate["batch"]["batch_by_label_by_group"] = {
                "b3": {"A": {"g1": 124, "g2": 124},
                       "B": {"g1": 124, "g2": 124},
                       "C": {"g1": 2, "g2": 2}},
                "b4": {"A": {"g1": 124, "g2": 124},
                       "B": {"g1": 126, "g2": 126}}}
            candidate["labels"]["rejection"].update(
                accepted_error_counts_by_label={
                    "A": 1, "B": 4, "C": 4})
            candidate["truncation"].update(
                truncated_cells=4, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 0, "B": 0, "C": 4},
                truncated_counts_by_donor={"d11": 4},
                truncated_counts_by_batch={"b3": 4},
                label_flip_cells=3,
                flip_counts_by_label={"A": 0, "B": 0, "C": 3},
                flip_counts_by_donor={"d11": 3},
                flip_counts_by_batch={"b3": 3})
            candidate["stability"] = {
                "exact_equal": False,
                "maximum_absolute_difference": 0.001,
                "tolerance": 0.01, "tolerance_basis": "fixture basis",
                "prespecified_max_tolerance": 0.01,
                "embedding_scale": 1.0,
                "embedding_scale_basis": "measured_embedding_norm",
                "label_flip_cells": 4, "replicates": 2,
                "perturbation": "gene_dropout_resampling",
                "perturbation_magnitude": 0.1,
                "prespecified_max_flip_rate": 0.05,
                "flip_counts_by_label": {"A": 0, "B": 0, "C": 4},
                "flip_counts_by_donor": {"d11": 4},
                "flip_counts_by_batch": {"b3": 4}}
        report = self.cohort(mutate)
        self.assertNotEqual(report["overall_disposition"], "PASS")
        for name in ("truncation", "stability", "label_rejection",
                     "batch_confounders"):
            self.assertNotEqual(gate(report, name)["result"], "PASS", name)

    def test_per_label_rejection_coverage_is_judged(self):
        def mutate(reference, candidate):
            for manifest, batches in (
                    (reference, ("b1", "b2")), (candidate, ("b3", "b4"))):
                manifest["labels"].update(
                    vocabulary=["A", "B", "C"],
                    definitions={"A": "fixture A", "B": "fixture B",
                                 "C": "fixture C"},
                    ontology_ids={"A": "CL:0000001",
                                  "B": "CL:0000002",
                                  "C": "CL:0000003"})
                manifest["model"]["label_vocabulary"] = ["A", "B", "C"]
                set_label_counts(
                    manifest, {"A": 450, "B": 450, "C": 100}, batches)
            candidate["labels"]["rejection"].update(
                coverage_fraction=0.9, coverage_numerator=900,
                coverage_denominator=1000,
                accepted_error_rate=9 / 900,
                accepted_error_denominator=900,
                accepted_counts_by_label={"A": 450, "B": 450, "C": 0},
                accepted_error_counts_by_label={"A": 5, "B": 4, "C": 0},
                accepted_counts_by_donor={
                    f"d{i}": 90 for i in range(11, 21)},
                accepted_counts_by_batch={"b3": 450, "b4": 450},
                prespecified_min_coverage_fraction=0.8)
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "label_rejection")["result"], "FAIL")

    def test_joint_subgroup_boundary_does_not_pass(self):
        def mutate(reference, candidate):
            for manifest, batches in (
                    (reference, ("b1", "b2")), (candidate, ("b3", "b4"))):
                manifest["labels"].update(
                    vocabulary=["A", "B", "C"],
                    definitions={"A": "fixture A", "B": "fixture B",
                                 "C": "fixture C"},
                    ontology_ids={"A": "CL:0000001",
                                  "B": "CL:0000002",
                                  "C": "CL:0000003"})
                manifest["model"]["label_vocabulary"] = ["A", "B", "C"]
                set_label_counts(
                    manifest, {"A": 450, "B": 450, "C": 100}, batches)
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=25, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 0, "B": 0, "C": 25},
                truncated_counts_by_donor={"d11": 25},
                truncated_counts_by_batch={"b3": 25})
            candidate["stability"] = {
                "exact_equal": False,
                "maximum_absolute_difference": 0.001,
                "tolerance": 0.01, "tolerance_basis": "fixture basis",
                "prespecified_max_tolerance": 0.01,
                "embedding_scale": 1.0,
                "embedding_scale_basis": "measured_embedding_norm",
                "label_flip_cells": 25, "replicates": 2,
                "perturbation": "gene_dropout_resampling",
                "perturbation_magnitude": 0.1,
                "prespecified_max_flip_rate": 0.05,
                "flip_counts_by_label": {"A": 0, "B": 0, "C": 25},
                "flip_counts_by_donor": {"d11": 25},
                "flip_counts_by_batch": {"b3": 25}}
            candidate["labels"]["rejection"].update(
                coverage_fraction=925 / 1000, coverage_numerator=925,
                coverage_denominator=1000,
                accepted_error_rate=25 / 925,
                accepted_error_numerator=25,
                accepted_error_denominator=925,
                accepted_counts_by_label={"A": 425, "B": 425, "C": 75},
                accepted_error_counts_by_label={"A": 0, "B": 0, "C": 25},
                accepted_error_counts_by_donor={"d11": 25},
                accepted_counts_by_donor={
                    **{f"d{i}": 93 for i in range(11, 16)},
                    **{f"d{i}": 92 for i in range(16, 21)}},
                accepted_error_counts_by_batch={"b3": 25},
                accepted_counts_by_batch={"b3": 463, "b4": 462})
        report = self.cohort(mutate)
        self.assertEqual(
            gate(report, "label_compatibility")["result"], "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    # Finding 4. Pretraining declaration.

    def test_pretraining_declaration_holes_are_unknown(self):
        def unchecked_study(reference, candidate):
            candidate["dataset"]["study_accession"] = "STUDY-1"
        report = self.cohort(unchecked_study)
        self.assertEqual(
            gate(report, "pretraining_overlap")["result"], "UNKNOWN")

        def placeholder_corpus(reference, candidate):
            candidate["pretraining_overlap"].update(
                corpus_name="xyz", corpus_version="zzz",
                corpus_release_id="zzz", checked_by="abc",
                cutoff_date="1990-01-01")
        report = self.cohort(placeholder_corpus)
        self.assertEqual(
            gate(report, "pretraining_overlap")["result"], "UNKNOWN")

        report = self.cohort(
            lambda r, c: c["pretraining_overlap"].pop("donor_comparison"))
        self.assertEqual(
            gate(report, "pretraining_overlap")["result"], "UNKNOWN")

        def donor_overlap(reference, candidate):
            candidate["pretraining_overlap"]["donor_comparison"][
                "overlapping_donors"] = 1
        report = self.cohort(donor_overlap)
        self.assertEqual(
            gate(report, "pretraining_overlap")["result"], "FAIL")

    # Finding 5. Donor support and partition by label.

    def test_nominal_donors_do_not_pass(self):
        def mutate(reference, candidate):
            candidate["cells"]["donor_ids"] = (
                ["d11"] * 498 + ["d12", "d13"]
                + ["d14"] * 498 + ["d15", "d16"])
            candidate["cells"]["partitions"] = {
                "train": {
                    "cell_ids": candidate["cells"]["ids"][:500],
                    "donor_ids": ["d11", "d12", "d13"]},
                "test": {
                    "cell_ids": candidate["cells"]["ids"][500:],
                    "donor_ids": ["d14", "d15", "d16"]}}
            candidate["batch"]["batch_by_donor"] = {
                "b3": {"d11": 498, "d12": 1, "d13": 1},
                "b4": {"d14": 498, "d15": 1, "d16": 1}}
            candidate["labels"]["rejection"].update(
                accepted_error_counts_by_donor={"d11": 5, "d14": 4},
                accepted_counts_by_donor={"d11": 475, "d14": 475})
            candidate["pretraining_overlap"]["donor_comparison"][
                "candidate_donors_checked"] = 6
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "donor_leakage")["result"],
                         "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_partition_by_label_confounding(self):
        report = self.cohort(
            lambda r, c: c["cells"].pop("partition_by_label"))
        self.assertEqual(gate(report, "donor_leakage")["result"],
                         "UNKNOWN")

        def confounded(reference, candidate):
            candidate["cells"]["partition_by_label"] = {
                "train": {"A": 500, "B": 0},
                "test": {"A": 0, "B": 500}}
        report = self.cohort(confounded)
        self.assertEqual(gate(report, "donor_leakage")["result"], "FAIL")

    # Finding 6. Truncation severity and loss uncertainty.

    def test_loss_at_cap_on_small_denominator_is_unknown(self):
        def mutate(reference, candidate):
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=10, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 5, "B": 5},
                truncated_counts_by_donor={"d11": 10},
                truncated_counts_by_batch={"b3": 10},
                marker_genes_lost_fraction=0.05,
                marker_genes_lost_numerator=1,
                marker_genes_lost_denominator=20,
                count_mass_lost_fraction=0.05,
                count_mass_lost_numerator=50,
                count_mass_lost_denominator=1000)
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")

    def test_truncation_contradictions_fail(self):
        # Truncated cells measured after mapping with the limit far
        # above the panel cannot happen as recorded.
        def limit_above_panel(reference, candidate):
            candidate["truncation"].update(
                truncated_cells=10, excess_genes_median=512,
                excess_genes_p95=512,
                truncated_counts_by_label={"A": 5, "B": 5},
                truncated_counts_by_donor={"d11": 10},
                truncated_counts_by_batch={"b3": 10})
        report = self.cohort(limit_above_panel)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

        def per_label_flips(reference, candidate):
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["truncation"].update(
                truncated_cells=50, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 0, "B": 50},
                truncated_counts_by_donor={"d11": 50},
                truncated_counts_by_batch={"b3": 50},
                label_flip_cells=3,
                flip_counts_by_label={"A": 3, "B": 0},
                flip_counts_by_donor={"d11": 3},
                flip_counts_by_batch={"b3": 3})
        report = self.cohort(per_label_flips)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_median_genes_basis_and_depth_boundary(self):
        def no_basis(reference, candidate):
            for manifest in (reference, candidate):
                manifest["dataset"]["median_genes_per_cell"] = 20000
                manifest["dataset"].pop("median_genes_per_cell_basis")
        report = self.cohort(no_basis)
        self.assertEqual(
            gate(report, "manifest_completeness")["result"], "UNKNOWN")

        def panel_basis(reference, candidate):
            for manifest in (reference, candidate):
                manifest["dataset"][
                    "median_genes_per_cell_basis"] = "panel_detected_genes"
        report = self.cohort(panel_basis)
        self.assertEqual(
            gate(report, "manifest_completeness")["result"], "FAIL")

        report = self.cohort(
            lambda r, c: c["dataset"].update(median_genes_per_cell=4000))
        self.assertEqual(
            gate(report, "manifest_completeness")["result"], "UNKNOWN")

    # Finding 7. Batch exclusivity, corrected V, bounded scope, fields.

    def test_batch_exclusivity_dilution_is_unknown(self):
        manifest = complete_manifest()
        manifest["cells"]["ids"] = [f"c{i}" for i in range(81000)]
        manifest["artifact"]["shape"] = [81000, 10]
        manifest["truncation"]["total_cells"] = 81000
        manifest["cells"]["donor_ids"] = ["d1"] * 40949 + ["d2"] * 40051
        manifest["labels"].update(
            vocabulary=["A", "B", "C"],
            definitions={"A": "fixture A", "B": "fixture B",
                         "C": "fixture C"},
            ontology_ids={"A": "CL:0000001", "B": "CL:0000002",
                          "C": "CL:0000003"},
            counts={"A": 40000, "B": 40000, "C": 1000})
        manifest["batch"] = {
            "batch_by_group": {
                "b1": {"g1": 20475, "g2": 20474},
                "b2": {"g1": 20026, "g2": 20025}},
            "batch_by_label": {
                "b1": {"A": 20000, "B": 20000, "C": 949},
                "b2": {"A": 20000, "B": 20000, "C": 51}},
            "batch_by_donor": {
                "b1": {"d1": 40949}, "b2": {"d2": 40051}},
            "batch_by_label_by_group": {
                "b1": {"A": {"g1": 10000, "g2": 10000},
                       "B": {"g1": 10000, "g2": 10000},
                       "C": {"g1": 475, "g2": 474}},
                "b2": {"A": {"g1": 10000, "g2": 10000},
                       "B": {"g1": 10000, "g2": 10000},
                       "C": {"g1": 26, "g2": 25}}},
            "batch_field": "batch", "group_field": "group",
            "claim_scope": "cross_batch"}
        candidate = copy.deepcopy(manifest)
        candidate["artifact_id"] = "fixture-b"
        report = run_preflight(
            manifest, candidate, operation="cohort_to_cohort",
            evidence_base=self.base)
        batch = gate(report, "batch_confounders")
        self.assertEqual(batch["result"], "UNKNOWN")
        self.assertTrue(any(
            "exclusivity" in item for item in batch["missing_information"]))

    def test_bias_corrected_cramers_v(self):
        table = {}
        for row in range(20):
            table[f"b{row}"] = {
                f"g{(row + offset) % 20}": 1 for offset in range(10)}
        self.assertGreater(_cramers_v(table), 0.2)
        self.assertLess(_cramers_v_bias_corrected(table), 0.05)

    def test_single_batch_bounded_scope_and_negation_fields(self):
        def one_batch(reference, candidate):
            for manifest in (reference, candidate):
                manifest["batch"].update(
                    claim_scope="within_cohort",
                    batch_by_group={"b1": {"g1": 500, "g2": 500}},
                    batch_by_label={"b1": {"A": 500, "B": 500}},
                    batch_by_donor={
                        "b1": {f"d{i}": 100 for i in range(1, 11)}},
                    batch_by_label_by_group={
                        "b1": {"A": {"g1": 250, "g2": 250},
                               "B": {"g1": 250, "g2": 250}}})
                manifest["labels"]["rejection"].update(
                    accepted_error_counts_by_batch={"b1": 9},
                    accepted_counts_by_batch={"b1": 950})
        report = self.same(one_batch)
        self.assertEqual(gate(report, "batch_confounders")["result"],
                         "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

        def negation(reference, candidate):
            candidate["labels"]["annotation_provenance"] = (
                "not marker based, no manual review, "
                "uncurated clustering guess")
            candidate["batch"].update(
                batch_field="not_a_batch_random_id",
                group_field="no_grouping_used")
            reference["batch"].update(
                batch_field="not_a_batch_random_id",
                group_field="no_grouping_used")
        report = self.cohort(negation)
        self.assertEqual(
            gate(report, "label_compatibility")["result"], "UNKNOWN")
        self.assertEqual(gate(report, "batch_confounders")["result"],
                         "UNKNOWN")

    # Finding 8. Stability count, breakdown and magnitude.

    def test_stability_rate_without_count_or_magnitude(self):
        def rate_only(reference, candidate):
            candidate["stability"] = {
                "exact_equal": False,
                "maximum_absolute_difference": 0.001,
                "tolerance": 0.01, "tolerance_basis": "fixture basis",
                "prespecified_max_tolerance": 0.01,
                "embedding_scale": 1.0,
                "embedding_scale_basis": "measured_embedding_norm",
                "any_replicate_flip_rate": 0.03, "replicates": 2,
                "perturbation": "gene_dropout_resampling",
                "perturbation_magnitude": 0.1,
                "prespecified_max_flip_rate": 0.05}
        report = self.cohort(rate_only)
        stability = gate(report, "stability")
        self.assertEqual(stability["result"], "UNKNOWN")
        self.assertTrue(any(
            "label_flip_cells" in item
            for item in stability["missing_information"]))

        def tiny_magnitude(reference, candidate):
            rate_only(reference, candidate)
            candidate["stability"].update(
                label_flip_cells=0, any_replicate_flip_rate=0.0,
                perturbation_magnitude=0.001)
        report = self.cohort(tiny_magnitude)
        self.assertEqual(gate(report, "stability")["result"], "UNKNOWN")

    def test_stability_tolerance_scale_probe(self):
        def mutate(reference, candidate):
            candidate["stability"] = {
                "exact_equal": False,
                "maximum_absolute_difference": 999,
                "tolerance": 1000, "tolerance_basis": "because",
                "prespecified_max_tolerance": 1000,
                "embedding_scale": 1000,
                "label_flip_cells": 0, "replicates": 2,
                "perturbation": "gene_dropout_resampling",
                "perturbation_magnitude": 0.1,
                "prespecified_max_flip_rate": 0.01,
                "median_cosine": 0.99, "minimum_cosine": 0.99,
                "cosine_threshold": 0.9}
        report = self.cohort(mutate)
        self.assertEqual(gate(report, "stability")["result"], "UNKNOWN")

    # Finding 9. Joint budget and prevalence boundaries.

    def test_joint_stack_just_under_old_trigger_does_not_pass(self):
        def mutate(reference, candidate):
            for manifest in (reference, candidate):
                manifest["truncation"]["sequence_limit"] = 50
            candidate["genes"].update(
                marker_coverage_fraction=0.83,
                marker_coverage_numerator=83,
                marker_coverage_denominator=100,
                marker_universe_size=1000,
                expressed_coverage_fraction=0.83,
                expressed_coverage_numerator=83,
                expressed_coverage_denominator=100,
                expressed_universe_size=100,
                unresolved_mappings=["U1", "U2", "U3"])
            candidate["truncation"].update(
                truncated_cells=50, excess_genes_median=10,
                excess_genes_p95=10,
                truncated_counts_by_label={"A": 25, "B": 25},
                truncated_counts_by_donor={"d11": 50},
                truncated_counts_by_batch={"b3": 50},
                count_mass_lost_fraction=0.05,
                count_mass_lost_numerator=100000,
                count_mass_lost_denominator=2000000,
                marker_genes_lost_fraction=0.039,
                marker_genes_lost_numerator=39,
                marker_genes_lost_denominator=1000)
            candidate["stability"] = {
                "exact_equal": False,
                "maximum_absolute_difference": 0.001,
                "tolerance": 0.01, "tolerance_basis": "fixture basis",
                "prespecified_max_tolerance": 0.01,
                "embedding_scale": 1.0,
                "embedding_scale_basis": "measured_embedding_norm",
                "label_flip_cells": 30, "replicates": 2,
                "perturbation": "gene_dropout_resampling",
                "perturbation_magnitude": 0.1,
                "prespecified_max_flip_rate": 0.05,
                "flip_counts_by_label": {"A": 15, "B": 15},
                "flip_counts_by_donor": {"d11": 30},
                "flip_counts_by_batch": {"b3": 30}}
            candidate["labels"]["rejection"].update(
                coverage_fraction=0.83, coverage_numerator=830,
                coverage_denominator=1000,
                accepted_error_rate=25 / 830,
                accepted_error_numerator=25,
                accepted_error_denominator=830,
                accepted_counts_by_label={"A": 415, "B": 415},
                accepted_error_counts_by_label={"A": 13, "B": 12},
                accepted_error_counts_by_donor={"d11": 25},
                accepted_counts_by_donor={
                    f"d{i}": 83 for i in range(11, 21)},
                accepted_error_counts_by_batch={"b3": 25},
                accepted_counts_by_batch={"b3": 415, "b4": 415},
                prespecified_min_coverage_fraction=0.8)
        report = self.cohort(mutate)
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertTrue(any(
            "Joint harm budget" in warning
            for warning in report["warnings"]))

    def test_prevalence_relative_collapse_is_unknown(self):
        def mutate(reference, candidate):
            for manifest, batches, counts in (
                    (reference, ("b1", "b2"), {"A": 800, "C": 200}),
                    (candidate, ("b3", "b4"), {"A": 990, "C": 10})):
                manifest["labels"].update(
                    vocabulary=["A", "C"],
                    definitions={"A": "fixture A", "C": "fixture C"},
                    ontology_ids={"A": "CL:0000001",
                                  "C": "CL:0000003"})
                manifest["model"]["label_vocabulary"] = ["A", "C"]
                set_label_counts(manifest, counts, batches)
            reference["labels"]["rejection"].update(
                accepted_counts_by_label={"A": 760, "C": 190},
                accepted_error_counts_by_label={"A": 5, "C": 4})
            candidate["labels"]["rejection"].update(
                accepted_counts_by_label={"A": 940, "C": 10},
                accepted_error_counts_by_label={"A": 9, "C": 0})
        report = self.cohort(mutate)
        label = gate(report, "label_compatibility")
        self.assertEqual(label["result"], "UNKNOWN")
        self.assertAlmostEqual(
            label["details"]["prevalence_total_variation_distance"],
            0.19, places=6)


if __name__ == "__main__":
    unittest.main()
