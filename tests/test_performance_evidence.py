import unittest

from cellboundary.performance_evidence import evaluate_performance_evidence


def rule(**changes):
    value = {
        "material_accuracy_margin": 0.01,
        "maximum_top_label_ece_equal_width_10": 0.1,
        "maximum_classwise_ece_equal_width_10_macro": 0.1,
        "maximum_log_loss_ratio_vs_baseline": 1.1,
        "maximum_brier_ratio_vs_baseline": 1.1,
        "maximum_confidence_exact_1_error_rate": 0.0,
        "maximum_top_label_ece_equal_count_10": 0.1,
        "maximum_classwise_ece_per_class": 0.1,
        "maximum_donor_top_label_ece_q90": 0.1,
        "maximum_donor_top_label_ece": 0.1,
        "maximum_confidence_at_least_0_999_error_rate": 0.1,
        "minimum_balanced_accuracy": 0.5,
        "minimum_per_class_recall": 0.5,
        "minimum_class_support": 20,
        "rule_recorded_before_results": True,
        "candidate_id": "fixture candidate",
        "candidate_kind": "fixture model",
        "candidate_checkpoint_sha256": "0" * 64,
        "baseline_id": "fixture baseline",
        "baseline_kind": "simple model",
        "baseline_fairness_basis": "identical rows and labels",
        "evaluation_design": "donor grouped fixture",
        "calibration_state": "raw probabilities",
        "claim_scope": "fixture only",
        "candidate_fit_excludes_evaluation_donor": True,
        "baseline_fit_excludes_evaluation_donor": True,
        "calibration_fit_excludes_evaluation_donor": True,
        "comparison_family_size": 1,
        "multiplicity_rule": "single candidate",
        "evidence_refs": ["fixture rule"],
    }
    value.update(changes)
    return value


class PerformanceEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{index // 20}" for index in range(200)]
        self.cell_ids = [f"cell-{index}" for index in range(200)]
        self.classes = ["a", "b"]
        self.good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in self.labels]
        self.baseline = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in self.labels]

    def evaluate(self, candidate=None, baseline=None, decision_rule=None):
        return evaluate_performance_evidence(
            self.good if candidate is None else candidate,
            self.baseline if baseline is None else baseline,
            self.labels,
            self.donors,
            self.classes,
            rule() if decision_rule is None else decision_rule,
            ["fixture probabilities"],
            cell_ids=self.cell_ids,
        )

    def test_pass_requires_recorded_rule_and_meets_it(self):
        report = self.evaluate()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual([gate["result"] for gate in report["gates"]], ["PASS", "PASS"])

    def test_missing_baseline_is_unknown(self):
        report = evaluate_performance_evidence(
            self.good, None, self.labels, self.donors, self.classes, rule(), cell_ids=self.cell_ids
        )
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertIn("baseline_probabilities", report["missing_information"])

    def test_post_hoc_rule_blocks_pass(self):
        report = self.evaluate(decision_rule=rule(rule_recorded_before_results=False))
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertTrue(all(gate["result"] == "UNKNOWN" for gate in report["gates"]))

    def test_missing_calibration_tolerance_blocks_pass(self):
        incomplete = rule()
        del incomplete["maximum_top_label_ece_equal_width_10"]
        report = self.evaluate(decision_rule=incomplete)
        self.assertEqual(report["gates"][0]["result"], "PASS")
        self.assertEqual(report["gates"][1]["result"], "UNKNOWN")

    def test_materially_worse_candidate_fails_baseline(self):
        bad = [[0.1, 0.9] if label == 0 else [0.9, 0.1] for label in self.labels]
        report = self.evaluate(candidate=bad)
        self.assertEqual(report["gates"][0]["result"], "FAIL")
        self.assertEqual(report["overall_disposition"], "FAIL")

    def test_calibration_tolerance_failure_fails(self):
        report = self.evaluate(
            decision_rule=rule(maximum_top_label_ece_equal_width_10=0.01)
        )
        self.assertEqual(report["gates"][1]["result"], "FAIL")

    def test_brier_definitions_are_both_named(self):
        metrics = self.evaluate()["metrics"]["candidate"]
        self.assertAlmostEqual(
            metrics["brier_mean_sum_over_classes"],
            2 * metrics["brier_mean_average_over_classes"],
        )
        self.assertIn("brier_mean_sum_over_classes", self.evaluate()["metrics"]["definitions"])

    def test_invalid_probabilities_rejected(self):
        with self.assertRaises(ValueError):
            self.evaluate(candidate=[[0.9, 0.2]] * 200)
        with self.assertRaises(ValueError):
            self.evaluate(candidate=[[float("nan"), 1.0]] * 200)

    def test_shape_mismatch_rejected(self):
        with self.assertRaises(ValueError):
            self.evaluate(baseline=self.baseline[:-1])

    def test_donor_identity_required(self):
        report = evaluate_performance_evidence(
            self.good, self.baseline, self.labels, None, self.classes, rule(), cell_ids=self.cell_ids
        )
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertIn("donor_ids", report["missing_information"])

    def test_exact_saturation_errors_are_counted(self):
        saturated = [[1.0, 0.0] if index % 2 == 0 else [1.0, 0.0] for index in range(200)]
        report = self.evaluate(candidate=saturated)
        metrics = report["metrics"]["candidate"]
        self.assertEqual(metrics["confidence_exact_1_cells"], 200)
        self.assertEqual(metrics["confidence_exact_1_errors"], 100)
        self.assertEqual(report["gates"][1]["result"], "FAIL")

    def test_zero_true_probability_blocks_log_loss_pass(self):
        candidate = [[1.0, 0.0] if label == 0 else [0.1, 0.9] for label in self.labels]
        candidate[1] = [1.0, 0.0]
        report = self.evaluate(candidate=candidate)
        self.assertIsNone(report["metrics"]["candidate"]["log_loss_natural"])
        self.assertEqual(report["gates"][1]["result"], "FAIL")


    def test_missing_baseline_context_blocks_pass(self):
        incomplete = rule()
        del incomplete["baseline_fairness_basis"]
        report = self.evaluate(decision_rule=incomplete)
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertIn("decision_rule.baseline_fairness_basis", report["missing_information"])

    def test_absurd_tolerances_rejected(self):
        with self.assertRaises(ValueError):
            self.evaluate(decision_rule=rule(material_accuracy_margin=10))
        with self.assertRaises(ValueError):
            self.evaluate(decision_rule=rule(maximum_log_loss_ratio_vs_baseline=1000000000))

    def test_two_donors_cannot_pass(self):
        report = evaluate_performance_evidence(
            [[0.9, 0.1], [0.1, 0.9]],
            [[0.8, 0.2], [0.2, 0.8]],
            [0, 1],
            ["donor-a", "donor-b"],
            self.classes,
            rule(),
            cell_ids=["cell-a", "cell-b"],
        )
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["gates"][0]["result"], "UNKNOWN")

    def test_missing_cell_ids_blocks_pass(self):
        report = evaluate_performance_evidence(
            self.good, self.baseline, self.labels, self.donors, self.classes, rule()
        )
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertIn("cell_ids", report["missing_information"])

    def test_report_echoes_rule_and_input_identity(self):
        report = self.evaluate()
        self.assertEqual(report["decision_rule"]["baseline_id"], "fixture baseline")
        self.assertEqual(report["input_identity"]["cells"], 200)
        self.assertEqual(len(report["input_identity"]["cell_ids_sha256"]), 64)

    def test_perfect_baseline_positive_candidate_fails_ratio(self):
        perfect = [[1.0, 0.0] if label == 0 else [0.0, 1.0] for label in self.labels]
        report = self.evaluate(baseline=perfect)
        self.assertEqual(report["gates"][1]["result"], "FAIL")

    def test_both_perfect_ratio_passes_absolute_floor(self):
        perfect = [[1.0, 0.0] if label == 0 else [0.0, 1.0] for label in self.labels]
        report = self.evaluate(candidate=perfect, baseline=perfect)
        self.assertEqual(report["gates"][1]["result"], "PASS")

    def test_zero_support_class_blocks_calibration_pass(self):
        candidate = [[0.89, 0.1, 0.01] if label == 0 else [0.1, 0.89, 0.01] for label in self.labels]
        baseline = [[0.79, 0.2, 0.01] if label == 0 else [0.2, 0.79, 0.01] for label in self.labels]
        report = evaluate_performance_evidence(
            candidate, baseline, self.labels, self.donors, ["a", "b", "unused"], rule(), cell_ids=self.cell_ids
        )
        self.assertNotEqual(report["gates"][1]["result"], "PASS")

    def test_post_hoc_material_failure_still_fails_descriptively(self):
        bad = [[0.1, 0.9] if label == 0 else [0.9, 0.1] for label in self.labels]
        report = self.evaluate(candidate=bad, decision_rule=rule(rule_recorded_before_results=False))
        self.assertEqual(report["gates"][0]["result"], "FAIL")

    def test_family_size_blocks_unadjusted_pass(self):
        report = self.evaluate(decision_rule=rule(comparison_family_size=2, multiplicity_rule="Holm external"))
        self.assertEqual(report["overall_disposition"], "UNKNOWN")

    def test_split_exposure_fails(self):
        report = self.evaluate(decision_rule=rule(calibration_fit_excludes_evaluation_donor=False))
        self.assertEqual(report["gates"][1]["result"], "FAIL")


if __name__ == "__main__":
    unittest.main()
