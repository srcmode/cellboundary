import copy
import math
import unittest

from cellboundary.performance_evidence import (
    _distribution,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


class SelfComparisonTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{index // 20}" for index in range(200)]
        self.cells = [f"cell-{index}" for index in range(200)]
        self.good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in self.labels]
        self.base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in self.labels]
        self.report = evaluate_performance_evidence(
            self.good, self.base, self.labels, self.donors, ["a", "b"], rule(),
            ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(self.report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(self.report), [])

    def test_distinctness_mutation_alone_rejected(self):
        report = copy.deepcopy(self.report)
        paired = report["metrics"]["paired_baseline_comparison"]
        paired["candidate_baseline_mean_absolute_probability_difference"] = 0.9
        report["gates"][0]["details"] = copy.deepcopy(paired)
        self.assertTrue(validate_report(rehash(report)))

    def test_self_comparison_genuine_report_validates(self):
        report = evaluate_performance_evidence(
            self.good, self.good, self.labels, self.donors, ["a", "b"], rule(),
            ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(report["gates"][0]["result"], "UNKNOWN")
        self.assertEqual(validate_report(report), [])

    def test_baseline_log_loss_inflation_rejected(self):
        report = copy.deepcopy(self.report)
        baseline = report["metrics"]["baseline"]
        baseline["log_loss_natural"] = 5.0
        baseline["per_donor_log_loss"] = {
            key: 5.0 for key in baseline["per_donor_log_loss"]
        }
        baseline["donor_log_loss_distribution"] = _distribution([5.0] * 10)
        report["gates"][1]["details"]["baseline_log_loss_natural"] = 5.0
        self.assertTrue(validate_report(rehash(report)))

    def test_baseline_brier_inflation_rejected(self):
        report = copy.deepcopy(self.report)
        baseline = report["metrics"]["baseline"]
        baseline["brier_mean_sum_over_classes"] = 1.9
        baseline["brier_mean_average_over_classes"] = 0.95
        report["gates"][1]["details"]["baseline_brier_mean_sum_over_classes"] = 1.9
        self.assertTrue(validate_report(rehash(report)))

    def test_per_donor_log_loss_shape_rejected(self):
        report = copy.deepcopy(self.report)
        candidate = report["metrics"]["candidate"]
        keys = sorted(candidate["per_donor_log_loss"])
        values = [0.0] * 5 + [2.0 * -math.log(0.9)] * 5
        candidate["per_donor_log_loss"] = dict(zip(keys, values))
        candidate["donor_log_loss_distribution"] = _distribution(values)
        self.assertTrue(validate_report(rehash(report)))

    def test_bootstrap_interval_mutation_rejected_any_disposition(self):
        report = copy.deepcopy(self.report)
        paired = report["metrics"]["paired_baseline_comparison"]
        paired["donor_bootstrap_95ci"] = [-0.05, 0.02]
        report["gates"][0]["details"] = copy.deepcopy(paired)
        self.assertTrue(validate_report(rehash(report)))

    def test_bootstrap_mc_se_mutation_rejected(self):
        report = copy.deepcopy(self.report)
        paired = report["metrics"]["paired_baseline_comparison"]
        paired["bootstrap_lower_bound_mc_se_batch_estimate"] = 0.01
        report["gates"][0]["details"] = copy.deepcopy(paired)
        self.assertTrue(validate_report(rehash(report)))

    def test_zero_support_class_genuine_report_validates(self):
        candidate = [[0.8, 0.1, 0.1] if label == 0 else [0.1, 0.8, 0.1]
                     for label in self.labels]
        baseline = [[0.7, 0.2, 0.1] if label == 0 else [0.2, 0.7, 0.1]
                    for label in self.labels]
        report = evaluate_performance_evidence(
            candidate, baseline, self.labels, self.donors,
            ["a", "b", "c"], rule(),
            ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(validate_report(report), [])

    def test_boundary_confidence_genuine_reports_validate(self):
        for confidence, correct_per_donor in ((0.8, 5), (0.9, 5), (0.9, 14)):
            labels = []
            candidate = []
            baseline = []
            donors = []
            cells = []
            index = 0
            for donor in range(10):
                for row in range(20):
                    label = row % 2
                    correct = row < correct_per_donor
                    predicted = label if correct else 1 - label
                    probs = [1.0 - confidence, 1.0 - confidence]
                    probs[predicted] = confidence
                    labels.append(label)
                    candidate.append(probs)
                    baseline.append([0.6, 0.4] if label == 0 else [0.4, 0.6])
                    donors.append(f"donor-{donor}")
                    cells.append(f"cell-{index}")
                    index += 1
            report = evaluate_performance_evidence(
                candidate, baseline, labels, donors, ["a", "b"], rule(),
                ["fixture probabilities"], cell_ids=cells,
            )
            self.assertEqual(
                validate_report(report), [],
                f"confidence {confidence} correct {correct_per_donor}",
            )


if __name__ == "__main__":
    unittest.main()
