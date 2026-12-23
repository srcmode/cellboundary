import copy
import unittest

from cellboundary.performance_evidence import (
    _distribution,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


def rows(labels, confidence, correct):
    result = []
    for label, is_correct in zip(labels, correct):
        predicted = label if is_correct else 1 - label
        row = [1.0 - confidence, 1.0 - confidence]
        row[predicted] = confidence
        result.append(row)
    return result


class BaselineInflationTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{index // 20}" for index in range(200)]
        self.cells = [f"cell-{index}" for index in range(200)]
        self.good = rows(self.labels, 0.9, [True] * 200)
        self.base = rows(self.labels, 0.8, [True] * 200)
        self.report = evaluate_performance_evidence(
            self.good, self.base, self.labels, self.donors, ["a", "b"],
            rule(), ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(validate_report(self.report), [])

    def evaluate(self, candidate, baseline, decision_rule=None):
        return evaluate_performance_evidence(
            candidate, baseline, self.labels, self.donors, ["a", "b"],
            rule() if decision_rule is None else decision_rule,
            ["fixture probabilities"], cell_ids=self.cells,
        )

    def test_baseline_inflation_beside_errors_rejected(self):
        correct = [index % 20 != 0 for index in range(200)]
        report = self.evaluate(
            rows(self.labels, 0.999, correct),
            rows(self.labels, 0.8, correct),
            rule(maximum_brier_ratio_vs_baseline=0.7),
        )
        baseline = report["metrics"]["baseline"]
        baseline["log_loss_natural"] = 5.0
        baseline["per_donor_log_loss"] = {
            key: 5.0 for key in baseline["per_donor_log_loss"]
        }
        baseline["donor_log_loss_distribution"] = _distribution([5.0] * 10)
        baseline["brier_mean_sum_over_classes"] = 0.16
        baseline["brier_mean_average_over_classes"] = 0.08
        errors = validate_report(rehash(report))
        self.assertTrue(any("above" in error and "bound" in error for error in errors), errors)

    def test_candidate_deflation_below_equal_count_floor_rejected(self):
        candidate = rows(
            self.labels, 0.95, [index % 20 != 0 for index in range(200)]
        )
        for index in range(0, 200, 20):
            label = self.labels[index]
            candidate[index] = [0.989, 0.011] if label == 1 else [0.011, 0.989]
        correct = [index % 20 != 0 for index in range(200)]
        report = self.evaluate(candidate, rows(self.labels, 0.9, correct))
        metrics = report["metrics"]["candidate"]
        metrics["log_loss_natural"] = 0.17
        metrics["per_donor_log_loss"] = {
            key: 0.17 for key in metrics["per_donor_log_loss"]
        }
        metrics["donor_log_loss_distribution"] = _distribution([0.17] * 10)
        metrics["brier_mean_sum_over_classes"] = 0.09
        metrics["brier_mean_average_over_classes"] = 0.045
        errors = validate_report(rehash(report))
        self.assertTrue(
            any("equal count group forced bound" in error for error in errors),
            errors,
        )

    def test_fabricated_classwise_bins_rejected(self):
        report = copy.deepcopy(self.report)
        candidate = report["metrics"]["candidate"]
        for class_name in ("a", "b"):
            bins = candidate["classwise_calibration_bins_equal_width_10"][class_name]
            for bin_value in bins:
                bin_value.update(
                    n=0, mean_probability=None,
                    observed_frequency=None, absolute_gap=None,
                )
            bins[0].update(
                n=100, mean_probability=0.05,
                observed_frequency=0.0, absolute_gap=0.05,
            )
            bins[9].update(
                n=100, mean_probability=0.95,
                observed_frequency=1.0, absolute_gap=0.05,
            )
            candidate["classwise_calibration"][class_name]["ece"] = 0.05
        candidate["classwise_ece_equal_width_10_macro"] = 0.05
        errors = validate_report(rehash(report))
        self.assertIn("classwise high bins contradict top label bins", errors)

    def test_exact_errors_force_zero_true_cells(self):
        candidate = []
        for index, label in enumerate(self.labels):
            if index < 10:
                candidate.append([0.0, 1.0] if label == 0 else [1.0, 0.0])
            elif index < 110:
                candidate.append([0.999, 0.001] if label == 0 else [0.001, 0.999])
            else:
                candidate.append([0.95, 0.05] if label == 0 else [0.05, 0.95])
        report = self.evaluate(candidate, self.base)
        metrics = report["metrics"]["candidate"]
        metrics["confidence_exact_1_errors"] = 1
        metrics["zero_true_probability_cells"] = 0
        metrics["log_loss_natural"] = 0.368
        metrics["per_donor_log_loss"] = {
            key: 0.368 for key in metrics["per_donor_log_loss"]
        }
        metrics["donor_log_loss_distribution"] = _distribution([0.368] * 10)
        errors = validate_report(rehash(report))
        # Exact saturation errors no longer force zero
        # true probability, because row sum tolerance allows true
        # probability up to 1e-6. The fabricated finite log loss is
        # still rejected by the subgroup log loss floors.
        self.assertTrue(
            any("log loss below" in error for error in errors), errors
        )

    def test_band_error_allocation_rejected_by_segment_ceiling(self):
        candidate = []
        for index, label in enumerate(self.labels):
            if index < 105:
                confidence = 0.98 + index * 0.00005
                row = [1.0 - confidence, 1.0 - confidence]
                row[label] = confidence
            else:
                correct = index >= 115
                predicted = label if correct else 1 - label
                row = [0.005, 0.005]
                row[predicted] = 0.995
            candidate.append(row)
        report = self.evaluate(candidate, self.base)
        metrics = report["metrics"]["candidate"]
        metrics["confidence_at_least_0_99_errors"] = 5
        metrics["confidence_at_least_0_99_error_rate"] = 5 / 95
        errors = validate_report(rehash(report))
        self.assertTrue(
            any("band equal count intersection forced bound" in error for error in errors),
            errors,
        )

    def test_per_donor_distinctness_shape_rejected(self):
        report = copy.deepcopy(self.report)
        paired = report["metrics"]["paired_baseline_comparison"]
        keys = sorted(paired["per_donor_mean_absolute_probability_difference"])
        paired["per_donor_mean_absolute_probability_difference"] = {
            key: 0.0 if index < 5 else 0.2 for index, key in enumerate(keys)
        }
        errors = validate_report(rehash(report))
        self.assertIn(
            "per donor distinctness contradicts donor mean confidence difference",
            errors,
        )

    def test_per_donor_log_loss_floor_rejected(self):
        report = copy.deepcopy(self.report)
        candidate = report["metrics"]["candidate"]
        pooled = candidate["log_loss_natural"]
        keys = sorted(candidate["per_donor_log_loss"])
        values = [0.0] * 5 + [2.0 * pooled] * 5
        candidate["per_donor_log_loss"] = dict(zip(keys, values))
        candidate["donor_log_loss_distribution"] = _distribution(values)
        errors = validate_report(rehash(report))
        self.assertIn("per donor log loss below donor bin forced bound", errors)

    def test_row_sum_tolerance_genuine_report_validates(self):
        candidate = [
            [0.9, 0.099999] if label == 0 else [0.099999, 0.9]
            for label in self.labels
        ]
        report = self.evaluate(candidate, self.base)
        self.assertEqual(validate_report(report), [])

    def test_single_class_rejected_by_engine(self):
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                [[1.0]] * 200, [[1.0]] * 200, [0] * 200,
                self.donors, ["a"], rule(),
                ["fixture probabilities"], cell_ids=self.cells,
            )

    def test_integer_serialization_genuine_report_validates(self):
        def convert(value):
            if isinstance(value, dict):
                return {key: convert(item) for key, item in value.items()}
            if isinstance(value, list):
                return [convert(item) for item in value]
            if isinstance(value, float) and value.is_integer():
                return int(value)
            return value

        self.assertEqual(validate_report(convert(copy.deepcopy(self.report))), [])


if __name__ == "__main__":
    unittest.main()
