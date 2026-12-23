import copy
import math
import unittest

from cellboundary.performance_evidence import (
    _distribution,
    _expected_gates,
    _subgroup_loss_bounds,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


def multiclass_report():
    labels, candidate, baseline, donors, cells = [], [], [], [], []
    index = 0
    for donor in range(10):
        for position in range(20):
            label = position % 10
            labels.append(label)
            donors.append(f"donor-{donor}")
            cells.append(f"cell-{index}")
            index += 1
            row = [0.0] * 10
            if position < 10:
                row = [0.1 / 9] * 10
                row[label] = 0.9
            else:
                correct = label in (0, 5)
                predicted = label if correct else (label + 1) % 10
                row[predicted] = 0.2
                if not correct:
                    row[label] = 0.05
                rest = [c for c in range(10) if c != predicted and c != label]
                remaining = 1.0 - sum(row)
                for c in rest:
                    row[c] = remaining / len(rest)
            candidate.append(row)
            base_row = [0.25 / 9] * 10
            base_row[label] = 0.75
            baseline.append(base_row)
    return evaluate_performance_evidence(
        candidate, baseline, labels, donors,
        [f"c{i}" for i in range(10)],
        rule(minimum_per_class_recall=0.1, minimum_balanced_accuracy=0.1,
             minimum_class_support=5),
        ["fixture"], cell_ids=cells,
    )


def regate(report):
    report["gates"] = _expected_gates(
        report["metrics"]["candidate"], report["metrics"]["baseline"],
        report["metrics"]["paired_baseline_comparison"],
        report["decision_rule"], [], True, 10,
    )
    results = [gate["result"] for gate in report["gates"]]
    report["overall_disposition"] = (
        "FAIL" if "FAIL" in results else
        "UNKNOWN" if "UNKNOWN" in results else "PASS"
    )
    return rehash(report)


class ConfidenceBoundsTests(unittest.TestCase):
    def test_low_confidence_error_bounds_use_predicted_maximum(self):
        log_floor, _, brier_floor, _ = _subgroup_loss_bounds(
            [(100, 0.2, 0.0, 0.2, 0.2)], 10)
        self.assertAlmostEqual(log_floor, -math.log(0.2))
        self.assertGreaterEqual(brier_floor, 0.68)
        _, log_ceiling, _, _ = _subgroup_loss_bounds(
            [(100, 0.11, 0.0, 0.11, 0.11)], 10)
        self.assertIsNotNone(log_ceiling)
        self.assertAlmostEqual(log_ceiling, -math.log(0.01))

    def test_candidate_deflation_below_low_confidence_floor_rejected(self):
        report = multiclass_report()
        self.assertEqual(validate_report(report), [])
        candidate = report["metrics"]["candidate"]
        candidate["log_loss_natural"] = 0.35
        candidate["per_donor_log_loss"] = {
            key: 0.35 for key in candidate["per_donor_log_loss"]}
        candidate["donor_log_loss_distribution"] = _distribution([0.35] * 10)
        candidate["brier_mean_sum_over_classes"] = 0.20
        candidate["brier_mean_average_over_classes"] = 0.02
        errors = validate_report(regate(report))
        self.assertTrue(any("bound" in error for error in errors), errors)

    def test_integer_serialization_class_named_like_integer_field(self):
        labels = [0, 1] * 100
        donors = [f"donor-{i // 20}" for i in range(200)]
        cells = [f"cell-{i}" for i in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        for classes in (["cells", "b"], ["n", "b"], ["support", "b"],
                        ["x_errors", "b"]):
            report = evaluate_performance_evidence(
                good, base, labels, donors, classes, rule(),
                ["fixture"], cell_ids=cells)

            def convert(value):
                if isinstance(value, dict):
                    return {k: convert(v) for k, v in value.items()}
                if isinstance(value, list):
                    return [convert(v) for v in value]
                if isinstance(value, float) and value.is_integer():
                    return int(value)
                return value

            self.assertEqual(validate_report(convert(copy.deepcopy(report))), [])

    def test_distinctness_does_not_mask_material_or_split_fail(self):
        labels = [0, 1] * 100
        donors = [f"donor-{i // 20}" for i in range(200)]
        cells = [f"cell-{i}" for i in range(200)]
        candidate = [[0.49999, 0.50001] if label == 0
                     else [0.50001, 0.49999] for label in labels]
        baseline = [[0.50001, 0.49999] if label == 0
                    else [0.49999, 0.50001] for label in labels]
        report = evaluate_performance_evidence(
            candidate, baseline, labels, donors, ["a", "b"], rule(),
            ["fixture"], cell_ids=cells)
        self.assertEqual(report["gates"][0]["result"], "FAIL")
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        report = evaluate_performance_evidence(
            good, good, labels, donors, ["a", "b"],
            rule(candidate_fit_excludes_evaluation_donor=False),
            ["fixture"], cell_ids=cells)
        self.assertEqual(report["gates"][0]["result"], "FAIL")

    def test_deep_report_returns_error_not_crash(self):
        deep = []
        current = deep
        for _ in range(5000):
            nxt = []
            current.append(nxt)
            current = nxt
        self.assertTrue(validate_report({"x": deep}))

    def test_oversized_generator_rejected_at_cap(self):
        def rows():
            for _ in range(600000):
                yield [0.9, 0.1]

        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                rows(), None, None, None, None, None, ["fixture"])


if __name__ == "__main__":
    unittest.main()
