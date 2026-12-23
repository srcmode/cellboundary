import copy
import unittest

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule


def saturated_report():
    labels, candidate, baseline, donors, cells = [], [], [], [], []
    for donor in range(10):
        for index in range(1000):
            label = index % 2
            labels.append(label)
            donors.append(f"donor-{donor}")
            cells.append(f"cell-{donor}-{index}")
            row = [1e-6, 1e-6]
            row[label] = 1.0
            candidate.append(row)
            base = [0.01, 0.01]
            base[label] = 0.99
            if index == 0:
                base = [0.99, 0.01] if label == 0 else [0.01, 0.99]
            baseline.append(base)
    candidate[0] = [1e-6, 1.0]
    return evaluate_performance_evidence(
        candidate, baseline, labels, donors, ["a", "b"],
        rule(maximum_confidence_exact_1_error_rate=0.1),
        ["fixture"], cell_ids=cells,
    )


class SaturatedPassTests(unittest.TestCase):
    def test_genuine_saturated_pass_validates(self):
        report = saturated_report()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(
            report["metrics"]["candidate"]["confidence_exact_1_errors"], 1)
        self.assertEqual(
            report["metrics"]["candidate"]["zero_true_probability_cells"], 0)
        self.assertEqual(validate_report(copy.deepcopy(report)), [])

    def test_rule_evidence_ref_cap_binds(self):
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                [[0.9, 0.1]] * 200, [[0.8, 0.2]] * 200,
                [0] * 200, [f"donor-{i // 20}" for i in range(200)],
                ["a", "b"],
                rule(evidence_refs=[f"ref-{i}" for i in range(50000)]),
                ["fixture"],
                cell_ids=[f"cell-{i}" for i in range(200)],
            )

    def test_report_evidence_ref_cap_validates(self):
        report = saturated_report()
        report["evidence_refs"] = [f"ref-{i:05d}" for i in range(10001)]
        errors = validate_report(report)
        self.assertTrue(
            any("evidence_refs exceeds" in error for error in errors), errors)


if __name__ == "__main__":
    unittest.main()
