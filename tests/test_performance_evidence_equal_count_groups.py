import copy
import unittest

from cellboundary.performance_evidence import (
    _fold_identifier,
    _subgroup_loss_bounds,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash
from tests.test_performance_evidence_confidence_bounds import regate


def binary_report(candidate_confidence_rows, classes=("a", "b")):
    labels, candidate, baseline, donors, cells = [], [], [], [], []
    index = 0
    for confidence, accuracy in candidate_confidence_rows:
        for position in range(100):
            label = position % 2
            correct = position < round(accuracy * 100)
            predicted = label if correct else 1 - label
            row = [1.0 - confidence, 1.0 - confidence]
            row[predicted] = confidence
            labels.append(label)
            candidate.append(row)
            base = [0.2, 0.2]
            base[label] = 0.8
            baseline.append(base)
            donors.append(f"donor-{index // 20}")
            cells.append(f"cell-{index}")
            index += 1
    return evaluate_performance_evidence(
        candidate, baseline, labels, donors, list(classes),
        rule(maximum_top_label_ece_equal_count_10=0.01,
             maximum_top_label_ece_equal_width_10=0.01,
             maximum_classwise_ece_equal_width_10_macro=0.1,
             maximum_classwise_ece_per_class=0.1,
             maximum_donor_top_label_ece_q90=0.1,
             maximum_donor_top_label_ece=0.1,
             minimum_per_class_recall=0.1,
             minimum_balanced_accuracy=0.1),
        ["fixture"], cell_ids=cells,
    )


class EqualCountGroupsTests(unittest.TestCase):
    def test_merged_equal_count_group_rejected(self):
        report = binary_report([(0.81, 1.0), (0.89, 0.7)])
        self.assertEqual(report["overall_disposition"], "FAIL")
        self.assertEqual(validate_report(report), [])
        candidate = report["metrics"]["candidate"]
        candidate["calibration_groups_equal_count_10"] = [{
            "group": 0, "n": 200, "mean_confidence": 0.85,
            "accuracy": 0.85, "absolute_gap": 0.0,
            "minimum_confidence": 0.81, "maximum_confidence": 0.89,
        }]
        candidate["top_label_ece_equal_count_10"] = 0.0
        errors = validate_report(regate(report))
        self.assertTrue(
            any("equal count" in error for error in errors), errors)

    def test_split_tied_confidence_group_rejected(self):
        report = binary_report([(0.85, 0.85), (0.85, 0.85)])
        candidate = report["metrics"]["candidate"]
        candidate["calibration_groups_equal_count_10"] = [
            {"group": 0, "n": 100, "mean_confidence": 0.85,
             "accuracy": 1.0, "absolute_gap": 0.15,
             "minimum_confidence": 0.85, "maximum_confidence": 0.85},
            {"group": 1, "n": 100, "mean_confidence": 0.85,
             "accuracy": 0.7, "absolute_gap": 0.15,
             "minimum_confidence": 0.85, "maximum_confidence": 0.85},
        ]
        candidate["top_label_ece_equal_count_10"] = 0.15
        errors = validate_report(regate(report))
        self.assertTrue(
            any("equal count" in error for error in errors), errors)

    def test_improvement_ratio_below_one_binds(self):
        labels = [0, 1] * 100
        donors = [f"donor-{i // 20}" for i in range(200)]
        cells = [f"cell-{i}" for i in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        # Candidate Brier ratio is 0.5 and log ratio about 0.47.
        # A recorded 0.4 improvement ratio is missed and must fail.
        report = evaluate_performance_evidence(
            good, base, labels, donors, ["a", "b"],
            rule(maximum_brier_ratio_vs_baseline=0.4,
                 maximum_log_loss_ratio_vs_baseline=0.4),
            ["fixture"], cell_ids=cells)
        self.assertEqual(report["gates"][1]["result"], "FAIL")
        self.assertEqual(validate_report(report), [])
        # Fabricated PASS under the same rule is rejected.
        report = evaluate_performance_evidence(
            good, base, labels, donors, ["a", "b"], rule(),
            ["fixture"], cell_ids=cells)
        self.assertEqual(report["overall_disposition"], "PASS")
        report["decision_rule"]["maximum_brier_ratio_vs_baseline"] = 0.4
        errors = validate_report(rehash(report))
        self.assertTrue(any("ratio" in error for error in errors), errors)

    def test_structural_class_names_validate(self):
        labels = [0, 1] * 100
        donors = [f"donor-{i // 20}" for i in range(200)]
        cells = [f"cell-{i}" for i in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        for classes in (
            ["per_class_recall", "b"], ["per_donor_accuracy", "b"],
            ["per_donor_log_loss", "b"], ["per_donor_difference", "b"],
            ["per_donor_cells", "b"],
        ):
            report = evaluate_performance_evidence(
                good, base, labels, donors, classes, rule(),
                ["fixture"], cell_ids=cells)
            self.assertEqual(report["overall_disposition"], "PASS", classes)
            self.assertEqual(validate_report(copy.deepcopy(report)), [], classes)

            def convert(value):
                if isinstance(value, dict):
                    return {k: convert(v) for k, v in value.items()}
                if isinstance(value, list):
                    return [convert(v) for v in value]
                if isinstance(value, float) and value.is_integer():
                    return int(value)
                return value

            self.assertEqual(
                validate_report(convert(copy.deepcopy(report))), [], classes)

    def test_brier_ceiling_respects_confidence_cap(self):
        _, _, _, ceiling = _subgroup_loss_bounds(
            [(400, 0.45, 0.45, 0.45, 0.45)], 4)
        self.assertAlmostEqual(ceiling, 1.010, places=9)
        # Envelope over a range stays a valid ceiling.
        _, _, _, ranged = _subgroup_loss_bounds(
            [(400, 0.5, 1.0, 0.4, 0.6)], 4)
        self.assertGreaterEqual(ranged, 0.5)

    def test_entry_cap_fires_while_streaming(self):
        consumed = 0

        def rows():
            nonlocal consumed
            for _ in range(50000):
                consumed += 1
                yield [1.0 / 200] * 200

        with self.assertRaisesRegex(ValueError, "entry count"):
            evaluate_performance_evidence(
                rows(), None, None, None, None, None, ["fixture"])
        # Cap is 1000000 entries at width 200, so streaming stops
        # at row 5001 instead of consuming all 50000 rows.
        self.assertLessEqual(consumed, 5001)

    def test_cell_repeated_separators_collide(self):
        self.assertEqual(
            _fold_identifier("cell-1", "cell"),
            _fold_identifier("cell--1", "cell"))
        self.assertEqual(
            _fold_identifier("cell-1", "cell"),
            _fold_identifier("cell.-1", "cell"))
        self.assertNotEqual(
            _fold_identifier("cell-1-23", "cell"),
            _fold_identifier("cell-12-3", "cell"))


if __name__ == "__main__":
    unittest.main()
