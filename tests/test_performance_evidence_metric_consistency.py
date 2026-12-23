import copy
import unittest

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_fabricated_pass import recompute_run_id


class MetricConsistencyTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{i // 20}" for i in range(200)]
        self.cells = [f"cell-{i}" for i in range(200)]
        self.classes = ["a", "b"]
        self.good = [[0.9, 0.1] if y == 0 else [0.1, 0.9] for y in self.labels]
        self.base = [[0.8, 0.2] if y == 0 else [0.2, 0.8] for y in self.labels]

    def ev(self, cand=None, base=None, r=None, labels=None, donors=None,
           classes=None, cells=None, refs=("ref",)):
        return evaluate_performance_evidence(
            self.good if cand is None else cand,
            self.base if base is None else base,
            self.labels if labels is None else labels,
            self.donors if donors is None else donors,
            self.classes if classes is None else classes,
            rule() if r is None else r,
            refs,
            cell_ids=self.cells if cells is None else cells,
        )

    def test_genuine_pass_validates(self):
        rep = self.ev()
        self.assertEqual(rep["overall_disposition"], "PASS")
        self.assertEqual(validate_report(rep), [])

    def test_fabricated_interval_rejected(self):
        fake = copy.deepcopy(self.ev())
        fake["metrics"]["paired_baseline_comparison"][
            "donor_bootstrap_95ci"] = [0.5, 0.6]
        fake["gates"][0]["details"] = copy.deepcopy(
            fake["metrics"]["paired_baseline_comparison"])
        recompute_run_id(fake)
        self.assertTrue(any("bootstrap interval" in e
                            for e in validate_report(fake)))

    def test_impossible_metrics_rejected(self):
        fake = copy.deepcopy(self.ev())
        cand = fake["metrics"]["candidate"]
        cand["brier_mean_sum_over_classes"] = 99.0
        cand["brier_mean_average_over_classes"] = 49.5
        cand["accuracy_donor_mean"] = 0.0
        cand["balanced_accuracy"] = 0.9
        cand["per_class_recall"] = {"a": 0.5, "b": 0.5}
        recompute_run_id(fake)
        errors = validate_report(fake)
        self.assertTrue(any("brier" in e for e in errors), errors)
        self.assertTrue(any("balanced accuracy" in e for e in errors), errors)

    def test_cells_per_donor_floor_in_validator(self):
        fake = copy.deepcopy(self.ev())
        fake["input_identity"]["donors"] = 100
        recompute_run_id(fake)
        self.assertTrue(any("cells per donor" in e
                            for e in validate_report(fake)))

    def test_epsilon_baseline_unknown(self):
        base = [[row[0] - 1e-9, row[1] + 1e-9] for row in self.good]
        rep = self.ev(base=base)
        self.assertEqual(rep["gates"][0]["result"], "UNKNOWN")
        self.assertIn("distinct_baseline_probabilities",
                      rep["gates"][0]["missing_information"])

    def test_validator_malformed_returns_errors_not_crash(self):
        rep = self.ev()
        for path, value in (
            (("metrics", "candidate", "classwise_calibration"), []),
            (("metrics", "paired_baseline_comparison",
              "per_donor_difference"), []),
            (("metrics", "paired_baseline_comparison",
              "donor_bootstrap_95ci"), []),
            (("metrics", "candidate", "accuracy_pooled_cells"), 10 ** 400),
        ):
            fake = copy.deepcopy(rep)
            node = fake
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = value
            errors = validate_report(fake)  # must not raise
            self.assertTrue(errors, path)

    def test_donor_harm_nine_percent_blocked(self):
        labels, donors, cells, cand, base = [], [], [], [], []
        for d in range(100):
            for i in range(100):
                y = i % 2
                labels.append(y)
                donors.append(f"donor-{d}")
                cells.append(f"cell-{d}-{i}")
                # 9 donors candidate worse by 0.09, 91 better by 0.02.
                if d < 9:
                    cand_correct = i >= 9
                    base_correct = True
                else:
                    cand_correct = True
                    base_correct = i >= 2
                cand.append([0.9, 0.1] if (y == 0) == cand_correct
                            else [0.1, 0.9])
                base.append([0.8, 0.2] if (y == 0) == base_correct
                            else [0.2, 0.8])
        rep = evaluate_performance_evidence(
            cand, base, labels, donors, self.classes, rule(), ("ref",),
            cell_ids=cells)
        self.assertNotEqual(rep["gates"][0]["result"], "PASS")

    def test_weak_many_class_blocked(self):
        classes = [f"c{i}" for i in range(50)]
        labels, donors, cells, cand, base = [], [], [], [], []
        for d in range(10):
            for i in range(500):
                y = i % 50
                labels.append(y)
                donors.append(f"donor-{d}")
                cells.append(f"cell-{d}-{i}")
                # Candidate correct 20 percent at confidence 0.20.
                pred = y if i % 5 == 0 else (y + 1) % 50
                crow = [0.8 / 49] * 50
                crow[pred] = 0.2
                brow = [0.81 / 49] * 50
                brow[pred] = 0.19
                cand.append(crow)
                base.append(brow)
        rep = evaluate_performance_evidence(
            cand, base, labels, donors, classes,
            rule(minimum_balanced_accuracy=0.1,
                 minimum_per_class_recall=0.1,
                 minimum_class_support=10),
            ("ref",), cell_ids=cells)
        self.assertEqual(rep["gates"][1]["result"], "FAIL")

    def test_definitions_and_warnings_pinned(self):
        fake = copy.deepcopy(self.ev())
        fake["metrics"]["definitions"] = {
            k: "banana" for k in fake["metrics"]["definitions"]}
        recompute_run_id(fake)
        self.assertTrue(any("definitions" in e
                            for e in validate_report(fake)))
        fake = copy.deepcopy(self.ev())
        fake["warnings"] = ["All proved externally"]
        self.assertTrue(any("warnings" in e for e in validate_report(fake)))

    def test_gate_details_must_equal_metrics(self):
        fake = copy.deepcopy(self.ev())
        fake["gates"][0]["details"] = {"contradiction": "not checked"}
        recompute_run_id(fake)
        self.assertTrue(any("details" in e for e in validate_report(fake)))

    def test_donor_confusables_rejected(self):
        donors = []
        names = ["donor-1", "donor-l", "donor-I", "donor_1", "donor.1",
                 "donor1", "donor-01", "donor-001", "donor-o", "donor-0"]
        for name in names:
            donors.extend([name] * 20)
        with self.assertRaises(ValueError):
            self.ev(donors=donors)

    def test_probability_entry_cap(self):
        # 10001 rows x 100 classes exceeds 1000000 entries.
        classes = [f"c{i}" for i in range(100)]
        labels = [0] * 10001
        donors = [f"donor-{i % 20}" for i in range(10001)]
        cells = [f"cell-{i}" for i in range(10001)]
        row = [0.01] * 100
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                [row] * 10001, [row] * 10001, labels, donors, classes,
                rule(), ("ref",), cell_ids=cells)

    def test_long_identifier_rejected(self):
        with self.assertRaises(ValueError):
            self.ev(donors=["d" * 300] * 100 + ["e" * 300] * 100)


if __name__ == "__main__":
    unittest.main()
