import copy
import json
import unittest

from cellboundary.performance_evidence import (
    _distribution,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


class CalibrationBoundsTests(unittest.TestCase):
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

    def sync_calibration(self, report):
        cand = report["metrics"]["candidate"]
        base = report["metrics"]["baseline"]
        details = report["gates"][1]["details"]
        details.update({
            "candidate_top_label_ece_equal_width_10": cand["top_label_ece_equal_width_10"],
            "candidate_top_label_ece_equal_count_10": cand["top_label_ece_equal_count_10"],
            "candidate_classwise_ece_equal_width_10_macro": cand["classwise_ece_equal_width_10_macro"],
            "candidate_log_loss_natural": cand["log_loss_natural"],
            "baseline_log_loss_natural": base["log_loss_natural"],
            "candidate_brier_mean_sum_over_classes": cand["brier_mean_sum_over_classes"],
            "baseline_brier_mean_sum_over_classes": base["brier_mean_sum_over_classes"],
            "candidate_confidence_exact_1_cells": cand["confidence_exact_1_cells"],
            "candidate_confidence_exact_1_errors": cand["confidence_exact_1_errors"],
            "candidate_donor_ece_distribution": copy.deepcopy(
                cand["donor_top_label_ece_equal_width_10_distribution"]
            ),
            "candidate_classwise_ece_per_class_maximum": max(
                value["ece"] for value in cand["classwise_calibration"].values()
                if value["support"]
            ),
        })
        return report

    def test_bin_forced_loss_and_ece_bounds_rejected(self):
        mutations = []
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["log_loss_natural"] = 1e-9
        report["metrics"]["candidate"]["donor_log_loss_distribution"] = {
            key: (10 if key == "n" else 1e-9)
            for key in report["metrics"]["candidate"]["donor_log_loss_distribution"]
        }
        mutations.append(report)
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["brier_mean_sum_over_classes"] = 1e-9
        report["metrics"]["candidate"]["brier_mean_average_over_classes"] = 5e-10
        mutations.append(report)
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        for key in cand["per_donor_top_label_ece_equal_width_10"]:
            cand["per_donor_top_label_ece_equal_width_10"][key] = 0.001
        cand["donor_top_label_ece_equal_width_10_distribution"] = _distribution([0.001] * 10)
        mutations.append(report)
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["donor_log_loss_distribution"] = {
            "n": 10, "minimum": 0.0, "q25": 0.0, "median": 0.0,
            "q75": 0.0, "q90": 0.0, "maximum": 10.0, "mean": 0.01,
        }
        mutations.append(report)
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        cand["top_label_ece_equal_count_10"] = 0.0
        cand["classwise_ece_equal_width_10_macro"] = 0.0
        for value in cand["classwise_calibration"].values():
            value["ece"] = 0.0
        mutations.append(report)
        for mutated in mutations:
            self.sync_calibration(mutated)
            self.assertTrue(validate_report(rehash(mutated)))

    def test_band_and_saturation_contradictions_rejected(self):
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        cand["confidence_exact_1_cells"] = 10
        cand["confidence_exact_1_errors"] = 1
        self.assertTrue(validate_report(rehash(self.sync_calibration(report))))
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        for label in ("0_95", "0_99", "0_999"):
            cand[f"confidence_at_least_{label}_cells"] = 190
            cand[f"confidence_at_least_{label}_errors"] = 0
            cand[f"confidence_at_least_{label}_error_rate"] = 0.0
            cand[f"confidence_at_least_{label}_mean_confidence"] = 0.999
        self.assertTrue(validate_report(rehash(self.sync_calibration(report))))
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        cand["calibration_bins_equal_width_10"][9].update(
            mean_confidence=1.0, accuracy=1.0, absolute_gap=0.0
        )
        cand["top_label_ece_equal_width_10"] = 0.0
        self.assertTrue(validate_report(rehash(self.sync_calibration(report))))

    def test_single_pass_cannot_hide_paired_or_missing(self):
        report = copy.deepcopy(self.report)
        report["gates"][0].update(result="FAIL", findings=["fabricated paired summary"])
        report["overall_disposition"] = "FAIL"
        paired = report["metrics"]["paired_baseline_comparison"]
        paired.update(
            donor_mean_difference=0.9, pooled_cell_accuracy_difference=0.9,
            worst_donor_difference=0.9, donor_difference_q10=0.9,
            donor_bootstrap_95ci=[0.9, 0.9],
        )
        report["gates"][0]["details"] = copy.deepcopy(paired)
        self.assertTrue(validate_report(rehash(report)))
        report = copy.deepcopy(self.report)
        report["gates"][0].update(result="FAIL", findings=["unproved words"])
        del report["gates"][0]["details"]
        report["overall_disposition"] = "FAIL"
        self.assertTrue(validate_report(rehash(report)))
        incomplete = rule()
        del incomplete["maximum_top_label_ece_equal_width_10"]
        report = evaluate_performance_evidence(
            self.good, self.base, self.labels, self.donors, ["a", "b"],
            incomplete, ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(validate_report(report), [])
        report["missing_information"] = []
        report["gates"][1]["missing_information"] = []
        self.assertTrue(validate_report(rehash(report)))
        report = copy.deepcopy(self.report)
        report["decision_rule"]["evidence_refs"] = ["not in top refs"]
        report["gates"][0].update(result="FAIL", findings=["baseline failed"])
        report["overall_disposition"] = "FAIL"
        self.assertTrue(validate_report(rehash(report)))

    def test_identifier_lookalikes_rejected(self):
        donor_variants = [
            "donor5", "donorS", "donor8", "donorB", "donor2",
            "donorZ", "donor6", "donorG", "donor9", "donorq",
        ]
        donors = [donor_variants[index // 20] for index in range(200)]
        attempts = [
            {"donors": donors},
            {"classes": ["a1", "aI"]},
            {"classes": ["a", "Ꭺ"]},
            {"refs": ["evidence1", "evidenceI"]},
            {"cells": [f"cell{index // 2}0" if index % 2 == 0 else f"cell{index // 2}O" for index in range(200)]},
        ]
        for attempt in attempts:
            with self.assertRaises(ValueError):
                evaluate_performance_evidence(
                    self.good, self.base, self.labels,
                    attempt.get("donors", self.donors),
                    attempt.get("classes", ["a", "b"]), rule(),
                    attempt.get("refs", ["fixture probabilities"]),
                    cell_ids=attempt.get("cells", self.cells),
                )
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                self.good, self.base, self.labels, self.donors, ["a", "b"],
                rule(candidate_id="model1", baseline_id="modelI"),
                ["fixture probabilities"], cell_ids=self.cells,
            )

    def test_validator_returns_errors_not_crashes(self):
        mutations = [
            lambda r: r["metrics"]["candidate"].update(per_class_recall=[{"a": 1}]),
            lambda r: r["metrics"]["candidate"].update(classwise_calibration=[{"a": 1}]),
            lambda r: r["input_identity"].update(classes=[{"a": 1}, "b"]),
            lambda r: r.update(evidence_refs=[{"a": 1}]),
        ]
        for mutate in mutations:
            report = copy.deepcopy(self.report)
            mutate(report)
            self.assertTrue(validate_report(report))

    def test_schema_single_pass_and_closed_paired(self):
        with open("schemas/performance_evidence_report_v1.schema.json") as handle:
            schema = json.load(handle)
        self.assertEqual(len(schema["allOf"]), 3)
        paired = schema["properties"]["metrics"]["properties"]["paired_baseline_comparison"]
        self.assertFalse(paired["additionalProperties"])
        self.assertIn("per_donor_difference", paired["properties"])
        self.assertIn(
            "candidate",
            schema["properties"]["metrics"]["anyOf"][1]["required"],
        )
        with open("schemas/performance_evidence_input_v1.schema.json") as handle:
            input_schema = json.load(handle)
        self.assertEqual(len(input_schema["required"]), 8)
        self.assertIn("omitted keys", input_schema["description"])


if __name__ == "__main__":
    unittest.main()
