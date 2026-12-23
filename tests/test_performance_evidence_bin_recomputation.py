import copy
import unittest

from cellboundary.performance_evidence import (
    _distribution,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


class BinRecomputationTests(unittest.TestCase):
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

    def test_detailed_bins_recompute_ece_values(self):
        cand = self.report["metrics"]["candidate"]
        self.assertEqual(sum(cand["per_donor_cells"].values()), 200)
        self.assertEqual(
            sum(group["n"] for group in cand["calibration_groups_equal_count_10"]),
            200,
        )
        for bins in cand["classwise_calibration_bins_equal_width_10"].values():
            self.assertEqual(sum(item["n"] for item in bins), 200)
        mutations = []
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        for key in cand["per_donor_top_label_ece_equal_width_10"]:
            cand["per_donor_top_label_ece_equal_width_10"][key] = 0.0
        cand["donor_top_label_ece_equal_width_10_distribution"] = _distribution([0.0] * 10)
        report["gates"][1]["details"]["candidate_donor_ece_distribution"] = copy.deepcopy(
            cand["donor_top_label_ece_equal_width_10_distribution"]
        )
        mutations.append(report)
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["top_label_ece_equal_count_10"] = 0.0
        report["gates"][1]["details"]["candidate_top_label_ece_equal_count_10"] = 0.0
        mutations.append(report)
        report = copy.deepcopy(self.report)
        cand = report["metrics"]["candidate"]
        cand["classwise_ece_equal_width_10_macro"] = 0.0
        for value in cand["classwise_calibration"].values():
            value["ece"] = 0.0
        report["gates"][1]["details"]["candidate_classwise_ece_equal_width_10_macro"] = 0.0
        report["gates"][1]["details"]["candidate_classwise_ece_per_class_maximum"] = 0.0
        mutations.append(report)
        for mutated in mutations:
            self.assertTrue(validate_report(rehash(mutated)))

    def test_coptic_identifier_splitting_rejected(self):
        donors = [
            name
            for name in ("A", "Ⲁ", "B", "Ⲃ", "E", "Ⲉ", "H", "Ⲏ", "K", "Ⲕ")
            for _ in range(20)
        ]
        attempts = [
            {"donors": donors},
            {"classes": ["A", "Ⲁ"]},
            {"refs": ["evidenceA", "evidenceⲀ"]},
            {
                "cells": [
                    f"cell{index // 2}A" if index % 2 == 0 else f"cell{index // 2}Ⲁ"
                    for index in range(200)
                ]
            },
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
                rule(candidate_id="modelA", baseline_id="modelⲀ"),
                ["fixture probabilities"], cell_ids=self.cells,
            )

    def test_support_and_distinctness_contradictions_rejected(self):
        report = copy.deepcopy(self.report)
        supports = report["metrics"]["baseline"]["classwise_calibration"]
        supports["a"]["support"] = 150
        supports["b"]["support"] = 50
        report["metrics"]["baseline"]["minimum_class_support"] = 50
        self.assertTrue(validate_report(rehash(report)))
        report = copy.deepcopy(self.report)
        paired = report["metrics"]["paired_baseline_comparison"]
        paired["candidate_baseline_mean_absolute_probability_difference"] = 0.01
        report["gates"][0]["details"] = copy.deepcopy(paired)
        self.assertTrue(validate_report(rehash(report)))

    def test_quantile_ordering_float_epsilon_accepted(self):
        report = copy.deepcopy(self.report)
        dist = report["metrics"]["candidate"]["donor_log_loss_distribution"]
        dist["q90"] = dist["q75"] - 1e-16
        self.assertEqual(validate_report(rehash(report)), [])


if __name__ == "__main__":
    unittest.main()
