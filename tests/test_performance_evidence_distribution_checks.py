import copy
import json
import unittest
from pathlib import Path

from cellboundary.performance_evidence import (
    DEFINITIONS,
    _distribution,
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


class DistributionChecksTests(unittest.TestCase):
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

    def test_recall_contradicting_classwise_bins_rejected(self):
        labels = []
        donors = []
        for donor in range(10):
            labels.extend([0] * 18 + [1] * 2)
            donors.extend([f"donor-{donor}"] * 20)
        candidate = [[0.9, 0.1]] * 200
        baseline = [[0.8, 0.2]] * 200
        report = evaluate_performance_evidence(
            candidate, baseline, labels, donors, ["a", "b"], rule(),
            ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(report["gates"][1]["result"], "FAIL")
        mutated = copy.deepcopy(report)
        mutated["metrics"]["candidate"]["per_class_recall"] = {"a": 0.9, "b": 0.9}
        mutated["metrics"]["candidate"]["balanced_accuracy"] = 0.9
        self.assertTrue(validate_report(rehash(mutated)))

    def test_band_errors_contradicting_equal_count_groups_rejected(self):
        labels = []
        donors = []
        candidate = []
        baseline = []
        for donor in range(10):
            for index in range(200):
                label = index % 2
                labels.append(label)
                donors.append(f"donor-{donor}")
                if index < 190:
                    candidate.append([0.94, 0.06] if label == 0 else [0.06, 0.94])
                elif index < 195:
                    candidate.append([0.99, 0.01] if label == 0 else [0.01, 0.99])
                else:
                    candidate.append([0.01, 0.99] if label == 0 else [0.99, 0.01])
                baseline.append([0.8, 0.2] if label == 0 else [0.2, 0.8])
        cells = [f"cell-{index}" for index in range(2000)]
        report = evaluate_performance_evidence(
            candidate, baseline, labels, donors, ["a", "b"],
            rule(maximum_confidence_at_least_0_999_error_rate=0.0),
            ["fixture probabilities"], cell_ids=cells,
        )
        self.assertEqual(report["gates"][1]["result"], "FAIL")
        mutated = copy.deepcopy(report)
        for label in ("0_95", "0_99"):
            mutated["metrics"]["candidate"][f"confidence_at_least_{label}_errors"] = 0
            mutated["metrics"]["candidate"][f"confidence_at_least_{label}_error_rate"] = 0.0
            mutated["gates"][1]["details"][f"candidate_confidence_at_least_{label}_error_rate"] = 0.0
        self.assertTrue(validate_report(rehash(mutated)))

    def test_non_ascii_identifier_splitting_rejected(self):
        attempts = [
            {"donors": [name for name in ("cell1", "cell2", "cell3", "cell4", "cell5", "ⲥⲉⲗⲗ1", "ⲥⲉⲗⲗ2", "ⲥⲉⲗⲗ3", "ⲥⲉⲗⲗ4", "ⲥⲉⲗⲗ5") for _ in range(20)]},
            {"classes": ["cell", "ⲥⲉⲗⲗ"]},
            {"refs": ["cell", "ⲥⲉⲗⲗ"]},
            {"cells": [f"cell{index}" if index < 100 else f"ⲥⲉⲗⲗ{index - 100}" for index in range(200)]},
            {"donors": [name for name in ("data1", "dɑtɑ1", "donor3", "donor4", "donor5", "donor6", "donor7", "donor8", "donor9", "donor10") for _ in range(20)]},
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
                rule(candidate_id="cell", baseline_id="ⲥⲉⲗⲗ"),
                ["fixture probabilities"], cell_ids=self.cells,
            )

    def test_non_pass_disposition_and_findings_recompute(self):
        for result in ("FAIL", "UNKNOWN"):
            mutated = copy.deepcopy(self.report)
            for gate in mutated["gates"]:
                gate["result"] = result
                gate["findings"] = ["Candidate accuracy was 0.01 and calibration failed badly."]
                if result == "UNKNOWN":
                    gate["missing_information"] = [
                        "sufficient_donor_evidence_for_non_inferiority"
                    ]
            mutated["overall_disposition"] = result
            self.assertTrue(validate_report(rehash(mutated)))
        mutated = copy.deepcopy(self.report)
        mutated["gates"][1]["result"] = "FAIL"
        mutated["gates"][1]["findings"] = ["Calibration failed badly."]
        mutated["overall_disposition"] = "FAIL"
        self.assertTrue(validate_report(rehash(mutated)))

    def test_missing_evidence_gates_recompute(self):
        report = evaluate_performance_evidence(
            None, None, None, None, None, None, [], cell_ids=None
        )
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertEqual(validate_report(report), [])
        mutated = copy.deepcopy(report)
        mutated["gates"][0]["findings"] = ["Baseline failed badly."]
        self.assertTrue(validate_report(rehash(mutated)))

    def test_schema_accepts_engine_definitions_and_empty_unknown(self):
        schema = json.loads(
            Path("schemas/performance_evidence_report_v1.schema.json").read_text()
        )
        definitions = schema["properties"]["metrics"]["properties"]["definitions"]
        self.assertEqual(set(definitions["properties"]), set(DEFINITIONS))
        self.assertEqual(set(definitions["required"]), set(DEFINITIONS))
        for name in ("metrics", "input_identity"):
            self.assertIn({"maxProperties": 0}, schema["properties"][name]["anyOf"])
        for side in ("candidate", "baseline"):
            method = schema["properties"]["metrics"]["properties"][side]
            self.assertIn("per_donor_log_loss", method["properties"])
            self.assertIn("per_donor_log_loss", method["required"])

    def test_per_donor_log_loss_recomputes_distribution_and_pooled(self):
        candidate = self.report["metrics"]["candidate"]
        self.assertEqual(len(candidate["per_donor_log_loss"]), 10)
        mutated = copy.deepcopy(self.report)
        for side in ("candidate", "baseline"):
            mutated["metrics"][side]["donor_log_loss_distribution"] = {
                "n": 10, "minimum": 0.1, "q25": 0.1, "median": 0.1,
                "q75": 0.9, "q90": 0.9, "maximum": 0.9, "mean": 0.5,
            }
        self.assertTrue(validate_report(rehash(mutated)))
        mutated = copy.deepcopy(self.report)
        values = mutated["metrics"]["candidate"]["per_donor_log_loss"]
        for key in values:
            values[key] = 0.01
        mutated["metrics"]["candidate"]["donor_log_loss_distribution"] = _distribution(
            [0.01] * 10
        )
        self.assertTrue(validate_report(rehash(mutated)))

    def test_near_self_baseline_unknown(self):
        candidate = [
            [0.900002, 0.099998] if label == 0 else [0.099998, 0.900002]
            for label in self.labels
        ]
        report = evaluate_performance_evidence(
            candidate, self.good, self.labels, self.donors, ["a", "b"], rule(),
            ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(report["gates"][0]["result"], "UNKNOWN")
        self.assertEqual(validate_report(report), [])


if __name__ == "__main__":
    unittest.main()
