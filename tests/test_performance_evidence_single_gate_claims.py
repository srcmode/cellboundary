import copy
import json
import unittest

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


class SingleGateClaimsTests(unittest.TestCase):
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

    def test_single_fabricated_pass_gate_rejected(self):
        for gate_index, other in ((0, "UNKNOWN"), (1, "FAIL")):
            report = copy.deepcopy(self.report)
            report["gates"][1 - gate_index]["result"] = other
            report["gates"][gate_index]["findings"] = [
                "PASS clinically proven demand confirmed"
            ]
            report["overall_disposition"] = other
            self.assertTrue(validate_report(rehash(report)))

    def test_genuine_single_pass_gate_validates(self):
        # Calibration tolerances missing. Baseline can still PASS.
        incomplete = rule()
        del incomplete["maximum_top_label_ece_equal_width_10"]
        report = evaluate_performance_evidence(
            self.good, self.base, self.labels, self.donors, ["a", "b"],
            incomplete, ["fixture probabilities"], cell_ids=self.cells,
        )
        self.assertEqual(report["gates"][0]["result"], "PASS")
        self.assertEqual(validate_report(report), [])

    def test_metric_contradictions_rejected(self):
        mutations = [
            lambda r: r["metrics"]["candidate"]["per_class_recall"].update(a=None),
            lambda r: r["metrics"]["candidate"].update(
                confidence_at_least_0_80_cells=0,
                confidence_at_least_0_80_errors=0,
                confidence_at_least_0_80_error_rate=None,
                confidence_at_least_0_80_mean_confidence=None,
            ),
            lambda r: r["metrics"]["candidate"].update(
                donor_top_label_ece_equal_width_10_distribution={
                    "n": 10, "minimum": 0.0, "q25": 0.0, "median": 0.0,
                    "q75": 0.0, "q90": 0.0, "maximum": 0.0, "mean": 0.0,
                }
            ),
            lambda r: r["metrics"]["candidate"].update(log_loss_natural=1e-9),
            lambda r: r["metrics"]["paired_baseline_comparison"].update(
                candidate_baseline_mean_absolute_probability_difference=1.1e-6
            ),
            lambda r: r["metrics"]["baseline"].update(
                zero_true_probability_cells=200, log_loss_natural=None,
                donor_log_loss_distribution=None,
            ),
            lambda r: r.update(evidence_refs=["x" * 1000]),
        ]
        for mutate in mutations:
            report = copy.deepcopy(self.report)
            mutate(report)
            if "candidate_baseline" in str(mutate):
                pass
            report["gates"][0]["details"] = copy.deepcopy(
                report["metrics"]["paired_baseline_comparison"]
            )
            self.assertTrue(validate_report(rehash(report)))

    def test_identifier_splitting_rejected(self):
        donor_variants = [
            "donor1", "donor/1", "donor|1", "donor:1", "donor;1",
            "donor,1", "donor#1", "donor+1", "(donor1)", "donor1)",
        ]
        donors = [donor_variants[index // 20] for index in range(200)]
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                self.good, self.base, self.labels, donors, ["a", "b"], rule(),
                ["fixture probabilities"], cell_ids=self.cells,
            )
        unicode_donors = [
            "donor" + chr(codepoint)
            for codepoint in (0x31, 0x661, 0x6F1, 0x967, 0x9E7,
                              0xA67, 0xAE7, 0xB67, 0xBE7, 0xC67)
        ]
        donors = [unicode_donors[index // 20] for index in range(200)]
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                self.good, self.base, self.labels, donors, ["a", "b"], rule(),
                ["fixture probabilities"], cell_ids=self.cells,
            )
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                self.good, self.base, self.labels, self.donors,
                ["ace", "ace!"], rule(), ["fixture probabilities"],
                cell_ids=self.cells,
            )
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                self.good, self.base, self.labels, self.donors,
                ["rn", "m"], rule(), ["fixture probabilities"],
                cell_ids=self.cells,
            )

    def test_schema_pass_gates_and_bounds(self):
        with open("schemas/performance_evidence_report_v1.schema.json") as handle:
            schema = json.load(handle)
        gate = schema["allOf"][0]["then"]["properties"]["gates"]["items"]
        self.assertEqual(gate["properties"]["result"], {"const": "PASS"})
        self.assertEqual(
            schema["properties"]["evidence_refs"]["items"]["maxLength"], 256
        )
        for side in ("candidate", "baseline"):
            method = schema["properties"]["metrics"]["properties"][side]
            self.assertFalse(method["additionalProperties"])
            self.assertIn("donor_log_loss_distribution", method["required"])


if __name__ == "__main__":
    unittest.main()
