import copy
import hashlib
import json
import unittest

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule


def rehash(report):
    canonical = json.dumps(
        {
            "gates": report["gates"],
            "evidence_refs": report["evidence_refs"],
            "metrics": report["metrics"],
            "decision_rule": report["decision_rule"],
            "input_identity": report["input_identity"],
            "missing": sorted(set(report["missing_information"])),
            "unauthenticated_fields": report["unauthenticated_fields"],
            "schema_version": "1.0",
            "engine_version": "1.0",
        },
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode()
    report["run_id"] = hashlib.sha256(canonical).hexdigest()
    return report


class FindingClaimsTests(unittest.TestCase):
    def setUp(self):
        labels = [0, 1] * 100
        donors = [f"donor-{index // 20}" for index in range(200)]
        cells = [f"cell-{index}" for index in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        self.report = evaluate_performance_evidence(
            good, base, labels, donors, ["a", "b"], rule(),
            ["fixture probabilities"], cell_ids=cells,
        )
        self.assertEqual(self.report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(self.report), [])

    def test_fabricated_pass_finding_rejected(self):
        report = copy.deepcopy(self.report)
        report["gates"][0]["findings"] = [
            "Candidate is clinically proven and demand is confirmed."
        ]
        self.assertTrue(validate_report(rehash(report)))

    def test_fabricated_calibration_finding_rejected(self):
        report = copy.deepcopy(self.report)
        report["gates"][1]["findings"] = ["Calibration is perfect everywhere."]
        self.assertTrue(validate_report(rehash(report)))

    def test_class_set_mismatch_rejected(self):
        # JSON key order is not semantic and writers sort
        # keys, so order swap alone is not a defect. A different class
        # set is.
        report = copy.deepcopy(self.report)
        report["input_identity"]["classes"] = ["b", "c"]
        self.assertTrue(validate_report(rehash(report)))

    def test_extra_metric_field_rejected(self):
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["extra_claim"] = "proven"
        self.assertTrue(validate_report(rehash(report)))

    def test_extra_paired_field_rejected(self):
        report = copy.deepcopy(self.report)
        report["metrics"]["paired_baseline_comparison"]["extra"] = 1
        report["gates"][0]["details"] = copy.deepcopy(
            report["metrics"]["paired_baseline_comparison"]
        )
        self.assertTrue(validate_report(rehash(report)))


if __name__ == "__main__":
    unittest.main()
