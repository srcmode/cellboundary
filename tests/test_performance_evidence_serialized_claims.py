import copy
import json
import unittest

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule
from tests.test_performance_evidence_finding_claims import rehash


class SerializedClaimsTests(unittest.TestCase):
    def setUp(self):
        labels = [0, 1] * 100
        donors = [f"donor-{index // 20}" for index in range(200)]
        cells = [f"cell-{index}" for index in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        # Non alphabetical class order. Serialized sorted key reports
        # must still validate.
        self.report = evaluate_performance_evidence(
            good, base, labels, donors, ["b", "a"], rule(),
            ["fixture probabilities"], cell_ids=cells,
        )
        self.assertEqual(self.report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(self.report), [])

    def test_serialized_sorted_keys_validate(self):
        loaded = json.loads(json.dumps(self.report, sort_keys=True))
        self.assertEqual(validate_report(loaded), [])

    def test_appended_pass_claim_rejected(self):
        report = copy.deepcopy(self.report)
        report["gates"][0]["findings"][0] += " Clinical proof and confirmed demand."
        self.assertTrue(validate_report(rehash(report)))

    def test_appended_calibration_claim_rejected(self):
        report = copy.deepcopy(self.report)
        report["gates"][1]["findings"][0] += " Perfect subgroup calibration."
        self.assertTrue(validate_report(rehash(report)))

    def test_false_finding_number_rejected(self):
        report = copy.deepcopy(self.report)
        report["gates"][1]["findings"][0] = report["gates"][1]["findings"][0].replace(
            str(self.report["metrics"]["candidate"]["top_label_ece_equal_width_10"]),
            "0.0", 1,
        )
        self.assertTrue(validate_report(rehash(report)))

    def test_nested_extra_fields_rejected(self):
        for mutate in (
            lambda r: r["metrics"]["candidate"]["calibration_bins_equal_width_10"][0].update(extra=1),
            lambda r: r["metrics"]["candidate"]["classwise_calibration"]["b"].update(extra=1),
            lambda r: r["metrics"]["candidate"].update(donor_log_loss_distribution="fabricated"),
        ):
            report = copy.deepcopy(self.report)
            mutate(report)
            self.assertTrue(validate_report(rehash(report)))

    def test_bin_index_and_support_type_rejected(self):
        report = copy.deepcopy(self.report)
        for bin_value in report["metrics"]["candidate"]["calibration_bins_equal_width_10"]:
            bin_value["bin"] = 99
        self.assertTrue(validate_report(rehash(report)))
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["classwise_calibration"]["b"]["support"] = 100.0
        self.assertTrue(validate_report(rehash(report)))

    def test_pooled_accuracy_contradiction_rejected(self):
        report = copy.deepcopy(self.report)
        for side in ("candidate", "baseline"):
            report["metrics"][side]["accuracy_pooled_cells"] -= 0.05
        report["metrics"]["paired_baseline_comparison"]["pooled_cell_accuracy_difference"] = (
            report["metrics"]["candidate"]["accuracy_pooled_cells"]
            - report["metrics"]["baseline"]["accuracy_pooled_cells"]
        )
        report["gates"][0]["details"] = copy.deepcopy(
            report["metrics"]["paired_baseline_comparison"]
        )
        self.assertTrue(validate_report(rehash(report)))

    def test_per_donor_range_and_hash_keys_rejected(self):
        report = copy.deepcopy(self.report)
        key = next(iter(report["metrics"]["candidate"]["per_donor_accuracy"]))
        report["metrics"]["candidate"]["per_donor_accuracy"][key] = 1.5
        self.assertTrue(validate_report(rehash(report)))
        report = copy.deepcopy(self.report)
        for side in ("candidate", "baseline"):
            report["metrics"][side]["per_donor_accuracy"] = {
                f"donor{index}": value
                for index, value in enumerate(
                    report["metrics"][side]["per_donor_accuracy"].values()
                )
            }
        self.assertTrue(validate_report(rehash(report)))

    def test_band_monotonicity_rejected(self):
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["confidence_at_least_0_80_cells"] = 0
        report["metrics"]["candidate"]["confidence_at_least_0_80_errors"] = 0
        report["metrics"]["candidate"]["confidence_at_least_0_80_error_rate"] = None
        report["metrics"]["candidate"]["confidence_at_least_0_80_mean_confidence"] = None
        self.assertTrue(validate_report(rehash(report)))

    def test_zero_log_loss_contradiction_rejected(self):
        report = copy.deepcopy(self.report)
        report["metrics"]["candidate"]["log_loss_natural"] = 0.0
        self.assertTrue(validate_report(rehash(report)))

    def test_homoglyph_donor_splitting_rejected(self):
        labels = [0, 1] * 100
        donors = ["ace"] * 100 + ["асе"] * 100
        cells = [f"cell-{index}" for index in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                good, base, labels, donors, ["a", "b"], rule(),
                ["fixture probabilities"], cell_ids=cells,
            )

    def test_homoglyph_class_splitting_rejected(self):
        labels = [0, 1] * 100
        donors = [f"donor-{index // 20}" for index in range(200)]
        cells = [f"cell-{index}" for index in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                good, base, labels, donors, ["ace", "асе"], rule(),
                ["fixture probabilities"], cell_ids=cells,
            )

    def test_trailing_punctuation_donor_splitting_rejected(self):
        labels = [0, 1] * 100
        donors = ["donor1"] * 100 + ["donor1!"] * 100
        cells = [f"cell-{index}" for index in range(200)]
        good = [[0.9, 0.1] if label == 0 else [0.1, 0.9] for label in labels]
        base = [[0.8, 0.2] if label == 0 else [0.2, 0.8] for label in labels]
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                good, base, labels, donors, ["a", "b"], rule(),
                ["fixture probabilities"], cell_ids=cells,
            )


if __name__ == "__main__":
    unittest.main()
