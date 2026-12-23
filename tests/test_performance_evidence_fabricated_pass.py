import copy
import hashlib
import json
import unittest
from pathlib import Path

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule

ROOT = Path(__file__).resolve().parents[1]


def recompute_run_id(report):
    canonical = json.dumps(
        {
            "gates": report["gates"],
            "evidence_refs": report["evidence_refs"],
            "metrics": report["metrics"],
            "decision_rule": report["decision_rule"],
            "input_identity": report["input_identity"],
            "missing": sorted(set(report["missing_information"])),
            "unauthenticated_fields": report["unauthenticated_fields"],
            "schema_version": report["schema_version"],
            "engine_version": report["engine_version"],
        },
        sort_keys=True, separators=(",", ":"), allow_nan=False,
    ).encode()
    report["run_id"] = hashlib.sha256(canonical).hexdigest()
    return report


class FabricatedPassTests(unittest.TestCase):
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

    def test_inconsistent_fabricated_pass_rejected(self):
        rep = copy.deepcopy(self.ev())
        rep["metrics"]["candidate"]["accuracy_pooled_cells"] = 0.0
        rep["metrics"]["candidate"]["balanced_accuracy"] = 0.0
        rep["metrics"]["candidate"]["top_label_ece_equal_width_10"] = 1.0
        rep["metrics"]["candidate"]["log_loss_natural"] = 99.0
        paired = rep["metrics"]["paired_baseline_comparison"]
        paired["donor_mean_difference"] = -1.0
        paired["donor_bootstrap_95ci"] = [-1.0, -1.0]
        paired["candidate_worse_donor_share"] = 1.0
        paired["candidate_worse_donors"] = 999
        rep["input_identity"]["cells"] = 1
        rep["input_identity"]["donors"] = 1
        for key in list(rep["decision_rule"]):
            if key.startswith(("maximum_", "material_")):
                rep["decision_rule"][key] = 0.0
        recompute_run_id(rep)
        self.assertTrue(validate_report(rep))

    def test_identifier_variants_rejected_or_folded(self):
        variants = [
            "donor-1\ufe0f", "donor-\uff11", "donor-1\u0301",
            "donor\u20101", "donor\u22121", "donor-\u2160",
            "donor-\u2460", "donor-1\u034f",
        ]
        for variant in variants:
            with self.subTest(variant=repr(variant)):
                donors = [variant if d == "donor-1" else d for d in self.donors]
                with self.assertRaises(ValueError):
                    self.ev(donors=donors)
        for variant in ("donor-1.", "DONOR-1"):
            with self.subTest(variant=variant):
                donors = list(self.donors)
                donors[0] = variant
                with self.assertRaises(ValueError):
                    self.ev(donors=donors)

    def test_candidate_baseline_folded_id_rejected(self):
        with self.assertRaises(ValueError):
            self.ev(r=rule(candidate_id="Model", baseline_id="model"))

    def test_identical_probabilities_unknown(self):
        rep = self.ev(base=self.good)
        self.assertEqual(rep["overall_disposition"], "UNKNOWN")
        self.assertEqual(rep["gates"][0]["result"], "UNKNOWN")
        self.assertIn(
            "distinct_baseline_probabilities",
            rep["gates"][0]["missing_information"],
        )

    def test_donor_harm_composition_blocked(self):
        # 10 of 100 donors worse by 0.09, rest tied, margin 0.02.
        labels, donors, cells, cand, base = [], [], [], [], []
        for d in range(100):
            for i in range(100):
                y = i % 2
                labels.append(y)
                donors.append(f"donor-{d}")
                cells.append(f"cell-{d}-{i}")
                cand_correct = i >= 9 if d < 10 else True
                cand.append([0.9, 0.1] if (y == 0) == cand_correct else [0.1, 0.9])
                base.append([0.8, 0.2] if y == 0 else [0.2, 0.8])
        rep = evaluate_performance_evidence(
            cand, base, labels, donors, self.classes,
            rule(material_accuracy_margin=0.02), ("ref",), cell_ids=cells,
        )
        self.assertNotEqual(rep["gates"][0]["result"], "PASS")
        self.assertIn(
            "pooled_and_donor_harm_within_bounds",
            rep["gates"][0]["missing_information"],
        )

    def test_missing_does_not_mask_single_donor_or_rule_gaps(self):
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                self.good, None, self.labels, ["donor-0"] * 200,
                self.classes, {}, (), cell_ids=self.cells,
            )
        rep = evaluate_performance_evidence(
            self.good, None, self.labels, self.donors,
            self.classes, {}, (), cell_ids=self.cells,
        )
        self.assertIn("baseline_probabilities", rep["missing_information"])
        self.assertIn("evidence_refs", rep["missing_information"])
        self.assertTrue(any(
            item.startswith("decision_rule.")
            for item in rep["missing_information"]
        ))

    def test_mixed_type_rule_keys_rejected_not_crash(self):
        with self.assertRaises(ValueError):
            self.ev(r={1: "x", "y": "z"})
        rep = self.ev()
        rep["decision_rule"] = {1: "x", "y": "z"}
        self.assertTrue(validate_report(rep))

    def test_ratio_epsilon_equality_passes(self):
        # Candidate log loss ratio exceeds tolerance by 5e-13 only.
        import math
        base_p = math.exp(-0.05)
        cand_p = math.exp(-0.055000000000025)
        labels = [0, 1] * 100
        cand = [[cand_p, 1 - cand_p] if y == 0 else [1 - cand_p, cand_p]
                for y in labels]
        base = [[base_p, 1 - base_p] if y == 0 else [1 - base_p, base_p]
                for y in labels]
        rep = self.ev(cand=cand, base=base, r=rule(
            maximum_log_loss_ratio_vs_baseline=1.1,
            maximum_brier_ratio_vs_baseline=2.0,
        ))
        self.assertNotIn(
            "Log loss ratio against baseline exceeds the recorded tolerance.",
            rep["gates"][1]["findings"],
        )

    def test_size_caps_enforced(self):
        donors = [f"donor-{i}" for i in range(2001)]
        labels = [0] * 2001
        cand = [[0.9, 0.1]] * 2001
        cells = [f"cell-{i}" for i in range(2001)]
        with self.assertRaises(ValueError):
            evaluate_performance_evidence(
                cand, cand, labels, donors, self.classes,
                rule(), ("ref",), cell_ids=cells,
            )

    def test_schemas_require_band_and_definition_fields(self):
        report_schema = json.loads(
            (ROOT / "schemas/performance_evidence_report_v1.schema.json")
            .read_text()
        )
        metrics = report_schema["properties"]["metrics"]["properties"]
        for side in ("candidate", "baseline"):
            required = metrics[side]["required"]
            self.assertIn("brier_mean_average_over_classes", required)
            self.assertIn("zero_true_probability_cells", required)
            self.assertIn("confidence_at_least_0_80_error_rate", required)
        self.assertIn(
            "log_loss_natural",
            metrics["definitions"]["required"],
        )
        paired_required = metrics["paired_baseline_comparison"]["required"]
        self.assertIn("donor_difference_q10", paired_required)
        self.assertIn(
            "candidate_worse_than_margin_donor_share", paired_required
        )
        input_schema = json.loads(
            (ROOT / "schemas/performance_evidence_input_v1.schema.json")
            .read_text()
        )
        self.assertEqual(
            input_schema["properties"]["donor_ids"]["maxItems"], 500000
        )


if __name__ == "__main__":
    unittest.main()
