"""Tests for scripts/gate_validity_outcome.py.

Synthetic donors only. The point is that the frozen routes run,
the clean contrast is null without clean donors, and the metric
matches the worked example in the protocol.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "gate_validity_outcome.py"
TEMPLATE = ROOT / "docs" / "gate_validity_pairs_template.json"

spec = importlib.util.spec_from_file_location("gate_validity_outcome", SCRIPT)
outcome = importlib.util.module_from_spec(spec)
spec.loader.exec_module(outcome)


def synthetic_rows(n_donors=24, cells=50, clean=True, route="pred"):
    rows = []
    for donor in range(n_donors):
        for cell in range(cells):
            label = "A" if cell % 2 == 0 else "B"
            # Transfer is perfect on overlapping donors and wrong on
            # half the cells of clean donors, so the clean gap is
            # positive by construction.
            is_clean = donor % 2 == 0
            if is_clean and cell % 4 == 0:
                transfer = "B" if label == "A" else "A"
            else:
                transfer = label
            row = {
                "donor_id": f"donor-{donor:02d}",
                "label": label,
            }
            # Exactly x_pc01 to x_pc50, the frozen feature route.
            for index in range(1, 51):
                if index == 1:
                    row[f"x_pc{index:02d}"] = (
                        "1.0" if label == "A" else "-1.0")
                elif index == 2:
                    row[f"x_pc{index:02d}"] = (
                        "0.1" if cell % 3 else "-0.1")
                else:
                    row[f"x_pc{index:02d}"] = "0.0"
            if clean:
                row["donor_clean"] = "1" if is_clean else "0"
            if route == "pred":
                row["transfer_pred"] = transfer
            elif route == "prob":
                row["prob_A"] = "0.9" if transfer == "A" else "0.1"
                row["prob_B"] = "0.1" if transfer == "A" else "0.9"
            elif route == "emb":
                row["emb_1"] = "1.0" if label == "A" else "-1.0"
                row["emb_2"] = "0.05" if cell % 5 else "-0.05"
            rows.append(row)
    return rows


class OutcomeScriptTests(unittest.TestCase):
    def test_worked_example_macro_f1(self) -> None:
        truth = ["A", "A", "B"]
        transfer = ["A", "B", "B"]
        reference = ["A", "A", "C"]
        self.assertAlmostEqual(
            outcome.donor_macro_f1(truth, transfer, reference), 4 / 9)
        self.assertAlmostEqual(
            outcome.donor_macro_f1(truth, reference, transfer), 1 / 3)

    def test_saved_prediction_route_and_clean_contrast(self) -> None:
        result = outcome.measure(synthetic_rows(), "saved_probability_reuse")
        self.assertEqual(result["n_donors"], 24)
        self.assertEqual(result["clean_n_donors"], 12)
        self.assertEqual(result["overlap_donor_fraction"], 0.5)
        self.assertGreater(result["diluted_optimism_gap"], 0)
        # Undiluted estimand: diluted gap divided by the overlap
        # fraction, equal to overlap minus clean performance.
        self.assertAlmostEqual(
            result["optimism_gap"],
            result["diluted_optimism_gap"] / 0.5)
        self.assertAlmostEqual(
            result["optimism_gap"],
            result["overlap_transfer_performance"]
            - result["clean_transfer_performance"])
        self.assertEqual(
            result["material_optimism"],
            result["optimism_gap"] >= 0.05)
        self.assertEqual(len(result["donor_reference_macro_f1"]), 24)
        self.assertLessEqual(result["degradation_ci_low"],
                             result["degradation"])
        self.assertGreaterEqual(result["degradation_ci_high"],
                                result["degradation"])

    def test_probability_and_embedding_routes(self) -> None:
        prob = outcome.measure(synthetic_rows(route="prob"),
                               "bounded_pipeline_comparison")
        self.assertGreater(prob["transfer_performance"], 0.5)
        emb = outcome.measure(synthetic_rows(route="emb"),
                              "direct_embedding_comparison")
        self.assertGreater(emb["transfer_performance"], 0.9)

    def test_missing_clean_records_give_null_not_false(self) -> None:
        result = outcome.measure(synthetic_rows(clean=False),
                                 "saved_probability_reuse")
        self.assertIsNone(result["material_optimism"])
        self.assertIsNone(result["optimism_gap"])
        self.assertIsNone(result["diluted_optimism_gap"])
        self.assertIsNone(result["clean_n_donors"])

    def test_too_few_donors_rejected(self) -> None:
        with self.assertRaises(ValueError):
            outcome.measure(synthetic_rows(n_donors=12),
                            "saved_probability_reuse")

    def test_low_cell_donors_removed_and_counted(self) -> None:
        rows = synthetic_rows()
        tiny = {"donor_id": "donor-tiny", "label": "A",
                "donor_clean": "1", "transfer_pred": "A"}
        tiny.update({f"x_pc{index:02d}": "0.0"
                     for index in range(1, 51)})
        rows += [dict(tiny) for _ in range(10)]
        result = outcome.measure(rows, "saved_probability_reuse")
        self.assertEqual(result["n_donors_removed_low_cells"], 1)
        self.assertEqual(result["n_donors"], 24)

    def test_cli_measure_and_self_hash(self) -> None:
        rows = synthetic_rows()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.csv"
            with path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            freeze = "sha256:" + hashlib.sha256(b"freeze").hexdigest()
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "measure", str(path),
                 "--operation", "saved_probability_reuse",
                 "--measured-at", "2027-01-01T00:00:00+00:00",
                 "--verdict-freeze-hash", freeze,
                 "--frozen-overall", "FAIL",
                 "--rerun-overall", "FAIL",
                 "--rerun-gates-match", "true",
                 "--evidence-hash-match", "true",
                 "--rerun-report-hash",
                 "sha256:" + hashlib.sha256(b"rerun").hexdigest(),
                 "--rerun-procedure-hash",
                 "sha256:" + hashlib.sha256(b"procedure").hexdigest()],
                capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            measured = json.loads(result.stdout)
            self.assertEqual(measured["outcome_hash"],
                             outcome.outcome_hash(measured))
            self.assertEqual(
                measured["outcome_input_hash"],
                "sha256:" + hashlib.sha256(
                    path.read_bytes()).hexdigest())
            self.assertEqual(measured["reference_feature_count"], 50)
            self.assertEqual(
                measured["reference_feature_route"],
                "log1p_hvg2000_pca50_v1")
            self.assertEqual(
                measured["analysis_populations"]["external_stage2"],
                False)
            self.assertFalse(measured["reproducibility_failure"])
        self_hash = subprocess.run(
            [sys.executable, str(SCRIPT), "self-hash"],
            capture_output=True, text=True)
        self.assertEqual(self_hash.returncode, 0)
        template = json.loads(TEMPLATE.read_text(encoding="utf-8"))
        self.assertEqual(self_hash.stdout.strip(),
                         template["outcome_script"]["script_hash"])


class ReviewThreeAnalysisTests(unittest.TestCase):
    """Named test variants and corrected region probabilities."""

    def test_fisher_probability_ordering_and_newcombe_method_10(
            self) -> None:
        self.assertAlmostEqual(
            outcome.fisher_exact_two_sided(2, 23, 9, 23), 0.0351,
            places=4)
        low, high = outcome.newcombe_risk_difference_interval(
            0, 23, 0, 23)
        self.assertAlmostEqual(low, -0.143, places=3)
        self.assertAlmostEqual(high, 0.143, places=3)
        _low, high = outcome.newcombe_risk_difference_interval(
            2, 23, 2, 23)
        self.assertAlmostEqual(high, 0.192, places=3)
        self.assertAlmostEqual(
            outcome.clopper_pearson_lower(6, 23), 0.102, places=3)
        self.assertEqual(outcome.decision_region(2, 23, 9, 23),
                         "supported")
        self.assertEqual(outcome.decision_region(0, 23, 0, 23),
                         "not_supported")
        self.assertEqual(outcome.decision_region(2, 23, 6, 23),
                         "inconclusive")

    def test_decision_region_probabilities_by_enumeration(self) -> None:
        cases = (
            (0.20, 0.50, 0.420, 0.307, 0.274),
            (0.10, 0.30, 0.228, 0.069, 0.703),
            (0.20, 0.40, 0.210, 0.321, 0.470),
        )
        for pass_rate, fail_rate, supported, not_supported, \
                inconclusive in cases:
            probabilities = outcome.decision_region_probabilities(
                pass_rate, fail_rate, 23)
            self.assertAlmostEqual(
                probabilities["supported"], supported, places=3)
            self.assertAlmostEqual(
                probabilities["not_supported"], not_supported, places=3)
            self.assertAlmostEqual(
                probabilities["inconclusive"], inconclusive, places=3)

    def test_fisher_null_rejection_is_about_half_nominal(self) -> None:
        import math
        worst = 0.0
        for step in range(1, 20):
            rate = step / 20
            rejection = 0.0
            for pass_failures in range(24):
                for fail_failures in range(24):
                    if outcome.fisher_exact_two_sided(
                            pass_failures, 23, fail_failures, 23) < 0.05:
                        rejection += (
                            math.comb(23, pass_failures)
                            * rate ** pass_failures
                            * (1 - rate) ** (23 - pass_failures)
                            * math.comb(23, fail_failures)
                            * rate ** fail_failures
                            * (1 - rate) ** (23 - fail_failures))
            worst = max(worst, rejection)
        self.assertLessEqual(worst, 0.027)
        self.assertGreater(worst, 0.02)

    def test_small_overlap_contrast_is_null_not_false(self) -> None:
        rows = synthetic_rows()
        for row in rows:
            donor = int(row["donor_id"].split("-")[1])
            row["donor_clean"] = "0" if donor >= 22 else "1"
        result = outcome.measure(rows, "saved_probability_reuse")
        self.assertEqual(result["clean_n_donors"], 22)
        self.assertLess(result["overlap_donor_fraction"], 0.20)
        self.assertIsNotNone(result["diluted_optimism_gap"])
        self.assertIsNone(result["optimism_gap"])
        self.assertIsNone(result["material_optimism"])

    def test_class_count_and_reference_bands(self) -> None:
        self.assertEqual(outcome.class_count_band(2), "2_to_4_classes")
        self.assertEqual(outcome.class_count_band(9), "5_to_9_classes")
        self.assertEqual(outcome.class_count_band(10),
                         "10_to_19_classes")
        self.assertEqual(outcome.class_count_band(50),
                         "20_or_more_classes")
        self.assertEqual(outcome.reference_level_band(0.79),
                         "reference_below_0_80")
        self.assertEqual(outcome.reference_level_band(0.80),
                         "reference_at_least_0_80")


class ReviewFourOutcomeTests(unittest.TestCase):
    """Feature route, finite values, clean flags, majority pairing."""

    def test_nonfinite_values_rejected_everywhere(self) -> None:
        for route, column in (("pred", "x_pc01"),
                              ("prob", "prob_A"),
                              ("emb", "emb_1")):
            for bad in ("nan", "inf", "-inf"):
                rows = synthetic_rows(route=route)
                rows[0][column] = bad
                operation = {
                    "pred": "saved_probability_reuse",
                    "prob": "bounded_pipeline_comparison",
                    "emb": "direct_embedding_comparison",
                }[route]
                with self.assertRaisesRegex(ValueError, "non-finite"):
                    outcome.measure(rows, operation)

    def test_partial_clean_flags_rejected(self) -> None:
        rows = synthetic_rows()
        for row in rows:
            donor = int(row["donor_id"].split("-")[1])
            if donor >= 15:
                row["donor_clean"] = ""
        with self.assertRaisesRegex(ValueError, "complete for every"):
            outcome.measure(rows, "saved_probability_reuse")
        rows = synthetic_rows()
        for row in rows:
            row["donor_clean"] = ""
        with self.assertRaisesRegex(ValueError, "complete for every"):
            outcome.measure(rows, "saved_probability_reuse")

    def test_feature_set_is_exactly_the_frozen_route(self) -> None:
        rows = synthetic_rows()
        for row in rows:
            row["x_gene"] = "1.0"
        with self.assertRaisesRegex(ValueError, "x_pc01 to x_pc50"):
            outcome.measure(rows, "saved_probability_reuse")
        rows = synthetic_rows()
        for row in rows:
            del row["x_pc50"]
        with self.assertRaisesRegex(ValueError, "x_pc01 to x_pc50"):
            outcome.measure(rows, "saved_probability_reuse")
        result = outcome.measure(synthetic_rows(),
                                 "saved_probability_reuse")
        self.assertEqual(result["reference_feature_count"], 50)
        expected = "sha256:" + hashlib.sha256(
            "\n".join(f"x_pc{index:02d}"
                      for index in range(1, 51)).encode()).hexdigest()
        self.assertEqual(result["reference_feature_names_hash"],
                         expected)
        self.assertTrue(result["outcome_input_hash"].startswith(
            "sha256:"))
        self.assertIsNone(result["embedding_dimension"])
        emb = outcome.measure(synthetic_rows(route="emb"),
                              "direct_embedding_comparison")
        self.assertEqual(emb["embedding_dimension"], 2)
        self.assertTrue(emb["embedding_names_hash"].startswith(
            "sha256:"))

    def test_majority_pairing_excludes_invented_labels(self) -> None:
        # Majority predicts A for a donor whose truth is A, A, B.
        # Its label set is A and B only. A label C invented by the
        # reference does not enter and does not lower the baseline.
        truth = ["A", "A", "B"]
        majority = ["A", "A", "A"]
        self.assertAlmostEqual(
            outcome.donor_macro_f1(truth, majority, []),
            (0.8 + 0.0) / 2)
        self.assertLess(
            outcome.donor_macro_f1(truth, majority, ["A", "A", "C"]),
            outcome.donor_macro_f1(truth, majority, []))
        result = outcome.measure(synthetic_rows(),
                                 "saved_probability_reuse")
        self.assertEqual(
            result["majority_label_set_rule"],
            "union_true_and_majority_prediction_per_donor")

    def test_reference_trainer_finishes_realistic_size(self) -> None:
        # Mechanics timing only, synthetic features. The pure
        # Python trainer did not finish this size in 60 seconds.
        import time

        import numpy as np
        rng = np.random.default_rng(20261225)
        features = rng.normal(size=(2000, 50))
        labels = [f"C{index % 10}" for index in range(2000)]
        classes = [f"C{index}" for index in range(10)]
        started = time.perf_counter()
        model = outcome.train_logistic(features, labels, classes)
        predictions = outcome.predict_logistic(
            model, features[:100], classes)
        elapsed = time.perf_counter() - started
        self.assertEqual(len(predictions), 100)
        self.assertLess(elapsed, 20.0)

    def test_clean_identity_matches_validator(self) -> None:
        result = outcome.measure(synthetic_rows(),
                                 "saved_probability_reuse")
        self.assertAlmostEqual(
            result["overlap_donor_fraction"],
            1.0 - result["clean_n_donors"] / result["n_donors"])


if __name__ == "__main__":
    unittest.main()
