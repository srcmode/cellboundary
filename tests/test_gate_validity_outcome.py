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
                "x_1": "1.0" if label == "A" else "-1.0",
                "x_2": "0.1" if cell % 3 else "-0.1",
            }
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
        self.assertGreater(result["optimism_gap"], 0)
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
        self.assertIsNone(result["clean_n_donors"])

    def test_too_few_donors_rejected(self) -> None:
        with self.assertRaises(ValueError):
            outcome.measure(synthetic_rows(n_donors=12),
                            "saved_probability_reuse")

    def test_low_cell_donors_removed_and_counted(self) -> None:
        rows = synthetic_rows()
        rows += [{"donor_id": "donor-tiny", "label": "A",
                  "donor_clean": "1", "x_1": "1.0", "x_2": "0.0",
                  "transfer_pred": "A"}] * 10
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
            self.assertFalse(measured["reproducibility_failure"])
        self_hash = subprocess.run(
            [sys.executable, str(SCRIPT), "self-hash"],
            capture_output=True, text=True)
        self.assertEqual(self_hash.returncode, 0)
        template = json.loads(TEMPLATE.read_text(encoding="utf-8"))
        self.assertEqual(self_hash.stdout.strip(),
                         template["outcome_script"]["script_hash"])


if __name__ == "__main__":
    unittest.main()
