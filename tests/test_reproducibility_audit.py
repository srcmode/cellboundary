import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "audit_reproducibility.py"
spec = importlib.util.spec_from_file_location("audit_reproducibility", SCRIPT)
audit_reproducibility = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit_reproducibility)


def write_experiment(root, name, metrics=None, predictions=None, extra=None):
    exp = root / "experiments" / name
    exp.mkdir(parents=True)
    if metrics is not None:
        (exp / "metrics.json").write_text(json.dumps(metrics), encoding="utf-8")
    if predictions is not None:
        (exp / "predictions.csv").write_text(predictions, encoding="utf-8")
    for filename, content in (extra or {}).items():
        (exp / filename).write_text(content, encoding="utf-8")
    return exp


PREDICTIONS = (
    "barcode,donor,label,predicted_label,correct,prob_A,prob_B\n"
    "c1,d1,A,A,True,0.9,0.1\n"
    "c2,d1,B,A,False,0.6,0.4\n"
    "c3,d2,B,B,True,0.2,0.8\n"
    "c4,d2,A,A,True,0.7,0.3\n"
)


class TestReproducibilityAudit(unittest.TestCase):
    def audit(self, root):
        return audit_reproducibility.audit(root, root / "experiments")

    def test_reproduced_metrics_and_per_donor(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_experiment(
                root, "EXP-OK",
                metrics={"primary": {"accuracy": 0.75}},
                predictions=PREDICTIONS,
            )
            report = self.audit(root)
            exp = report["experiments"][0]
            self.assertEqual(
                exp["prediction_status"], "RECOMPUTED_FROM_SAVED_PREDICTIONS")
            result = exp["prediction_recomputation"][0]["results"][0]
            self.assertEqual(result["metrics"]["n"], 4)
            self.assertEqual(result["metrics"]["accuracy"], 0.75)
            self.assertEqual(
                result["comparison"]["accuracy"]["status"], "REPRODUCED")
            self.assertEqual(result["comparison"]["accuracy"]["reported_path"],
                             "primary.accuracy")
            self.assertEqual(result["donor_summary"]["donors"], 2)
            self.assertEqual(result["saved_correct_flag_agreement_rate"], 1.0)
            prob = result["probability_metrics"]["primary"]
            self.assertLess(prob["metrics"]["max_probability_row_sum_error"], 1e-12)
            self.assertEqual(
                prob["metrics"]["argmax_matches_saved_pred_rate"], 1.0)

    def test_metric_mismatch_is_flagged_not_hidden(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_experiment(
                root, "EXP-MISMATCH",
                metrics={"primary": {"accuracy": 0.99}},
                predictions=PREDICTIONS,
            )
            result = self.audit(root)["experiments"][0][
                "prediction_recomputation"][0]["results"][0]
            comparison = result["comparison"]["accuracy"]
            self.assertEqual(comparison["status"], "MISMATCH_OR_UNMAPPED")
            self.assertAlmostEqual(comparison["abs_diff"], 0.24)

    def test_missing_predictions_are_unverified(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_experiment(root, "EXP-NONE", metrics={"accuracy": 0.5})
            (root / "experiments" / "EXP-EMPTY").mkdir()
            report = self.audit(root)
            by_name = {e["experiment"]: e for e in report["experiments"]}
            self.assertEqual(by_name["EXP-NONE"]["prediction_status"],
                             "UNVERIFIED_NO_SAVED_PREDICTIONS")
            self.assertIn("saved predictions/probabilities",
                          by_name["EXP-NONE"]["inventory"][
                              "absent_evidence_may_be_not_applicable"])
            self.assertEqual(report["summary"]["empty_experiment_dirs"],
                             ["EXP-EMPTY"])

    def test_sha256_ok_tamper_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            good = "good content\n"
            good_hash = hashlib.sha256(good.encode()).hexdigest()
            tampered_hash = hashlib.sha256(b"original\n").hexdigest()
            missing_hash = hashlib.sha256(b"absent\n").hexdigest()
            write_experiment(
                root, "EXP-SHA",
                extra={
                    "good.txt": good,
                    "tampered.txt": "changed after hashing\n",
                    "sha256sums.txt": (
                        f"{good_hash}  good.txt\n"
                        f"{tampered_hash}  tampered.txt\n"
                        f"{missing_hash}  missing.txt\n"
                        "not a checksum line\n"
                    ),
                },
            )
            exp = self.audit(root)["experiments"][0]
            statuses = {e.get("entry"): e["status"]
                        for e in exp["sha256_verification"]}
            self.assertEqual(statuses["good.txt"], "OK")
            self.assertEqual(statuses["tampered.txt"], "MISMATCH")
            self.assertEqual(statuses["missing.txt"], "MISSING_FILE")
            self.assertIn("UNPARSEABLE",
                          [e["status"] for e in exp["sha256_verification"]])

    def test_brier_average_over_classes_is_annotated(self):
        # Recomputed sum-over-classes Brier for PREDICTIONS is 0.25;
        # average over 2 classes is 0.125. A report of 0.125 must be
        # flagged as an alternative definition, not reproduced as-is.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_experiment(
                root, "EXP-BRIER",
                metrics={"primary": {"accuracy": 0.75, "brier": 0.125}},
                predictions=PREDICTIONS,
            )
            result = self.audit(root)["experiments"][0][
                "prediction_recomputation"][0]["results"][0]
            comparison = result["probability_metrics"]["primary"][
                "comparison"]["brier"]
            self.assertEqual(comparison["status"], "MISMATCH_OR_UNMAPPED")
            self.assertEqual(
                comparison["alternative_definition_match"]["definition"],
                "mean_average_over_classes")

    def test_cli_writes_json_and_markdown_to_chosen_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_experiment(
                root, "EXP-CLI",
                metrics={"primary": {"accuracy": 0.75}},
                predictions=PREDICTIONS,
            )
            out_json = root / "out" / "audit.json"
            out_md = root / "out" / "audit.md"
            exit_code = audit_reproducibility.main([
                "--root", str(root),
                "--out-json", str(out_json),
                "--out-md", str(out_md),
            ])
            self.assertEqual(exit_code, 0)
            report = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(report["summary"]["experiment_dirs"], 1)
            markdown = out_md.read_text(encoding="utf-8")
            self.assertIn("EXP-CLI", markdown)
            self.assertIn("UNVERIFIED", markdown)

    def test_cli_exit_nonzero_on_sha_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_experiment(
                root, "EXP-TAMPER",
                extra={
                    "file.txt": "changed\n",
                    "sha256sums.txt":
                        hashlib.sha256(b"original\n").hexdigest()
                        + "  file.txt\n",
                },
            )
            exit_code = audit_reproducibility.main([
                "--root", str(root),
                "--out-json", str(root / "audit.json"),
            ])
            self.assertEqual(exit_code, 1)


if __name__ == "__main__":
    unittest.main()
