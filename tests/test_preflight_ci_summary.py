"""CI summary hook tests: exit codes are the contract.

0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid. UNKNOWN blocks with its own
code. A report claiming overall PASS while a gate is not PASS is
invalid input, never trusted.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def make_report(overall, gate_results):
    return {
        "overall_disposition": overall,
        "gates": [
            {"gate": name, "result": result,
             "findings": [f"{name} finding"],
             "missing_information": [] if result == "PASS" else [f"{name}.evidence"],
             "corrective_actions": [] if result == "PASS"
             else [f"Fix {name} with source evidence."]}
            for name, result in gate_results
        ],
    }


class PreflightCiSummaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def run_summary(self, report, *extra, env_extra=None):
        path = self.dir / "report.json"
        if isinstance(report, str):
            path.write_text(report)
        else:
            path.write_text(json.dumps(report))
        env = {**os.environ}
        env.pop("GITHUB_STEP_SUMMARY", None)
        env.update(env_extra or {})
        return subprocess.run(
            [sys.executable,
             str(ROOT / "scripts" / "preflight_ci_summary.py"),
             str(path), *extra],
            cwd=ROOT, env=env, text=True, capture_output=True,
            check=False, timeout=60)

    def test_pass_exits_0(self):
        gates = ("manifest_completeness", "cell_identity", "gene_vocabulary", "input_scale", "checkpoint", "truncation", "label_compatibility", "label_rejection", "donor_leakage", "pretraining_overlap", "batch_confounders", "stability", "artifact_compatibility")
        result = self.run_summary(make_report(
            "PASS", [(name, "PASS") for name in gates]))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("overall: PASS", result.stdout)
        self.assertIn("gene_vocabulary: PASS", result.stdout)
        self.assertIn("| donor_leakage | PASS |", result.stdout)

    def test_fail_exits_10_with_corrective_action(self):
        result = self.run_summary(make_report(
            "FAIL", [("gene_vocabulary", "PASS"),
                     ("donor_leakage", "FAIL")]))
        self.assertEqual(result.returncode, 10)
        self.assertIn("donor_leakage: FAIL -- Fix donor_leakage",
                      result.stdout)

    def test_unknown_exits_11_and_is_not_a_soft_pass(self):
        result = self.run_summary(make_report(
            "UNKNOWN", [("gene_vocabulary", "UNKNOWN")]))
        self.assertEqual(result.returncode, 11)
        self.assertIn("not a soft pass", result.stdout)

    def test_unknown_overall_with_all_gates_pass_still_blocks(self):
        # Tampered-evidence shape: gates pass, overall UNKNOWN because
        # evidence is not VERIFIED. CI must still block, with code 11.
        result = self.run_summary(make_report(
            "UNKNOWN", [("gene_vocabulary", "PASS")]))
        self.assertEqual(result.returncode, 11)

    def test_inconsistent_pass_is_invalid(self):
        result = self.run_summary(make_report(
            "PASS", [("donor_leakage", "UNKNOWN")]))
        self.assertEqual(result.returncode, 2)
        self.assertIn("invalid report", result.stderr)

    def test_malformed_reports_exit_2(self):
        for bad in ("not json", "[]", json.dumps({"gates": []}),
                    json.dumps(make_report("MAYBE", [("g", "PASS")])),
                    json.dumps(make_report("PASS", [("g", "MAYBE")]))):
            result = self.run_summary(bad)
            self.assertEqual(result.returncode, 2, bad)

    def test_missing_file_exits_2(self):
        result = subprocess.run(
            [sys.executable,
             str(ROOT / "scripts" / "preflight_ci_summary.py"),
             str(self.dir / "absent.json")],
            cwd=ROOT, text=True, capture_output=True, check=False,
            timeout=60)
        self.assertEqual(result.returncode, 2)

    def test_github_step_summary_file_is_appended(self):
        summary = self.dir / "summary.md"
        summary.write_text("previous step\n")
        result = self.run_summary(
            make_report("FAIL", [("truncation", "FAIL")]),
            env_extra={"GITHUB_STEP_SUMMARY": str(summary)})
        self.assertEqual(result.returncode, 10)
        text = summary.read_text()
        self.assertIn("previous step", text)
        self.assertIn("## CellBoundary preflight", text)
        self.assertIn("| truncation | FAIL |", text)
        # Markdown went to the file, not duplicated on stdout.
        self.assertNotIn("## CellBoundary preflight", result.stdout)

    def test_sample_inspect_report_exits_11(self):
        result = subprocess.run(
            [sys.executable,
             str(ROOT / "scripts" / "preflight_ci_summary.py"),
             str(ROOT / "samples" / "inspect_report.json")],
            cwd=ROOT, env={k: v for k, v in os.environ.items()
                           if k != "GITHUB_STEP_SUMMARY"},
            text=True, capture_output=True, check=False, timeout=60)
        self.assertEqual(result.returncode, 11, result.stderr)
        self.assertIn("overall: UNKNOWN", result.stdout)
        self.assertIn("truncation: UNKNOWN", result.stdout)


if __name__ == "__main__":
    unittest.main()
