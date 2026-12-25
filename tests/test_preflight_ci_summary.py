"""CI summary hook tests: exit codes are the contract.

0 PASS, 10 FAIL, 11 UNKNOWN, 2 invalid. UNKNOWN blocks with its own
code. The summary applies the same strict report contract as
explain and verify-report, so reports here are real reports from
the engine, not hand shaped stand ins. A tampered report that the
product would reject must not print a gate table in CI either.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.transfer_preflight import run_preflight  # noqa: E402
from cellboundary.validation_kit import (  # noqa: E402
    GATE_EVIDENCE_REF, complete_manifest, write_evidence)


class PreflightCiSummaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        write_evidence(self.dir)
        self.reference = complete_manifest()
        self.candidate = copy.deepcopy(self.reference)
        self.candidate["artifact_id"] = "kit-fixture-b"

    def make_report(self, candidate=None):
        return run_preflight(
            self.reference, candidate or self.candidate,
            operation="direct_embedding_comparison",
            evidence_base=self.dir)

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
        result = self.run_summary(self.make_report())
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("overall: PASS", result.stdout)
        self.assertIn("gene_vocabulary: PASS", result.stdout)
        self.assertIn("| donor_leakage | PASS |", result.stdout)

    def test_fail_exits_10_with_corrective_action(self):
        candidate = copy.deepcopy(self.candidate)
        candidate["preprocessing"]["input_scale"] = "log1p_normalized"
        result = self.run_summary(self.make_report(candidate))
        self.assertEqual(result.returncode, 10, result.stderr)
        self.assertIn("input_scale: FAIL --", result.stdout)

    def test_unknown_exits_11_and_is_not_a_soft_pass(self):
        candidate = copy.deepcopy(self.candidate)
        candidate.pop("genes")
        result = self.run_summary(self.make_report(candidate))
        self.assertEqual(result.returncode, 11, result.stderr)
        self.assertIn("not a soft pass", result.stdout)

    def test_unknown_overall_with_all_gates_pass_still_blocks(self):
        # Tampered evidence shape: gates pass, overall UNKNOWN
        # because evidence is not VERIFIED. CI must still block,
        # with code 11. The report itself is valid, so the gate
        # table may print.
        (self.dir / GATE_EVIDENCE_REF).write_text("tampered\n")
        report = self.make_report()
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        result = self.run_summary(report)
        self.assertEqual(result.returncode, 11, result.stderr)

    def test_tampered_gate_results_are_invalid(self):
        # Every gate edited to PASS on a report whose overall
        # stays UNKNOWN. Explain and verify reject this. The CI
        # summary must too, and must not print the edited table.
        report = json.loads(
            (ROOT / "samples" / "inspect_report.json").read_text())
        for gate in report["gates"]:
            gate["result"] = "PASS"
        result = self.run_summary(report)
        self.assertEqual(result.returncode, 2)
        self.assertIn("invalid report", result.stderr)
        self.assertNotIn("gene_vocabulary: PASS", result.stdout)

    def test_added_fields_are_invalid(self):
        for extra in ({"trust_score": 0.99},
                      {"junk": "x" * 2_000_000}):
            report = self.make_report()
            report.update(extra)
            result = self.run_summary(report)
            self.assertEqual(result.returncode, 2, list(extra))
            self.assertIn("invalid report", result.stderr)

    def test_inconsistent_pass_is_invalid(self):
        report = self.make_report()
        report["gates"][0]["result"] = "UNKNOWN"
        result = self.run_summary(report)
        self.assertEqual(result.returncode, 2)
        self.assertIn("invalid report", result.stderr)

    def test_malformed_reports_exit_2(self):
        for bad in ("not json", "[]", json.dumps({"gates": []}),
                    json.dumps({"overall_disposition": "PASS",
                                "gates": [{"gate": "g",
                                           "result": "PASS"}]})):
            result = self.run_summary(bad)
            self.assertEqual(result.returncode, 2, bad)

    def test_missing_file_exits_2_without_errno(self):
        result = subprocess.run(
            [sys.executable,
             str(ROOT / "scripts" / "preflight_ci_summary.py"),
             str(self.dir / "absent.json")],
            cwd=ROOT, text=True, capture_output=True, check=False,
            timeout=60)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Errno", result.stderr)

    def test_directory_report_exits_2_without_errno_or_fd(self):
        result = subprocess.run(
            [sys.executable,
             str(ROOT / "scripts" / "preflight_ci_summary.py"),
             str(self.dir)],
            cwd=ROOT, text=True, capture_output=True, check=False,
            timeout=60)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Errno", result.stderr)
        self.assertIn("not a regular file", result.stderr)

    def test_github_step_summary_file_is_appended(self):
        candidate = copy.deepcopy(self.candidate)
        candidate["truncation"].update(
            truncated_cells=100, label_flip_cells=20,
            excess_genes_median=10,
            truncated_counts_by_label={"A": 50, "B": 50},
            flip_counts_by_label={"A": 10, "B": 10})
        summary = self.dir / "summary.md"
        summary.write_text("previous step\n")
        result = self.run_summary(
            self.make_report(candidate),
            env_extra={"GITHUB_STEP_SUMMARY": str(summary)})
        self.assertEqual(result.returncode, 10, result.stderr)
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
