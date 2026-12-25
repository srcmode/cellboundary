"""External validation kit tests.

The kit is what an external tester runs, so it is tested the way a
tester runs it: as a subprocess, in a fresh output directory, with no
network and no third-party packages. Planted scenarios must match
their recorded expectations exactly. The tester report must contain
no fixture gene, donor or label identity strings.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENV = {**os.environ, "PYTHONPATH": str(ROOT / "src")}


def run_kit(out_dir, *extra):
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "external_validation_kit.py"),
         "--out-dir", str(out_dir), *extra],
        cwd=out_dir.parent, env=ENV, text=True, capture_output=True,
        check=False, timeout=300)


class ExternalValidationKitTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name) / "out"

    def test_planted_scenarios_all_match_expected(self):
        result = run_kit(self.out)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads((self.out / "tester_report.json").read_text())
        self.assertEqual(report["scenarios_matched"],
                         len(report["scenarios"]))
        self.assertEqual(len(report["scenarios"]), 18)
        by_name = {item["scenario"]: item for item in report["scenarios"]}
        self.assertEqual(by_name["clean_pair"]["observed_overall"], "PASS")
        self.assertEqual(by_name["donor_leakage"]["observed_nonpass_gates"],
                         {"donor_leakage": "FAIL"})
        self.assertEqual(by_name["missing_genes"]["observed_overall"],
                         "UNKNOWN")
        tampered = by_name["tampered_evidence"]
        self.assertEqual(tampered["observed_overall"], "UNKNOWN")
        self.assertEqual(tampered["observed_nonpass_gates"], {})
        self.assertEqual(tampered["evidence_integrity"], "INVALID")
        self.assertEqual(report["own_cohort"], {"status": "not_run"})
        covered = set()
        for item in report["scenarios"]:
            covered.update(item["observed_nonpass_gates"])
        self.assertEqual(len(covered), 13, covered)
        self.assertEqual(by_name["benign_identical_pair"]
                         ["observed_overall"], "PASS")
        self.assertEqual(by_name["graded_truncation_small"]
                         ["observed_nonpass_gates"],
                         {"truncation": "FAIL"})
        # Success output gives the next value step and the exact
        # return destination, and names both report files.
        for phrase in ("tester_report.md", "tester_report.json",
                       "scenarios folder",
                       "--cohort your-cohort.h5ad",
                       "cellboundary explain",
                       "template=external-validation.yml",
                       "Do not attach raw patient data"):
            self.assertIn(phrase, result.stdout)
        markdown = (self.out / "tester_report.md").read_text()
        self.assertIn("only if returning this as an external tester",
                      markdown)

    def test_tester_report_has_no_fixture_identity_strings(self):
        result = run_kit(self.out)
        self.assertEqual(result.returncode, 0, result.stderr)
        for name in ("tester_report.json", "tester_report.md"):
            text = (self.out / name).read_text()
            for secret in ("ENSG1", "ENSG2", "fixture A", "fixture B"):
                self.assertNotIn(secret, text, name)
        markdown = (self.out / "tester_report.md").read_text()
        self.assertIn("UNKNOWN is not a soft pass", markdown)
        self.assertIn("Do not attach raw patient data", markdown)

    def test_refuses_to_overwrite_previous_run(self):
        self.assertEqual(run_kit(self.out).returncode, 0)
        second = run_kit(self.out)
        self.assertEqual(second.returncode, 2)

    def test_cohort_requires_checkpoint_and_existing_file(self):
        missing_checkpoint = run_kit(
            self.out, "--cohort", str(Path(self.tmp.name) / "x.h5ad"))
        self.assertEqual(missing_checkpoint.returncode, 2)
        missing_file = run_kit(
            self.out, "--cohort", str(Path(self.tmp.name) / "x.h5ad"),
            "--checkpoint", "scgpt-blood")
        self.assertEqual(missing_file.returncode, 2)

    def test_refuses_partial_previous_run(self):
        (self.out / "scenarios" / "clean_pair").mkdir(parents=True)
        self.assertEqual(run_kit(self.out).returncode, 2)

    def test_own_cohort_invalid_input_exits_two(self):
        cohort = Path(self.tmp.name) / "bad.h5ad"
        cohort.write_bytes(b"not hdf5")
        result = run_kit(self.out, "--cohort", str(cohort),
                         "--checkpoint", "scgpt-blood")
        self.assertEqual(result.returncode, 2, result.stderr)
        report = json.loads((self.out / "tester_report.json").read_text())
        self.assertEqual(report["own_cohort"]["status"], "invalid_input")

    def test_protocol_records_success_criteria_in_advance(self):
        protocol = (ROOT / "docs" / "external_validation.md").read_text()
        self.assertIn("recorded here before testers are recruited", protocol)
        self.assertIn("at least three testers", protocol)
        self.assertIn("not biological", protocol)
        template = (ROOT / ".github" / "ISSUE_TEMPLATE"
                    / "external-validation.yml").read_text()
        self.assertIn("do not attach raw patient data", template)


if __name__ == "__main__":
    unittest.main()
