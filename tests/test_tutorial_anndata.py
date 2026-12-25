"""AnnData tutorial tests.

The tutorial is the first-user surface, so it is tested the way a
first user runs it: as a subprocess, no network. With h5py installed
it must inspect a synthetic cohort redacted; without h5py it must say
so clearly and demonstrate the synthetic manifest-pair path instead.
Synthetic fixtures are software demonstrations, not biological
evidence.
"""

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENV = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
HAVE_H5PY = importlib.util.find_spec("h5py") is not None
HAVE_ANNDATA = importlib.util.find_spec("anndata") is not None


def run_tutorial(out_dir, *extra):
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "tutorial_anndata.py"),
         "--out-dir", str(out_dir), *extra],
        cwd=ROOT, env=ENV, text=True, capture_output=True,
        check=False, timeout=300)


class TutorialTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name) / "out"

    def test_tutorial_completes_and_teaches_unknown(self):
        result = run_tutorial(self.out)
        self.assertEqual(result.returncode, 0, result.stderr)
        summary = (self.out / "tutorial_summary.md").read_text()
        self.assertIn("UNKNOWN means the proof is not there", summary)
        self.assertIn("not a soft pass", summary)
        self.assertIn("No checkpoint vocabulary is", summary)
        self.assertIn("not biological evidence", summary)
        # anndata itself is optional. Inspect reads h5ad metadata
        # through h5py, so the tutorial must complete and report
        # availability honestly whether anndata is present or not.
        # Plain first lines. AnnData is optional either way, and
        # without h5py the output names the h5ad extra install
        # that makes the first run touch an h5ad file.
        self.assertIn("AnnData itself is optional", result.stdout)
        if not HAVE_H5PY:
            self.assertIn('python3 -m pip install ".[h5ad]"',
                          result.stdout)
        # Documented output contract on every path.
        root_report = json.loads((self.out / "report.json").read_text())
        self.assertEqual(len(root_report["gates"]), 13)
        self.assertTrue((self.out / "report.md").is_file())
        ci = subprocess.run(
            [sys.executable,
             str(ROOT / "scripts" / "preflight_ci_summary.py"),
             str(self.out / "report.json")],
            cwd=ROOT, env=ENV, text=True, capture_output=True,
            check=False, timeout=120)
        expected = {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}
        self.assertEqual(
            ci.returncode,
            expected[root_report["overall_disposition"]], ci.stderr)
        if HAVE_H5PY:
            self.assertIn("synthetic cohort inspect", summary)
            report = json.loads(
                (self.out / "inspect" / "report.json").read_text())
            self.assertEqual(len(report["gates"]), 13)
            gates = {g["gate"]: g["result"] for g in report["gates"]}
            # No vocabulary file is supplied or invented, so exact
            # overlap stays UNKNOWN. One synthetic cell exceeds the
            # scgpt-blood gene-token limit before vocabulary mapping,
            # which is exposure UNKNOWN, not a measured FAIL.
            self.assertEqual(gates["gene_vocabulary"], "UNKNOWN")
            self.assertEqual(gates["truncation"], "UNKNOWN")
            self.assertIn("evidence that would change this", result.stdout)
        else:
            self.assertIn("h5py is not installed", result.stdout)
            self.assertIn("synthetic manifest-pair fallback", summary)
            self.assertIn("clean pair", result.stdout)
            self.assertIn("planted donor leakage", result.stdout)
            self.assertIn("donor_leakage: FAIL", result.stdout)
            self.assertIn("Overall disposition: PASS", result.stdout)
            # Fallback root report is the synthetic leakage scenario,
            # labelled synthetic inside the report itself.
            self.assertEqual(root_report["overall_disposition"], "FAIL")
            self.assertTrue(any("Synthetic tutorial fixture" in w
                                for w in root_report["warnings"]))
            self.assertIn("Synthetic tutorial report",
                          (self.out / "report.md").read_text())
            clean = json.loads((self.out / "synthetic_pair"
                                / "clean_pair_report.json").read_text())
            self.assertEqual(clean["overall_disposition"], "PASS")
            self.assertTrue(any("Synthetic tutorial fixture" in w
                                for w in clean["warnings"]))
            # Summary points at the clean PASS and at a report
            # with an UNKNOWN queue, not at explaining the FAIL.
            self.assertIn("clean_pair_report.md", summary)
            self.assertIn("samples/inspect_report.json", summary)

    def test_missing_cohort_is_invalid_input(self):
        result = run_tutorial(
            self.out, "--cohort", str(Path(self.tmp.name) / "nope.h5ad"))
        self.assertEqual(result.returncode, 2)

    def test_refuses_to_overwrite_without_force(self):
        self.assertEqual(run_tutorial(self.out).returncode, 0)
        self.assertEqual(run_tutorial(self.out).returncode, 2)
        self.assertEqual(run_tutorial(self.out, "--force").returncode, 0)

    def test_tutorial_doc_covers_gates_and_limits(self):
        doc = (ROOT / "docs" / "tutorial_anndata.md").read_text()
        for gate in ("manifest_completeness", "gene_vocabulary",
                     "donor_leakage", "pretraining_overlap",
                     "artifact_compatibility"):
            self.assertIn(gate, doc)
        self.assertIn("UNKNOWN means the proof is not there", doc)
        self.assertIn("--checkpoint-vocab", doc)
        self.assertIn("preflight_ci_summary.py", doc)
        self.assertIn("tutorial-out/report.json", doc)
        self.assertIn("How to resolve UNKNOWN", doc)
        self.assertIn("cellboundary explain", doc)
        self.assertIn("do not attach raw patient data", doc.lower())


if __name__ == "__main__":
    unittest.main()
