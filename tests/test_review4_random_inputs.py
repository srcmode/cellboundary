"""Regression tests for the fourth review, random inputs lane.

Each test names the finding it covers. Probes are malformed or
mutated inputs made for the review. No biological claim rests on
them.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.checkpoint_verification import (  # noqa: E402
    load_vocabulary_metadata)
from cellboundary.manifest_builder import (  # noqa: E402
    BuilderOptions, build_manifest)
from cellboundary.remediation import (  # noqa: E402
    invalid_disposition_records, render_remediation,
    unknown_disposition)
from cellboundary.transfer_preflight import (  # noqa: E402
    run_preflight, validate_manifest, validate_report)


def run_cli(*args, cwd=None):
    env = {**os.environ,
           "PYTHONPATH": str(ROOT / "src") + os.pathsep
           + os.environ.get("PYTHONPATH", "")}
    return subprocess.run(
        [sys.executable, "-m", "cellboundary", *args],
        cwd=cwd or ROOT, env=env, text=True, capture_output=True,
        check=False, timeout=120)


class Review4RandomInputsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def test_real_cohort_doc_verify_expectation(self):
        # Finding 2. The doc promised verify exit 0 and VERIFIED.
        # An unsigned report is CONSISTENT_UNAUTHENTICATED, exit 12.
        text = (ROOT / "docs" / "real_cohort_run.md").read_text()
        self.assertIn("verify-report 12", text)
        self.assertIn("CONSISTENT_UNAUTHENTICATED", text)
        self.assertIn("--consistency-only", text)
        self.assertIn("--expected-report-sha256", text)
        self.assertNotIn("verify-report 0", text)
        self.assertNotIn("VERIFIED by independent recomputation", text)

    def test_json_vocabulary_with_text_suffix_is_rejected(self):
        # Finding 3. Identical bytes, wrong suffix, used to match
        # nothing and fail the cohort. Now the format problem is
        # named before any verdict.
        for name, content in (
                ("vocab.txt", '["ENSG1", "ENSG2"]'),
                ("vocab.txt", "{no"),
                ("vocab", '{"ENSG1": 0, "ENSG2": 1}'),
                ("vocab.csv", '["ENSG1"]')):
            path = self.dir / name
            path.write_text(content)
            with self.assertRaises(ValueError) as caught:
                load_vocabulary_metadata(path)
            self.assertIn("looks like JSON", str(caught.exception))
            self.assertIn(".json", str(caught.exception))

    def test_text_vocabulary_still_loads(self):
        # Finding 3 guard. A plain list, including a special token
        # first line, is still a text vocabulary.
        path = self.dir / "vocab.txt"
        path.write_text("[PAD]\nENSG1\nENSG2\n")
        metadata = load_vocabulary_metadata(path)
        self.assertEqual(metadata["genes"], ["[PAD]", "ENSG1", "ENSG2"])
        good = self.dir / "vocab.json"
        good.write_text('["ENSG1", "ENSG2"]')
        self.assertEqual(load_vocabulary_metadata(good)["genes"],
                         ["ENSG1", "ENSG2"])

    def test_invalid_waiver_dispositions_are_named(self):
        # Finding 4. A bare string record, an unrecognised status,
        # and a record under an unknown gate name all used to be
        # dropped in silence.
        disposition = unknown_disposition(
            "gene_vocabulary", {"gene_vocabulary": "waived"})
        self.assertTrue(disposition["blocking"])
        self.assertFalse(disposition["waived"])
        self.assertTrue(any("not an object" in error
                            for error in disposition["waiver_errors"]))

        disposition = unknown_disposition(
            "gene_vocabulary",
            {"gene_vocabulary": {"waiver_status": "waived"}})
        self.assertTrue(disposition["blocking"])
        self.assertTrue(any("not recognised" in error
                            for error in disposition["waiver_errors"]))

        report = json.loads(
            (ROOT / "samples" / "inspect_report.json").read_text())
        report["unknown_dispositions"] = {
            "gene_vocabulary": "waived",
            "no_such_gate": {"waiver_status": "approved"},
        }
        problems = invalid_disposition_records(report)
        self.assertTrue(any("gene_vocabulary" in p for p in problems))
        self.assertTrue(any("no_such_gate" in p for p in problems))
        text = render_remediation(report)
        self.assertIn("Invalid disposition records", text)
        self.assertIn("gene_vocabulary", text)
        payload = json.loads(render_remediation(report, "json"))
        self.assertTrue(payload["invalid_disposition_records"])

    def test_explain_dispositions_file_names_invalid_record(self):
        # Finding 4 through the CLI. Exit code still follows the
        # report. The invalid record is named, not honoured.
        dispositions = self.dir / "dispositions.json"
        dispositions.write_text(json.dumps({"gene_vocabulary": "waived"}))
        result = run_cli(
            "explain", str(ROOT / "samples" / "inspect_report.json"),
            "--dispositions", str(dispositions))
        self.assertEqual(result.returncode, 11, result.stderr)
        self.assertIn("Invalid disposition records", result.stdout)
        self.assertIn("not an object", result.stdout)

    def test_blank_gene_identifier_produces_a_report(self):
        # Finding 5. One blank gene identifier used to kill the
        # build with no report. Now the manifest records it as
        # found and the gene vocabulary gate fails by name.
        cohort = self.dir / "cohort.csv"
        cohort.write_text("cell_id,,GENE2\nc1,1,2\nc2,3,4\n")
        manifest, record = build_manifest(
            cohort, BuilderOptions(artifact_kind="expression_matrix"))
        self.assertEqual(validate_manifest(manifest), [])
        self.assertIn("", manifest["genes"]["ids"])
        self.assertEqual(record["genes"]["blank_gene_identifiers"], 1)
        self.assertTrue(any("blank gene identifier" in entry
                            for entry in
                            manifest["genes"]["unresolved_mappings"]))
        report = run_preflight(
            manifest, manifest, operation="cohort_to_cohort",
            evidence_base=self.dir)
        self.assertEqual(validate_report(report), [])
        gate = next(g for g in report["gates"]
                    if g["gate"] == "gene_vocabulary")
        self.assertEqual(gate["result"], "FAIL")
        self.assertTrue(any("blank" in finding
                            for finding in gate["findings"]))
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_directory_and_file_paths_have_plain_errors(self):
        # Finding 6. No errno text and no descriptor number.
        manifest = self.dir / "ref.json"
        manifest.write_text("{}")
        cases = [
            ("preflight", "--reference", str(manifest),
             "--candidate", str(self.dir),
             "--json-out", str(self.dir / "out.json"),
             "--markdown-out", str(self.dir / "out.md")),
            ("explain", str(self.dir)),
            ("verify-report", str(self.dir),
             "--evidence-base", str(self.dir)),
        ]
        for args in cases:
            result = run_cli(*args)
            self.assertEqual(result.returncode, 2, args)
            self.assertNotIn("Errno", result.stderr, args)
            self.assertIn("not a regular file", result.stderr, args)

        cohort = self.dir / "cohort.h5ad"
        cohort.write_text("not a cohort")
        existing = self.dir / "existing.json"
        existing.write_text("{}")
        result = run_cli(
            "inspect", str(cohort), "--checkpoint", "scgpt-blood",
            "--out-dir", str(existing))
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Errno", result.stderr)
        self.assertIn("existing file", result.stderr)

    def test_kit_rejects_bad_checkpoint_before_fixtures(self):
        # Finding 7. No synthetic PASS summary ahead of the error,
        # and no output directory created for a run that never ran.
        cohort = self.dir / "cohort.h5ad"
        cohort.write_text("not a cohort")
        out_dir = self.dir / "kit-out"
        result = run_cli(
            "kit", "--out-dir", str(out_dir),
            "--cohort", str(cohort), "--checkpoint", "nope")
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("Synthetic planted fixtures", result.stdout)
        self.assertNotIn("PASS", result.stdout)
        self.assertIn("unknown checkpoint nope", result.stderr)
        self.assertIn("scgpt-blood", result.stderr)
        self.assertFalse(out_dir.exists())


if __name__ == "__main__":
    unittest.main()
