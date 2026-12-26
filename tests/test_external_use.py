"""External user acceptance tests.

Real subprocesses only. No mocked success. A fresh virtual environment
installs a locally built wheel with no index access, then the installed
console command is exercised from a different working directory. The
manifest pair flow runs through the installed preflight subcommand.
Overall PASS requires VERIFIED evidence for every manifest schema
version. Legacy unverified evidence reports UNKNOWN.

Exit code contract under test. PASS is 0. FAIL is 10. UNKNOWN is 11.
Invalid input is 2. UNKNOWN is preserved and never reported as PASS.
"""

import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

from cellboundary.transfer_preflight import validate_report
from test_gate_edge_cases import (
    EVIDENCE_TEXT,
    GATE_EVIDENCE_REF,
    complete_manifest,
    write_evidence_files,
)
from test_packaging import build_python
from test_privacy_exports import (
    BATCH_SECRET,
    CELL_SECRET,
    DONOR_SECRET,
    GENE_SECRET,
    LABEL_SECRET,
    write_h5ad,
)

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None
    np = None

ENV = {**os.environ, "PYTHONPATH": str(ROOT / "src")}


def run(command, cwd, env=None, timeout=180):
    return subprocess.run(command, cwd=cwd, env=env or ENV, text=True,
                          capture_output=True, check=False, timeout=timeout)


def write_minimal_h5ad(path):
    with h5py.File(path, "w") as root:
        obs = root.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index",
                           data=np.array(["c1", "c2"], dtype="S"))
        var = root.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(["CD3D"], dtype="S"))
        root.create_dataset("X", data=np.zeros((2, 1)))


class ManifestPairAcceptanceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        # Real gate and pretraining evidence files under the evidence
        # base. A PASS pair must verify against these files.
        write_evidence_files(self.dir)

    def write_pair(self, mutate=None):
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        if mutate:
            mutate(reference, candidate)
        (self.dir / "ref.json").write_text(json.dumps(reference))
        (self.dir / "cand.json").write_text(json.dumps(candidate))

    def run_pair(self, operation="direct_embedding_comparison"):
        return run(
            [sys.executable, "-m", "cellboundary", "preflight",
             "--reference", str(self.dir / "ref.json"),
             "--candidate", str(self.dir / "cand.json"),
             "--operation", operation,
             "--json-out", str(self.dir / "report.json"),
             "--markdown-out", str(self.dir / "report.md"),
             "--evidence-base", str(self.dir)],
            cwd=self.dir)

    def assert_report_files(self, expected_overall):
        report = json.loads((self.dir / "report.json").read_text())
        self.assertEqual(report["overall_disposition"], expected_overall)
        self.assertEqual(len(report["gates"]), 13)
        self.assertTrue(report["schema_version"])
        self.assertEqual(validate_report(report), [])
        markdown = (self.dir / "report.md").read_text()
        self.assertIn(expected_overall, markdown)
        for item in report["gates"]:
            self.assertIn(item["gate"], markdown)
            self.assertIn(item["result"], markdown)
        return report

    def test_valid_pair_passes_exit_0_json_and_markdown(self):
        self.write_pair()
        result = self.run_pair()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("PASS", result.stdout)
        report = self.assert_report_files("PASS")
        self.assertTrue(all(g["result"] == "PASS" for g in report["gates"]))
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        self.assertEqual(report["checkpoint_compatibility"]["status"],
                         "COMPATIBLE")

    def test_incompatible_pair_fails_exit_10(self):
        self.write_pair(lambda r, c: c["preprocessing"].update(
            input_scale="log1p_normalized"))
        result = self.run_pair()
        self.assertEqual(result.returncode, 10, result.stderr)
        report = self.assert_report_files("FAIL")
        failed = [g["gate"] for g in report["gates"]
                  if g["result"] == "FAIL"]
        self.assertEqual(failed, ["input_scale"])

    def test_incomplete_pair_unknown_exit_11(self):
        self.write_pair(lambda r, c: c.pop("genes"))
        result = self.run_pair()
        self.assertEqual(result.returncode, 11, result.stderr)
        report = self.assert_report_files("UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_invalid_and_missing_inputs_exit_2_without_traceback(self):
        # Desired contract. Invalid input is exit 2, matching the
        # installed inspect command and argparse usage errors.
        self.write_pair()
        (self.dir / "cand.json").write_text("{corrupt json")
        result = self.run_pair()
        self.assertEqual(result.returncode, 2,
                         f"corrupt manifest exit {result.returncode} "
                         f"{result.stderr}")
        self.assertNotIn("Traceback", result.stderr)
        (self.dir / "cand.json").write_text(json.dumps(
            {"schema_version": "9.9", "artifact_id": "x"}))
        result = self.run_pair()
        self.assertEqual(result.returncode, 2, result.stderr)
        (self.dir / "cand.json").unlink()
        result = self.run_pair()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_output_must_not_overwrite_input_or_evidence(self):
        self.write_pair()
        for output in (self.dir / "ref.json",
                       self.dir / "pretraining-evidence.json",
                       self.dir / GATE_EVIDENCE_REF):
            result = run(
                [sys.executable,
                 str(ROOT / "scripts" / "transfer_preflight.py"),
                 "--reference", str(self.dir / "ref.json"),
                 "--candidate", str(self.dir / "cand.json"),
                 "--json-out", str(output),
                 "--markdown-out", str(self.dir / "report.md"),
                 "--evidence-base", str(self.dir)],
                cwd=self.dir)
            self.assertNotEqual(result.returncode, 0)
        # Inputs are untouched.
        self.assertEqual(
            json.loads((self.dir / "ref.json").read_text())["artifact_id"],
            "fixture-a")
        self.assertEqual(
            (self.dir / "pretraining-evidence.json").read_text(),
            EVIDENCE_TEXT)

    def test_tampered_evidence_and_manifest_change_outcome(self):
        self.write_pair()
        first = self.run_pair()
        self.assertEqual(first.returncode, 0, first.stderr)
        first_report = self.assert_report_files("PASS")
        # Tamper with the evidence bytes after the report was issued.
        (self.dir / "pretraining-evidence.json").write_text("tampered\n")
        second = self.run_pair()
        self.assertEqual(second.returncode, 10, second.stderr)
        second_report = self.assert_report_files("FAIL")
        self.assertNotEqual(first_report["run_id"], second_report["run_id"])
        # Restore evidence, then tamper with the candidate manifest.
        (self.dir / "pretraining-evidence.json").write_text(EVIDENCE_TEXT)
        candidate = json.loads((self.dir / "cand.json").read_text())
        candidate["dataset"]["version"] = "tampered"
        (self.dir / "cand.json").write_text(json.dumps(candidate))
        third = self.run_pair()
        self.assertEqual(third.returncode, 11, third.stderr)
        third_report = self.assert_report_files("UNKNOWN")
        self.assertNotEqual(first_report["run_id"], third_report["run_id"])
        # The recorded input hash no longer matches the tampered file.
        recorded = first_report["inputs"]["input_hashes"].get(
            "candidate_manifest")
        if recorded:
            actual = hashlib.sha256(
                (self.dir / "cand.json").read_bytes()).hexdigest()
            self.assertNotEqual(recorded, actual)


    def test_verify_report_command_detects_tampered_evidence(self):
        # Start from a genuine verified PASS report.
        self.write_pair()
        self.assertEqual(self.run_pair().returncode, 0)
        report = self.assert_report_files("PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        command = [sys.executable, "-m", "cellboundary", "verify-report",
                   str(self.dir / "report.json"),
                   "--evidence-base", str(self.dir)]
        # The report is unsigned. Consistency alone is not VERIFIED
        # and does not exit 0.
        result = run(command, cwd=self.dir)
        self.assertEqual(result.returncode, 12,
                         result.stdout + result.stderr)
        self.assertIn("CONSISTENT_UNAUTHENTICATED", result.stdout)
        trusted = hashlib.sha256(
            (self.dir / "report.json").read_bytes()).hexdigest()
        result = run(
            command + ["--expected-report-sha256", trusted],
            cwd=self.dir)
        self.assertEqual(result.returncode, 0,
                         result.stdout + result.stderr)
        self.assertIn("Evidence integrity VERIFIED", result.stdout)
        # Tamper with evidence bytes after the PASS report was issued.
        (self.dir / "pretraining-evidence.json").write_text("tampered\n")
        result = run(command, cwd=self.dir)
        self.assertEqual(result.returncode, 10,
                         result.stdout + result.stderr)
        self.assertIn("Evidence integrity INVALID", result.stdout)
        # Restore evidence. The same pair as legacy schema 1.0 without
        # provenance is unverified and reports UNKNOWN overall.
        write_evidence_files(self.dir)
        def legacy(reference, candidate):
            for manifest in (reference, candidate):
                manifest["schema_version"] = "1.0"
                manifest.pop("evidence_provenance")
        self.write_pair(legacy)
        self.assertEqual(self.run_pair().returncode, 11)
        legacy_report = self.assert_report_files("UNKNOWN")
        self.assertTrue(all(g["result"] == "PASS"
                            for g in legacy_report["gates"]))
        self.assertEqual(legacy_report["evidence_integrity"]["status"],
                         "UNVERIFIED")
        result = run(command, cwd=self.dir)
        self.assertEqual(result.returncode, 11,
                         result.stdout + result.stderr)
        self.assertIn("Evidence integrity UNVERIFIED", result.stdout)

    def test_migrate_report_command_preserves_unknown(self):
        # Genuine verified PASS first. Stripped to the legacy 1.2
        # contract it is a legacy PASS report with no evidence section.
        self.write_pair()
        self.assertEqual(self.run_pair().returncode, 0)
        genuine = self.assert_report_files("PASS")
        self.assertEqual(genuine["evidence_integrity"]["status"], "VERIFIED")
        legacy_report = copy.deepcopy(genuine)
        for field in ("generated_at", "framework", "identities",
                      "evidence_integrity", "checkpoint_compatibility",
                      "report_quality", "reason_codes"):
            legacy_report.pop(field)
        legacy_report["schema_version"] = "1.2"
        for item in legacy_report["gates"]:
            item.pop("critical")
            item.pop("reason_codes")
        legacy_report["reproducibility"] = {
            "engine": "cellboundary.transfer_preflight",
            "schema_version": "1.2",
            "engine_version": "1.2",
            "deterministic_run_id": "legacy fixture",
            "foundation_inference_run": False,
            "network_used": False,
        }
        self.assertEqual(validate_report(legacy_report), [])
        (self.dir / "legacy-report.json").write_text(
            json.dumps(legacy_report))
        migrated = self.dir / "migrated.json"
        result = run(
            [sys.executable, "-m", "cellboundary", "migrate-report",
             str(self.dir / "legacy-report.json"), "--out", str(migrated)],
            cwd=self.dir)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        report = json.loads(migrated.read_text())
        # Migration must not invent verified evidence or compatibility.
        # A legacy PASS becomes UNKNOWN.
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertEqual(report["evidence_integrity"]["status"],
                         "UNVERIFIED")
        self.assertEqual(report["checkpoint_compatibility"]["status"],
                         "UNKNOWN")
        self.assertEqual(validate_report(report), [])
        same = run(
            [sys.executable, "-m", "cellboundary", "migrate-report",
             str(self.dir / "legacy-report.json"),
             "--out", str(self.dir / "legacy-report.json")],
            cwd=self.dir)
        self.assertEqual(same.returncode, 2, same.stdout + same.stderr)

    def test_tampered_report_json_detected(self):
        self.write_pair()
        self.assertEqual(self.run_pair().returncode, 0)
        genuine = self.assert_report_files("PASS")
        self.assertEqual(genuine["evidence_integrity"]["status"], "VERIFIED")
        report = json.loads((self.dir / "report.json").read_text())
        report["overall_disposition"] = "FAIL"
        self.assertTrue(validate_report(report))
        report = json.loads((self.dir / "report.json").read_text())
        report["gates"][0]["result"] = "UNKNOWN"
        self.assertTrue(validate_report(report))


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class InspectAcceptanceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.cohort = self.dir / "cohort.h5ad"
        write_h5ad(self.cohort, uns_secrets=False)

    def inspect(self, cohort=None, checkpoint="scgpt-blood", extra=(),
                out_name="out"):
        return run(
            [sys.executable, "-m", "cellboundary", "inspect",
             str(cohort or self.cohort), "--checkpoint", checkpoint,
             "--out-dir", str(self.dir / out_name), *extra],
            cwd=self.dir)

    def test_valid_cohort_report_json_markdown_and_exit_code(self):
        result = self.inspect()
        self.assertIn(result.returncode, (10, 11), result.stderr)
        self.assertIn("X count values were not read", result.stdout)
        self.assertIn("Overall", result.stdout)
        out = self.dir / "out"
        self.assertEqual(
            {path.name for path in out.iterdir()},
            {"candidate_manifest.json", "checkpoint_contract_manifest.json",
             "evidence_integrity.json", "evidence_plan.md",
             "inspect_record.json",
             "report.json", "report.md"})
        report = json.loads((out / "report.json").read_text())
        record = json.loads((out / "inspect_record.json").read_text())
        self.assertEqual(len(report["gates"]), 13)
        self.assertEqual(validate_report(report), [])
        # Inspect can never truthfully PASS without supplied evidence.
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertEqual(record["exit_code"], result.returncode)
        self.assertEqual(record["vocabulary_overlap"]["status"], "UNKNOWN")
        self.assertFalse(record["x_values_read"])
        self.assertFalse(record["network_used"])
        markdown = (out / "report.md").read_text()
        for item in report["gates"]:
            self.assertIn(item["gate"], markdown)
        combined = "".join(path.read_text() for path in sorted(out.iterdir()))
        for secret in (CELL_SECRET, DONOR_SECRET, BATCH_SECRET, "999999"):
            self.assertNotIn(secret, combined)

    def test_incomplete_cohort_unknown_exit_11(self):
        minimal = self.dir / "minimal.h5ad"
        write_minimal_h5ad(minimal)
        result = self.inspect(cohort=minimal, out_name="minimal-out")
        self.assertEqual(result.returncode, 11, result.stderr)
        report = json.loads(
            (self.dir / "minimal-out" / "report.json").read_text())
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertTrue(all(g["result"] in {"UNKNOWN", "PASS"}
                            for g in report["gates"]))
        self.assertTrue(any(g["result"] == "UNKNOWN"
                            for g in report["gates"]))

    def test_incompatible_vocab_and_scale_fail_exit_10(self):
        vocab = self.dir / "vocab.json"
        vocab.write_text(json.dumps({"<pad>": 0, "OTHERGENE": 1}))
        result = self.inspect(extra=("--checkpoint-vocab", str(vocab),
                                     "--input-scale", "raw_counts"),
                              out_name="incompatible-out")
        self.assertEqual(result.returncode, 10, result.stderr)
        report = json.loads(
            (self.dir / "incompatible-out" / "report.json").read_text())
        gates = {g["gate"]: g["result"] for g in report["gates"]}
        self.assertEqual(gates["gene_vocabulary"], "FAIL")
        self.assertEqual(gates["input_scale"], "FAIL")

    def test_invalid_missing_and_usage_errors_exit_2(self):
        corrupt = self.dir / "corrupt.h5ad"
        corrupt.write_bytes(b"not an hdf5 file")
        cases = [
            [sys.executable, "-m", "cellboundary"],
            [sys.executable, "-m", "cellboundary", "inspect"],
            [sys.executable, "-m", "cellboundary", "inspect",
             str(self.dir / "absent.h5ad"), "--checkpoint", "scgpt-blood"],
            [sys.executable, "-m", "cellboundary", "inspect",
             str(self.cohort), "--checkpoint", "not-a-checkpoint"],
            [sys.executable, "-m", "cellboundary", "inspect",
             str(corrupt), "--checkpoint", "scgpt-blood"],
            [sys.executable, "-m", "cellboundary", "inspect",
             str(self.dir / "cohort.txt"), "--checkpoint", "scgpt-blood"],
            [sys.executable, "-m", "cellboundary", "inspect",
             str(self.cohort), "--checkpoint", "scgpt-blood",
             "--checkpoint-vocab", str(self.dir / "absent-vocab.json")],
            [sys.executable, "-m", "cellboundary", "inspect",
             str(self.cohort), "--checkpoint", "scgpt-blood",
             "--input-scale", "counts-ish"],
        ]
        for command in cases:
            with self.subTest(command=command[3:]):
                result = run(command, cwd=self.dir)
                self.assertEqual(result.returncode, 2,
                                 f"{command} gave {result.returncode} "
                                 f"{result.stdout} {result.stderr}")
                self.assertNotIn("Traceback", result.stderr)

    def test_help_exit_0_and_version_available(self):
        result = run([sys.executable, "-m", "cellboundary", "--help"],
                     cwd=self.dir)
        self.assertEqual(result.returncode, 0, result.stderr)
        for name in ("inspect", "preflight", "auto", "manifest",
                     "verify-report", "migrate-report", "schemas"):
            self.assertIn(name, result.stdout)
        for name in ("inspect", "preflight", "auto", "manifest",
                     "verify-report", "migrate-report", "schemas"):
            result = run([sys.executable, "-m", "cellboundary", name,
                          "--help"], cwd=self.dir)
            self.assertEqual(result.returncode, 0,
                             f"{name} help gave {result.returncode} "
                             f"{result.stderr}")
            self.assertIn(name, result.stdout)
        # Desired behaviour. External users and CI need a version.
        result = run([sys.executable, "-m", "cellboundary", "--version"],
                     cwd=self.dir)
        self.assertEqual(result.returncode, 0,
                         f"--version gave {result.returncode} {result.stderr}")
        self.assertTrue(result.stdout.strip())

    def test_redacted_inspect_privacy(self):
        result = self.inspect(extra=("--redacted",), out_name="redacted-out")
        self.assertIn(result.returncode, (10, 11), result.stderr)
        out = self.dir / "redacted-out"
        combined = "".join(path.read_text() for path in sorted(out.iterdir()))
        combined += result.stdout + result.stderr
        for secret in (CELL_SECRET, DONOR_SECRET, BATCH_SECRET, LABEL_SECRET,
                       GENE_SECRET, "999999"):
            self.assertNotIn(secret, combined)

    def test_auto_accepts_per_side_column_options(self):
        # Two cohorts from different studies rarely share metadata
        # schemas. A stranger's first guess, per side columns,
        # must parse instead of erroring.
        result = run(
            [sys.executable, "-m", "cellboundary", "auto",
             "--reference", str(self.cohort),
             "--candidate", str(self.cohort),
             "--reference-label-column", "cell_type",
             "--candidate-donor-column", "donor_id",
             "--candidate-label-column", "cell_type",
             "--out-dir", str(self.dir / "auto-sides")],
            cwd=self.dir)
        self.assertIn(result.returncode, (0, 10, 11), result.stderr)
        self.assertNotIn("unrecognized arguments", result.stderr)

    def test_auto_pair_missing_artifact_no_report(self):
        out = self.dir / "auto-out"
        result = run(
            [sys.executable, str(ROOT / "scripts" / "transfer_preflight_auto.py"),
             "--reference", str(self.cohort),
             "--candidate", str(self.dir / "absent.h5ad"),
             "--out-dir", str(out)],
            cwd=self.dir)
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn("Traceback", result.stderr)
        self.assertFalse((out / "report.json").exists())


class InstallationAcceptanceTests(unittest.TestCase):
    """Build a wheel and install it into a fresh environment.

    The wheel install itself uses no index. Building uses the
    pinned build tools from requirements-dev.txt, fetched into a
    throwaway venv when the ambient setuptools predates the SPDX
    licence floor, so this test runs in the active CI job instead
    of skipping there.
    """

    def build_interpreter(self):
        candidates = [sys.executable, shutil.which("python3"),
                      "/usr/bin/python3"]
        for candidate in candidates:
            if not candidate:
                continue
            probe = subprocess.run(
                [candidate, "-c", "import setuptools, wheel, pip; "
                 "assert int(setuptools.__version__.split('.')[0]) >= 77"],
                text=True, capture_output=True, check=False)
            if probe.returncode == 0:
                return candidate
        return None

    def test_wheel_installs_and_console_command_runs_elsewhere(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            builder = self.build_interpreter() or build_python(work)
            # Copy only distributable source so the build cannot borrow
            # experiments, data or the development virtual environment.
            source = work / "source"
            source.mkdir()
            for name in ("pyproject.toml", "README.md", "LICENSE"):
                shutil.copy2(ROOT / name, source / name)
            if (ROOT / "MANIFEST.in").exists():
                shutil.copy2(ROOT / "MANIFEST.in", source / "MANIFEST.in")
            shutil.copytree(ROOT / "src", source / "src",
                            ignore=shutil.ignore_patterns("__pycache__"))
            dist = work / "dist"
            dist.mkdir()
            build = run(
                [builder, "-m", "pip", "wheel", str(source),
                 "--no-deps", "--no-build-isolation", "--no-index",
                 "-w", str(dist)],
                cwd=work, env={**os.environ, "PIP_DISABLE_PIP_VERSION_CHECK": "1"})
            self.assertEqual(build.returncode, 0,
                             build.stdout + build.stderr)
            wheels = list(dist.glob("cellboundary-*.whl"))
            self.assertEqual(len(wheels), 1, list(dist.iterdir()))
            with zipfile.ZipFile(wheels[0]) as archive:
                names = archive.namelist()
            self.assertIn("cellboundary/cli.py", names)
            self.assertIn("cellboundary/transfer_preflight.py", names)
            self.assertFalse(any(name.startswith("experiments/")
                                 for name in names))
            self.assertFalse(any(name.endswith(".h5ad") for name in names))

            venv = work / "venv"
            create = run([sys.executable, "-m", "venv", str(venv)], cwd=work)
            self.assertEqual(create.returncode, 0, create.stderr)
            venv_python = venv / "bin" / "python"
            console = venv / "bin" / "cellboundary"
            install = run(
                [str(venv_python), "-m", "pip", "install", "--no-index",
                 "--no-deps", str(wheels[0])],
                cwd=work,
                env={**os.environ, "PIP_DISABLE_PIP_VERSION_CHECK": "1"})
            self.assertEqual(install.returncode, 0,
                             install.stdout + install.stderr)
            self.assertTrue(console.exists())
            elsewhere = work / "elsewhere"
            elsewhere.mkdir()
            clean_env = {key: value for key, value in os.environ.items()
                         if key != "PYTHONPATH"}
            help_result = run([str(console), "--help"], cwd=elsewhere,
                              env=clean_env)
            self.assertEqual(help_result.returncode, 0, help_result.stderr)
            self.assertIn("inspect", help_result.stdout)
            # Core import and UNKNOWN preservation without third parties.
            probe = run(
                [str(venv_python), "-c",
                 "from cellboundary.transfer_preflight import run_preflight;"
                 "r=run_preflight({'schema_version':'1.0',"
                 "'artifact_id':'a'},{'schema_version':'1.0',"
                 "'artifact_id':'b'});"
                 "print(r['overall_disposition'], len(r['gates']))"],
                cwd=elsewhere, env=clean_env)
            self.assertEqual(probe.returncode, 0, probe.stderr)
            self.assertIn("UNKNOWN 13", probe.stdout)
            # Without the h5ad extra, inspect must fail clearly at exit 2
            # rather than guessing or crashing with a traceback. The
            # cohort file only needs to exist to reach the reader check
            # in a core only environment. If h5py is somehow present the
            # corrupt file is still an exit 2 invalid input.
            cohort = elsewhere / "cohort.h5ad"
            cohort.write_bytes(b"not hdf5")
            inspect_result = run(
                [str(console), "inspect", str(cohort),
                 "--checkpoint", "scgpt-blood",
                 "--out-dir", str(elsewhere / "out")],
                cwd=elsewhere, env=clean_env)
            self.assertEqual(inspect_result.returncode, 2,
                             inspect_result.stdout + inspect_result.stderr)
            self.assertNotIn("Traceback", inspect_result.stderr)


if __name__ == "__main__":
    unittest.main()
