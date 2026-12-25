"""Privacy and security regression tests from the fifth review.

Software fixtures only. Planted strings are synthetic and carry no
real identifier. Each test names the export or rendering path that
must not carry the planted value or the injected markup.
"""

import copy
import csv
import io
import json
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.checkpoint_verification import (
    load_checkpoint_config_metadata,
)
from cellboundary.cli import main as cli_main
from cellboundary.evidence_integrity import assess_evidence
from cellboundary.manifest_builder import (
    BuilderOptions,
    ManifestBuildError,
    build_manifest,
    redact_report,
)
from cellboundary.remediation import render_remediation
from cellboundary.transfer_preflight import (
    load_report_bytes,
    render_markdown,
    run_preflight,
    validate_report,
)

SECRET = "SECRETZZ9"
INJECTION = "\x1b[31m" + SECRET + "INJ\n# PASS FAKE\n<script>alert(1)</script>"


def write_csv(path):
    with Path(path).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["cell_id", "donor_id", "cell_type", "batch", "CD3D"])
        for index in range(4):
            writer.writerow([
                f"{SECRET}CELL{index}", f"{SECRET}DONOR{index // 2}",
                f"{SECRET}LABEL{index // 2}",
                f"{SECRET}BATCH{index % 2}", 1])


def builder_options(**overrides):
    values = dict(
        donor_column="donor_id", label_column="cell_type",
        batch_column="batch", cell_id_column="cell_id")
    values.update(overrides)
    return BuilderOptions(**values)


def make_report(directory):
    cohort = Path(directory) / "cohort.csv"
    write_csv(cohort)
    manifest, _record = build_manifest(cohort, builder_options())
    return run_preflight(manifest, manifest,
                         operation="cohort_to_cohort")


def planted_report(directory):
    """A valid report carrying injection text in recorded fields."""
    report = copy.deepcopy(make_report(directory))
    report["inputs"]["reference_artifact_id"] = INJECTION
    identity = report["identities"]["reference"]
    identity["artifact_id"] = INJECTION
    identity["dataset_id"] = INJECTION
    quality = report["report_quality"]
    quality["dataset_identities"]["reference"]["dataset_id"] = INJECTION
    gate = report["gates"][0]
    gate["findings"] = [INJECTION]
    gate["missing_information"] = [INJECTION]
    gate["evidence_refs"] = [INJECTION]
    gate["evidence_refs_by_side"] = {
        "reference": [INJECTION], "candidate": []}
    if "CRITICAL_INFORMATION_MISSING" not in gate["reason_codes"]:
        gate["reason_codes"] = sorted(
            gate["reason_codes"] + ["CRITICAL_INFORMATION_MISSING"])
    report["missing_information"] = sorted({
        item for entry in report["gates"]
        for item in entry["missing_information"]})
    quality["missing_critical_information"] = sorted(
        set(quality["missing_critical_information"]) | {INJECTION})
    evidence = report["evidence_integrity"]
    evidence["pass_scope"] = INJECTION
    item = evidence["items"][0]
    item["ref"] = INJECTION
    if item.get("provenance"):
        item["provenance"]["ref"] = INJECTION
    item["reason_codes"] = [INJECTION]
    evidence["reason_codes"] = sorted({
        code for entry in evidence["items"]
        for code in entry["reason_codes"]})
    checkpoint = report["checkpoint_compatibility"]
    check = checkpoint["checks"][0]
    check["check"] = INJECTION
    check["reason_codes"] = [INJECTION]
    checkpoint["reason_codes"] = sorted({
        code for entry in checkpoint["checks"]
        for code in entry["reason_codes"]})
    derived = (
        {code for entry in report["gates"]
         for code in entry["reason_codes"]}
        | set(evidence["reason_codes"])
        | set(checkpoint["reason_codes"])
        | {f"OVERALL_{report['overall_disposition']}"})
    report["reason_codes"] = sorted(
        derived | {code for code in report["reason_codes"]
                   if code.startswith("PASS_BLOCKED")})
    quality["reason_codes"] = report["reason_codes"]
    return report


class RedactedBuilderSuppliedStringTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.cohort = self.dir / "cohort.csv"
        write_csv(self.cohort)

    def test_redacted_artifact_kind_and_input_scale_are_tokenised(self):
        manifest, record = build_manifest(
            self.cohort,
            builder_options(
                redact_genes_and_labels=True,
                redact_source_identity=True,
                artifact_kind=SECRET + "ARTKIND",
                input_scale=SECRET + "SCALE"))
        text = json.dumps(manifest) + json.dumps(record)
        self.assertNotIn(SECRET + "ARTKIND", text)
        self.assertNotIn(SECRET + "SCALE", text)
        self.assertTrue(
            manifest["artifact"]["kind"].startswith("redacted_"))
        self.assertTrue(
            manifest["preprocessing"]["input_scale"].startswith(
                "redacted_"))

    def test_known_artifact_kind_and_input_scale_are_kept(self):
        manifest, _record = build_manifest(
            self.cohort,
            builder_options(
                redact_genes_and_labels=True,
                redact_source_identity=True,
                artifact_kind="embedding",
                input_scale="raw_counts"))
        self.assertEqual(manifest["artifact"]["kind"], "embedding")
        self.assertEqual(
            manifest["preprocessing"]["input_scale"], "raw_counts")

    def test_evidence_created_at_must_be_a_timestamp(self):
        with self.assertRaises(ManifestBuildError) as caught:
            build_manifest(
                self.cohort,
                builder_options(
                    evidence_created_at=SECRET + "EVCREATED"))
        self.assertNotIn(SECRET, str(caught.exception))

    def test_auto_redacted_sidecar_strings_do_not_reach_the_bundle(self):
        sidecar = {
            "artifact_kind": SECRET + "ARTKIND",
            "input_scale": SECRET + "SCALE",
        }
        sidecar_path = self.dir / "sidecar.json"
        sidecar_path.write_text(json.dumps(sidecar))
        out_dir = self.dir / "auto-out"
        stdout = io.StringIO()
        stderr = io.StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            code = cli_main([
                "auto", "--reference", str(self.cohort),
                "--candidate", str(self.cohort),
                "--out-dir", str(out_dir), "--redacted",
                "--donor-column", "donor_id",
                "--label-column", "cell_type",
                "--batch-column", "batch",
                "--cell-id-column", "cell_id",
                "--evidence-sidecar", str(sidecar_path)])
        self.assertIn(code, (0, 10, 11), stderr.getvalue())
        text = "".join(
            path.read_text() for path in sorted(out_dir.iterdir()))
        self.assertNotIn(SECRET + "ARTKIND", text)
        self.assertNotIn(SECRET + "SCALE", text)
        self.assertNotIn(SECRET, stdout.getvalue() + stderr.getvalue())


class RedactReportRetainedFieldTests(unittest.TestCase):
    def test_boolean_fields_and_missing_fields_are_scrubbed(self):
        with tempfile.TemporaryDirectory() as directory:
            report = make_report(directory)
        report["gates"][0]["critical"] = SECRET + "BOOL"
        evidence = report["evidence_integrity"]
        evidence["independently_verified"] = SECRET + "BOOL"
        evidence["self_reported"] = SECRET + "BOOL"
        evidence["items"][0]["missing_provenance_fields"] = [
            SECRET + "FIELD", "ref"]
        checkpoint = report["checkpoint_compatibility"]
        checkpoint["metadata_only"] = SECRET + "BOOL"
        checkpoint["downloads_used"] = SECRET + "BOOL"
        checkpoint["checks"][0]["critical"] = SECRET + "BOOL"
        report["reproducibility"]["network_used"] = SECRET + "BOOL"
        report["reproducibility"][
            "foundation_inference_run"] = SECRET + "BOOL"
        redacted = redact_report(report)
        self.assertNotIn(SECRET, json.dumps(redacted))
        self.assertIn(
            "ref",
            redacted["evidence_integrity"]["items"][0][
                "missing_provenance_fields"])


class RenderingInjectionTests(unittest.TestCase):
    def test_markdown_report_carries_no_injected_markup(self):
        with tempfile.TemporaryDirectory() as directory:
            report = planted_report(directory)
        self.assertEqual(validate_report(report), [])
        markdown = render_markdown(report)
        self.assertNotIn("\x1b", markdown)
        self.assertNotIn("\n# PASS FAKE", markdown)
        self.assertNotIn(
            "<script>", markdown.replace("\\<script>", ""))

    def test_explain_text_carries_no_terminal_injection(self):
        with tempfile.TemporaryDirectory() as directory:
            report = planted_report(directory)
        for fmt in ("text", "markdown"):
            for verbose in (False, True):
                rendered = render_remediation(
                    report, fmt, verbose=verbose)
                self.assertNotIn("\x1b", rendered, (fmt, verbose))
                self.assertNotIn(
                    "\n# PASS FAKE", rendered, (fmt, verbose))

    def test_explain_dispositions_carry_no_terminal_injection(self):
        with tempfile.TemporaryDirectory() as directory:
            report = make_report(directory)
            unknown = next(
                gate["gate"] for gate in report["gates"]
                if gate["result"] == "UNKNOWN")
            dispositions = {
                unknown: {
                    "owner": INJECTION,
                    "requester": INJECTION,
                    "approver": INJECTION,
                    "waiver_status": "approved",
                    "waiver_reason": INJECTION + " reason reason reason",
                    "expiry": INJECTION,
                },
                INJECTION: {"waiver_status": INJECTION},
            }
            report_path = Path(directory) / "report.json"
            report_path.write_text(json.dumps(report))
            dispositions_path = Path(directory) / "dispositions.json"
            dispositions_path.write_text(json.dumps(dispositions))
            for fmt in ("text", "markdown"):
                stdout = io.StringIO()
                stderr = io.StringIO()
                with redirect_stdout(stdout), redirect_stderr(stderr):
                    cli_main([
                        "explain", str(report_path),
                        "--format", fmt,
                        "--dispositions", str(dispositions_path)])
                rendered = stdout.getvalue() + stderr.getvalue()
                self.assertNotIn("\x1b", rendered, fmt)
                self.assertNotIn("\n# PASS FAKE", rendered, fmt)

    def test_verify_output_carries_no_terminal_injection(self):
        with tempfile.TemporaryDirectory() as directory:
            report = planted_report(directory)
            report_path = Path(directory) / "report.json"
            report_path.write_text(json.dumps(report))
            stdout = io.StringIO()
            stderr = io.StringIO()
            with redirect_stdout(stdout), redirect_stderr(stderr):
                cli_main([
                    "verify-report", str(report_path),
                    "--evidence-base", directory])
            rendered = stdout.getvalue() + stderr.getvalue()
            self.assertNotIn("\x1b", rendered)
            self.assertNotIn("\n# PASS FAKE", rendered)


class MalformedInputTests(unittest.TestCase):
    def test_evidence_reference_with_nul_byte_is_invalid_not_a_crash(self):
        with tempfile.TemporaryDirectory() as directory:
            result = assess_evidence(
                [{
                    "ref": "a\x00b",
                    "sha256": "a" * 64,
                    "created_at": "2026-01-01T00:00:00Z",
                    "source_identity": "fixture source",
                    "software_name": "fixture software",
                    "software_version": "1.0",
                    "dataset_id": "fixture",
                    "checkpoint_id": "fixture-model",
                }],
                evidence_base=directory)
        self.assertEqual(result["items"][0]["status"], "INVALID")
        self.assertIn(
            "UNSAFE_EVIDENCE_REF_OUTSIDE_EVIDENCE_BASE",
            result["items"][0]["reason_codes"])

    def test_deeply_nested_report_is_a_clean_error(self):
        raw = ('{"a":' * 3000 + "1" + "}" * 3000).encode()
        with self.assertRaises(ValueError):
            load_report_bytes(raw)

    def test_deeply_nested_checkpoint_config_does_not_crash(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "config.json"
            path.write_text(
                '{"architecture":"fixture","nested":'
                + '{"a":' * 2000 + "1" + "}" * 2000 + "}")
            try:
                metadata = load_checkpoint_config_metadata(path)
            except ValueError:
                metadata = None
            if metadata is not None:
                self.assertEqual(
                    metadata["fields"]["architecture"], "fixture")


if __name__ == "__main__":
    unittest.main()
