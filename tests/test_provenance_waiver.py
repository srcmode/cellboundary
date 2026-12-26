"""Provenance, waiver and qualifier tests.

Software fixtures only. These are not biological evidence.
"""

import copy
import hashlib
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from datetime import date
from pathlib import Path

from cellboundary.cli import main as cli_main
from cellboundary.evidence_integrity import (
    COMPATIBLE_SCOPE,
    PASS_SCOPE,
    VERIFIED_SCOPE,
    assess_evidence,
    crosscheck_manifest_provenance,
    make_provenance_record,
    verify_report_evidence,
)
from cellboundary.manifest_builder import gate_summary_lines
from cellboundary.remediation import render_remediation, unknown_disposition
from cellboundary.transfer_preflight import run_preflight, validate_report
from cellboundary.validation_kit import (
    complete_manifest as kit_manifest,
    render_markdown as kit_markdown,
    write_evidence as kit_write_evidence,
)

try:
    from test_gate_edge_cases import complete_manifest, write_evidence_files
except ImportError:
    from tests.test_gate_edge_cases import (
        complete_manifest, write_evidence_files)


def structured(kind="gate_evidence", subject="fixture-dataset", **measured):
    return json.dumps({
        "kind": kind, "subject_id": subject,
        "measured": measured or {"vocabulary_size": 2, "donor_count": 6},
    }) + "\n"


def record_for(path, ref="evidence.json", **overrides):
    values = dict(
        path=path, created_at="2026-12-23T00:00:00Z",
        source_identity="fixture source", software_name="fixture",
        software_version="1.0", dataset_id="fixture-dataset",
        checkpoint_id="fixture-checkpoint", kind="gate_evidence",
        subject_id="fixture-dataset",
        claims={"vocabulary_size": 2, "donor_count": 6})
    values.update(overrides)
    return make_provenance_record(ref, **values)


class EvidenceContentTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def write(self, name, text):
        path = self.base / name
        if isinstance(text, bytes):
            path.write_bytes(text)
        else:
            path.write_text(text)
        return path

    def test_one_line_free_text_cannot_support_verified(self):
        path = self.write("evidence.json", "fixture evidence\n")
        result = assess_evidence([record_for(path)], evidence_base=self.base)
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertIn("EVIDENCE_CONTENT_NOT_STRUCTURED",
                      result["reason_codes"])
        self.assertFalse(result["independently_verified"])

    def test_structured_record_cross_checked_verified(self):
        path = self.write("evidence.json", structured(
            label_set=["A", "B"], accession_ids=["ACC-1"],
            checkpoint_sha256="a" * 64, vocabulary_size=2, donor_count=6))
        record = record_for(path, claims={
            "vocabulary_size": 2, "donor_count": 6,
            "label_set": ["B", "A"], "accession_ids": ["ACC-1"],
            "checkpoint_sha256": "a" * 64})
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "VERIFIED")
        check = result["items"][0]["content_check"]
        self.assertTrue(check["parsed"])
        self.assertIn("checkpoint_sha256", check["cross_checked_fields"])
        self.assertEqual(result["pass_scope"], PASS_SCOPE)
        self.assertEqual(result["verified_scope"], VERIFIED_SCOPE)
        self.assertEqual(result["compatible_scope"], COMPATIBLE_SCOPE)

    def test_measured_mismatch_is_invalid_never_verified(self):
        path = self.write("evidence.json", structured(
            vocabulary_size=99, donor_count=6))
        result = assess_evidence([record_for(path)], evidence_base=self.base)
        self.assertEqual(result["status"], "INVALID")
        self.assertIn("EVIDENCE_CONTENT_CLAIM_MISMATCH",
                      result["reason_codes"])

    def test_subject_mismatch_and_unmeasured_claim_block(self):
        path = self.write("evidence.json", structured(
            subject="other-dataset"))
        result = assess_evidence([record_for(path)], evidence_base=self.base)
        self.assertEqual(result["status"], "INVALID")
        self.assertIn("EVIDENCE_CONTENT_SUBJECT_MISMATCH",
                      result["reason_codes"])
        path = self.write("evidence.json", structured())
        record = record_for(path, claims={"vocabulary_size": 2,
                                          "cell_count": 12})
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertIn("EVIDENCE_CONTENT_CLAIM_NOT_MEASURED",
                      result["reason_codes"])

    def test_expected_claims_cross_check_gate_inputs(self):
        path = self.write("evidence.json", structured(
            checkpoint_sha256="b" * 64, vocabulary_size=2, donor_count=6))
        result = assess_evidence(
            [record_for(path)], evidence_base=self.base,
            expected_claims={"evidence.json": {
                "checkpoint_sha256": "a" * 64}})
        self.assertEqual(result["status"], "INVALID")

    def test_checkpoint_file_must_be_binary(self):
        path = self.write("checkpoint.bin", "not a checkpoint\n")
        record = record_for(path, ref="checkpoint.bin",
                            kind="checkpoint_file", claims=None)
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "INVALID")
        self.assertIn("EVIDENCE_CONTENT_KIND_MISMATCH",
                      result["reason_codes"])
        path = self.write("checkpoint.bin", b"PK\x03\x04" + b"\x00" * 64)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        record = record_for(path, ref="checkpoint.bin",
                            kind="checkpoint_file",
                            claims={"checkpoint_sha256": digest})
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "VERIFIED")

    def test_pickle_container_checkpoint_is_verified_without_loading(self):
        path = self.write("checkpoint.joblib",
                          b"\x80\x04\x95\x03\x00\x00\x00\x00\x00\x00\x00.")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        record = record_for(path, ref="checkpoint.joblib",
                            kind="checkpoint_file",
                            claims={"checkpoint_sha256": digest})
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "VERIFIED")

    def test_absent_evidence_stays_missing(self):
        record = record_for(self.write("evidence.json", structured()))
        (self.base / "evidence.json").unlink()
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "MISSING")

    def test_dangling_field_source_caps_unverified(self):
        path = self.write("evidence.json", structured())
        record = record_for(
            path, evidence_id="ev-1",
            field_sources={"genes.ids": "no-such-evidence"})
        result = assess_evidence([record], evidence_base=self.base)
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertIn("PROVENANCE_FIELD_SOURCE_DANGLING",
                      result["reason_codes"])

    def test_duplicate_evidence_id_invalid(self):
        first = self.write("evidence.json", structured())
        second = self.write("other.json", structured())
        records = [
            record_for(first, evidence_id="ev-1"),
            record_for(second, ref="other.json", evidence_id="ev-1"),
        ]
        result = assess_evidence(records, evidence_base=self.base)
        self.assertEqual(result["status"], "INVALID")
        self.assertIn("DUPLICATE_EVIDENCE_ID", result["reason_codes"])

    def test_manifest_provenance_crosscheck(self):
        manifest = complete_manifest()
        self.assertEqual(crosscheck_manifest_provenance(manifest), [])
        dangling = copy.deepcopy(manifest)
        dangling["provenance"]["field_sources"] = {
            "genes.ids": "missing-evidence"}
        codes = [code for code, _ in
                 crosscheck_manifest_provenance(dangling)]
        self.assertIn("PROVENANCE_FIELD_SOURCE_DANGLING", codes)
        bad_hash = copy.deepcopy(manifest)
        bad_hash["model"]["checkpoint_sha256"] = "not-a-hash"
        codes = [code for code, _ in
                 crosscheck_manifest_provenance(bad_hash)]
        self.assertIn("CHECKPOINT_SHA256_MALFORMED", codes)
        bad_claim = copy.deepcopy(manifest)
        bad_claim["evidence_provenance"][0]["claims"] = {
            "vocabulary_size": 99}
        codes = [code for code, _ in
                 crosscheck_manifest_provenance(bad_claim)]
        self.assertIn("EVIDENCE_CLAIM_MANIFEST_MISMATCH", codes)


class WaiverTests(unittest.TestCase):
    def record(self, **overrides):
        record = {
            "owner": "cohort owner", "requester": "study scientist",
            "approver": "quality owner", "waiver_status": "approved",
            "waiver_reason": "assay recorded in source system",
            "decided_on": "2026-12-01", "expiry": "2027-03-01",
            "artifact_id": "saved-embedding", "cohort_id": "new-cohort",
            "operation": "cohort_to_cohort", "report_run_id": "report-1",
        }
        record.update(overrides)
        return {"manifest_completeness": record}

    def disposition(self, record, gate="manifest_completeness"):
        return unknown_disposition(gate, record, today=date(2026, 12, 15))

    def test_year_9999_expiry_rejected(self):
        result = self.disposition(self.record(expiry="9999-12-31"))
        self.assertFalse(result["waived"])
        self.assertTrue(result["blocking"])
        self.assertTrue(any("180 days" in error
                            for error in result["waiver_errors"]))

    def test_expiry_over_180_days_rejected_boundary_ok(self):
        result = self.disposition(self.record(expiry="2027-05-30"))
        self.assertTrue(result["waived"], result["waiver_errors"])
        result = self.disposition(self.record(expiry="2027-05-31"))
        self.assertFalse(result["waived"])

    def test_future_decision_and_placeholder_identities_rejected(self):
        result = self.disposition(self.record(decided_on="2027-01-01",
                                              expiry="2027-03-01"))
        self.assertTrue(result["blocking"])
        self.assertIn("decided_on is in the future",
                      result["waiver_errors"])
        for field, value in (("requester", "test"), ("approver", "admin"),
                             ("owner", "x"), ("approver", "ab")):
            result = self.disposition(self.record(**{field: value}))
            self.assertTrue(result["blocking"], (field, value))
            self.assertTrue(any("placeholder" in error
                                for error in result["waiver_errors"]))

    def test_scope_gate_list_must_exist_and_include_gate(self):
        result = self.disposition(self.record(
            scope_gates=["not_a_gate"]))
        self.assertTrue(result["blocking"])
        result = self.disposition(self.record(
            scope_gates=["stability"]))
        self.assertTrue(result["blocking"])
        result = self.disposition(self.record(
            scope_gates=["manifest_completeness", "stability"]))
        self.assertTrue(result["waived"], result["waiver_errors"])
        result = unknown_disposition(
            "not_a_gate", {"not_a_gate": self.record()[
                "manifest_completeness"]}, today=date(2026, 12, 15))
        self.assertTrue(result["blocking"])

    def test_expired_waiver_blocking_in_explain(self):
        report = {
            "overall_disposition": "UNKNOWN",
            "gates": [{
                "gate": "manifest_completeness", "result": "UNKNOWN",
                "missing_information": ["candidate.dataset.assay"],
                "corrective_actions": [],
            }],
            "unknown_dispositions": self.record(
                decided_on="2026-01-01", expiry="2026-03-01"),
        }
        item = json.loads(render_remediation(report, "json"))
        disposition = item["remediation"][0]["disposition"]
        self.assertTrue(disposition["expired"])
        self.assertTrue(disposition["blocking"])
        text = render_remediation(report)
        self.assertIn("blocking", text)
        self.assertNotIn("waived until expiry", text)


class QualifierAndVerifyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        self.report = run_preflight(
            reference, candidate,
            operation="direct_embedding_comparison",
            evidence_base=self.base)

    def test_pass_report_json_carries_qualifiers(self):
        self.assertEqual(self.report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(self.report), [])
        evidence = self.report["evidence_integrity"]
        self.assertIn("recorded fields only", evidence["pass_scope"])
        self.assertIn("not biological safety", evidence["pass_scope"])
        self.assertIn("gate validity is unproven",
                      evidence["pass_scope"])
        self.assertIn("unsigned", evidence["verified_scope"])
        self.assertIn("recorded metadata only",
                      evidence["compatible_scope"])
        summary = "\n".join(gate_summary_lines(self.report))
        self.assertIn(PASS_SCOPE, summary)
        self.assertIn(COMPATIBLE_SCOPE, summary)
        payload = json.loads(render_remediation(self.report, "json"))
        self.assertEqual(payload["pass_scope"], PASS_SCOPE)

    def test_editing_gates_to_pass_does_not_verify(self):
        # Start from a report whose gates are UNKNOWN and overall
        # UNKNOWN. Editing every gate to PASS leaves the stored
        # overall disagreeing with the recomputed overall.
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        candidate["dataset"].pop("assay")
        report = run_preflight(
            reference, candidate,
            operation="direct_embedding_comparison",
            evidence_base=self.base)
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        edited = copy.deepcopy(report)
        for gate in edited["gates"]:
            gate["result"] = "PASS"
            gate["missing_information"] = []
        result = verify_report_evidence(edited, self.base)
        self.assertEqual(result["status"], "INVALID")
        self.assertIn("REPORT_OVERALL_DISPOSITION_MISMATCHES_GATES",
                      result["reason_codes"])
        self.assertEqual(result["recomputed_overall_disposition"],
                         "PASS")
        # Editing the overall too still does not authenticate. The
        # evidence checks pass, so the status is the evidence
        # status, and the report stays unauthenticated. The CLI
        # prints CONSISTENT_UNAUTHENTICATED without a trusted
        # digest, never VERIFIED.
        edited["overall_disposition"] = "PASS"
        edited["report_quality"]["overall_disposition"] = "PASS"
        result = verify_report_evidence(edited, self.base)
        self.assertFalse(result["report_authenticated"])
        self.assertEqual(result["authentication"],
                         "unauthenticated_unsigned_report")
        # A fully consistent report, forged or genuine, is still
        # only consistent. Without a trusted digest the CLI must
        # not call it VERIFIED.
        report_path = self.base / "edited-report.json"
        report_path.write_text(json.dumps(self.report))
        out = io.StringIO()
        with redirect_stdout(out):
            code = cli_main(["verify-report", str(report_path),
                             "--evidence-base", str(self.base)])
        self.assertEqual(code, 12)
        self.assertIn("CONSISTENT_UNAUTHENTICATED", out.getvalue())
        self.assertNotIn("Evidence integrity VERIFIED", out.getvalue())
        self.assertIn("recorded fields only", out.getvalue())

    def test_pass_with_unverified_evidence_does_not_verify(self):
        edited = copy.deepcopy(self.report)
        gate_path = self.base / "fixture-gate-evidence.json"
        gate_path.write_text("one line of free text\n")
        # Record the new digest so the hash matches. Content still
        # cannot support VERIFIED, so the stored PASS disagrees
        # with the recomputed UNKNOWN.
        digest = hashlib.sha256(gate_path.read_bytes()).hexdigest()
        for item in edited["evidence_integrity"]["items"]:
            if item["ref"] == "fixture-gate-evidence.json":
                item["expected_sha256"] = digest
                item["observed_sha256"] = digest
                item["provenance"]["sha256"] = digest
        result = verify_report_evidence(edited, self.base)
        self.assertEqual(result["status"], "INVALID")
        self.assertIn("EVIDENCE_CONTENT_NOT_STRUCTURED",
                      result["reason_codes"])
        self.assertEqual(result["recomputed_overall_disposition"],
                         "UNKNOWN")

    def test_cli_preflight_pass_prints_qualifier_and_caps_dangling(self):
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        candidate["provenance"]["field_sources"] = {
            "genes.ids": "missing-evidence"}
        ref_path = self.base / "ref.json"
        cand_path = self.base / "cand.json"
        ref_path.write_text(json.dumps(reference))
        cand_path.write_text(json.dumps(candidate))
        out = io.StringIO()
        with redirect_stdout(out):
            code = cli_main([
                "preflight", "--reference", str(ref_path),
                "--candidate", str(cand_path),
                "--operation", "same_cells",
                "--json-out", str(self.base / "report.json"),
                "--markdown-out", str(self.base / "report.md"),
                "--evidence-base", str(self.base)])
        self.assertEqual(code, 11)
        self.assertIn("UNKNOWN", out.getvalue())
        self.assertIn("recorded fields only", out.getvalue())
        report = json.loads((self.base / "report.json").read_text())
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertTrue(any("PROVENANCE_FIELD_SOURCE_DANGLING" in warning
                            for warning in report["warnings"]))
        markdown = (self.base / "report.md").read_text()
        self.assertIn("Scope of PASS, VERIFIED, and COMPATIBLE", markdown)
        self.assertIn("gate validity is unproven", markdown)


class KitWordingTests(unittest.TestCase):
    def test_kit_clean_pair_mechanics_only_wording(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            kit_write_evidence(base)
            reference = kit_manifest()
            candidate = copy.deepcopy(reference)
            candidate["artifact_id"] = "kit-fixture-b"
            report = run_preflight(
                reference, candidate,
                operation="direct_embedding_comparison",
                evidence_base=base)
            self.assertEqual(report["overall_disposition"], "PASS")
            self.assertEqual(report["evidence_integrity"]["status"],
                             "VERIFIED")
        markdown = kit_markdown({
            "kit_version": "test", "cellboundary_version": "test",
            "environment": {"python": "test", "platform": "test"},
            "scenarios_matched": 0, "scenarios": [],
            "own_cohort": {"status": "not_run"},
        })
        self.assertIn("invented 1000 cell fixture", markdown)
        self.assertIn("synthetic mechanics only, not biological",
                      markdown)
        self.assertIn(PASS_SCOPE, markdown)


class Hdf5DepthTests(unittest.TestCase):
    def test_deep_forbidden_object_hard_link_refused(self):
        try:
            import h5py
        except ImportError:
            self.skipTest("h5py is not installed")
        from cellboundary.manifest_builder import (
            ManifestBuildError, _H5Metadata)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "deep.h5ad"
            with h5py.File(path, "w") as handle:
                group = handle.create_group("layers")
                for index in range(40):
                    group = group.create_group(f"level{index}")
                dataset = group.create_dataset("counts", data=[1, 2, 3])
                obs = handle.create_group("obs")
                obs["donor_id"] = dataset
            with h5py.File(path, "r") as handle:
                reader = _H5Metadata(handle)
                with self.assertRaises(ManifestBuildError):
                    reader.values("obs/donor_id")


if __name__ == "__main__":
    unittest.main()
