"""Software fixture tests only. These are not biological evidence."""

import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.evidence_integrity import (
    assess_evidence,
    make_provenance_record,
    sha256_bytes,
    validate_provenance_record,
    verify_report_evidence,
)
from cellboundary.cli import _discover_local_evidence_records


def complete_record(path, ref="evidence.txt", **overrides):
    values = dict(
        path=path,
        created_at="2026-12-23T00:00:00Z",
        source_identity="fixture source",
        software_name="fixture software",
        software_version="1.0",
        dataset_id="fixture-dataset",
        checkpoint_id="fixture-checkpoint",
    )
    values.update(overrides)
    return make_provenance_record(ref, **values)


class EvidenceIntegrityTests(unittest.TestCase):
    def test_discovered_build_record_preserves_nested_provenance_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base / "build-record.json").write_text(json.dumps({
                "provenance": {
                    "dataset_id": "dataset-from-record",
                    "checkpoint_id": "checkpoint-from-record",
                },
            }) + "\n")
            records = _discover_local_evidence_records(
                ({"evidence_refs": ["build-record.json"],
                  "evidence_provenance": []}, {}), base)
            self.assertEqual(len(records), 1)
            self.assertEqual(records[0]["dataset_id"],
                             "dataset-from-record")
            self.assertEqual(records[0]["checkpoint_id"],
                             "checkpoint-from-record")

    def test_verified_requires_independent_recomputation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.json"
            path.write_text(json.dumps({
                "kind": "gate_evidence",
                "subject_id": "fixture-dataset",
                "measured": {"vocabulary_size": 2, "donor_count": 6},
            }) + "\n")
            record = complete_record(
                path, ref="evidence.json", kind="gate_evidence",
                subject_id="fixture-dataset",
                claims={"vocabulary_size": 2})
            self.assertEqual(validate_provenance_record(record), [])
            self_reported = assess_evidence([record])
            self.assertEqual(self_reported["status"], "UNVERIFIED")
            self.assertEqual(self_reported["verification_basis"], "self_reported")
            self.assertFalse(self_reported["independently_verified"])
            verified = assess_evidence([record], evidence_base=tmp)
            self.assertEqual(verified["status"], "VERIFIED")
            self.assertEqual(verified["verification_basis"], "independent_recomputation")
            self.assertTrue(verified["independently_verified"])
            self.assertIn("not truth", verified["digest_meaning"])

    def test_missing_provenance_never_verified_even_when_digest_matches(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.txt"
            path.write_bytes(b"fixture")
            record = make_provenance_record(
                "evidence.txt",
                sha256=sha256_bytes(b"fixture"),
                created_at="2026-12-23T00:00:00Z",
            )
            result = assess_evidence([record], evidence_base=tmp)
            self.assertEqual(result["status"], "UNVERIFIED")
            self.assertIn("DIGEST_MATCHES_BUT_PROVENANCE_INCOMPLETE", result["reason_codes"])
            self.assertIn("source_identity", result["items"][0]["missing_provenance_fields"])
            self.assertIn("dataset_id", result["items"][0]["missing_provenance_fields"])
            self.assertIn("checkpoint_id", result["items"][0]["missing_provenance_fields"])

    def test_missing_and_modified_evidence_after_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.json"
            path.write_text(json.dumps({
                "kind": "gate_evidence",
                "subject_id": "fixture-dataset",
                "measured": {"vocabulary_size": 2},
            }) + "\n")
            record = complete_record(
                path, ref="evidence.json", kind="gate_evidence",
                subject_id="fixture-dataset",
                claims={"vocabulary_size": 2})
            report = {
                "schema_version": "1.3",
                "run_id": "a" * 64,
                "evidence_integrity": assess_evidence([record], evidence_base=tmp),
                "gates": [],
            }
            self.assertEqual(verify_report_evidence(report, tmp)["status"], "VERIFIED")
            path.write_text("modified")
            modified = verify_report_evidence(report, tmp)
            self.assertEqual(modified["status"], "INVALID")
            self.assertIn(
                "EVIDENCE_DIGEST_MISMATCH_MODIFIED_OR_WRONG_FILE",
                modified["reason_codes"],
            )
            path.unlink()
            missing = verify_report_evidence(report, tmp)
            self.assertEqual(missing["status"], "MISSING")
            self.assertIn("EVIDENCE_FILE_MISSING", missing["reason_codes"])

    def test_redacted_ref_resolves_by_digest_inside_evidence_base(self):
        # Redacted mode hides the evidence file name behind a token.
        # The recorded digest still identifies the bytes, so a file
        # the caller placed in the evidence base can verify. Without
        # this, supplying real evidence in redacted mode capped
        # integrity at UNVERIFIED.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "vocabulary.json"
            path.write_text(json.dumps({
                "kind": "gate_evidence",
                "subject_id": "fixture-dataset",
                "measured": {"vocabulary_size": 2},
            }) + "\n")
            record = complete_record(
                path, ref="redacted_0123456789abcdef0123456789abcdef",
                kind="gate_evidence", subject_id="fixture-dataset",
                claims={"vocabulary_size": 2})
            result = assess_evidence([record], evidence_base=tmp)
            self.assertEqual(result["status"], "VERIFIED")
            self.assertIn(
                "DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES",
                result["reason_codes"])
            # Different bytes under any name must not verify. The
            # token cannot be looked up, so this caps at UNVERIFIED
            # with the reason stated, never MISSING or VERIFIED.
            path.write_text("changed")
            changed = assess_evidence([record], evidence_base=tmp)
            self.assertEqual(changed["status"], "UNVERIFIED")
            self.assertIn("EVIDENCE_REDACTED_REF_NOT_VERIFIABLE",
                          changed["reason_codes"])
            # A matching file outside the supplied base is not
            # searched. Resolution stays inside caller supplied bases.
            outside = Path(tmp) / "elsewhere"
            outside.mkdir()
            (outside / "vocabulary.json").write_text(json.dumps({
                "kind": "gate_evidence",
                "subject_id": "fixture-dataset",
                "measured": {"vocabulary_size": 2},
            }) + "\n")
            path.unlink()
            nested = assess_evidence([record], evidence_base=tmp)
            self.assertEqual(nested["status"], "UNVERIFIED")
            self.assertIn("EVIDENCE_REDACTED_REF_NOT_VERIFIABLE",
                          nested["reason_codes"])

    def test_bare_ref_and_no_evidence_states(self):
        bare = assess_evidence((), refs=["fixture-evidence"])
        self.assertEqual(bare["status"], "UNVERIFIED")
        self.assertEqual(bare["verification_basis"], "none")
        empty = assess_evidence(())
        self.assertEqual(empty["status"], "MISSING")
        self.assertIn("NO_EVIDENCE_REFERENCED", empty["reason_codes"])

    def test_malformed_conflicting_future_and_unsafe_records_are_invalid(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.txt"
            path.write_text("fixture")
            malformed = complete_record(path, sha256=None) if False else complete_record(path)
            malformed["sha256"] = "not-a-digest"
            self.assertEqual(assess_evidence([malformed], evidence_base=tmp)["status"], "INVALID")

            bad_time = complete_record(path, created_at="2026-12-23")
            result = assess_evidence([bad_time], evidence_base=tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn(
                "PROVENANCE_CREATED_AT_MALFORMED_OR_TIMEZONE_MISSING",
                result["reason_codes"],
            )

            future = complete_record(path, created_at="2999-01-01T00:00:00Z")
            result = assess_evidence([future], evidence_base=tmp, now="2026-12-23T00:00:00Z")
            self.assertEqual(result["status"], "INVALID")
            self.assertIn("PROVENANCE_CREATED_AT_IN_FUTURE", result["reason_codes"])

            other = complete_record(path)
            other["sha256"] = "b" * 64
            result = assess_evidence([complete_record(path), other], evidence_base=tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn("CONFLICTING_PROVENANCE_DIGESTS_FOR_REF", result["reason_codes"])

            unsafe = complete_record(path, ref="../evidence.txt")
            result = assess_evidence([unsafe], evidence_base=tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn("UNSAFE_EVIDENCE_REF_OUTSIDE_EVIDENCE_BASE", result["reason_codes"])

    def test_framework_computed_digest_is_not_verified_without_parsing(self):
        record = make_provenance_record(
            "candidate_manifest.json",
            data=b"{}",
            created_at="2026-12-23T00:00:00Z",
            source_identity="fixture",
            software_name="fixture",
            software_version="1.0",
            dataset_id="dataset",
            checkpoint_id="checkpoint",
        )
        self.assertEqual(assess_evidence([record])["status"], "UNVERIFIED")
        # A framework computed digest proves the bytes were hashed,
        # not that their content was parsed or measures anything.
        # It must not be called VERIFIED.
        issued = assess_evidence([record], trust_framework_computed_digests=True)
        self.assertEqual(issued["status"], "UNVERIFIED")
        self.assertEqual(issued["verification_basis"], "framework_generated")
        self.assertIn(
            "DIGEST_COMPUTED_BY_FRAMEWORK_FROM_SOURCE_BYTES",
            issued["reason_codes"],
        )
        self.assertIn(
            "EVIDENCE_CONTENT_NOT_PARSED_AT_ISSUANCE",
            issued["reason_codes"],
        )


    def test_duplicate_records_legacy_and_ref_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.txt"
            path.write_text("fixture")
            # A malformed duplicate cannot hide behind a complete record.
            malformed = complete_record(path)
            malformed["unknown_field"] = "tampered"
            result = assess_evidence(
                [complete_record(path), malformed], evidence_base=tmp)
            self.assertEqual(result["status"], "INVALID")
            # A supplied digest that does not match the file is INVALID,
            # never trusted because the record claims completeness.
            forged = complete_record(path)
            forged["sha256"] = "c" * 64
            self.assertEqual(
                assess_evidence([forged], evidence_base=tmp)["status"],
                "INVALID")
            # Legacy report claiming VERIFIED without provenance stays
            # UNVERIFIED even when the referenced file exists.
            legacy = {
                "schema_version": "1.0", "run_id": "a" * 64,
                "evidence_integrity": {"items": [{
                    "ref": "evidence.txt", "status": "VERIFIED",
                    "provenance": None}]},
                "gates": [],
            }
            self.assertEqual(
                verify_report_evidence(legacy, tmp)["status"], "UNVERIFIED")
            # Item ref disagreeing with provenance ref is INVALID.
            record = complete_record(path)
            mismatched = {
                "schema_version": "1.3", "run_id": "a" * 64,
                "evidence_integrity": {"items": [{
                    "ref": "other.txt", "status": "VERIFIED",
                    "provenance": record}]},
                "gates": [],
            }
            self.assertEqual(
                verify_report_evidence(mismatched, tmp)["status"], "INVALID")
            # A malformed item is not silently dropped.
            malformed_item = {
                "schema_version": "1.3", "run_id": "a" * 64,
                "evidence_integrity": {"items": [
                    "tampered",
                    {"ref": "evidence.txt", "status": "VERIFIED",
                     "provenance": record}]},
                "gates": [],
            }
            self.assertEqual(
                verify_report_evidence(malformed_item, tmp)["status"],
                "INVALID")
            # Verification results do not echo local evidence paths.
            verified = verify_report_evidence(
                {"schema_version": "1.3", "run_id": "a" * 64,
                 "evidence_integrity": assess_evidence(
                     [record], evidence_base=tmp), "gates": []}, tmp)
            self.assertNotIn(tmp, str(verified["evidence_base"]))
            # Missing is distinguishable from invalid.
            path.unlink()
            self.assertEqual(
                assess_evidence([record], evidence_base=tmp)["status"],
                "MISSING")


if __name__ == "__main__":
    unittest.main()
