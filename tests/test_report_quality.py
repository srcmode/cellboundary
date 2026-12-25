"""Software fixture tests only. These are not biological evidence."""

import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.cli import main as cli_main
from cellboundary.evidence_integrity import make_provenance_record, verify_report_evidence
from cellboundary.transfer_preflight import (
    migrate_manifest,
    migrate_report,
    render_markdown,
    run_preflight,
    validate_manifest,
    validate_report,
)
from tests.test_transfer_preflight import (
    GATE_EVIDENCE_REF,
    GATE_EVIDENCE_TEXT,
    PRETRAINING_EVIDENCE_REF,
    PRETRAINING_EVIDENCE_TEXT,
    complete_manifest,
    write_evidence_files,
)

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None
    np = None


def pair(mutate=None, **kwargs):
    reference = complete_manifest()
    candidate = copy.deepcopy(reference)
    candidate["artifact_id"] = "fixture-b"
    if mutate:
        mutate(reference, candidate)
    kwargs.setdefault("generated_at", "2026-12-23T00:00:00Z")
    if "evidence_base" in kwargs:
        return run_preflight(reference, candidate, **kwargs)
    # Real evidence files under a temporary evidence base, so a PASS
    # report from this helper is a genuine verified PASS.
    with tempfile.TemporaryDirectory() as tmp:
        write_evidence_files(tmp)
        return run_preflight(reference, candidate, evidence_base=tmp, **kwargs)


def legacy(reference, candidate):
    for manifest in (reference, candidate):
        manifest["schema_version"] = "1.0"
        manifest.pop("evidence_provenance", None)


def provenance(ref, path):
    # A record with no kind, subject or claims cannot verify.
    # The claims repeat the measured values in the evidence file,
    # so content parsing can cross check them.
    pretraining = ref == PRETRAINING_EVIDENCE_REF
    return make_provenance_record(
        ref,
        path=path,
        created_at="2026-12-23T00:00:00Z",
        source_identity="fixture source",
        software_name="fixture software",
        software_version="1.0",
        dataset_id="fixture",
        checkpoint_id="fixture-model",
        evidence_id=ref,
        kind="pretraining_overlap" if pretraining else "gate_evidence",
        subject_id="fixture",
        claims=({"accession_ids": ["FIXTURE-ACC-1"],
                 "overlap_level": "none",
                 "checkpoint_sha256": "a" * 64}
                if pretraining else
                {"vocabulary_size": 100, "donor_count": 10,
                 "cell_count": 1000, "label_set": ["A", "B"],
                 "accession_ids": ["FIXTURE-ACC-1"],
                 "checkpoint_sha256": "a" * 64}),
        field_sources=(
            {"pretraining_overlap.accessions_checked": ref}
            if pretraining else {"genes.ids": ref}),
    )


class ReportQualityTests(unittest.TestCase):
    def test_legacy_complete_report_quality_fields(self):
        # Legacy schema 1.0 manifests without provenance are unverified.
        # All gates pass and overall disposition stays UNKNOWN.
        report = pair(legacy)
        self.assertEqual(report["schema_version"], "1.3")
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertEqual(report["evidence_integrity"]["status"], "UNVERIFIED")
        self.assertEqual(report["checkpoint_compatibility"]["status"], "COMPATIBLE")
        quality = report["report_quality"]
        self.assertEqual(quality["gate_counts"], {"PASS": 13, "FAIL": 0, "UNKNOWN": 0})
        self.assertEqual(quality["critical_unknown_gates"], [])
        self.assertEqual(quality["evidence_status"], "UNVERIFIED")
        self.assertEqual(quality["checkpoint_compatibility_status"], "COMPATIBLE")
        self.assertEqual(quality["framework_version"], "1.3")
        self.assertEqual(quality["generated_at"], "2026-12-23T00:00:00Z")
        self.assertEqual(quality["dataset_identities"]["reference"]["dataset_id"], "fixture")
        self.assertEqual(
            quality["checkpoint_identities"]["candidate"]["checkpoint_id"],
            "fixture-model",
        )
        self.assertIn("OVERALL_UNKNOWN", report["reason_codes"])
        self.assertIn("PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED", report["reason_codes"])
        self.assertNotIn(
            "LEGACY_MANIFEST_EVIDENCE_UNVERIFIED_DISPOSITION_PRESERVED",
            report["reason_codes"],
        )
        self.assertEqual(validate_report(report), [])
        markdown = render_markdown(report)
        for heading in ("Evidence integrity", "Checkpoint compatibility", "Report quality"):
            self.assertIn(heading, markdown)
        self.assertIn("not truth of the contents", markdown)

    def test_new_manifest_unverified_evidence_blocks_pass(self):
        def mutate(reference, candidate):
            for manifest in (reference, candidate):
                manifest["schema_version"] = "1.1"
                manifest["evidence_provenance"] = []
        report = pair(mutate)
        self.assertTrue(all(gate["result"] == "PASS" for gate in report["gates"]))
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertIn("PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED", report["reason_codes"])
        self.assertEqual(validate_report(report), [])

        # The flag is always in effect now. Legacy unverified evidence
        # blocks PASS with it, and verified evidence passes with it.
        required = pair(legacy, require_verified_evidence=True)
        self.assertEqual(required["overall_disposition"], "UNKNOWN")
        verified = pair(require_verified_evidence=True)
        self.assertEqual(verified["evidence_integrity"]["status"], "VERIFIED")
        self.assertEqual(verified["overall_disposition"], "PASS")

    def test_verified_evidence_and_modified_or_missing_blocks_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            write_evidence_files(base)
            evidence = base / GATE_EVIDENCE_REF
            pretraining = base / PRETRAINING_EVIDENCE_REF
            self.assertEqual(evidence.read_text(), GATE_EVIDENCE_TEXT)
            self.assertEqual(pretraining.read_text(), PRETRAINING_EVIDENCE_TEXT)
            # Records are captured once from the genuine files. Tampering
            # later must not rebuild them to match changed bytes.
            records = [
                provenance(GATE_EVIDENCE_REF, evidence),
                provenance(PRETRAINING_EVIDENCE_REF, pretraining),
            ]

            def mutate(reference, candidate):
                for manifest in (reference, candidate):
                    manifest["schema_version"] = "1.1"
                    manifest["evidence_provenance"] = copy.deepcopy(records)

            report = pair(mutate, evidence_base=base)
            self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
            self.assertEqual(report["overall_disposition"], "PASS")
            self.assertEqual(report["report_quality"]["reproducibility_status"], "REPRODUCIBLE")
            self.assertEqual(validate_report(report), [])
            self.assertEqual(verify_report_evidence(report, base)["status"], "VERIFIED")

            evidence.write_text("modified")
            modified = pair(mutate, evidence_base=base)
            self.assertEqual(verify_report_evidence(report, base)["status"], "INVALID")
            self.assertEqual(modified["evidence_integrity"]["status"], "INVALID")
            self.assertEqual(modified["overall_disposition"], "UNKNOWN")
            self.assertIn("PASS_BLOCKED_BY_EVIDENCE_INVALID_OR_MISSING",
                          modified["reason_codes"])
            self.assertEqual(validate_report(modified), [])

            evidence.unlink()
            missing = verify_report_evidence(report, base)
            self.assertEqual(missing["status"], "MISSING")
            missing_report = pair(mutate, evidence_base=base)
            self.assertEqual(missing_report["evidence_integrity"]["status"], "MISSING")
            self.assertEqual(missing_report["overall_disposition"], "UNKNOWN")

    def test_checkpoint_unknown_or_incompatible_blocks_pass_without_new_fail(self):
        unknown = pair(checkpoint_verification={
            "schema_version": "1.0",
            "status": "UNKNOWN",
            "outcome": "UNKNOWN",
            "checkpoint_id": "fixture-model",
            "checks": [{
                "check": "vocabulary_availability",
                "outcome": "UNKNOWN",
                "critical": True,
                "reason_codes": ["VOCABULARY_LIST_UNAVAILABLE"],
                "findings": ["No vocabulary list."],
                "missing_information": ["checkpoint_vocabulary_list"],
                "corrective_actions": ["Supply the vocabulary list."],
            }],
            "missing_information": ["checkpoint_vocabulary_list"],
            "corrective_actions": ["Supply the vocabulary list."],
            "reason_codes": ["VOCABULARY_LIST_UNAVAILABLE"],
            "vocabulary_overlap": {},
            "candidate_vocabulary": None,
            "checkpoint_vocabulary": None,
            "comparison_basis": "observed_checkpoint_metadata",
            "metadata_only": True,
            "downloads_used": False,
            "untrusted_code_executed": False,
            "weights_loaded": False,
            "meaning": "Metadata existing alone is UNKNOWN.",
        })
        self.assertEqual(unknown["overall_disposition"], "UNKNOWN")
        self.assertEqual(validate_report(unknown), [])

    def test_fabricated_pass_cannot_conceal_unknown_or_bad_quality(self):
        # Each tamper starts from a genuine verified PASS report.
        report = pair()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        self.assertEqual(validate_report(report), [])
        report["gates"][0]["result"] = "UNKNOWN"
        self.assertTrue(validate_report(report))

        report = pair()
        report["checkpoint_compatibility"]["status"] = "UNKNOWN"
        report["checkpoint_compatibility"]["outcome"] = "UNKNOWN"
        report["report_quality"]["checkpoint_compatibility_status"] = "UNKNOWN"
        self.assertTrue(validate_report(report))

        report = pair()
        report["evidence_integrity"]["status"] = "INVALID"
        report["report_quality"]["evidence_status"] = "INVALID"
        self.assertTrue(validate_report(report))

    def test_manifest_and_report_migration_are_explicit(self):
        # Migrating a legacy manifest adds empty provenance. It does not
        # invent verified evidence.
        manifest = complete_manifest()
        legacy(manifest, manifest)
        migrated_manifest = migrate_manifest(manifest)
        self.assertEqual(migrated_manifest["schema_version"], "1.1")
        self.assertEqual(migrated_manifest["evidence_provenance"], [])
        self.assertEqual(validate_manifest(migrated_manifest), [])
        # Provenance records on a schema 1.0 manifest are invalid.
        bad = complete_manifest()
        bad["schema_version"] = "1.0"
        self.assertTrue(validate_manifest(bad))

        # A genuine verified PASS report stripped to the legacy 1.2
        # contract still validates as a legacy report. Migration to
        # 1.3 then downgrades it because provenance cannot be invented.
        report = pair()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        legacy_report = copy.deepcopy(report)
        for field in (
            "generated_at", "framework", "identities", "evidence_integrity",
            "checkpoint_compatibility", "report_quality", "reason_codes",
        ):
            legacy_report.pop(field)
        legacy_report["schema_version"] = "1.2"
        for gate in legacy_report["gates"]:
            gate.pop("critical")
            gate.pop("reason_codes")
        legacy_report["reproducibility"] = {
            "engine": "cellboundary.transfer_preflight",
            "schema_version": "1.2",
            "engine_version": "1.2",
            "deterministic_run_id": "legacy fixture",
            "foundation_inference_run": False,
            "network_used": False,
        }
        self.assertEqual(validate_report(legacy_report), [])
        migrated = migrate_report(legacy_report)
        self.assertEqual(migrated["schema_version"], "1.3")
        self.assertEqual(migrated["run_id"], legacy_report["run_id"])
        self.assertIsNone(migrated["generated_at"])
        self.assertEqual(migrated["overall_disposition"], "UNKNOWN")
        self.assertEqual(migrated["evidence_integrity"]["status"], "UNVERIFIED")
        self.assertEqual(migrated["checkpoint_compatibility"]["status"], "UNKNOWN")
        self.assertTrue(migrated["report_quality"]["migration"]["disposition_changed"])
        self.assertEqual(validate_report(migrated), [])

    def test_new_schemas_exist(self):
        root = Path(__file__).resolve().parents[1]
        expected = {
            "transfer_preflight_manifest_v1_1.schema.json": "1.1",
            "transfer_preflight_report_v1_3.schema.json": "1.3",
            "evidence_provenance_v1.schema.json": "1.0",
            "checkpoint_verification_v1.schema.json": "1.0",
        }
        for name, version in expected.items():
            schema = json.loads((root / "schemas" / name).read_text())
            self.assertEqual(schema["properties"]["schema_version"]["const"], version)

    @unittest.skipIf(h5py is None, "h5py optional dependency not installed")
    def test_inspect_report_quality_evidence_and_cli_verify(self):
        from cellboundary.inspect import inspect_cohort
        from tests.test_inspect import write_cohort

        with tempfile.TemporaryDirectory() as tmp:
            cohort = Path(tmp) / "cohort.h5ad"
            out = Path(tmp) / "out"
            write_cohort(cohort)
            report, record, _ = inspect_cohort(
                cohort,
                "scgpt-blood",
                out,
                generated_at="2026-12-23T00:00:00Z",
            )
            self.assertEqual(validate_report(report), [])
            self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
            self.assertEqual(report["checkpoint_compatibility"]["status"], "UNKNOWN")
            self.assertEqual(record["evidence_verification_after_write"]["status"], "VERIFIED")
            self.assertTrue((out / "evidence_integrity.json").is_file())
            # Unsigned consistency alone exits 12. A trusted report
            # digest obtained out of band is what earns VERIFIED.
            self.assertEqual(
                cli_main(["verify-report", str(out / "report.json"), "--evidence-base", str(out)]),
                12,
            )
            trusted = hashlib.sha256(
                (out / "report.json").read_bytes()).hexdigest()
            self.assertEqual(
                cli_main(["verify-report", str(out / "report.json"),
                          "--evidence-base", str(out),
                          "--expected-report-sha256", trusted]),
                0,
            )
            candidate = out / "candidate_manifest.json"
            candidate.write_text(candidate.read_text() + " ")
            self.assertEqual(verify_report_evidence(report, out)["status"], "INVALID")
            self.assertEqual(
                cli_main(["verify-report", str(out / "report.json"), "--evidence-base", str(out)]),
                10,
            )
            candidate.unlink()
            self.assertEqual(verify_report_evidence(report, out)["status"], "MISSING")


    def test_cross_section_tampering_is_detected(self):
        report = pair()
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(report), [])

        def tampered(mutate):
            changed = copy.deepcopy(report)
            mutate(changed)
            return validate_report(changed)

        cases = [
            lambda r: r["report_quality"]["dataset_identities"][
                "candidate"].update(dataset_id="tampered"),
            lambda r: r["report_quality"].update(
                evidence_verification_basis="self_reported"),
            lambda r: r["report_quality"].update(
                reproducibility_status="PARTIALLY_REPRODUCIBLE"),
            lambda r: r["evidence_integrity"].update(reason_codes=[]),
            lambda r: r["evidence_integrity"].update(
                verification_basis="self_reported"),
            lambda r: r["checkpoint_compatibility"].update(reason_codes=[]),
            lambda r: r["checkpoint_compatibility"].update(
                missing_information=["tampered"]),
            lambda r: r["checkpoint_compatibility"].update(
                outcome="UNKNOWN"),
            lambda r: (r.update(reason_codes=[
                code for code in r["reason_codes"]
                if not code.startswith("EVIDENCE") and "DIGEST" not in code]),
                r["report_quality"].update(reason_codes=r["reason_codes"])),
            lambda r: r["evidence_integrity"]["items"][0].update(
                ref="tampered.txt"),
        ]
        for mutate in cases:
            self.assertNotEqual(tampered(mutate), [], mutate)


if __name__ == "__main__":
    unittest.main()
