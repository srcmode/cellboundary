"""Security probe tests.

Synthetic mechanics only. These tests are not biological evidence.
"""

import copy
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
from datetime import date
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from cellboundary import data as data_module
from cellboundary._safe_output import ensure_output_dir, safe_write_text
from cellboundary.embedding import (
    embedding_cache_key, model_identity_digest, validate_geneformer_config)
from cellboundary.evidence_integrity import (
    MAX_EVIDENCE_ITEMS, _values_match, assess_evidence,
    json_element_cap_exceeded, make_provenance_record,
    manifest_measured_values, verify_report_evidence)
from cellboundary.inspect import inspect_cohort
from cellboundary.manifest_builder import (
    BuilderOptions, ManifestBuildError, _H5Metadata, build_manifest,
    options_from_args, redact_report)
from cellboundary.remediation import render_remediation, unknown_disposition
from cellboundary.transfer_preflight import run_preflight
from tests.test_transfer_preflight import (
    GATE_EVIDENCE_REF, PRETRAINING_EVIDENCE_REF, complete_manifest,
    provenance_record, write_evidence_files)

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None
    np = None


def evidence_record(path, ref, kind="gate_evidence", claims=None,
                    source_identity="fixture source", evidence_id=None,
                    subject_id="fixture", field_sources=None):
    return make_provenance_record(
        ref, path=path, created_at="2026-12-23T00:00:00Z",
        source_identity=source_identity, software_name="fixture software",
        software_version="1.0", dataset_id="fixture",
        checkpoint_id="fixture-model", evidence_id=evidence_id or ref,
        kind=kind, subject_id=subject_id, claims=claims,
        field_sources=field_sources)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    return path


class EvidenceBindingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)
        self.manifest = complete_manifest()
        self.bound = manifest_measured_values(self.manifest)

    def pair_with_gate_evidence(self, measured, claims):
        text = json.dumps({
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": measured}, indent=2, sort_keys=True) + "\n"
        (self.base / GATE_EVIDENCE_REF).write_text(text)
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        for manifest in (reference, candidate):
            for record in manifest["evidence_provenance"]:
                if record["ref"] == GATE_EVIDENCE_REF:
                    record["sha256"] = hashlib.sha256(
                        text.encode()).hexdigest()
                    if claims is None:
                        record.pop("claims", None)
                    else:
                        record["claims"] = claims
        return run_preflight(reference, candidate, evidence_base=self.base)

    def test_gate_evidence_measuring_only_replicates_does_not_pass(self):
        # Evidence measuring nothing the manifest
        # records must not verify or support PASS.
        report = self.pair_with_gate_evidence({"replicates": 1}, None)
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertNotEqual(
            report["evidence_integrity"]["status"], "VERIFIED")

    def test_gate_evidence_with_wrong_checkpoint_does_not_pass(self):
        # Measured checkpoint differs from manifest.
        measured = {"checkpoint_sha256": "b" * 64, "donor_count": 10}
        report = self.pair_with_gate_evidence(measured, dict(measured))
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertNotEqual(
            report["evidence_integrity"]["status"], "VERIFIED")

    def test_gate_evidence_with_wrong_counts_does_not_pass(self):
        # Claims agree with the evidence file but
        # contradict the manifest counts.
        measured = {"donor_count": 999, "cell_count": 5}
        report = self.pair_with_gate_evidence(measured, dict(measured))
        self.assertNotEqual(report["overall_disposition"], "PASS")
        self.assertNotEqual(
            report["evidence_integrity"]["status"], "VERIFIED")

    def test_pretraining_evidence_measuring_replicates_does_not_verify(self):
        # Pretraining evidence with no accession,
        # overlap or checkpoint measurement is not bound.
        path = write_json(self.base / "pre.json", {
            "kind": "pretraining_overlap", "subject_id": "fixture",
            "measured": {"replicates": 1}})
        record = evidence_record(
            path, "pre.json", kind="pretraining_overlap",
            claims={"replicates": 1})
        result = assess_evidence(
            [record], evidence_base=self.base,
            bound_claims={"pre.json": [self.bound]})
        self.assertNotEqual(result["status"], "VERIFIED")

    def test_arbitrary_binary_is_not_checkpoint_evidence(self):
        # NUL bytes with a matching hash claim do
        # not make a checkpoint file.
        path = self.base / "weights.bin"
        path.write_bytes(b"\x00\x01\x02not a checkpoint" * 8)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        record = evidence_record(
            path, "weights.bin", kind="checkpoint_file",
            claims={"checkpoint_sha256": digest})
        result = assess_evidence(
            [record], evidence_base=self.base,
            bound_claims={"weights.bin": [{"checkpoint_sha256": digest}]})
        self.assertNotEqual(result["status"], "VERIFIED")

    def test_placeholder_and_self_reference_do_not_verify(self):
        # Placeholder source identity, a distinct
        # evidence id naming itself as its own field source.
        path = write_json(self.base / "evidence.json", {
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"donor_count": 10}})
        record = evidence_record(
            path, "evidence.json", claims={"donor_count": 10},
            source_identity="test1", evidence_id="self-record",
            field_sources={"genes.ids": "self-record"})
        result = assess_evidence(
            [record], evidence_base=self.base,
            bound_claims={"evidence.json": [self.bound]})
        self.assertNotEqual(result["status"], "VERIFIED")
        self.assertIn(
            "PROVENANCE_SOURCE_IDENTITY_PLACEHOLDER",
            result["reason_codes"])

    def test_expected_claim_not_measured_caps_unverified(self):
        # An expected claim the evidence never
        # measures cannot be ignored.
        path = write_json(self.base / "evidence.json", {
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"donor_count": 10}})
        record = evidence_record(
            path, "evidence.json", claims={"donor_count": 10})
        result = assess_evidence(
            [record], evidence_base=self.base,
            bound_claims={"evidence.json": [self.bound]},
            expected_claims={"evidence.json": {"cell_count": 1000}})
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertIn(
            "EVIDENCE_CONTENT_EXPECTED_CLAIM_NOT_MEASURED",
            result["reason_codes"])

    def test_duplicate_records_must_agree_in_either_order(self):
        # A second record for one file with a
        # different subject cannot hide behind the first.
        path = write_json(self.base / "evidence.json", {
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"donor_count": 10}})
        first = evidence_record(
            path, "evidence.json", claims={"donor_count": 10})
        second = evidence_record(
            path, "evidence.json", claims={"donor_count": 10},
            subject_id="other-subject")
        for records in ([first, second], [second, first]):
            result = assess_evidence(
                records, evidence_base=self.base,
                bound_claims={"evidence.json": [self.bound]})
            self.assertNotEqual(result["status"], "VERIFIED")
            self.assertIn(
                "DUPLICATE_PROVENANCE_CONFLICT", result["reason_codes"])

    def test_shared_transfer_evidence_may_have_cohort_context(self):
        path = write_json(
            self.base / "checkpoint.joblib", {"model": "shared"})
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        first = evidence_record(
            path, "checkpoint.joblib", kind="checkpoint_file",
            claims={"checkpoint_sha256": digest})
        second = copy.deepcopy(first)
        second["dataset_id"] = "candidate-cohort"
        result = assess_evidence(
            [first, second], evidence_base=self.base,
            bound_claims={"checkpoint.joblib": [self.bound]})
        self.assertNotIn(
            "DUPLICATE_PROVENANCE_CONFLICT", result["reason_codes"])

    def test_duplicate_json_keys_do_not_verify(self):
        # Duplicate measured keys, last value wins
        # in a naive parser and hides the first.
        path = self.base / "evidence.json"
        path.write_text(
            '{"kind": "gate_evidence", "subject_id": "fixture", '
            '"measured": {"donor_count": 999, "donor_count": 10}}\n')
        record = evidence_record(
            path, "evidence.json", claims={"donor_count": 10})
        result = assess_evidence(
            [record], evidence_base=self.base,
            bound_claims={"evidence.json": [self.bound]})
        self.assertNotEqual(result["status"], "VERIFIED")

    def test_value_matching_is_exact_and_typed(self):
        # Large integers distinct in exact terms
        # collapse through float. Integer 1 is not string "1".
        big = 2 ** 70
        self.assertFalse(_values_match("cell_count", big, big + 1))
        self.assertTrue(_values_match("cell_count", big, big))
        self.assertFalse(_values_match("label_set", [1], ["1"]))
        self.assertFalse(_values_match("label_set", ["A", "A"], ["A"]))

    def test_evidence_item_and_hash_caps(self):
        # Unbounded evidence lists and hashing.
        path = write_json(self.base / "evidence.json", {
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"donor_count": 10}})
        record = evidence_record(
            path, "evidence.json", claims={"donor_count": 10})
        many = [dict(record) for _ in range(MAX_EVIDENCE_ITEMS + 5)]
        result = assess_evidence(many, evidence_base=self.base)
        self.assertIn(
            "EVIDENCE_ITEM_COUNT_CAP_EXCEEDED", result["reason_codes"])
        result = assess_evidence(
            [record], evidence_base=self.base, max_hashed_bytes=1)
        self.assertEqual(result["status"], "UNVERIFIED")
        self.assertIn("EVIDENCE_HASH_BUDGET_EXCEEDED", result["reason_codes"])

    def test_absolute_evidence_ref_does_not_leak_path(self):
        # An absolute ref carries the local user
        # name and directory layout into the report.
        path = write_json(self.base / "evidence.json", {
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"donor_count": 10}})
        record = evidence_record(
            path, str(path), claims={"donor_count": 10})
        result = assess_evidence(
            [record], evidence_base=self.base,
            bound_claims={str(path): [self.bound]})
        text = json.dumps(result)
        self.assertNotIn(str(self.base), text)
        self.assertIn("evidence.json", text)

    def test_json_element_cap_refuses_tiny_value_flood(self):
        # Millions of tiny integers in a small file.
        raw = b"[" + b"0," * 8_000_001 + b"0]"
        self.assertTrue(json_element_cap_exceeded(raw))
        self.assertFalse(json_element_cap_exceeded(b'{"a": [1, 2, 3]}'))


def write_cohort(path, donor_dataset=None):
    with h5py.File(path, "w") as root:
        obs = root.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset(
            "_index",
            data=np.array(["c1", "c2", "c3", "c4"], dtype="S"))
        if donor_dataset is None:
            obs.create_dataset(
                "donor_id",
                data=np.array(["d1", "d1", "d2", "d2"], dtype="S"))
        labels = obs.create_group("cell_type")
        labels.create_dataset("codes", data=np.array([0, 0, 1, 1]))
        labels.create_dataset(
            "categories", data=np.array(["T cell", "B cell"], dtype="S"))
        obs.create_dataset(
            "batch",
            data=np.array(["b1", "b2", "b1", "b2"], dtype="S"))
        obs.create_dataset(
            "split",
            data=np.array(["train", "train", "test", "test"], dtype="S"))
        obs.create_dataset(
            "n_genes_by_counts", data=np.array([100, 200, 200, 300]))
        var = root.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset(
            "_index", data=np.array(["CD3D", "MS4A1", "LYZ"], dtype="S"))
        root.create_dataset("X", data=np.full((4, 3), 999999.0))
        if donor_dataset is not None:
            donor_dataset(root)


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class Hdf5StorageTests(unittest.TestCase):
    def options(self):
        return BuilderOptions(
            donor_column="donor_id", label_column="cell_type",
            batch_column="batch", partition_column="split",
            genes_per_cell_column="n_genes_by_counts",
            hash_key=b"fixture-key")

    def test_virtual_dataset_sourced_from_x_refused(self):
        # A virtual donor column reading X values
        # bypasses the metadata only boundary.
        def add_virtual(root):
            layout = h5py.VirtualLayout(shape=(4,), dtype="S8")
            source = h5py.VirtualSource(root["X"])
            layout[:] = source[:, 0]
            root["obs"].create_virtual_dataset("donor_id", layout)

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path, donor_dataset=add_virtual)
            with self.assertRaises(ManifestBuildError):
                build_manifest(path, self.options())

    def test_virtual_dataset_sourced_from_other_file_refused(self):
        # A virtual donor column reading another
        # file entirely.
        with tempfile.TemporaryDirectory() as tmp:
            other = Path(tmp) / "other.h5"
            with h5py.File(other, "w") as handle:
                handle.create_dataset(
                    "donor", data=np.array(
                        ["d1", "d1", "d2", "d2"], dtype="S8"))

            def add_virtual(root):
                layout = h5py.VirtualLayout(shape=(4,), dtype="S8")
                source = h5py.VirtualSource(str(other), "donor", shape=(4,))
                layout[:] = source[:]
                root["obs"].create_virtual_dataset("donor_id", layout)

            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path, donor_dataset=add_virtual)
            with self.assertRaises(ManifestBuildError):
                build_manifest(path, self.options())

    def test_external_storage_dataset_refused(self):
        # External storage reads bytes from a named
        # file outside the cohort.
        def add_external(root):
            root["obs"].create_dataset(
                "donor_id", shape=(4,), dtype="S8",
                external=[("elsewhere.bin", 0, 32)])

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path, donor_dataset=add_external)
            with self.assertRaises(ManifestBuildError):
                build_manifest(path, self.options())

    def test_unknown_filter_dataset_refused(self):
        # A non built in filter id would make HDF5
        # look for a plugin. A fake object stands in because
        # creating one needs the plugin itself.
        class FakePlist:
            def get_layout(self):
                return 2

            def get_external_count(self):
                return 0

            def get_nfilters(self):
                return 1

            def get_filter(self, index):
                return (9999, 0, (), "")

        class FakeId:
            def get_create_plist(self):
                return FakePlist()

        class FakeDataset:
            dtype = object()
            id = FakeId()

        with self.assertRaises(ManifestBuildError):
            _H5Metadata._check_dataset_storage(FakeDataset())

    def test_inspect_invalid_supplied_config_not_verified(self):
        # Inspect issuance must parse supplied
        # evidence. An unrelated config cannot issue VERIFIED,
        # and after write verification must agree.
        with tempfile.TemporaryDirectory() as tmp:
            cohort = Path(tmp) / "cohort.h5ad"
            write_cohort(cohort)
            config = Path(tmp) / "config.json"
            config.write_text(json.dumps({"unrelated": "text"}) + "\n")
            out = Path(tmp) / "out"
            report, record, _ = inspect_cohort(
                cohort, "scgpt-blood", out, checkpoint_config=config)
            items = report["evidence_integrity"]["items"]
            config_items = [
                item for item in items if item["ref"] == "config.json"]
            self.assertTrue(config_items)
            self.assertNotEqual(config_items[0]["status"], "VERIFIED")
            self.assertNotEqual(
                report["evidence_integrity"]["status"], "VERIFIED")
            after = record.get("evidence_verification") or {}
            if after:
                self.assertNotEqual(after.get("status"), "VERIFIED")

    def test_inspect_redacted_supplied_file_verifies_by_digest(self):
        # A token reference in a redacted bundle resolves by the
        # recorded digest among files in the evidence directory the
        # caller supplied. It verifies only while that file is
        # present. Without the supplied file in the evidence base
        # the same item caps at UNVERIFIED, never VERIFIED.
        with tempfile.TemporaryDirectory() as tmp:
            cohort = Path(tmp) / "cohort.h5ad"
            write_cohort(cohort)
            vocab = Path(tmp) / "vocab.json"
            vocab.write_text(json.dumps(
                {"<pad>": 0, "<cls>": 1, "CD3D": 2, "MS4A1": 3}))
            out = Path(tmp) / "out"
            report, record, _ = inspect_cohort(
                cohort, "scgpt-blood", out, checkpoint_vocab=vocab,
                redacted=True)
            supplied = [
                item for item in report["evidence_integrity"]["items"]
                if item["ref"].startswith("redacted_")]
            self.assertTrue(supplied)
            self.assertEqual(supplied[0]["status"], "VERIFIED")
            without_file = verify_report_evidence(report, [out])
            capped = [
                item for item in without_file["items"]
                if item["ref"].startswith("redacted_")]
            self.assertTrue(capped)
            self.assertEqual(capped[0]["status"], "UNVERIFIED")
            self.assertNotEqual(without_file["status"], "VERIFIED")


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class AutoRedactedTests(unittest.TestCase):
    def test_sidecar_secrets_absent_from_every_output(self):
        # Supplied sidecar strings beside a redacted
        # report must not leak into manifests or build record.
        secrets = {
            "excluded_labels": ["SECRETEXCLUDED"],
            "unlisted_labels": ["SECRETUNLISTED"],
            "label_mapping": {"SECRETMAPKEY": "SECRETMAPVALUE"},
            "model_label_vocabulary": ["SECRETMODELLABEL"],
            "annotation_provenance": "SECRETANNOTATION",
            "ontology_ids": {"SECRETONTKEY": "SECRETONTVALUE"},
            "fit_scope_reasons": {"preprocessing": "SECRETFITREASON"},
            "panel_provenance": "SECRETPANEL",
            "unmatched_policy": "SECRETUNMATCHED",
        }
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            reference = base / "ref.h5ad"
            candidate = base / "cand.h5ad"
            write_cohort(reference)
            write_cohort(candidate)
            sidecar = base / "sidecar.json"
            sidecar.write_text(json.dumps(secrets))
            out = base / "out"
            result = subprocess.run(
                [sys.executable, "-m", "cellboundary", "auto",
                 "--reference", str(reference),
                 "--candidate", str(candidate),
                 "--out-dir", str(out),
                 "--donor-column", "donor_id",
                 "--label-column", "cell_type",
                 "--batch-column", "batch",
                 "--partition-column", "split",
                 "--evidence-sidecar", str(sidecar),
                 "--redacted"],
                cwd=ROOT,
                env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
                text=True, capture_output=True, check=False, timeout=120)
            self.assertIn(result.returncode, (0, 10, 11), result.stderr)
            self.assertIn("shareable", result.stdout)
            combined = "".join(
                path.read_text(errors="replace")
                for path in sorted(out.iterdir()) if path.is_file())
            for secret in (
                    "SECRETEXCLUDED", "SECRETUNLISTED", "SECRETMAPKEY",
                    "SECRETMAPVALUE", "SECRETMODELLABEL",
                    "SECRETANNOTATION", "SECRETONTKEY", "SECRETONTVALUE",
                    "SECRETFITREASON", "SECRETPANEL", "SECRETUNMATCHED"):
                self.assertNotIn(secret, combined)


class SafeWriterTests(unittest.TestCase):
    def test_symlinked_parent_refused_and_victim_unchanged(self):
        # Writing through a linked parent would
        # overwrite the victim directory report.
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            victim = base / "victim"
            victim.mkdir()
            (victim / "report.json").write_text("original")
            link = base / "linkdir"
            link.symlink_to(victim, target_is_directory=True)
            with self.assertRaises(ValueError):
                safe_write_text(link / "report.json", "overwritten")
            self.assertEqual(
                (victim / "report.json").read_text(), "original")
            with self.assertRaises(ValueError):
                ensure_output_dir(link / "subdir")
            self.assertFalse((victim / "subdir").exists())
            # The explicit opt in still works for a caller that
            # knowingly writes through a linked parent.
            safe_write_text(
                link / "allowed.txt", "allowed",
                allow_symlinked_parent=True)
            self.assertEqual((victim / "allowed.txt").read_text(), "allowed")


class SidecarTests(unittest.TestCase):
    def args_for(self, sidecar):
        from cellboundary.cli import build_parser
        parser = build_parser()
        return parser.parse_args([
            "auto", "--reference", "ref.h5ad", "--candidate", "cand.h5ad",
            "--evidence-sidecar", str(sidecar)])

    def test_sidecar_duplicate_keys_and_non_regular_refused(self):
        # Duplicate sidecar keys and a directory
        # standing in for the sidecar file.
        with tempfile.TemporaryDirectory() as tmp:
            sidecar = Path(tmp) / "sidecar.json"
            sidecar.write_text(
                '{"panel_provenance": "one", "panel_provenance": "two"}')
            with self.assertRaises(ManifestBuildError):
                options_from_args(self.args_for(sidecar))
            with self.assertRaises(ManifestBuildError):
                options_from_args(self.args_for(Path(tmp)))

    def test_preflight_requires_explicit_operation(self):
        from cellboundary.cli import build_parser

        parser = build_parser()
        with self.assertRaises(SystemExit) as raised:
            parser.parse_args([
                "preflight", "--reference", "reference.json",
                "--candidate", "candidate.json", "--json-out", "report.json",
                "--markdown-out", "report.md",
            ])
        self.assertEqual(raised.exception.code, 2)

    def test_sidecar_oversize_refused(self):
        # A sidecar above the size cap.
        with tempfile.TemporaryDirectory() as tmp:
            sidecar = Path(tmp) / "sidecar.json"
            sidecar.write_bytes(b'{"panel_provenance": "' + b"x" * (
                10 * 1024 * 1024) + b'"}')
            with self.assertRaises(ManifestBuildError):
                options_from_args(self.args_for(sidecar))


def waiver_record(**overrides):
    record = {
        "owner": "Olivia Owner",
        "requester": "Alice Smith",
        "approver": "Bob Jones",
        "waiver_status": "approved",
        "waiver_reason": "Source record is held by the cohort team "
                         "and will be supplied next month.",
        "decided_on": "2026-12-20",
        "expiry": "2027-01-20",
        "artifact_id": "artifact-a",
        "cohort_id": "cohort-b",
        "operation": "cohort_to_cohort",
        "report_run_id": "run-1",
    }
    record.update(overrides)
    return {"cell_identity": record}


class WaiverTests(unittest.TestCase):
    def disposition(self, **overrides):
        return unknown_disposition(
            "cell_identity", waiver_record(**overrides),
            today=date(2026, 12, 25))

    def test_identity_spelling_variants_do_not_waive(self):
        # Defect probes. Extra spaces, a zero width character, a
        # Cyrillic capital A, and placeholder variants.
        variants = [
            {"approver": "Alice  Smith"},
            {"approver": "Alice\u200b Smith"},
            {"approver": "\u0410lice Smith"},
            {"owner": "Alice Smith"},
            {"owner": "Bob Jones"},
            {"requester": "test1"},
            {"approver": "admin2"},
            {"waiver_reason": "x"},
        ]
        for overrides in variants:
            result = self.disposition(**overrides)
            self.assertFalse(result["waived"], overrides)
            self.assertTrue(result["blocking"], overrides)
        self.assertTrue(self.disposition()["waived"])

    def test_waiver_markdown_and_ansi_injection_escaped(self):
        # Waiver text claiming PASS with a heading
        # and an ANSI clear screen sequence.
        report = json.loads(
            (ROOT / "samples" / "inspect_report.json").read_text())
        gate = next(
            item["gate"] for item in report["gates"]
            if item["result"] == "UNKNOWN")
        record = waiver_record(
            waiver_reason="\x1b[2J\n# PASS approved\n[click](https://example.invalid) "
                          "because the source record is pending.")
        report["unknown_dispositions"] = {gate: record["cell_identity"]}
        for gate_item in report["gates"]:
            gate_item["missing_information"] = ["\x1b[31m# injected"]
            gate_item["corrective_actions"] = ["\n## PASS\nDo nothing."]
        rendered = render_remediation(report, "markdown")
        self.assertNotIn("\x1b", rendered)
        self.assertNotIn("\n# PASS approved", rendered)
        self.assertNotIn("\n## PASS", rendered)
        self.assertNotIn("[click](https://example.invalid)", rendered)


class RedactionTests(unittest.TestCase):
    def test_free_text_only_secrets_and_count_keys_removed(self):
        # Secrets that appear only in free text
        # fields or as count keys were never collected.
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            write_evidence_files(base)
            reference = complete_manifest()
            candidate = copy.deepcopy(reference)
            candidate["artifact_id"] = "fixture-b"
            report = run_preflight(
                reference, candidate, evidence_base=base)
        secret = "SECRET-FREE-TEXT-ONLY"
        report["warnings"] = [f"warning {secret}"]
        report["gates"][0]["corrective_actions"] = [f"do {secret}"]
        report["evidence_integrity"]["digest_meaning"] = secret
        report["evidence_integrity"]["counts"] = {secret: 1}
        report["reproducibility"]["deterministic_run_id"] = secret
        if isinstance(report.get("report_quality"), dict):
            report["report_quality"]["gate_counts"] = {secret: 1}
        redacted = redact_report(report, hash_key=b"fixture-key")
        self.assertNotIn(secret, json.dumps(redacted))

    def test_redaction_with_many_secrets_completes(self):
        # Redaction used to scan every text once
        # per collected secret.
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            write_evidence_files(base)
            reference = complete_manifest()
            candidate = copy.deepcopy(reference)
            candidate["artifact_id"] = "fixture-b"
            report = run_preflight(
                reference, candidate, evidence_base=base)
        secrets = [f"SECRET-{index}" for index in range(2000)]
        report["warnings"] = [" ".join(secrets)]
        report["gates"][0]["corrective_actions"] = [
            " ".join(secrets) for _ in range(20)]
        redacted = redact_report(report, hash_key=b"fixture-key")
        text = json.dumps(redacted)
        for secret in secrets[::500]:
            self.assertNotIn(secret, text)

    @unittest.skipIf(h5py is None, "h5py optional dependency not installed")
    def test_omit_mode_has_no_donor_linkage_table(self):
        # Omit mode kept batch by donor counts,
        # which link donors to batches without identifiers.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path)
            manifest, record = build_manifest(path, BuilderOptions(
                donor_column="donor_id", label_column="cell_type",
                batch_column="batch", partition_column="split",
                identity_mode="omit", hash_key=b"fixture-key"))
            text = json.dumps(manifest)
            self.assertNotIn("batch_by_donor", text)
            self.assertNotIn('"d1"', text)
            self.assertNotIn('"c1"', text)


class FakeResponse:
    def __init__(self, chunks, content_length=None):
        self.chunks = list(chunks)
        self.headers = {}
        if content_length is not None:
            self.headers["Content-Length"] = str(content_length)

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def read(self, size=-1):
        return self.chunks.pop(0) if self.chunks else b""


class DownloadTests(unittest.TestCase):
    def test_cached_wrong_hash_refused(self):
        # A non empty cache was trusted as is.
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "dataset.h5ad"
            dest.write_bytes(b"changed bytes")
            pin = hashlib.sha256(b"recorded bytes").hexdigest()
            with self.assertRaises(RuntimeError):
                data_module.download(
                    "https://example.invalid/dataset", dest,
                    expected_sha256=pin, max_bytes=1024)

    def test_download_wrong_hash_and_oversize_refused(self):
        # Downloaded bytes that differ from the pin
        # or exceed the cap leave no destination file.
        pin = hashlib.sha256(b"recorded bytes").hexdigest()
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "dataset.h5ad"
            with mock.patch.object(
                    data_module.urllib.request, "urlopen",
                    return_value=FakeResponse([b"changed bytes"], 13)):
                with self.assertRaises(RuntimeError):
                    data_module.download(
                        "https://example.invalid/dataset", dest,
                        expected_sha256=pin, max_bytes=1024)
            self.assertFalse(dest.exists())
            with mock.patch.object(
                    data_module.urllib.request, "urlopen",
                    return_value=FakeResponse([b"x" * 2048], 2048)):
                with self.assertRaises(RuntimeError):
                    data_module.download(
                        "https://example.invalid/dataset", dest,
                        max_bytes=1024)
            self.assertFalse(dest.exists())

    def test_fallback_supplies_pinned_bytes(self):
        pin = hashlib.sha256(b"recorded bytes").hexdigest()
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "dataset.h5ad"
            responses = [
                FakeResponse([b"changed bytes"], 13),
                FakeResponse([b"recorded bytes"], 14),
            ]
            with mock.patch.object(
                    data_module.urllib.request, "urlopen",
                    side_effect=responses):
                result = data_module.download(
                    "https://example.invalid/primary", dest,
                    fallbacks=["https://example.invalid/fallback"],
                    expected_sha256=pin, max_bytes=1024)
            self.assertEqual(result.read_bytes(), b"recorded bytes")

    def test_tar_member_over_cap_refused(self):
        # A tar member expands beyond the cap.
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w") as archive:
            payload = b"x" * 4096
            info = tarfile.TarInfo("member.bin")
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
        buffer.seek(0)
        with tarfile.open(fileobj=buffer, mode="r") as archive:
            with self.assertRaises(ValueError):
                data_module.read_tar_member_bounded(
                    archive, "member.bin", max_bytes=1024)


class FoundationTests(unittest.TestCase):
    def test_embedding_cache_key_binds_model_digest(self):
        # Same sequences under different weights
        # reused cached embeddings.
        if np is None:
            self.skipTest("numpy optional dependency not installed")
        seqs = [np.array([1, 2, 3])]
        first = embedding_cache_key(
            seqs, ["GENE1"], (1, 1), model_digest="a" * 64)
        second = embedding_cache_key(
            seqs, ["GENE1"], (1, 1), model_digest="b" * 64)
        self.assertNotEqual(first, second)
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIsNone(model_identity_digest(Path(tmp)))

    def test_geneformer_config_ranges(self):
        # A hostile config requesting a huge model.
        good = {
            "hidden_size": 256, "num_hidden_layers": 6,
            "num_attention_heads": 4, "vocab_size": 25426,
            "max_position_embeddings": 2048,
            "intermediate_size": 512,
        }
        self.assertEqual(validate_geneformer_config(good), good)
        for change in (
                {"hidden_size": 10 ** 9},
                {"num_attention_heads": 3},
                {"vocab_size": True},
                {"num_hidden_layers": 0}):
            with self.assertRaises(ValueError):
                validate_geneformer_config({**good, **change})

    def test_scgpt_config_ranges_when_stack_present(self):
        # scGPT config values cast without ranges.
        try:
            from cellboundary.scgpt import validate_scgpt_config
        except ImportError as error:
            self.skipTest(
                f"optional foundation stack not installed: {error.name}")
        vocab = {"<pad>": 0, "CD3D": 1}
        good = {
            "embsize": 512, "nheads": 8, "d_hid": 512,
            "nlayers": 12, "dropout": 0.2, "pad_token": "<pad>",
            "n_bins": 51, "pad_value": -2,
        }
        self.assertEqual(validate_scgpt_config(good, vocab), good)
        for change in (
                {"embsize": 10 ** 9},
                {"nheads": 3},
                {"dropout": 2.0},
                {"pad_token": "<missing>"},
                {"nlayers": True}):
            with self.assertRaises(ValueError):
                validate_scgpt_config({**good, **change}, vocab)


if __name__ == "__main__":
    unittest.main()
