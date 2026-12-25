"""Regression tests for the security review fixes.

Software fixtures only. These are not biological evidence.
"""

import copy
import hashlib
import io
import json
import os
import pickle
import stat
import tempfile
import unittest
import warnings
import zipfile
from pathlib import Path
from unittest import mock

from cellboundary._safe_output import safe_write_text
from cellboundary.checkpoint_verification import (
    load_checkpoint_config_metadata,
    load_vocabulary_metadata,
)
from cellboundary.cli import main as cli_main
from cellboundary.evidence_integrity import (
    assess_evidence,
    make_provenance_record,
    sha256_bytes,
    verify_report_evidence,
)
from cellboundary.inspect import inspect_cohort
from cellboundary.manifest_builder import (
    BuilderOptions,
    ManifestBuildError,
    _H5Metadata,
    _hash_value,
    build_manifest,
    redact_report,
)
from cellboundary.transfer_preflight import (
    _pretraining_gate,
    load_manifest,
    run_preflight,
    validate_report,
)

try:
    import h5py
except ImportError:
    h5py = None

try:
    import numpy as np
except ImportError:
    np = None


def complete_record(path, ref):
    return make_provenance_record(
        ref,
        path=path,
        created_at="2026-12-23T00:00:00Z",
        source_identity="fixture source",
        software_name="fixture software",
        software_version="1.0",
        dataset_id="fixture-dataset",
        checkpoint_id="fixture-checkpoint",
    )


class GeneformerHashGateTests(unittest.TestCase):
    def test_mismatched_pickle_is_refused_before_execution(self):
        from cellboundary import geneformer

        with tempfile.TemporaryDirectory() as tmp:
            marker = Path(tmp) / "executed"
            payload = (
                b"cos\nsystem\np0\n(S'touch " + str(marker).encode()
                + b"'\np1\ntp2\nRp3\n.")
            for name in geneformer.PINNED_DICTIONARY_SHA256:
                (Path(tmp) / name).write_bytes(payload)
            with self.assertRaises(ValueError):
                geneformer.load_dictionaries(tmp)
            self.assertFalse(marker.exists())

    def test_pinned_bytes_load_and_missing_file_fails_closed(self):
        from cellboundary import geneformer

        with tempfile.TemporaryDirectory() as tmp:
            values = [{"ENSG1": 1}, {"ENSG1": 0.5}, {"ENSG1": "ENSG1"}]
            pins = {}
            for name, value in zip(
                    geneformer.PINNED_DICTIONARY_SHA256, values):
                data = pickle.dumps(value)
                (Path(tmp) / name).write_bytes(data)
                pins[name] = hashlib.sha256(data).hexdigest()
            with mock.patch.dict(
                    geneformer.PINNED_DICTIONARY_SHA256, pins, clear=True):
                self.assertEqual(
                    geneformer.load_dictionaries(tmp), tuple(values))
                (Path(tmp) / next(iter(pins))).unlink()
                with self.assertRaises(ValueError):
                    geneformer.load_dictionaries(tmp)


class _HardLink:
    pass


class _SoftLink:
    def __init__(self, path):
        self.path = path


class _ExternalLink:
    def __init__(self, filename, path):
        self.filename = filename
        self.path = path


class _FakeDataset:
    def __init__(self, values):
        self.values = values
        self.shape = (len(values),)

        class Dtype:
            itemsize = 8
            names = None

        self.dtype = Dtype()

    def __getitem__(self, key):
        return self.values


class _FakeGroup:
    def __init__(self, children, links=None):
        self.children = children
        self.links = links or {}
        self.attrs = {}

    def keys(self):
        return list(self.children)

    def getlink(self, name):
        if name in self.links:
            return self.links[name]
        return _HardLink() if name in self.children else None

    def __getitem__(self, name):
        return self.children[name]


class H5AllowlistTests(unittest.TestCase):
    def _reader(self):
        obs = _FakeGroup(
            {"_index": _FakeDataset(["c1"]), "donor_id": _FakeDataset([1])},
            links={"donor_id": _SoftLink("/X")})
        uns = _FakeGroup(
            {"input_scale": _FakeDataset(["raw_counts"])},
            links={"input_scale": _ExternalLink("other.h5", "/scale")})
        root = _FakeGroup({"obs": obs, "uns": uns, "X": _FakeDataset([9])})
        return _H5Metadata(root)

    def test_soft_and_external_links_refused(self):
        reader = self._reader()
        with self.assertRaises(ManifestBuildError):
            reader.values("obs/donor_id")
        with self.assertRaises(ManifestBuildError):
            reader.values("uns/input_scale")
        with self.assertRaises(ManifestBuildError):
            reader.dataframe_column(
                "obs", {"kind": "group", "index_name": "_index"}, "donor_id")

    def test_path_injection_components_refused(self):
        reader = self._reader()
        for path in ("obs/../X", "/X", "obs/./donor_id", "X"):
            with self.subTest(path=path):
                with self.assertRaises(ManifestBuildError):
                    reader.values(path)
        with self.assertRaises(ManifestBuildError):
            reader.shape_only("obsm/../X")
        for column in ("../X", "a/b", "..", "."):
            with self.subTest(column=column):
                with self.assertRaises(ManifestBuildError):
                    reader.dataframe_column(
                        "obs", {"kind": "group", "index_name": "_index"},
                        column)

    @unittest.skipUnless(h5py is not None, "h5py not installed")
    def test_real_h5ad_soft_link_to_x_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            with h5py.File(path, "w") as root:
                root.create_dataset("X", data=[[1, 2]])
                obs = root.create_group("obs")
                obs.create_dataset("_index", data=[b"c1", b"c2"])
                obs["donor_id"] = h5py.SoftLink("/X")
                var = root.create_group("var")
                var.create_dataset("_index", data=[b"ENSG1", b"ENSG2"])
            with self.assertRaises(ManifestBuildError):
                build_manifest(path, BuilderOptions(donor_column="donor_id"))


class DigestDisclosureTests(unittest.TestCase):
    def test_mismatch_does_not_disclose_observed_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "secret.txt"
            path.write_bytes(b"short private value" * 100000)
            record = complete_record(path, "secret.txt")
            record["sha256"] = "0" * 64
            result = assess_evidence([record], evidence_base=tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIsNone(result["items"][0]["observed_sha256"])
            self.assertNotIn(
                hashlib.sha256(path.read_bytes()).hexdigest(),
                json.dumps(result))

    def test_pretraining_mismatch_does_not_disclose_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pretraining.txt"
            path.write_bytes(b"private evidence" * 100000)
            manifest = {
                "evidence_refs": [],
                "pretraining_overlap": {
                    "status": "evidence_no_overlap",
                    "evidence_refs": [
                        {"ref": "pretraining.txt", "sha256": "0" * 64}],
                },
            }
            gate = _pretraining_gate(manifest, manifest, tmp)
            self.assertEqual(gate["result"], "FAIL")
            self.assertNotIn(
                hashlib.sha256(path.read_bytes()).hexdigest(),
                json.dumps(gate))
            resolved = gate["details"]["reference"]["resolved_evidence"]
            self.assertEqual(resolved[0]["state"], "hash_mismatch")
            self.assertNotIn("sha256", resolved[0])


class VerifyReportCrossCheckTests(unittest.TestCase):
    def test_deleted_gate_evidence_item_cannot_verify(self):
        with tempfile.TemporaryDirectory() as tmp:
            good = Path(tmp) / "good.txt"
            good.write_text("good")
            missing = Path(tmp) / "missing.txt"
            missing.write_text("missing")
            records = [
                complete_record(good, "good.txt"),
                complete_record(missing, "missing.txt"),
            ]
            missing.unlink()
            evidence = assess_evidence(records, evidence_base=tmp)
            self.assertEqual(evidence["status"], "MISSING")
            evidence["items"] = [
                item for item in evidence["items"]
                if item["ref"] != "missing.txt"]
            report = {
                "schema_version": "1.3",
                "run_id": "a" * 64,
                "overall_disposition": "PASS",
                "evidence_integrity": evidence,
                "gates": [{
                    "gate": "cell_identity",
                    "evidence_refs": ["good.txt", "missing.txt"],
                    "evidence_refs_by_side": {
                        "reference": ["good.txt"],
                        "candidate": ["missing.txt"],
                    },
                }],
            }
            result = verify_report_evidence(report, tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn(
                "REPORT_GATE_EVIDENCE_CLAIM_WITHOUT_ITEM",
                result["reason_codes"])
            self.assertFalse(result["report_signed"])
            self.assertIn("unsigned", result["verification_scope"])

    def test_duplicate_item_and_extra_provenance_item(self):
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "first.json"
            second = Path(tmp) / "second.json"
            for path in (first, second):
                path.write_text(json.dumps({
                    "kind": "gate_evidence",
                    "subject_id": "fixture-dataset",
                    "measured": {"vocabulary_size": 2}}) + "\n")
            records = [
                complete_record(first, "first.json"),
                complete_record(second, "second.json"),
            ]
            # Structured gate evidence must record the claim it
            # measures. Without claims it no longer verifies.
            for record in records:
                record["kind"] = "gate_evidence"
                record["subject_id"] = "fixture-dataset"
                record["claims"] = {"vocabulary_size": 2}
            evidence = assess_evidence(records, evidence_base=tmp)
            report = {
                "schema_version": "1.3", "run_id": "a" * 64,
                "evidence_integrity": evidence,
                "gates": [{"gate": "cell_identity",
                           "evidence_refs": ["first.json"]}],
            }
            # Supplied file provenance beyond gate claims is legitimate
            # in inspect bundles and is still recomputed.
            self.assertEqual(
                verify_report_evidence(report, tmp)["status"], "VERIFIED")
            duplicate = copy.deepcopy(report)
            duplicate["evidence_integrity"]["items"].append(
                copy.deepcopy(evidence["items"][0]))
            result = verify_report_evidence(duplicate, tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn(
                "REPORT_EVIDENCE_ITEM_DUPLICATE_REF", result["reason_codes"])


class SafeOutputTests(unittest.TestCase):
    def test_symlink_refused_permissions_and_input_collision(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            victim = base / "victim.txt"
            victim.write_text("victim")
            link = base / "report.json"
            link.symlink_to(victim)
            with self.assertRaises(ValueError):
                safe_write_text(link, "report")
            self.assertEqual(victim.read_text(), "victim")

            out = base / "out.json"
            safe_write_text(out, "report")
            self.assertEqual(stat.S_IMODE(out.stat().st_mode), 0o600)
            with self.assertRaises(ValueError):
                safe_write_text(out, "again", inputs=[out])

    def test_auto_symlink_and_input_collision_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            reference = base / "reference.csv"
            candidate = base / "candidate.csv"
            reference.write_text("cell_id,donor,ENSG1\nc1,d1,1\n")
            candidate.write_text("cell_id,donor,ENSG1\nc1,d1,1\n")
            out = base / "out"
            out.mkdir()
            victim = base / "victim.txt"
            victim.write_text("victim")
            (out / "report.json").symlink_to(victim)
            code = cli_main([
                "auto", "--reference", str(reference),
                "--candidate", str(candidate), "--out-dir", str(out),
                "--donor-column", "donor",
            ])
            self.assertEqual(code, 2)
            self.assertEqual(victim.read_text(), "victim")

            collision_out = base / "collision"
            collision_out.mkdir()
            inside = collision_out / "candidate_manifest.json"
            inside.write_text("cell_id,donor,ENSG1\nc1,d1,1\n")
            code = cli_main([
                "auto", "--reference", str(reference),
                "--candidate", str(inside), "--out-dir", str(collision_out),
                "--donor-column", "donor",
            ])
            self.assertEqual(code, 2)
            self.assertIn("cell_id", inside.read_text())

    def test_inspect_supplied_input_collision_refused_before_reading(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            cohort = base / "cohort.h5ad"
            cohort.write_bytes(b"not read before the output check")
            out = base / "out"
            out.mkdir()
            supplied = out / "report.json"
            supplied.write_text("supplied checkpoint bytes")
            with self.assertRaises(ManifestBuildError):
                inspect_cohort(
                    cohort, "scgpt-blood", out, checkpoint_file=supplied)
            self.assertEqual(supplied.read_text(), "supplied checkpoint bytes")


class RedactionTests(unittest.TestCase):
    def test_short_identifiers_and_unknown_fields_stripped(self):
        manifest = {
            "schema_version": "1.0",
            "artifact_id": "D1",
            "dataset": {"id": "HIV", "version": "SFO"},
            "cells": {"ids": ["a"], "donor_ids": ["D1"]},
            "artifact": {"kind": "embedding", "shape": [1, 1]},
        }
        report = run_preflight(
            manifest, manifest, operation="bounded_pipeline_comparison")
        report["future_secret_field"] = "TOPSECRETVALUE"
        report["gates"][0]["future_secret_field"] = "GATESECRETVALUE"
        report["gates"][0]["corrective_actions"] = [
            "Check D1 at HIV site SFO before reuse."]
        report["report_quality"]["future_secret_field"] = "QUALITYSECRET"
        item = report["evidence_integrity"]["items"][0]
        item["future_secret_field"] = "ITEMSECRET"
        item["provenance"] = {
            "ref": item["ref"],
            "media_type": "MEDIASECRET",
        }
        item["observed_sha256"] = "b" * 64
        item["expected_sha256"] = "a" * 64

        redacted = redact_report(report)
        text = json.dumps(redacted)
        for secret in (
                "TOPSECRETVALUE", "GATESECRETVALUE", "QUALITYSECRET",
                "ITEMSECRET", "MEDIASECRET"):
            self.assertNotIn(secret, text)
        action = redacted["gates"][0]["corrective_actions"][0]
        for short in (" D1 ", " HIV ", " SFO "):
            self.assertNotIn(short, action)
        self.assertNotIn("future_secret_field", redacted)
        self.assertNotIn("future_secret_field", redacted["gates"][0])
        self.assertIsNone(
            redacted["evidence_integrity"]["items"][0]["observed_sha256"])


class ParserCapTests(unittest.TestCase):
    def test_csv_field_limit_becomes_manifest_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "wide.csv"
            path.write_text("cell_id,donor\nc1," + "x" * 200000 + "\n")
            with self.assertRaises(ManifestBuildError):
                build_manifest(path, BuilderOptions(donor_column="donor"))

    def test_deep_json_and_size_cap_become_value_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "manifest.json"
            path.write_text("[" * 10000 + "]" * 10000)
            with self.assertRaises(ValueError):
                load_manifest(path)
            path.write_text(json.dumps({
                "schema_version": "1.0", "artifact_id": "x" * 100}))
            with mock.patch(
                    "cellboundary.transfer_preflight.MAX_MANIFEST_BYTES", 10):
                with self.assertRaisesRegex(ValueError, "size cap"):
                    load_manifest(path)

            config = Path(tmp) / "config.json"
            config.write_text('{"a":' * 10000 + "1" + "}" * 10000)
            with self.assertRaises(ValueError):
                load_checkpoint_config_metadata(config)

    def test_vocabulary_sentinel_name_is_real_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "vocab.json"
            path.write_text(json.dumps({
                "__cellboundary_duplicate_keys__": 1, "ENSG1": 2}))
            metadata = load_vocabulary_metadata(path)
            self.assertIn("__cellboundary_duplicate_keys__", metadata["genes"])
            self.assertEqual(metadata["duplicate_json_keys"], [])

    @unittest.skipUnless(np is not None, "numpy not installed")
    def test_npz_duplicate_members_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "duplicate.npz"
            buffer = io.BytesIO()
            np.save(buffer, np.array(["c1"]))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with zipfile.ZipFile(path, "w") as archive:
                    archive.writestr("cell_ids.npy", buffer.getvalue())
                    archive.writestr("cell_ids.npy", buffer.getvalue())
                    embedding = io.BytesIO()
                    np.save(embedding, np.zeros((1, 1)))
                    archive.writestr("embedding.npy", embedding.getvalue())
            with self.assertRaises(ManifestBuildError):
                build_manifest(path)

    @unittest.skipUnless(np is not None, "numpy not installed")
    def test_npz_fabricated_header_shape_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fabricated.npz"
            header = str({
                "descr": "<f8", "fortran_order": False,
                "shape": (100000, 100000)}).encode("latin1")
            header += b" " * (64 - len(header) % 64 - 1) + b"\n"
            member = (
                b"\x93NUMPY\x01\x00" + len(header).to_bytes(2, "little")
                + header)
            with zipfile.ZipFile(path, "w") as archive:
                archive.writestr("embedding.npy", member)
                cells = io.BytesIO()
                np.save(cells, np.array(["c1"]))
                archive.writestr("cell_ids.npy", cells.getvalue())
            with self.assertRaisesRegex(ManifestBuildError, "smaller"):
                build_manifest(path)


class IdentifierHashingTests(unittest.TestCase):
    def test_type_tagged_encoding_and_strict_utf8(self):
        key = b"k" * 32
        hashes = {
            _hash_value(key, "donor", value)
            for value in (1, "1", 1.0, True)
        }
        self.assertEqual(len(hashes), 4)
        self.assertEqual(
            _hash_value(key, "donor", b"1"),
            _hash_value(key, "donor", "1"))
        with self.assertRaises(ManifestBuildError):
            _hash_value(key, "donor", b"\xff\xfe")

    def test_hash_key_not_pickled(self):
        options = BuilderOptions(hash_key=b"secret-key-material-123456")
        data = pickle.dumps(options)
        self.assertNotIn(b"secret-key-material-123456", data)
        restored = pickle.loads(data)
        self.assertNotEqual(restored.hash_key, options.hash_key)

    @unittest.skipUnless(np is not None, "numpy not installed")
    def test_npz_integer_and_string_donors_do_not_collapse(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifests = []
            for name, donors in (
                    ("int.npz", np.array([1, 1])),
                    ("str.npz", np.array(["1", "1"]))):
                path = Path(tmp) / name
                np.savez(
                    path,
                    embedding=np.zeros((2, 2)),
                    cell_ids=np.array(["c1", "c2"]),
                    donor_ids=donors,
                )
                manifest, _ = build_manifest(
                    path,
                    BuilderOptions(
                        donor_column="donor_ids", hash_key=b"k" * 32))
                manifests.append(manifest)
            self.assertNotEqual(
                manifests[0]["cells"]["donor_ids"],
                manifests[1]["cells"]["donor_ids"])


if __name__ == "__main__":
    unittest.main()
