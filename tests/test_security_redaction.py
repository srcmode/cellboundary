"""Redaction and parser security tests.

Software fixtures only, in disposable directories. These are not
biological evidence.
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
import zipfile
from pathlib import Path
from unittest import mock

from cellboundary._safe_output import ensure_output_dir, safe_write_text
from cellboundary.checkpoint_verification import load_checkpoint_config_metadata
from cellboundary.cli import main as cli_main
from cellboundary.evidence_integrity import (
    assess_evidence,
    make_provenance_record,
    sha256_file,
    verify_report_evidence,
)
from cellboundary.inspect import inspect_cohort
from cellboundary.manifest_builder import (
    BuilderOptions,
    ManifestBuildError,
    _H5Metadata,
    build_manifest,
    redact_report,
)
from cellboundary.transfer_preflight import run_preflight, validate_report
from cellboundary.tutorial import main as tutorial_main
from cellboundary.validation_kit import (
    complete_manifest,
    main as kit_main,
    write_evidence,
)

try:
    from test_gate_edge_cases import (
        complete_manifest as passable_manifest,
        write_evidence_files as write_passable_evidence,
    )
except ModuleNotFoundError:
    from tests.test_gate_edge_cases import (
        complete_manifest as passable_manifest,
        write_evidence_files as write_passable_evidence,
    )

try:
    import h5py
except ImportError:
    h5py = None

try:
    import numpy as np
except ImportError:
    np = None

try:
    import pyarrow
    import pyarrow.parquet
except ImportError:
    pyarrow = None


def complete_record(path, ref, **overrides):
    values = {
        "created_at": "2026-12-23T00:00:00Z",
        "source_identity": "fixture source",
        "software_name": "fixture software",
        "software_version": "1.0",
        "dataset_id": "fixture-dataset",
        "checkpoint_id": "fixture-checkpoint",
    }
    values.update(overrides)
    return make_provenance_record(ref, path=path, **values)


@unittest.skipUnless(h5py is not None, "h5py not installed")
class Hdf5HardLinkTests(unittest.TestCase):
    def _write(self, path, mode):
        with h5py.File(path, "w") as root:
            counts = root.create_dataset("X", data=[111, 222])
            obs = root.create_group("obs")
            obs.create_dataset("_index", data=[b"c1", b"c2"])
            var = root.create_group("var")
            var.create_dataset("_index", data=[b"ENSG1", b"ENSG2"])
            if mode == "donor_x":
                obs["donor_id"] = counts
            elif mode == "var_x":
                strings = root.create_dataset(
                    "strings", data=[b"ENSG1", b"ENSG2"])
                root["X2"] = strings
                # X itself is numeric here, so link var index to a
                # dataset that is also under layers.
                layers = root.create_group("layers")
                layers["counts"] = strings
                del var["_index"]
                var["_index"] = strings
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])
            elif mode == "codes_x":
                labels = obs.create_group("cell_type")
                labels["codes"] = counts
                labels.create_dataset(
                    "categories", data=[b"T cell", b"B cell"])
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])
            elif mode == "uns_x":
                uns = root.create_group("uns")
                scale = root.create_dataset(
                    "scale_values", data=[b"raw_counts"])
                layers = root.create_group("layers")
                layers["scale"] = scale
                uns["input_scale"] = scale
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])
            elif mode == "obs_layers":
                layers = root.create_group("layers")
                fake_obs = layers.create_group("obs_like")
                fake_obs.create_dataset("_index", data=[b"c1", b"c2"])
                fake_obs.create_dataset("donor_id", data=[b"d1", b"d2"])
                del root["obs"]
                root["obs"] = fake_obs
            elif mode == "obsm_shape_x":
                obsm = root.create_group("obsm")
                obsm["embedding"] = counts
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])
            else:
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])

    def test_hard_links_to_forbidden_data_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            for mode in ("donor_x", "var_x", "codes_x", "obs_layers"):
                with self.subTest(mode=mode):
                    path = Path(tmp) / f"{mode}.h5ad"
                    self._write(path, mode)
                    options = BuilderOptions(donor_column="donor_id")
                    if mode == "codes_x":
                        options.label_column = "cell_type"
                    with self.assertRaises(ManifestBuildError):
                        build_manifest(path, options)

    def test_uns_hard_link_and_obsm_shape_hard_link_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "uns.h5ad"
            self._write(path, "uns_x")
            with h5py.File(path, "r") as root:
                with self.assertRaises(ManifestBuildError):
                    _H5Metadata(root).values("uns/input_scale")
            path = Path(tmp) / "shape.h5ad"
            self._write(path, "obsm_shape_x")
            with h5py.File(path, "r") as root:
                with self.assertRaises(ManifestBuildError):
                    _H5Metadata(root).shape_only("obsm/embedding")

    def test_normal_metadata_and_obsm_shape_still_work(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ok.h5ad"
            with h5py.File(path, "w") as root:
                root.create_dataset("X", data=[[1, 2], [3, 4]])
                obs = root.create_group("obs")
                obs.create_dataset("_index", data=[b"c1", b"c2"])
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])
                var = root.create_group("var")
                var.create_dataset("_index", data=[b"ENSG1", b"ENSG2"])
                obsm = root.create_group("obsm")
                obsm.create_dataset("embedding", data=[[0.1], [0.2]])
            manifest, _ = build_manifest(
                path,
                BuilderOptions(
                    donor_column="donor_id", embedding_key="embedding"))
            self.assertEqual(manifest["artifact"]["shape"], [2, 1])

    def test_variable_length_string_bytes_charged(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "vlen.h5ad"
            dtype = h5py.string_dtype(encoding="utf-8")
            with h5py.File(path, "w") as root:
                obs = root.create_group("obs")
                obs.create_dataset("_index", data=[b"c1", b"c2"])
                obs.create_dataset(
                    "donor_id",
                    data=np.array(["d" * 5000, "e" * 5000], dtype=object),
                    dtype=dtype)
                var = root.create_group("var")
                var.create_dataset("_index", data=[b"ENSG1", b"ENSG2"])
            with mock.patch(
                    "cellboundary.manifest_builder.MAX_TOTAL_METADATA_BYTES",
                    4096):
                with self.assertRaises(ManifestBuildError):
                    build_manifest(
                        path, BuilderOptions(donor_column="donor_id"))

    def test_many_keys_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "keys.h5ad"
            with h5py.File(path, "w") as root:
                obs = root.create_group("obs")
                obs.create_dataset("_index", data=[b"c1"])
                for index in range(20):
                    obs.create_dataset(f"col_{index}", data=[b"x"])
                var = root.create_group("var")
                var.create_dataset("_index", data=[b"ENSG1"])
            with mock.patch(
                    "cellboundary.manifest_builder.MAX_HDF5_KEYS", 5):
                with self.assertRaises(ManifestBuildError):
                    build_manifest(path)


class VerifyReportAuthenticationTests(unittest.TestCase):
    def _report_file(self, tmp):
        base = Path(tmp)
        # A PASS report needs realistic denominators, so this uses
        # the enlarged passable fixture pair.
        write_passable_evidence(base)
        manifest = passable_manifest()
        candidate = copy.deepcopy(manifest)
        candidate["artifact_id"] = "fixture-b"
        report = run_preflight(
            manifest, candidate,
            operation="direct_embedding_comparison", evidence_base=base)
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(report), [])
        path = base / "report.json"
        path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        return base, path, report

    def test_unsigned_consistent_report_is_not_verified(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, path, _ = self._report_file(tmp)
            with mock.patch("sys.stdout", new=io.StringIO()) as out:
                code = cli_main([
                    "verify-report", str(path),
                    "--evidence-base", str(base)])
            self.assertEqual(code, 12)
            self.assertIn("CONSISTENT_UNAUTHENTICATED", out.getvalue())
            self.assertNotIn("Evidence integrity VERIFIED", out.getvalue())

    def test_trusted_digest_verifies_and_wrong_digest_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, path, _ = self._report_file(tmp)
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            with mock.patch("sys.stdout", new=io.StringIO()) as out:
                code = cli_main([
                    "verify-report", str(path),
                    "--evidence-base", str(base),
                    "--expected-report-sha256", digest])
            self.assertEqual(code, 0)
            self.assertIn("Evidence integrity VERIFIED", out.getvalue())
            with mock.patch("sys.stdout", new=io.StringIO()):
                code = cli_main([
                    "verify-report", str(path),
                    "--evidence-base", str(base),
                    "--expected-report-sha256", "0" * 64])
            self.assertEqual(code, 10)

    def test_forged_consistent_report_needs_trusted_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, path, report = self._report_file(tmp)
            original_digest = hashlib.sha256(path.read_bytes()).hexdigest()
            forged = copy.deepcopy(report)
            forged["run_id"] = "f" * 64
            path.write_text(json.dumps(forged, indent=2, sort_keys=True) + "\n")
            with mock.patch("sys.stdout", new=io.StringIO()) as out:
                code = cli_main([
                    "verify-report", str(path),
                    "--evidence-base", str(base)])
            self.assertEqual(code, 12)
            self.assertNotIn("Evidence integrity VERIFIED", out.getvalue())
            with mock.patch("sys.stdout", new=io.StringIO()):
                code = cli_main([
                    "verify-report", str(path),
                    "--evidence-base", str(base),
                    "--expected-report-sha256", original_digest])
            self.assertEqual(code, 10)

    def test_consistency_only_exits_zero_without_verified_claim(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, path, _ = self._report_file(tmp)
            with mock.patch("sys.stdout", new=io.StringIO()) as out:
                code = cli_main([
                    "verify-report", str(path),
                    "--evidence-base", str(base), "--consistency-only"])
            self.assertEqual(code, 0)
            self.assertIn("CONSISTENT_UNAUTHENTICATED", out.getvalue())
            self.assertNotIn("Evidence integrity VERIFIED", out.getvalue())


class SafeWriterTests(unittest.TestCase):
    def test_kit_dangling_symlink_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            out = base / "kit-out"
            out.mkdir()
            victim = base / "victim.json"
            (out / "tester_report.json").symlink_to(victim)
            with self.assertRaises(SystemExit):
                kit_main(["--out-dir", str(out)])
            self.assertFalse(victim.exists())

    def test_tutorial_symlink_report_refused_and_modes(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            out = base / "tutorial-out"
            out.mkdir()
            victim = base / "victim.json"
            victim.write_text("victim")
            (out / "report.json").symlink_to(victim)
            with self.assertRaises(SystemExit):
                tutorial_main(["--out-dir", str(out)])
            self.assertEqual(victim.read_text(), "victim")

            clean = base / "clean"
            self.assertEqual(tutorial_main(["--out-dir", str(clean)]), 0)
            self.assertEqual(
                stat.S_IMODE((clean / "report.json").stat().st_mode), 0o600)
            self.assertEqual(
                stat.S_IMODE(clean.stat().st_mode), 0o700)

    def test_symlinked_output_directory_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            victim = base / "victim-dir"
            victim.mkdir()
            link = base / "out"
            link.symlink_to(victim, target_is_directory=True)
            with self.assertRaises(ValueError):
                ensure_output_dir(link)
            with self.assertRaises(SystemExit):
                kit_main(["--out-dir", str(link)])
            self.assertEqual(list(victim.iterdir()), [])

    def test_safe_write_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.txt"
            safe_write_text(path, "data")
            self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o600)


class RedactionTests(unittest.TestCase):
    def _report(self):
        manifest = {
            "schema_version": "1.0",
            "artifact_id": "D1",
            "dataset": {"id": "SecretCohort", "version": "1"},
            "cells": {"ids": ["a"], "donor_ids": ["D1"]},
            "artifact": {"kind": "embedding", "shape": [1, 1]},
        }
        return run_preflight(
            manifest, manifest, operation="bounded_pipeline_comparison")

    def test_secrets_in_retained_known_fields_removed(self):
        report = self._report()
        report["operation"] = "SECRETOPERATION"
        report["reason_codes"] = list(report["reason_codes"]) + ["SECRETCODE"]
        report["report_quality"]["reason_codes"] = list(report["reason_codes"])
        report["report_quality"]["dataset_identities"] = {
            "reference": {"dataset_id": "QUALITYSECRET"}}
        report["report_quality"]["migration"] = {
            "original_run_id": "MIGRATIONSECRET",
            "migrated_from": "MIGRATEDSECRET",
        }
        report["gates"][0]["details"] = {"donor_id": 987654321}
        report["gates"][0]["corrective_actions"] = [
            "Check _D1_ and secretcohort and SecretCohort before reuse."]
        redacted = redact_report(report)
        text = json.dumps(redacted)
        for secret in (
                "SECRETOPERATION", "SECRETCODE",
                "MIGRATIONSECRET", "MIGRATEDSECRET", "987654321",
                "_D1_", "secretcohort", "SecretCohort"):
            self.assertNotIn(secret, text)
        # Quality identity copies must not survive when the top
        # level identities section is absent.
        report = self._report()
        del report["identities"]
        report["report_quality"]["dataset_identities"] = {
            "reference": {"dataset_id": "QUALITYSECRET"}}
        self.assertNotIn(
            "QUALITYSECRET", json.dumps(redact_report(report)))

    def test_auto_redacted_raw_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            for name in ("ref.csv", "cand.csv"):
                (base / name).write_text("cell_id,donor,ENSG1\nc1,d1,1\n")
            with mock.patch("sys.stderr", new=io.StringIO()):
                code = cli_main([
                    "auto", "--reference", str(base / "ref.csv"),
                    "--candidate", str(base / "cand.csv"),
                    "--out-dir", str(base / "out"),
                    "--donor-column", "donor", "--redacted",
                    "--identity-mode", "raw"])
            self.assertEqual(code, 2)

    @unittest.skipUnless(h5py is not None, "h5py not installed")
    def test_inspect_redacted_secret_gene_column_not_in_bundle(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            cohort = base / "cohort.h5ad"
            with h5py.File(cohort, "w") as root:
                root.create_dataset("X", data=[[1, 2], [3, 4]])
                obs = root.create_group("obs")
                obs.create_dataset("_index", data=[b"c1", b"c2"])
                obs.create_dataset("donor_id", data=[b"d1", b"d2"])
                var = root.create_group("var")
                var.create_dataset("_index", data=[b"g1", b"g2"])
                var.create_dataset(
                    "SECRETGENECOLUMN", data=[b"ENSG1", b"ENSG2"])
            out = base / "out"
            inspect_cohort(
                cohort, "scgpt-blood", out, redacted=True,
                gene_id_column="SECRETGENECOLUMN")
            combined = "".join(
                path.read_text() for path in sorted(out.iterdir()))
            self.assertNotIn("SECRETGENECOLUMN", combined)


class ParserCapTests(unittest.TestCase):
    def test_preflight_cli_manifest_cap(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            manifest = complete_manifest()
            for name in ("ref.json", "cand.json"):
                (base / name).write_text(json.dumps(manifest))
            with mock.patch(
                    "cellboundary.transfer_preflight.MAX_MANIFEST_BYTES", 10):
                with mock.patch("sys.stderr", new=io.StringIO()):
                    code = cli_main([
                        "preflight",
                        "--reference", str(base / "ref.json"),
                        "--candidate", str(base / "cand.json"),
                        "--operation", "same_cells",
                        "--json-out", str(base / "report.json"),
                        "--markdown-out", str(base / "report.md"),
                        "--evidence-base", str(base)])
            self.assertEqual(code, 2)

    def test_csv_header_and_retained_caps(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data.csv"
            path.write_text("cell_id,donor\nc1," + "d" * 5000 + "\n")
            with mock.patch(
                    "cellboundary.manifest_builder.MAX_TOTAL_METADATA_BYTES",
                    1024):
                with self.assertRaises(ManifestBuildError):
                    build_manifest(path, BuilderOptions(donor_column="donor"))
            path.write_text("cell_id," + "x" * 5000 + "\nc1,1\n")
            with mock.patch(
                    "cellboundary.manifest_builder.MAX_CSV_HEADER_BYTES",
                    1024):
                with self.assertRaises(ManifestBuildError):
                    build_manifest(path)

    @unittest.skipUnless(np is not None, "numpy not installed")
    def test_npz_total_header_cap(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data.npz"
            np.savez(
                path, embedding=np.zeros((1, 1)),
                cell_ids=np.array(["c1"]))
            with mock.patch(
                    "cellboundary.manifest_builder.MAX_NPZ_TOTAL_HEADER_BYTES",
                    10):
                with self.assertRaises(ManifestBuildError):
                    build_manifest(path)

    def test_explain_deep_and_duplicate_dispositions_clean_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            write_evidence(base)
            manifest = complete_manifest()
            candidate = copy.deepcopy(manifest)
            candidate["artifact_id"] = "kit-fixture-b"
            report = run_preflight(
                manifest, candidate,
                operation="direct_embedding_comparison",
                evidence_base=base)
            report_path = base / "report.json"
            report_path.write_text(json.dumps(report))
            for content in (
                    "[" * 10000 + "]" * 10000,
                    '{"a": 1, "a": 2}'):
                dispositions = base / "dispositions.json"
                dispositions.write_text(content)
                with mock.patch("sys.stderr", new=io.StringIO()):
                    code = cli_main([
                        "explain", str(report_path),
                        "--dispositions", str(dispositions)])
                self.assertEqual(code, 2)

    def test_checkpoint_config_cap_checked_on_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "config.json"
            path.write_text(json.dumps({"architecture": "x" * 5000}))
            with mock.patch(
                    "cellboundary.checkpoint_verification._MAX_METADATA_BYTES",
                    1024):
                with self.assertRaises(ValueError):
                    load_checkpoint_config_metadata(path)

    @unittest.skipUnless(hasattr(os, "mkfifo"), "mkfifo unavailable")
    def test_evidence_fifo_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "evidence.fifo"
            os.mkfifo(fifo)
            with self.assertRaises(ValueError):
                sha256_file(fifo)


class EvidenceTests(unittest.TestCase):
    def test_incomplete_and_future_duplicates_not_hidden(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.txt"
            path.write_text("evidence")
            complete = complete_record(path, "evidence.txt")
            incomplete = dict(complete)
            incomplete["dataset_id"] = None
            result = assess_evidence(
                [complete, incomplete], evidence_base=tmp)
            self.assertEqual(result["status"], "UNVERIFIED")
            future = complete_record(
                path, "evidence.txt",
                created_at="2999-01-01T00:00:00Z")
            result = assess_evidence(
                [complete, future], evidence_base=tmp,
                now="2026-12-25T00:00:00Z")
            self.assertEqual(result["status"], "INVALID")

    def test_malformed_record_unknown_fields_not_echoed(self):
        result = assess_evidence(
            [{"secret_field": "TOPSECRETVALUE"}], evidence_base=None)
        self.assertNotIn("TOPSECRETVALUE", json.dumps(result))

    def test_ambiguous_evidence_bases_invalid(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            first = base / "first"
            second = base / "second"
            first.mkdir()
            second.mkdir()
            (first / "evidence.txt").write_text("first")
            (second / "evidence.txt").write_text("second")
            record = complete_record(first / "evidence.txt", "evidence.txt")
            result = assess_evidence(
                [record], evidence_base=[first, second])
            self.assertEqual(result["status"], "INVALID")
            self.assertIn(
                "AMBIGUOUS_EVIDENCE_BASE_MATCH", result["reason_codes"])
            self.assertIsNone(result["items"][0]["observed_sha256"])

    def test_provenance_identity_mismatch_invalid(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "evidence.txt"
            path.write_text("evidence")
            record = complete_record(
                path, "evidence.txt", dataset_id="other-dataset")
            record["side"] = "candidate"
            evidence = assess_evidence([record], evidence_base=tmp)
            report = {
                "schema_version": "1.3",
                "run_id": "a" * 64,
                "identities": {
                    "candidate": {
                        "dataset_id": "fixture-dataset",
                        "checkpoint_id": "fixture-checkpoint",
                    },
                },
                "evidence_integrity": evidence,
                "gates": [{
                    "gate": "cell_identity",
                    "evidence_refs": ["evidence.txt"],
                }],
            }
            result = verify_report_evidence(report, tmp)
            self.assertEqual(result["status"], "INVALID")
            self.assertIn(
                "REPORT_PROVENANCE_IDENTITY_MISMATCH",
                result["reason_codes"])
            self.assertFalse(result["report_authenticated"])


class GeneformerTests(unittest.TestCase):
    def test_wrong_dictionary_types_refused(self):
        from cellboundary import geneformer

        with tempfile.TemporaryDirectory() as tmp:
            values = [{"ENSG1": "not-an-int"}, {"ENSG1": 0.5},
                      {"ENSG1": "ENSG1"}]
            pins = {}
            for name, value in zip(
                    geneformer.PINNED_DICTIONARY_SHA256, values):
                data = pickle.dumps(value)
                (Path(tmp) / name).write_bytes(data)
                pins[name] = hashlib.sha256(data).hexdigest()
            with mock.patch.dict(
                    geneformer.PINNED_DICTIONARY_SHA256, pins, clear=True):
                with self.assertRaises(ValueError):
                    geneformer.load_dictionaries(tmp)

    @unittest.skipUnless(hasattr(os, "mkfifo"), "mkfifo unavailable")
    def test_dictionary_fifo_does_not_block(self):
        from cellboundary import geneformer

        with tempfile.TemporaryDirectory() as tmp:
            for name in geneformer.PINNED_DICTIONARY_SHA256:
                os.mkfifo(Path(tmp) / name)
            with self.assertRaises(ValueError):
                geneformer.load_dictionaries(tmp)


class ParquetAndCacheTests(unittest.TestCase):
    @unittest.skipUnless(pyarrow is not None, "pyarrow not installed")
    def test_parquet_selected_byte_cap(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data.parquet"
            pyarrow.parquet.write_table(
                pyarrow.table({
                    "cell_id": ["c1", "c2"],
                    "donor": ["d" * 5000, "e" * 5000],
                    "ENSG1": [1, 2],
                }), path)
            manifest, _ = build_manifest(
                path,
                BuilderOptions(
                    cell_id_column="cell_id", donor_column="donor"))
            self.assertEqual(manifest["artifact"]["shape"], [2, 1])
            with mock.patch(
                    "cellboundary.manifest_builder.MAX_TOTAL_METADATA_BYTES",
                    1024):
                with self.assertRaises(ManifestBuildError):
                    build_manifest(
                        path,
                        BuilderOptions(
                            cell_id_column="cell_id",
                            donor_column="donor"))

    @unittest.skipUnless(np is not None, "numpy not installed")
    def test_embedding_cache_pickle_not_executed(self):
        from cellboundary.embedding import load_embeddingsedding_cache

        with tempfile.TemporaryDirectory() as tmp:
            marker = Path(tmp) / "executed"
            payload = (
                b"cos\nsystem\np0\n(S'touch " + str(marker).encode()
                + b"'\np1\ntp2\nRp3\n.")
            cache = Path(tmp) / "cache.npz"
            with zipfile.ZipFile(cache, "w") as archive:
                archive.writestr("emb.npy", payload)
                archive.writestr("cache_key.npy", payload)
            self.assertIsNone(
                load_embeddingsedding_cache(cache, "key", 1))
            self.assertFalse(marker.exists())


if __name__ == "__main__":
    unittest.main()
