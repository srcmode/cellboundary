"""Privacy tests over actual exported artifacts.

Software fixtures only. Distinct secret strings are planted in cell,
donor, batch, label, gene, diagnosis, unselected column, uns metadata,
matrix and file name positions. Exported manifests, records, reports,
Markdown and error messages are then searched for those strings.

Documented exposures are asserted as documented. Gene and label strings
are exported by the default builder and hashed only in redacted mode.
Raw identity mode exports raw identifiers by explicit request. Anything
beyond the documented exposure is a defect and the test fails on
purpose. See docs/known_issues.md.
"""

import copy
import csv
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.inspect import inspect_cohort
from cellboundary.manifest_builder import (
    BuilderOptions,
    ManifestBuildError,
    build_manifest,
    redact_report,
)
from cellboundary.transfer_preflight import render_markdown, run_preflight

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None
    np = None

CELL_SECRET = "CELLSECRET7f3a"
DONOR_SECRET = "DONORSECRET7f3a"
BATCH_SECRET = "BATCHSECRET7f3a"
LABEL_SECRET = "LABELSECRET7f3a"
GENE_SECRET = "GENESECRET7f3a"
DIAG_SECRET = "DIAGSECRET7f3a"
UNSELECTED_SECRET = "UNSELECTEDSECRET7f3a"
UNS_SECRET = "UNSSECRET7f3a"
TOKEN_SECRET = "sk-TOKENSECRET7f3a123456"
FILENAME_SECRET = "FILENAMESECRET7f3a"
HASH_KEY = b"privacy-fixture-hmac-key-0123456789"


def write_h5ad(path, uns_secrets=True):
    with h5py.File(path, "w") as root:
        obs = root.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset(
            "_index",
            data=np.array([f"{CELL_SECRET}-{i}" for i in range(4)], dtype="S"))
        obs.create_dataset(
            "donor_id",
            data=np.array([f"{DONOR_SECRET}-a"] * 2
                          + [f"{DONOR_SECRET}-b"] * 2, dtype="S"))
        obs.create_dataset(
            "cell_type",
            data=np.array([f"{LABEL_SECRET}-A"] * 2
                          + [f"{LABEL_SECRET}-B"] * 2, dtype="S"))
        obs.create_dataset(
            "batch",
            data=np.array([f"{BATCH_SECRET}-1", f"{BATCH_SECRET}-2"] * 2,
                          dtype="S"))
        obs.create_dataset(
            "split", data=np.array(["train", "train", "test", "test"],
                                   dtype="S"))
        obs.create_dataset("n_genes_by_counts",
                           data=np.array([10, 20, 30, 40]))
        obs.create_dataset(
            "total_counts",
            data=np.array([111111.0, 222222.0, 333333.0, 444444.0]))
        obs.create_dataset(
            "diagnosis", data=np.array([DIAG_SECRET] * 4, dtype="S"))
        obs.create_dataset(
            "private_note", data=np.array([UNSELECTED_SECRET] * 4, dtype="S"))
        var = root.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset(
            "_index",
            data=np.array([f"{GENE_SECRET}1", "CD3D", "MS4A1"], dtype="S"))
        uns = root.create_group("uns")
        uns.create_dataset("input_scale", data=np.array("raw_counts",
                                                        dtype="S"))
        if uns_secrets:
            uns.create_dataset("secret_scalar",
                               data=np.array(UNS_SECRET, dtype="S"))
            uns.create_dataset("api_token",
                               data=np.array(TOKEN_SECRET, dtype="S"))
            uns.create_dataset("private_array",
                               data=np.array([UNS_SECRET], dtype="S"))
        obsm = root.create_group("obsm")
        obsm.create_dataset("X_emb", data=np.full((4, 2), 777777.0))
        root.create_dataset("X", data=np.full((4, 3), 999999.0))
        raw = root.create_group("raw")
        raw.create_dataset("X", data=np.full((4, 3), 888888.0))
        layers = root.create_group("layers")
        layers.create_dataset("counts", data=np.full((4, 3), 666666.0))


def builder_options(**overrides):
    values = dict(donor_column="donor_id", label_column="cell_type",
                  batch_column="batch", partition_column="split",
                  hash_key=HASH_KEY)
    values.update(overrides)
    return BuilderOptions(**values)


def combined_text(mapping_or_paths):
    if isinstance(mapping_or_paths, (list, tuple)):
        return "".join(Path(path).read_text() for path in mapping_or_paths)
    return json.dumps(mapping_or_paths, sort_keys=True, default=str)


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class H5adPrivacyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.cohort = self.dir / "cohort.h5ad"
        write_h5ad(self.cohort)

    def assert_absent(self, text, secrets):
        for secret in secrets:
            self.assertNotIn(secret, text, f"secret leaked {secret}")

    def test_builder_hashed_default_hides_identity_and_matrix(self):
        manifest, record = build_manifest(self.cohort, builder_options())
        text = json.dumps(manifest) + json.dumps(record)
        self.assert_absent(text, [
            CELL_SECRET, DONOR_SECRET, BATCH_SECRET, DIAG_SECRET,
            UNSELECTED_SECRET, UNS_SECRET, TOKEN_SECRET,
            "999999", "888888", "666666", "777777",
            HASH_KEY.decode(), HASH_KEY.hex(),
        ])
        self.assertFalse(record["raw_cell_ids_exported"])
        self.assertFalse(record["raw_donor_ids_exported"])
        self.assertFalse(record["hash_key_exported"])
        # Documented exposure. Genes and labels need redacted mode.
        self.assertIn(GENE_SECRET, json.dumps(manifest))
        self.assertIn(LABEL_SECRET, json.dumps(manifest))

    def test_builder_redacted_hides_genes_labels_and_batch_groups(self):
        manifest, record = build_manifest(
            self.cohort, builder_options(redact_genes_and_labels=True))
        text = json.dumps(manifest)
        self.assert_absent(text, [
            CELL_SECRET, DONOR_SECRET, BATCH_SECRET, LABEL_SECRET,
            GENE_SECRET, DIAG_SECRET, UNSELECTED_SECRET,
        ])
        # The build record may name available columns. It must not carry
        # unselected values.
        self.assert_absent(json.dumps(record), [
            CELL_SECRET, DONOR_SECRET, DIAG_SECRET, UNSELECTED_SECRET,
            UNS_SECRET, TOKEN_SECRET,
        ])

    def test_builder_omit_mode_exports_no_raw_batch_identity(self):
        # Desired behaviour. Omit means no identity lists, and batch
        # identifiers are identity too.
        manifest, record = build_manifest(
            self.cohort, builder_options(identity_mode="omit"))
        self.assertNotIn("ids", manifest["cells"])
        self.assert_absent(json.dumps(manifest),
                           [CELL_SECRET, DONOR_SECRET, BATCH_SECRET])

    def test_builder_raw_mode_is_explicit_and_flagged(self):
        manifest, record = build_manifest(
            self.cohort, builder_options(identity_mode="raw"))
        self.assertIn(CELL_SECRET, json.dumps(manifest))
        self.assertTrue(record["raw_cell_ids_exported"])
        self.assertTrue(record["raw_donor_ids_exported"])
        # Even raw mode must not export matrix values or unselected data.
        self.assert_absent(json.dumps(manifest) + json.dumps(record),
                           ["999999", UNSELECTED_SECRET, DIAG_SECRET])

    def test_hmac_key_separation_and_determinism(self):
        first, _ = build_manifest(self.cohort, builder_options())
        again, _ = build_manifest(self.cohort, builder_options())
        other_key, _ = build_manifest(
            self.cohort, builder_options(hash_key=b"another-key-0123456789"))
        self.assertEqual(first["cells"]["ids"], again["cells"]["ids"])
        self.assertNotEqual(first["cells"]["ids"], other_key["cells"]["ids"])
        self.assertNotEqual(first["cells"]["donor_ids"],
                            other_key["cells"]["donor_ids"])
        # Domain separation. The same raw string as cell and donor must
        # not hash to the same value.
        self.assertTrue(set(first["cells"]["ids"]).isdisjoint(
            first["cells"]["donor_ids"]))
        # Hashes are full length hex, not truncated identifiers.
        for value in first["cells"]["ids"] + first["cells"]["donor_ids"]:
            self.assertEqual(len(value), 64)
            int(value, 16)
        self.assertNotIn(HASH_KEY.decode(), repr(builder_options()))

    def test_inspect_default_hides_identity_matrix_and_uns_secrets(self):
        out = self.dir / "inspect-out"
        report, record, _ = inspect_cohort(self.cohort, "scgpt-blood", out)
        files = sorted(out.iterdir())
        self.assertEqual(
            {path.name for path in files},
            {"candidate_manifest.json", "checkpoint_contract_manifest.json",
             "evidence_integrity.json", "evidence_plan.md",
             "inspect_record.json",
             "report.json", "report.md"})
        text = combined_text(files)
        self.assert_absent(text, [
            CELL_SECRET, DONOR_SECRET, BATCH_SECRET, DIAG_SECRET,
            UNSELECTED_SECRET, "999999", "888888", "666666",
        ])
        self.assertFalse(record["x_values_read"])
        self.assertFalse(record["raw_counts_read"])
        # Desired behaviour. Scalar uns values are arbitrary user data.
        # A token or secret stored there must not be copied into the
        # shareable inspect record.
        self.assert_absent(text, [UNS_SECRET, TOKEN_SECRET])

    def test_inspect_redacted_hides_genes_labels_uns_and_filename(self):
        cohort = self.dir / f"{FILENAME_SECRET}-cohort.h5ad"
        write_h5ad(cohort)
        out = self.dir / "inspect-redacted"
        inspect_cohort(cohort, "scgpt-blood", out, redacted=True)
        text = combined_text(sorted(out.iterdir()))
        self.assert_absent(text, [
            CELL_SECRET, DONOR_SECRET, BATCH_SECRET, LABEL_SECRET,
            GENE_SECRET, DIAG_SECRET, UNSELECTED_SECRET, "999999",
        ])
        # Desired behaviour. Redacted output is meant to be shareable.
        # The source file name and uns secrets must not survive it.
        self.assert_absent(text, [FILENAME_SECRET, UNS_SECRET, TOKEN_SECRET])

    def test_error_messages_do_not_enumerate_other_columns(self):
        # Desired behaviour. A missing column error may name the column
        # the user asked for. It must not list every other obs column,
        # whose names can themselves be sensitive, into logs.
        with self.assertRaises(ManifestBuildError) as caught:
            inspect_cohort(self.cohort, "scgpt-blood", self.dir / "err-out",
                           donor_column="missing_donor_column")
        message = str(caught.exception)
        self.assertIn("missing_donor_column", message)
        for other in ("diagnosis", "private_note", "total_counts"):
            self.assertNotIn(other, message)

    def test_corrupt_h5ad_error_carries_no_file_content(self):
        corrupt = self.dir / "corrupt.h5ad"
        corrupt.write_bytes(b"not hdf5 " + UNS_SECRET.encode() * 20)
        result = subprocess.run(
            [sys.executable, "-m", "cellboundary", "inspect", str(corrupt),
             "--checkpoint", "scgpt-blood", "--out-dir",
             str(self.dir / "corrupt-out")],
            cwd=self.dir,
            env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
            text=True, capture_output=True, check=False)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertNotIn(UNS_SECRET, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)


class TablePrivacyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def test_csv_builder_hashed_and_redacted(self):
        path = self.dir / "artifact.csv"
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["cell_id", "donor_id", "cell_type", "batch",
                             "split", "dim1", "dim2", "private_note"])
            for index in range(4):
                writer.writerow([
                    f"{CELL_SECRET}-{index}", f"{DONOR_SECRET}-{index // 2}",
                    f"{LABEL_SECRET}-{index // 2}",
                    f"{BATCH_SECRET}-{index % 2}",
                    "train" if index < 2 else "test",
                    424242, 1, UNSELECTED_SECRET])
        options = BuilderOptions(
            donor_column="donor_id", label_column="cell_type",
            batch_column="batch", partition_column="split", hash_key=HASH_KEY)
        manifest, record = build_manifest(path, options)
        text = json.dumps(manifest) + json.dumps(record)
        for secret in (CELL_SECRET, DONOR_SECRET, BATCH_SECRET,
                       UNSELECTED_SECRET, "424242"):
            self.assertNotIn(secret, text)
        redacted, _ = build_manifest(
            path, BuilderOptions(
                donor_column="donor_id", label_column="cell_type",
                batch_column="batch", partition_column="split",
                hash_key=HASH_KEY, redact_genes_and_labels=True))
        self.assertNotIn(LABEL_SECRET, json.dumps(redacted))

    @unittest.skipIf(np is None, "numpy optional dependency not installed")
    def test_npz_builder_hashed_redacted_and_batch_present(self):
        path = self.dir / "embedding.npz"
        np.savez(
            path,
            embedding=np.full((4, 2), 424242.0),
            cell_ids=np.array([f"{CELL_SECRET}-{i}" for i in range(4)]),
            donor_ids=np.array([f"{DONOR_SECRET}-{i // 2}" for i in range(4)]),
            labels=np.array([f"{LABEL_SECRET}-{i // 2}" for i in range(4)]),
            gene_ids=np.array([f"{GENE_SECRET}1", "CD3D"]),
            batch=np.array([f"{BATCH_SECRET}-{i % 2}" for i in range(4)]),
            partition=np.array(["train", "train", "test", "test"]),
            private_array=np.array([UNSELECTED_SECRET]),
        )
        manifest, record = build_manifest(path, BuilderOptions(
            donor_column="donor_ids", label_column="labels",
            batch_column="batch", partition_column="partition",
            hash_key=HASH_KEY, redact_genes_and_labels=True))
        text = json.dumps(manifest) + json.dumps(record)
        for secret in (CELL_SECRET, DONOR_SECRET, BATCH_SECRET, LABEL_SECRET,
                       GENE_SECRET, UNSELECTED_SECRET, "424242"):
            self.assertNotIn(secret, text)
        self.assertEqual(manifest["artifact"]["shape"], [4, 2])
        # Desired behaviour. Batch crossed with the selected label
        # column must be recorded for NPZ exactly as for h5ad and CSV.
        # Silently dropping it turns a checkable gate into UNKNOWN.
        self.assertIn("batch", manifest,
                      "NPZ batch by group counts were silently dropped")
        self.assertIn("batch_confounders", manifest["gate_evidence"])

    def test_parquet_builder_or_clear_optional_dependency_error(self):
        path = self.dir / "artifact.parquet"
        try:
            import pyarrow
            import pyarrow.parquet as parquet
        except ImportError:
            path.write_bytes(b"PAR1" + UNS_SECRET.encode())
            with self.assertRaises(ManifestBuildError) as caught:
                build_manifest(path, BuilderOptions(hash_key=HASH_KEY))
            self.assertIn("pyarrow", str(caught.exception))
            self.assertNotIn(UNS_SECRET, str(caught.exception))
            self.skipTest(
                "pyarrow not installed. Parquet export privacy is UNKNOWN "
                "in this environment and only the error path was checked.")
        table = pyarrow.table({
            "cell_id": [f"{CELL_SECRET}-{i}" for i in range(4)],
            "donor_id": [f"{DONOR_SECRET}-{i // 2}" for i in range(4)],
            "cell_type": [f"{LABEL_SECRET}-{i // 2}" for i in range(4)],
            "batch": [f"{BATCH_SECRET}-{i % 2}" for i in range(4)],
            "split": ["train", "train", "test", "test"],
            "dim1": [424242.0] * 4,
            "dim2": [1.0] * 4,
            "private_note": [UNSELECTED_SECRET] * 4,
            f"{DIAG_SECRET}_diagnosis": [UNSELECTED_SECRET] * 4,
        })
        parquet.write_table(table, path)
        manifest, record = build_manifest(path, BuilderOptions(
            cell_id_column="cell_id", donor_column="donor_id",
            label_column="cell_type", batch_column="batch",
            partition_column="split", hash_key=HASH_KEY,
            redact_genes_and_labels=True))
        text = json.dumps(manifest) + json.dumps(record)
        for secret in (CELL_SECRET, DONOR_SECRET, BATCH_SECRET, LABEL_SECRET,
                       UNSELECTED_SECRET, DIAG_SECRET, "424242",
                       "private_note"):
            self.assertNotIn(secret, text)
        self.assertEqual(record["format"], "parquet")
        self.assertEqual(manifest["artifact"]["shape"], [4, 4])


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class ExportedReportPrivacyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def test_auto_script_redacted_outputs_hide_identity(self):
        reference = self.dir / "ref.h5ad"
        candidate = self.dir / "cand.h5ad"
        write_h5ad(reference, uns_secrets=False)
        write_h5ad(candidate, uns_secrets=False)
        out = self.dir / "auto-out"
        result = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "transfer_preflight_auto.py"),
             "--reference", str(reference), "--candidate", str(candidate),
             "--out-dir", str(out), "--donor-column", "donor_id",
             "--label-column", "cell_type", "--batch-column", "batch",
             "--partition-column", "split", "--redacted"],
            cwd=self.dir,
            env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
            text=True, capture_output=True, check=False)
        self.assertIn(result.returncode, (0, 10, 11), result.stderr)
        files = sorted(out.iterdir())
        self.assertTrue(files)
        text = combined_text(files) + result.stdout + result.stderr
        for secret in (CELL_SECRET, DONOR_SECRET, BATCH_SECRET, LABEL_SECRET,
                       GENE_SECRET, DIAG_SECRET, UNSELECTED_SECRET, "999999"):
            self.assertNotIn(secret, text)
        # No temporary files are left behind in the output directory.
        self.assertEqual([p.name for p in files if p.name.startswith(".")],
                         [])

    def test_redact_report_scrubs_details_and_all_other_fields(self):
        manifest = {
            "schema_version": "1.0",
            "artifact_id": FILENAME_SECRET,
            "cells": {"ids": ["a", "b"], "donor_ids": ["d", "d"]},
            "batch": {
                "batch_by_group": {f"{BATCH_SECRET}-1": {LABEL_SECRET: 2}},
                "batch_field": "batch", "group_field": "group"},
            "artifact": {"kind": "embedding", "shape": [2, 2]},
            "gate_evidence": {"stability": [f"/private/{UNS_SECRET}.pdf"]},
        }
        other = copy.deepcopy(manifest)
        other["artifact_id"] = "other"
        report = run_preflight(manifest, other,
                               operation="bounded_pipeline_comparison")
        redacted = redact_report(report)
        # Gate details are scrubbed today.
        self.assertNotIn(BATCH_SECRET, json.dumps(
            [g.get("details", {}) for g in redacted["gates"]]))
        # Desired behaviour. A redacted report is the shareable artifact.
        # Artifact identity, evidence references and findings must not
        # carry the secret either, in JSON or in Markdown.
        text = json.dumps(redacted) + render_markdown(redacted)
        for secret in (FILENAME_SECRET, UNS_SECRET, BATCH_SECRET,
                       LABEL_SECRET):
            self.assertNotIn(secret, text)

    def test_transfer_script_leaves_no_temp_files_on_success_or_failure(self):
        sys.path.insert(0, str(ROOT / "tests"))
        from test_gate_edge_cases import complete_manifest, write_evidence_files
        # Real gate and pretraining evidence files under the evidence
        # base, so the success run is a genuine verified PASS.
        write_evidence_files(self.dir)
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        ref_path = self.dir / "ref.json"
        cand_path = self.dir / "cand.json"
        ref_path.write_text(json.dumps(reference))
        cand_path.write_text(json.dumps(candidate))
        command = [sys.executable,
                   str(ROOT / "scripts" / "transfer_preflight.py"),
                   "--reference", str(ref_path), "--candidate", str(cand_path),
                   "--operation", "same_cells",
                   "--json-out", str(self.dir / "report.json"),
                   "--markdown-out", str(self.dir / "report.md"),
                   "--evidence-base", str(self.dir)]
        env = {**os.environ, "PYTHONPATH": str(ROOT / "src")}
        result = subprocess.run(command, cwd=self.dir, env=env, text=True,
                                capture_output=True, check=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads((self.dir / "report.json").read_text())
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        self.assertEqual(
            [p.name for p in self.dir.iterdir()
             if p.name.startswith(".transfer-preflight-")], [])
        cand_path.write_text("{corrupt")
        result = subprocess.run(command, cwd=self.dir, env=env, text=True,
                                capture_output=True, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(
            [p.name for p in self.dir.iterdir()
             if p.name.startswith(".transfer-preflight-")], [])



@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class SensitiveColumnNameTests(unittest.TestCase):
    """Sensitive custom column names and
    every other user supplied string must not survive any file in a
    redacted inspect bundle, not only inspect_record.json."""

    SECRETS = (
        "patient_diagnosis_private", "internal_clinical_notes",
        "restricted_donor_identifier", "secret_var_column",
        "SECRETFILE", "SECRETVOCABGENE", "SECRETCONFIGARCH",
        "SECRETSTEP", "SECRETORG", "SECRETVERSION", "SECRETMAPFILE",
        "SECRETCHECKFILE", "SECRETCONFIGFILE", "SECRETVOCABFILE",
        "secret_partition_value", "secret_batch_value",
        "secret_label_value", "secret_donor_value",
        "secret_cell_value", "secret_dup_key",
    )

    def write_sensitive_cohort(self, path):
        with h5py.File(path, "w") as root:
            obs = root.create_group("obs")
            obs.attrs["_index"] = "_index"
            obs.create_dataset("_index", data=np.array(
                [f"secret_cell_value-{i}" for i in range(4)], dtype="S"))
            obs.create_dataset("restricted_donor_identifier", data=np.array(
                ["secret_donor_value-a"] * 2 + ["secret_donor_value-b"] * 2,
                dtype="S"))
            obs.create_dataset("patient_diagnosis_private", data=np.array(
                ["secret_label_value-A"] * 2 + ["secret_label_value-B"] * 2,
                dtype="S"))
            obs.create_dataset("internal_clinical_notes", data=np.array(
                ["secret_batch_value-1", "secret_batch_value-2"] * 2,
                dtype="S"))
            obs.create_dataset("split", data=np.array(
                ["secret_partition_value"] * 2 + ["other_partition"] * 2,
                dtype="S"))
            obs.create_dataset("n_genes_by_counts",
                               data=np.array([10, 20, 30, 40]))
            obs.create_dataset("total_counts",
                               data=np.array([1.0, 2.0, 3.0, 4.0]))
            var = root.create_group("var")
            var.attrs["_index"] = "_index"
            var.create_dataset("_index", data=np.array(
                ["SECRETVOCABGENE", "CD3D"], dtype="S"))
            var.create_dataset("secret_var_column",
                               data=np.array(["x", "y"], dtype="S"))
            uns = root.create_group("uns")
            uns.create_dataset("input_scale",
                               data=np.array("raw_counts", dtype="S"))
            root.create_dataset("X", data=np.zeros((4, 2)))

    def test_sensitive_names_absent_from_every_redacted_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            cohort = base / "SECRETFILE-cohort.h5ad"
            self.write_sensitive_cohort(cohort)
            vocab = base / "SECRETVOCABFILE.json"
            vocab.write_text(
                '{"SECRETVOCABGENE": 0, "CD3D": 1, "SECRETVOCABGENE": 2}')
            config = base / "SECRETCONFIGFILE.json"
            config.write_text(
                '{"architectures": ["SECRETCONFIGARCH"], '
                '"hidden_size": 512, "secret_dup_key": 1, '
                '"secret_dup_key": 2}')
            checkpoint = base / "SECRETCHECKFILE.bin"
            checkpoint.write_bytes(b"fixture weights hashed only")
            mapping = base / "SECRETMAPFILE.csv"
            mapping.write_text(
                "source_id,target_id\nSECRETVOCABGENE,ENSG1\n")
            out = base / "out"
            _, record, _ = inspect_cohort(
                cohort, "scgpt-blood", out,
                donor_column="restricted_donor_identifier",
                label_column="patient_diagnosis_private",
                batch_column="internal_clinical_notes",
                partition_column="split",
                gene_id_column="secret_var_column",
                checkpoint_vocab=vocab, checkpoint_config=config,
                checkpoint_file=checkpoint, gene_mapping=mapping,
                redacted=True, organism="SECRETORG",
                vocabulary_version="SECRETVERSION",
                preprocessing_steps=["SECRETSTEP"])
            files = sorted(out.iterdir())
            self.assertEqual(len(files), 7)
            for path in files:
                text = path.read_text()
                for secret in self.SECRETS + (str(base),):
                    self.assertNotIn(
                        secret, text, f"{secret} leaked into {path.name}")
            # Detected columns are pseudonym tokens, consistent with
            # the available column tokens in the same bundle, and not
            # a bare hash a reader can dictionary attack.
            import hashlib
            detected = record["detected_columns"]
            for value in detected.values():
                if value is not None:
                    self.assertTrue(value.startswith("redacted_"))
            self.assertIn(detected["donor"],
                          record["available_obs_columns"])
            bare = "redacted_" + hashlib.sha256(
                b"restricted_donor_identifier").hexdigest()[:16]
            self.assertNotEqual(detected["donor"], bare)
            self.assertIn("not anonymization",
                          record["redaction"]["pseudonymization"])

    def test_redacted_tokens_differ_between_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            cohort = base / "cohort.h5ad"
            self.write_sensitive_cohort(cohort)
            tokens = []
            for index in range(2):
                _, record, _ = inspect_cohort(
                    cohort, "scgpt-blood", base / f"out{index}",
                    donor_column="restricted_donor_identifier",
                    redacted=True)
                tokens.append(record["detected_columns"]["donor"])
            self.assertNotEqual(tokens[0], tokens[1])

    def test_builder_redacted_fields_and_custom_partition(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            cohort = base / "SECRETFILE.h5ad"
            self.write_sensitive_cohort(cohort)
            manifest, record = build_manifest(cohort, BuilderOptions(
                donor_column="restricted_donor_identifier",
                label_column="patient_diagnosis_private",
                batch_column="internal_clinical_notes",
                partition_column="split",
                hash_key=HASH_KEY,
                redact_genes_and_labels=True,
                redact_source_identity=True,
                artifact_id="SECRETFILE-artifact",
                dataset_id="SECRETFILE-dataset",
                dataset_version="SECRETVERSION",
                organism="SECRETORG",
                preprocessing_steps=("SECRETSTEP",),
                model_id="SECRETMODELID",
                model_version="SECRETMODELVERSION",
                model_architecture="SECRETMODELARCH",
                training_vocabulary="SECRETTRAININGVOCAB",
            ))
            text = json.dumps(manifest) + json.dumps(record)
            for secret in self.SECRETS + (
                    "SECRETMODELID", "SECRETMODELVERSION",
                    "SECRETMODELARCH", "SECRETTRAININGVOCAB", str(base)):
                self.assertNotIn(secret, text)
            self.assertTrue(
                manifest["batch"]["batch_field"].startswith("redacted_"))
            self.assertTrue(
                manifest["batch"]["group_field"].startswith("redacted_"))

    def test_missing_file_errors_do_not_echo_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            missing = Path(tmp) / "SECRETFILE-missing.h5ad"
            with self.assertRaises(ManifestBuildError) as caught:
                inspect_cohort(missing, "scgpt-blood",
                               Path(tmp) / "out", redacted=True)
            self.assertNotIn("SECRETFILE", str(caught.exception))
            self.assertNotIn(str(tmp), str(caught.exception))
            with self.assertRaises(ManifestBuildError) as caught:
                build_manifest(missing, BuilderOptions(hash_key=HASH_KEY))
            self.assertNotIn("SECRETFILE", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
