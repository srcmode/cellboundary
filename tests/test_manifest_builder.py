"""Software fixture tests only. These are not biological evidence."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from cellboundary.manifest_builder import BuilderOptions, build_manifest, detect_gene_namespace, redact_report
from cellboundary.transfer_preflight import run_preflight, validate_manifest, validate_report

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None
    np = None


def write_h5ad(path, donor_order=("donor-a", "donor-a", "donor-b", "donor-b")):
    with h5py.File(path, "w") as root:
        obs = root.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=np.array(["cell-secret-1", "cell-secret-2", "cell-secret-3", "cell-secret-4"], dtype="S"))
        obs.create_dataset("donor_id", data=np.array(donor_order, dtype="S"))
        labels = obs.create_group("cell_type")
        labels.create_dataset("codes", data=np.array([0, 0, 1, 1]))
        labels.create_dataset("categories", data=np.array(["T cell", "B cell"], dtype="S"))
        obs.create_dataset("batch", data=np.array(["batch-1", "batch-2", "batch-1", "batch-2"], dtype="S"))
        obs.create_dataset("split", data=np.array(["train", "train", "test", "test"], dtype="S"))
        obs.create_dataset("n_genes_by_counts", data=np.array([100, 900, 200, 300]))
        obs.create_dataset("unselected_private_note", data=np.array(["do-not-export"] * 4, dtype="S"))
        var = root.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(["CD3D", "MS4A1", "LYZ"], dtype="S"))
        var.create_dataset("gene_ids", data=np.array(["ENSG00000167286", "ENSG00000156738", "ENSG00000090382"], dtype="S"))
        uns = root.create_group("uns")
        uns.create_dataset("private_note", data=np.array(["uns-secret"], dtype="S"))
        obsm = root.create_group("obsm")
        obsm.create_dataset("X_scGPT", data=np.full((4, 8), 777777.0))
        # Sentinel count matrix. The builder must not open or export it.
        root.create_dataset("X", data=np.full((4, 3), 999999.0))
        raw = root.create_group("raw")
        raw.create_dataset("X", data=np.full((4, 3), 888888.0))


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class ManifestBuilderTests(unittest.TestCase):
    def options(self, **overrides):
        values = dict(
            donor_column="donor_id", label_column="cell_type", batch_column="batch",
            partition_column="split", genes_per_cell_column="n_genes_by_counts",
            sequence_limit=500, embedding_key="X_scGPT", hash_key=b"fixture-key",
        )
        values.update(overrides)
        return BuilderOptions(**values)

    def test_h5ad_metadata_only_and_hashed_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fixture.h5ad"
            write_h5ad(path)
            manifest, record = build_manifest(path, self.options())
            text = json.dumps(manifest) + json.dumps(record)
            self.assertEqual(validate_manifest(manifest), [])
            self.assertEqual(manifest["artifact"], {"kind": "embedding", "shape": [4, 8]})
            self.assertEqual(manifest["genes"]["namespace"], "ensembl")
            self.assertEqual(manifest["labels"]["vocabulary"], ["B cell", "T cell"])
            self.assertEqual(manifest["truncation"]["truncated_cells"], 1)
            self.assertFalse(record["raw_counts_read"])
            self.assertIn("X values", record["not_read"])
            for secret in ("cell-secret", "donor-a", "batch-1", "999999", "888888", "777777", "do-not-export", "uns-secret"):
                self.assertNotIn(secret, text)
            self.assertNotIn("unselected_private_note", record["read"])

    def test_pair_identity_and_donor_leakage_use_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            ref_path = Path(tmp) / "ref.h5ad"
            cand_path = Path(tmp) / "cand.h5ad"
            write_h5ad(ref_path)
            write_h5ad(cand_path, donor_order=("donor-a", "donor-b", "donor-a", "donor-b"))
            reference, _ = build_manifest(ref_path, self.options(sequence_limit=None, genes_per_cell_column=None))
            candidate, _ = build_manifest(cand_path, self.options(sequence_limit=None, genes_per_cell_column=None))
            report = run_preflight(reference, candidate, operation="bounded_pipeline_comparison")
            gates = {gate["gate"]: gate["result"] for gate in report["gates"]}
            self.assertEqual(gates["cell_identity"], "FAIL")
            self.assertEqual(gates["donor_leakage"], "FAIL")
            # Claim scope and batch by label and donor tables are
            # derived from the columns the builder read, and the
            # recorded table is crossed with no material association.
            self.assertEqual(gates["batch_confounders"], "PASS")
            self.assertEqual(validate_report(report), [])

    def test_gene_mapping_counts_and_unknowns_block_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fixture.h5ad"
            mapping = Path(tmp) / "mapping.csv"
            write_h5ad(path)
            mapping.write_text(
                "source_id,target_id\n"
                "ENSG00000167286,ENSG00000167286\n"
                "ENSG00000156738,ENSG00000156738\n"
                "ENSG00000156738,ENSG99999999999\n"
            )
            manifest, record = build_manifest(path, self.options(gene_mapping=mapping))
            self.assertEqual(record["genes"]["mapping"]["mapped"], 1)
            self.assertEqual(record["genes"]["mapping"]["ambiguous"], 1)
            self.assertEqual(record["genes"]["mapping"]["unmapped"], 1)
            self.assertEqual(len(manifest["genes"]["unresolved_mappings"]), 2)
            self.assertIn("model contract", record["unknown_fields"])
            report = run_preflight(manifest, manifest, operation="bounded_pipeline_comparison")
            self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_one_command_flow_and_redacted_report(self):
        root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as tmp:
            ref_path = Path(tmp) / "ref.h5ad"
            cand_path = Path(tmp) / "cand.h5ad"
            out = Path(tmp) / "out"
            write_h5ad(ref_path)
            write_h5ad(cand_path)
            result = subprocess.run(
                [sys.executable, "scripts/transfer_preflight_auto.py",
                 "--reference", str(ref_path), "--candidate", str(cand_path),
                 "--out-dir", str(out), "--donor-column", "donor_id",
                 "--label-column", "cell_type", "--batch-column", "batch",
                 "--partition-column", "split", "--embedding-key", "X_scGPT",
                 "--redacted"],
                cwd=root, env={"PYTHONPATH": "src", "PATH": "/usr/bin:/bin"},
                text=True, capture_output=True, check=False,
            )
            self.assertIn(result.returncode, (10, 11), result.stderr)
            self.assertIn("more than gene overlap", result.stdout)
            for name in ("reference_manifest.json", "candidate_manifest.json", "auto_manifest_build_record.json", "report.redacted.json", "report.redacted.md"):
                self.assertTrue((out / name).is_file(), name)
            # A redacted run must not write the unredacted report
            # beside the redacted one.
            self.assertFalse((out / "report.json").exists())
            self.assertFalse((out / "report.md").exists())
            combined = "".join((out / name).read_text() for name in ("reference_manifest.json", "candidate_manifest.json", "auto_manifest_build_record.json", "report.redacted.json"))
            self.assertNotIn("cell-secret", combined)
            self.assertNotIn("donor-a", combined)
            self.assertNotIn("ENSG00000167286", combined)

    def test_npz_shape_from_header_without_matrix_values(self):
        if np is None:
            self.skipTest("numpy optional dependency not installed")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "embedding.npz"
            np.savez(
                path,
                embedding=np.full((3, 4), 424242.0),
                cell_ids=np.array(["cell-secret-1", "cell-secret-2", "cell-secret-3"]),
                donor_ids=np.array(["donor-a", "donor-a", "donor-b"]),
                gene_ids=np.array(["CD3D", "MS4A1"]),
            )
            manifest, record = build_manifest(
                path,
                BuilderOptions(donor_column="donor_ids", hash_key=b"fixture-key"),
            )
            self.assertEqual(manifest["artifact"]["shape"], [3, 4])
            self.assertIn("NPZ matrix values embedding", record["not_read"])
            self.assertNotIn("424242", json.dumps(manifest) + json.dumps(record))
            self.assertNotIn("cell-secret", json.dumps(manifest))

    def test_compressed_npz_and_fixed_width_metadata_are_supported(self):
        if np is None:
            self.skipTest("numpy optional dependency not installed")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "compressed.npz"
            np.savez_compressed(
                path,
                probabilities=np.zeros((3, 2), dtype=np.float32),
                labels=np.array(["a", "b", "a"], dtype="<U1"),
                label_vocabulary=np.array(["a", "b"], dtype="<U1"),
                cell_ids=np.array(["cell-1", "cell-2", "cell-3"], dtype="<U6"),
            )
            manifest, _ = build_manifest(
                path,
                BuilderOptions(
                    artifact_kind="probabilities",
                    label_column="labels",
                    cell_id_column="cell_ids",
                ),
            )
            self.assertEqual(manifest["artifact"]["shape"], [3, 2])
            self.assertEqual(manifest["labels"]["vocabulary"], ["a", "b"])

    def test_npz_object_metadata_fails_with_conversion_guidance(self):
        if np is None:
            self.skipTest("numpy optional dependency not installed")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "object-metadata.npz"
            np.savez_compressed(
                path,
                probabilities=np.zeros((3, 2), dtype=np.float32),
                labels=np.array(["a", "b", "a"], dtype=object),
            )
            with self.assertRaisesRegex(
                    Exception, "fixed-width Unicode.*never enables pickle"):
                build_manifest(
                    path,
                    BuilderOptions(
                        artifact_kind="probabilities", label_column="labels"),
                )

    def test_probability_labels_must_match_declared_vocabulary(self):
        if np is None:
            self.skipTest("numpy optional dependency not installed")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "mismatched-labels.npz"
            np.savez_compressed(
                path,
                probabilities=np.zeros((2, 2), dtype=np.float32),
                labels=np.array(["truth-A", "truth-B"], dtype="<U7"),
                label_vocabulary=np.array(["pred-A", "pred-B"], dtype="<U7"),
            )
            with self.assertRaisesRegex(
                    Exception, "not in label_vocabulary.*predicted labels"):
                build_manifest(
                    path,
                    BuilderOptions(
                        artifact_kind="probabilities", label_column="labels"),
                )

    def test_redact_report_keeps_contract(self):
        manifest = {
            "schema_version": "1.0", "artifact_id": "fixture",
            "batch": {"batch_by_group": {"private-batch": {"private-group": 2}}, "batch_field": "batch", "group_field": "group"},
            "artifact": {"kind": "embedding", "shape": [2, 2]},
            "cells": {"ids": ["a", "b"], "donor_ids": ["d", "d"]},
        }
        report = run_preflight(manifest, manifest, operation="bounded_pipeline_comparison")
        redacted = redact_report(report)
        self.assertEqual(validate_report(redacted), [])
        self.assertNotIn("private-batch", json.dumps(redacted))


class BuilderGeneCoverageTests(unittest.TestCase):
    """Coverage counts and bounds supplied to the builder.

    Invented CSV pair, software mechanics only. Without recorded
    numerators and denominators the gene gate caps at UNKNOWN
    however good the fractions look. With them, and the recorded
    bounds, a builder pair can pass the gene gate.
    """

    def _write_csv(self, path, cell_prefix, donor_start):
        genes = [f"ENSG{i}" for i in range(1, 101)]
        lines = [",".join(
            ["cell_id", "donor_id", "cell_type", "batch", "split"]
            + genes)]
        for index in range(1000):
            lines.append(",".join([
                f"{cell_prefix}{index + 1}",
                f"d{donor_start + index // 100}",
                "A" if index % 2 == 0 else "B",
                "b1" if index % 2 == 0 else "b2",
                "train" if index < 500 else "test",
            ] + ["0"] * len(genes)))
        path.write_text("\n".join(lines) + "\n")

    def test_builder_pair_can_pass_gene_gate_with_coverage_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            ref_path = base / "ref.csv"
            cand_path = base / "cand.csv"
            self._write_csv(ref_path, "rc", 1)
            self._write_csv(cand_path, "cc", 11)
            mapping = base / "mapping.csv"
            mapping.write_text(
                "source_id,target_id\n" + "".join(
                    f"ENSG{i},ENSG{i}\n" for i in range(1, 101)))

            def options(**overrides):
                values = dict(
                    artifact_kind="expression_matrix",
                    cell_id_column="cell_id", donor_column="donor_id",
                    label_column="cell_type", batch_column="batch",
                    partition_column="split", gene_mapping=mapping,
                    gene_vocabulary_version="fixture-v1",
                    panel_provenance="fixture panel record",
                    panel_selection_scope="frozen_external",
                    marker_coverage_fraction=0.95,
                    marker_coverage_numerator=95,
                    marker_coverage_denominator=100,
                    marker_universe_size=100,
                    expressed_coverage_fraction=0.95,
                    expressed_coverage_numerator=95,
                    expressed_coverage_denominator=100,
                    expressed_universe_size=100,
                    min_marker_coverage_fraction=0.8,
                    min_expressed_coverage_fraction=0.8,
                    min_candidate_coverage_fraction=0.9,
                    min_reference_coverage_fraction=0.8,
                    unmatched_policy=(
                        "drop unmatched genes and record count"),
                    hash_key=b"fixture-key",
                )
                values.update(overrides)
                return BuilderOptions(**values)

            reference, record = build_manifest(ref_path, options())
            candidate, _ = build_manifest(cand_path, options())
            self.assertEqual(validate_manifest(reference), [])
            self.assertEqual(validate_manifest(candidate), [])
            self.assertEqual(
                candidate["genes"]["marker_coverage_numerator"], 95)
            self.assertEqual(
                candidate["genes"]["expressed_coverage_denominator"],
                100)
            self.assertNotIn("panel coverage", record["unknown_fields"])
            report = run_preflight(
                reference, candidate, operation="cohort_to_cohort")
            gates = {gate["gate"]: gate["result"]
                     for gate in report["gates"]}
            self.assertEqual(gates["gene_vocabulary"], "PASS")

            bare_reference, _ = build_manifest(
                ref_path, options(
                    marker_coverage_numerator=None,
                    marker_coverage_denominator=None,
                    expressed_coverage_numerator=None,
                    expressed_coverage_denominator=None))
            bare_candidate, _ = build_manifest(
                cand_path, options(
                    marker_coverage_numerator=None,
                    marker_coverage_denominator=None,
                    expressed_coverage_numerator=None,
                    expressed_coverage_denominator=None))
            bare = run_preflight(
                bare_reference, bare_candidate,
                operation="cohort_to_cohort")
            bare_gates = {gate["gate"]: gate["result"]
                          for gate in bare["gates"]}
            self.assertEqual(bare_gates["gene_vocabulary"], "UNKNOWN")


class NamespaceDetectionTests(unittest.TestCase):
    def test_atypical_identifier_does_not_flip_panel_namespace(self):
        # Kang 2018 carries 7SK.2 among 15,705 symbol identifiers.
        # One atypical name must not make the panel unrecognised.
        genes = [f"GENE{i}" for i in range(1000)] + ["7SK.2"]
        namespace, counts = detect_gene_namespace(genes)
        self.assertEqual(namespace, "symbol")
        self.assertEqual(counts["other"], 1)

    def test_mixed_panel_stays_mixed(self):
        genes = [f"GENE{i}" for i in range(500)] + [
            f"ENSG{i:011d}" for i in range(500)]
        namespace, _ = detect_gene_namespace(genes)
        self.assertEqual(namespace, "mixed_ensembl_and_symbol")


if __name__ == "__main__":
    unittest.main()
