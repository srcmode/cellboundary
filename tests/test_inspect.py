"""Software fixture tests only. These are not biological evidence."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from cellboundary.checkpoint_registry import CHECKPOINTS, get_checkpoint
from cellboundary.inspect import inspect_cohort

try:
    import h5py
    import numpy as np
except ImportError:
    h5py = None
    np = None


def write_cohort(path, genes=("CD3D", "MS4A1", "NOTINDB"), n_genes=(100, 1500, 200, 300)):
    with h5py.File(path, "w") as root:
        obs = root.create_group("obs")
        obs.attrs["_index"] = "_index"
        obs.create_dataset("_index", data=np.array(["cell-secret-1", "cell-secret-2", "cell-secret-3", "cell-secret-4"], dtype="S"))
        obs.create_dataset("donor_id", data=np.array(["donor-a", "donor-a", "donor-b", "donor-b"], dtype="S"))
        labels = obs.create_group("cell_type")
        labels.create_dataset("codes", data=np.array([0, 0, 1, 1]))
        labels.create_dataset("categories", data=np.array(["T cell", "B cell"], dtype="S"))
        obs.create_dataset("batch", data=np.array(["batch-1", "batch-2", "batch-1", "batch-2"], dtype="S"))
        obs.create_dataset("split", data=np.array(["train", "train", "test", "test"], dtype="S"))
        obs.create_dataset("n_genes_by_counts", data=np.array(n_genes))
        obs.create_dataset("total_counts", data=np.array([1000.0, 2000.0, 1500.0, 1200.0]))
        var = root.create_group("var")
        var.attrs["_index"] = "_index"
        var.create_dataset("_index", data=np.array(list(genes), dtype="S"))
        uns = root.create_group("uns")
        uns.create_dataset("input_scale", data=np.array("quantile_binned_log1p", dtype="S"))
        uns.create_dataset("private_array", data=np.array(["uns-secret"], dtype="S"))
        # Sentinel count matrix. Inspect must never open or export it.
        root.create_dataset("X", data=np.full((4, len(genes)), 999999.0))
        raw = root.create_group("raw")
        raw.create_dataset("X", data=np.full((4, len(genes)), 888888.0))


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class InspectTests(unittest.TestCase):
    def test_registry_has_four_truthful_contracts(self):
        self.assertEqual(
            sorted(CHECKPOINTS),
            ["geneformer-v1-10m", "geneformer-v2-104m", "scgpt-blood", "scgpt-human"],
        )
        self.assertEqual(get_checkpoint("scgpt-blood")["max_gene_tokens"], 1199)
        self.assertIsNone(get_checkpoint("geneformer-v2-104m")["checkpoint_sha256"])
        with self.assertRaises(ValueError):
            get_checkpoint("not-a-checkpoint")

    def test_inspect_unknown_overlap_and_sentinel_not_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            out = Path(tmp) / "out"
            write_cohort(path)
            report, record, _ = inspect_cohort(path, "scgpt-blood", out)
            self.assertEqual(len(report["gates"]), 13)
            self.assertIn(report["overall_disposition"], ("FAIL", "UNKNOWN"))
            self.assertEqual(record["vocabulary_overlap"]["status"], "UNKNOWN")
            self.assertEqual(record["hgnc_alias_mapping"]["status"], "UNKNOWN")
            self.assertEqual(record["truncation"]["truncated_cells"], 1)
            self.assertEqual(record["expression_scale"]["status"], "quantile_binned_log1p")
            self.assertFalse(record["x_values_read"])
            combined = "".join(
                (out / name).read_text()
                for name in ("candidate_manifest.json", "checkpoint_contract_manifest.json", "inspect_record.json", "report.json", "report.md")
            )
            for secret in ("cell-secret", "donor-a", "999999", "888888", "uns-secret"):
                self.assertNotIn(secret, combined)
            gates = {gate["gate"]: gate["result"] for gate in report["gates"]}
            self.assertEqual(gates["gene_vocabulary"], "UNKNOWN")
            # Upper bound exposure before vocabulary mapping caps at
            # UNKNOWN. It is not measured truncation and cannot FAIL.
            self.assertEqual(gates["truncation"], "UNKNOWN")
            self.assertEqual(report["operation"], "checkpoint_to_cohort")
            reference = json.loads(
                (out / "checkpoint_contract_manifest.json").read_text())
            # The contract is not cloned from the candidate.
            self.assertNotIn("cells", reference)
            self.assertNotIn("labels", reference)
            self.assertNotIn("batch", reference)
            self.assertNotIn("truncated_cells", reference["truncation"])

    def test_inspect_exact_overlap_with_supplied_vocab_and_mapping(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            vocab = Path(tmp) / "vocab.json"
            mapping = Path(tmp) / "hgnc.csv"
            out = Path(tmp) / "out"
            write_cohort(path, n_genes=(100, 200, 200, 300))
            vocab.write_text(json.dumps({"<pad>": 0, "<cls>": 1, "CD3D": 2, "MS4A1": 3, "LYZ": 4}))
            mapping.write_text("source_id,target_id\nCD3D,CD3D\nMS4A1,MS4A1\nNOTINDB,OLD1\nNOTINDB,OLD2\n")
            report, record, _ = inspect_cohort(
                path, "scgpt-blood", out, checkpoint_vocab=vocab, gene_mapping=mapping
            )
            overlap = record["vocabulary_overlap"]
            self.assertEqual(overlap["status"], "exact_from_supplied_vocabulary")
            self.assertEqual(overlap["matched_candidate_genes"], 2)
            self.assertEqual(overlap["unmatched_candidate_genes"], 1)
            self.assertEqual(record["hgnc_alias_mapping"]["ambiguous"], 1)
            gates = {gate["gate"]: gate["result"] for gate in report["gates"]}
            # Two of three candidate genes match, so candidate
            # coverage is 0.667 and only two genes match in
            # absolute terms. That is the UNKNOWN band for a
            # checkpoint vocabulary, and no unmatched dropping
            # policy was declared. Reference coverage against
            # the vocabulary does not fail the gate on its own.
            self.assertEqual(gates["gene_vocabulary"], "UNKNOWN")

    def test_gene_gate_passes_with_vocab_and_evidence_sidecar(self):
        # A complete user submission can pass: exact vocabulary,
        # panel provenance and coverage evidence in the sidecar,
        # redacted output. Nothing is bundled or guessed.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            vocab = Path(tmp) / "vocab.json"
            out = Path(tmp) / "out"
            genes = tuple(f"GENE{i}" for i in range(1200))
            write_cohort(path, genes=genes, n_genes=(100, 200, 200, 300))
            vocab.write_text(json.dumps(list(genes)))
            sidecar = {
                "panel_provenance": "frozen panel from source record",
                "panel_selection_scope": "frozen_external",
                "marker_coverage_fraction": 1.0,
                "marker_coverage_numerator": 1200,
                "marker_coverage_denominator": 1200,
                "marker_universe_size": 1200,
                "min_marker_coverage_fraction": 0.8,
                "expressed_coverage_fraction": 1.0,
                "expressed_coverage_numerator": 1200,
                "expressed_coverage_denominator": 1200,
                "expressed_universe_size": 1200,
                "min_expressed_coverage_fraction": 0.8,
            }
            report, _, _ = inspect_cohort(
                path, "scgpt-blood", out, checkpoint_vocab=vocab,
                checkpoint_vocab_complete=True, redacted=True,
                evidence_sidecar=sidecar)
            gates = {gate["gate"]: gate["result"] for gate in report["gates"]}
            self.assertEqual(gates["gene_vocabulary"], "PASS")
            candidate = json.loads((out / "candidate_manifest.json").read_text())
            self.assertEqual(candidate["genes"]["unresolved_mappings"], [])
            self.assertIn("vocabulary_version", candidate["genes"])

    def test_supplied_preprocessing_steps_survive_into_candidate_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            out = Path(tmp) / "out"
            write_cohort(path)
            steps = ("caller step one", "caller step two")
            _, record, _ = inspect_cohort(
                path, "scgpt-blood", out, preprocessing_steps=steps
            )
            candidate = json.loads((out / "candidate_manifest.json").read_text())
            self.assertEqual(candidate["preprocessing"]["steps"], list(steps))
            self.assertNotIn(
                "preprocessing.steps", record["build_record"]["unknown_fields"]
            )
            reference = json.loads(
                (out / "checkpoint_contract_manifest.json").read_text()
            )
            self.assertEqual(
                reference["preprocessing"]["steps"],
                get_checkpoint("scgpt-blood")["preprocessing_steps"],
            )

    def test_one_column_cannot_carry_two_roles(self):
        # Observed on a real cohort. One cluster column named as
        # donor, batch and partition earned gate credit. Refuse.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path)
            with self.assertRaises(Exception) as caught:
                inspect_cohort(
                    path, "scgpt-blood", Path(tmp) / "out",
                    donor_column="cell_type", batch_column="cell_type",
                    partition_column="cell_type")
            self.assertIn("two roles", str(caught.exception))

    def test_count_column_cannot_be_label_or_donor(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path)
            for kwargs in ({"label_column": "n_genes_by_counts"},
                           {"donor_column": "total_counts"}):
                with self.assertRaises(Exception) as caught:
                    inspect_cohort(
                        path, "scgpt-blood", Path(tmp) / "out", **kwargs)
                self.assertIn("count column", str(caught.exception))

    def test_holder_key_makes_redacted_tokens_match_across_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path)
            key = Path(tmp) / "holder.key"
            key.write_bytes(b"k" * 32)
            records = []
            for name in ("one", "two"):
                _, record, out = inspect_cohort(
                    path, "scgpt-blood", Path(tmp) / name,
                    redacted=True, pseudonym_key_file=key)
                records.append(record)
                combined = "".join(
                    (out / item).read_text() for item in
                    ("candidate_manifest.json", "inspect_record.json",
                     "report.json", "report.md"))
                self.assertNotIn("k" * 32, combined)
            self.assertEqual(records[0]["detected_columns"],
                             records[1]["detected_columns"])
            self.assertTrue(records[0]["redaction"]["cross_run_linkable"])
            short = Path(tmp) / "short.key"
            short.write_bytes(b"short")
            with self.assertRaises(Exception):
                inspect_cohort(
                    path, "scgpt-blood", Path(tmp) / "three",
                    redacted=True, pseudonym_key_file=short)

    def test_redacted_known_organism_stays_comparable(self):
        # Tokenising the organism made a redacted human cohort
        # fail organism mismatch against a human contract.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path)
            report, _, out = inspect_cohort(
                path, "scgpt-blood", Path(tmp) / "out",
                organism="Homo sapiens", redacted=True)
            candidate = json.loads(
                (out / "candidate_manifest.json").read_text())
            self.assertEqual(candidate["dataset"]["organism"],
                             "Homo sapiens")
            gates = {gate["gate"]: gate for gate in report["gates"]}
            details = gates["manifest_completeness"].get("details", {})
            self.assertNotIn("dataset.organism mismatch",
                             details.get("invalid_fields", []))

    def test_cli_and_script_exit_codes(self):
        root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            write_cohort(path)
            for command in (
                [sys.executable, "-m", "cellboundary", "inspect", str(path), "--checkpoint", "scgpt-blood", "--out-dir", str(Path(tmp) / "a")],
                [sys.executable, "scripts/cellboundary_inspect.py", str(path), "--checkpoint", "geneformer-v1-10m", "--out-dir", str(Path(tmp) / "b")],
            ):
                result = subprocess.run(
                    command, cwd=root,
                    env={"PYTHONPATH": "src", "PATH": "/usr/bin:/bin"},
                    text=True, capture_output=True, check=False,
                )
                self.assertIn(result.returncode, (10, 11), result.stderr)
                self.assertIn("X count values were not read", result.stdout)
                self.assertIn("Overall", result.stdout)


if __name__ == "__main__":
    unittest.main()
