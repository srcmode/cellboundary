"""Reference coverage semantics by operation.

Software fixtures only. These are not biological evidence.

A checkpoint vocabulary is a dictionary of genes the model can
tokenise, not an input panel. For checkpoint_to_cohort the
reference coverage fraction is descriptive only. Candidate
coverage, absolute matched gene count, namespace and a declared
unmatched dropping policy govern. For cohort_to_cohort both
sides are comparable measured panels and both coverages govern.
The thresholds are operational judgement, not validated
constants.
"""

import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.inspect import inspect_cohort
from cellboundary.transfer_preflight import run_preflight

try:
    from test_gate_edge_cases import complete_manifest, write_evidence_files
    from test_inspect import write_cohort
    from test_operation_semantics import new_cohort_candidate
except ModuleNotFoundError:
    from tests.test_gate_edge_cases import (
        complete_manifest, write_evidence_files)
    from tests.test_inspect import write_cohort
    from tests.test_operation_semantics import new_cohort_candidate

try:
    import h5py  # noqa: F401
except ImportError:
    h5py = None


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


class ReferenceCoverageTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def checkpoint_pair(self, matched=1686, unmatched=152,
                        vocabulary=20000):
        reference = complete_manifest()
        for section in ("cells", "labels", "batch", "stability",
                        "pretraining_overlap", "artifact"):
            reference.pop(section)
        reference["dataset"] = {
            "organism": "human", "taxon_id": "NCBITaxon:9606",
            "genome_build": "GRCh38"}
        reference["truncation"] = {"sequence_limit": 2048}
        reference["genes"]["ids"] = [
            f"ENSG{i}" for i in range(1, vocabulary + 1)]
        candidate = new_cohort_candidate()
        candidate["genes"]["ids"] = (
            [f"ENSG{i}" for i in range(1, matched + 1)]
            + [f"ENSG{i}" for i in range(
                vocabulary + 1, vocabulary + 1 + unmatched)])
        candidate["genes"]["unresolved_mappings"] = [
            f"ENSG{i}" for i in range(
                vocabulary + 1, vocabulary + 1 + unmatched)]
        candidate["genes"].pop("min_reference_coverage_fraction")
        candidate["artifact"] = {
            "kind": "expression_matrix",
            "shape": [1000, matched + unmatched]}
        return reference, candidate

    def run_checkpoint(self, reference, candidate):
        report = run_preflight(
            reference, candidate, operation="checkpoint_to_cohort",
            evidence_base=self.base)
        return gate(report, "gene_vocabulary")

    def test_checkpoint_reference_coverage_is_descriptive_only(self):
        # 1686 of 1838 candidate genes match a 20000 gene
        # vocabulary. Candidate coverage 0.9173, reference
        # coverage 0.0843. The low reference coverage does not
        # fail or block the gate.
        reference, candidate = self.checkpoint_pair()
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "PASS")
        self.assertEqual(
            gene["details"]["reference_coverage_role"],
            "descriptive_only")
        self.assertAlmostEqual(
            gene["details"]["reference_coverage_fraction"],
            1686 / 20000)
        self.assertAlmostEqual(
            gene["details"]["candidate_coverage_fraction"],
            1686 / 1838)
        self.assertNotIn(
            "candidate.genes.min_reference_coverage_fraction",
            gene["missing_information"])

    def test_explicit_reference_requirement_is_honoured(self):
        reference, candidate = self.checkpoint_pair()
        candidate["genes"]["min_reference_coverage_fraction"] = 0.8
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "FAIL")
        self.assertTrue(any(
            "user requirement" in finding
            for finding in gene["findings"]))
        reference, candidate = self.checkpoint_pair()
        candidate["genes"]["min_reference_coverage_fraction"] = 0.05
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "PASS")

    def test_tiny_panel_cannot_pass_on_coverage_alone(self):
        reference, candidate = self.checkpoint_pair(
            matched=100, unmatched=0)
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "UNKNOWN")
        self.assertIn(
            "candidate.genes.matched_genes_at_least_1000",
            gene["missing_information"])

    def test_candidate_coverage_middle_band_is_unknown(self):
        # Candidate coverage 0.75 with no recorded candidate
        # bound is UNKNOWN, not FAIL.
        reference, candidate = self.checkpoint_pair(
            matched=1500, unmatched=500)
        candidate["genes"].pop("min_candidate_coverage_fraction")
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "UNKNOWN")
        self.assertIn(
            "candidate.genes.candidate_coverage_at_least_0.90",
            gene["missing_information"])
        # A recorded candidate bound is a user requirement. The
        # same measured coverage below that bound FAILs, as a
        # recorded bound does in every other gate.
        reference, candidate = self.checkpoint_pair(
            matched=1500, unmatched=500)
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "FAIL")

    def test_candidate_coverage_below_half_fails(self):
        reference, candidate = self.checkpoint_pair(
            matched=800, unmatched=1200)
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "FAIL")

    def test_no_matched_genes_fails(self):
        reference, candidate = self.checkpoint_pair(
            matched=0, unmatched=1500)
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "FAIL")

    def test_unmatched_undeclared_is_unknown(self):
        reference, candidate = self.checkpoint_pair()
        candidate["genes"].pop("unmatched_policy")
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "UNKNOWN")
        self.assertIn(
            "candidate.genes.unmatched_policy",
            gene["missing_information"])

    def test_unmatched_declared_not_dropped_is_unknown(self):
        reference, candidate = self.checkpoint_pair()
        candidate["genes"]["unmatched_policy"] = (
            "keep unmatched genes with zero fill")
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "UNKNOWN")
        self.assertIn(
            "candidate.genes.unmatched_policy_declared_dropped",
            gene["missing_information"])

    def test_namespace_mismatch_still_fails(self):
        reference, candidate = self.checkpoint_pair()
        candidate["genes"]["namespace"] = "symbol"
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "FAIL")

    def test_unresolved_outside_panel_still_capped(self):
        # Unresolved entries in the panel are the unmatched panel
        # genes and are governed by candidate coverage. Entries
        # outside the declared panel keep the materiality cap.
        reference, candidate = self.checkpoint_pair()
        candidate["genes"]["unresolved_mappings"] += [
            f"OUTSIDE{i}" for i in range(2000)]
        gene = self.run_checkpoint(reference, candidate)
        self.assertEqual(gene["result"], "FAIL")
        self.assertEqual(
            gene["details"]["candidate_unresolved_in_panel"], 152)

    def test_cohort_to_cohort_reference_coverage_still_governs(self):
        # The same panel against the same gene list under
        # cohort_to_cohort is a comparable panel comparison, so
        # the reference coverage floor still fails it. The
        # checkpoint semantics do not weaken this operation.
        reference = complete_manifest()
        reference["genes"]["ids"] = [
            f"ENSG{i}" for i in range(1, 20001)]
        candidate = new_cohort_candidate()
        candidate["genes"]["ids"] = (
            [f"ENSG{i}" for i in range(1, 1687)]
            + [f"ENSG{i}" for i in range(20001, 20153)])
        report = run_preflight(
            reference, candidate, operation="cohort_to_cohort",
            evidence_base=self.base)
        gene = gate(report, "gene_vocabulary")
        self.assertEqual(gene["result"], "FAIL")
        self.assertEqual(
            gene["details"]["reference_coverage_role"], "governing")

    @unittest.skipIf(h5py is None, "h5py optional dependency not installed")
    def test_inspect_sets_no_default_coverage_bounds(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.h5ad"
            vocab = Path(tmp) / "vocab.json"
            write_cohort(path, n_genes=(100, 200, 200, 300))
            vocab.write_text(json.dumps(
                {"<pad>": 0, "<cls>": 1, "CD3D": 2, "MS4A1": 3,
                 "LYZ": 4}))
            out = Path(tmp) / "out"
            inspect_cohort(
                path, "scgpt-blood", out, checkpoint_vocab=vocab,
                allow_unmatched_genes=True)
            candidate = json.loads(
                (out / "candidate_manifest.json").read_text())
            genes = candidate["genes"]
            self.assertNotIn("min_reference_coverage_fraction", genes)
            self.assertNotIn("min_candidate_coverage_fraction", genes)
            self.assertEqual(
                genes["unmatched_policy"],
                "drop unmatched genes and record count")


if __name__ == "__main__":
    unittest.main()
