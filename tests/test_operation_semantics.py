"""Operation specific gate semantics.

Software fixtures only. These are not biological evidence. PASS must
be reachable for a genuinely new cohort, an upper bound truncation
count cannot FAIL, and recorded strings alone cannot buy PASS.
"""

import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.remediation import (
    remediation_items, render_remediation, unknown_disposition)
from cellboundary.transfer_preflight import run_preflight, validate_report

try:
    from test_gate_edge_cases import complete_manifest, write_evidence_files
except ModuleNotFoundError:
    from tests.test_gate_edge_cases import complete_manifest, write_evidence_files


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


def new_cohort_candidate():
    """Donor disjoint new cohort with a subset gene panel."""
    candidate = complete_manifest()
    candidate["artifact_id"] = "fixture-new-cohort"
    candidate["dataset"]["id"] = "fixture-new-cohort"
    candidate["dataset"]["version"] = "1"
    candidate["cells"]["ids"] = [f"c{i}" for i in range(1001, 2001)]
    candidate["cells"]["donor_ids"] = [f"d{i // 100 + 11}" for i in range(1000)]
    candidate["cells"]["partitions"] = {
        "train": {"cell_ids": [f"c{i}" for i in range(1001, 1501)],
                  "donor_ids": [f"d{i}" for i in range(11, 16)]},
        "test": {"cell_ids": [f"c{i}" for i in range(1501, 2001)],
                 "donor_ids": [f"d{i}" for i in range(16, 21)]},
    }
    # Subset panel, reordered labels and new batch identifiers are
    # normal for a new cohort. The panel keeps 90 of the 100
    # reference genes, above the reference coverage floor.
    candidate["genes"]["ids"] = [f"ENSG{i}" for i in range(1, 91)]
    candidate["labels"]["vocabulary"] = ["B", "A"]
    candidate["batch"]["batch_by_group"] = {
        "b3": {"g1": 250, "g2": 250}, "b4": {"g1": 250, "g2": 250}}
    candidate["batch"]["batch_by_label"] = {
        "b3": {"A": 250, "B": 250}, "b4": {"A": 250, "B": 250}}
    candidate["batch"]["batch_by_donor"] = {
        "b3": {f"d{i}": 100 for i in range(11, 16)},
        "b4": {f"d{i}": 100 for i in range(16, 21)}}
    candidate["batch"]["batch_by_label_by_group"] = {
        batch: {label: {"g1": 125, "g2": 125} for label in ("A", "B")}
        for batch in ("b3", "b4")}
    candidate["labels"]["rejection"].update(
        accepted_error_counts_by_donor={"d11": 5, "d12": 4},
        accepted_counts_by_donor={f"d{i}": 95 for i in range(11, 21)},
        accepted_error_counts_by_batch={"b3": 5, "b4": 4},
        accepted_counts_by_batch={"b3": 475, "b4": 475})
    return candidate


class OperationSemanticsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def run_pair(self, reference, candidate, operation):
        return run_preflight(reference, candidate, operation=operation,
                             evidence_base=self.base)

    def test_new_donor_disjoint_cohort_subset_panel_passes(self):
        report = self.run_pair(complete_manifest(), new_cohort_candidate(),
                               "cohort_to_cohort")
        self.assertEqual(
            {item["gate"]: item["result"] for item in report["gates"]
             if item["result"] != "PASS"}, {})
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(validate_report(report), [])

    def test_same_pair_fails_same_cells_semantics(self):
        report = self.run_pair(complete_manifest(), new_cohort_candidate(),
                               "same_cells")
        self.assertEqual(gate(report, "cell_identity")["result"], "FAIL")
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")

    def test_checkpoint_to_cohort_subset_panel_passes(self):
        reference = complete_manifest()
        # Reference is a checkpoint contract. It has no cohort cells,
        # labels, batches or replicates of its own.
        for section in ("cells", "labels", "batch", "stability",
                        "pretraining_overlap", "artifact"):
            reference.pop(section)
        reference["dataset"] = {"organism": "human", "taxon_id": "NCBITaxon:9606", "genome_build": "GRCh38"}
        reference["truncation"] = {"sequence_limit": 2048}
        # The reference gene list is a checkpoint vocabulary, a
        # dictionary of 20000 genes, not an input panel. The
        # candidate panel of 1838 genes matches 1686 of them, so
        # candidate coverage is 0.9173 and reference coverage is
        # 0.0843. Reference coverage is descriptive only for this
        # operation and does not block PASS. No reference coverage
        # bound is recorded, because the user set none.
        reference["genes"]["ids"] = [f"ENSG{i}" for i in range(1, 20001)]
        candidate = new_cohort_candidate()
        candidate["genes"]["ids"] = (
            [f"ENSG{i}" for i in range(1, 1687)]
            + [f"ENSG{i}" for i in range(20001, 20153)])
        candidate["genes"]["unresolved_mappings"] = [
            f"ENSG{i}" for i in range(20001, 20153)]
        candidate["genes"].pop("min_reference_coverage_fraction")
        # Candidate records the target checkpoint it will be checked
        # against. Without that, or strict observed checkpoint
        # metadata, the checkpoint gate stays UNKNOWN.
        candidate["artifact"] = {"kind": "expression_matrix", "shape": [1000, 1838]}
        # The gate evidence fixture measures a vocabulary of 100.
        # Record evidence for the 20000 gene vocabulary actually
        # used here, with matching digest and claims, so evidence
        # integrity stays VERIFIED on its own terms.
        evidence_text = json.dumps({
            "kind": "gate_evidence", "subject_id": "fixture",
            "measured": {"vocabulary_size": 20000, "donor_count": 10,
                         "cell_count": 1000, "label_set": ["A", "B"],
                         "accession_ids": ["FIXTURE-ACC-1"],
                         "checkpoint_sha256": "a" * 64},
        }, indent=2, sort_keys=True) + "\n"
        (self.base / "fixture-gate-evidence.json").write_text(evidence_text)
        evidence_sha = hashlib.sha256(evidence_text.encode()).hexdigest()
        for manifest in (reference, candidate):
            for record in manifest["evidence_provenance"]:
                if record["ref"] == "fixture-gate-evidence.json":
                    record["sha256"] = evidence_sha
                    record["claims"]["vocabulary_size"] = 20000
        report = self.run_pair(reference, candidate, "checkpoint_to_cohort")
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "PASS")
        self.assertEqual(gate(report, "cell_identity")["result"], "PASS")
        self.assertEqual(
            {item["gate"]: item["result"] for item in report["gates"]
             if item["result"] != "PASS"}, {})
        self.assertEqual(report["overall_disposition"], "PASS")

    def test_truncation_upper_bound_exposure_is_unknown_not_fail(self):
        candidate = new_cohort_candidate()
        candidate["truncation"].update(
            truncated_cells=1, label_flip_cells=0,
            measurement_basis="upper_bound_pre_vocabulary")
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        truncation = gate(report, "truncation")
        self.assertEqual(truncation["result"], "UNKNOWN")
        self.assertTrue(any("upper bound" in finding
                            for finding in truncation["findings"]))
        self.assertNotEqual(report["overall_disposition"], "FAIL")

    def test_truncation_measured_material_burden_fails(self):
        candidate = new_cohort_candidate()
        candidate["truncation"].update(
            truncated_cells=100, label_flip_cells=20,
            excess_genes_median=10,
            truncated_counts_by_label={"A": 50, "B": 50},
            flip_counts_by_label={"A": 10, "B": 10})
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_truncation_measured_without_prespecified_bound_unknown(self):
        # A truncated fraction above the materiality cap FAILs with
        # or without a recorded bound. The UNKNOWN case below the
        # cap is covered in the biology regression tests.
        candidate = new_cohort_candidate()
        candidate["truncation"].update(
            truncated_cells=100, excess_genes_median=10,
            truncated_counts_by_label={"A": 50, "B": 50})
        candidate["truncation"].pop("prespecified_max_truncated_fraction")
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_batch_near_total_confounding_does_not_pass(self):
        reference = complete_manifest()
        candidate = new_cohort_candidate()
        # 99.9 percent confounded, crossed by one token cell each way.
        cells = [f"x{i}" for i in range(2002)]
        donors = [f"e{i // 1001}" for i in range(2002)]
        for manifest in (reference, candidate):
            manifest["cells"]["ids"] = list(cells)
            manifest["cells"]["donor_ids"] = list(donors)
            manifest["cells"]["partitions"] = {
                "train": {"cell_ids": cells[:1001], "donor_ids": ["e0"]},
                "test": {"cell_ids": cells[1001:], "donor_ids": ["e1"]},
            }
            manifest["artifact"]["shape"] = [2002, 2]
            manifest["labels"]["counts"] = {"A": 1001, "B": 1001}
            manifest["truncation"]["total_cells"] = 2002
            manifest["batch"]["batch_by_group"] = {
                "b1": {"g1": 1000, "g2": 1},
                "b2": {"g1": 1, "g2": 1000},
            }
        candidate["cells"]["ids"] = [f"y{i}" for i in range(2002)]
        candidate["cells"]["donor_ids"] = [f"f{i // 1001}" for i in range(2002)]
        candidate["cells"]["partitions"] = {
            "train": {"cell_ids": candidate["cells"]["ids"][:1001],
                      "donor_ids": ["f0"]},
            "test": {"cell_ids": candidate["cells"]["ids"][1001:],
                     "donor_ids": ["f1"]},
        }
        report = self.run_pair(reference, candidate, "cohort_to_cohort")
        batch = gate(report, "batch_confounders")
        self.assertEqual(batch["result"], "FAIL")
        self.assertGreater(batch["details"]["candidate"]["cramers_v"], 0.99)

    def test_pretraining_hashed_file_without_structure_unknown(self):
        candidate = new_cohort_candidate()
        for field in ("corpus_name", "corpus_version", "accessions_checked",
                      "cutoff_date", "checked_by", "method", "overlap_level"):
            candidate["pretraining_overlap"].pop(field)
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "pretraining_overlap")["result"],
                         "UNKNOWN")

    def test_fit_scope_leakage_fails_despite_disjoint_donors(self):
        candidate = new_cohort_candidate()
        candidate["cells"]["fit_scope"]["feature_selection"] = "all_cells"
        candidate["cells"]["fit_scope"]["labels"] = "train_and_test"
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "donor_leakage")["result"], "FAIL")

    def test_absent_tractable_fields_are_unknown(self):
        candidate = new_cohort_candidate()
        candidate["dataset"].pop("assay")
        candidate["labels"].pop("ontology_ids")
        candidate["labels"]["rejection"] = {
            "supported": True, "method": "coin flip"}
        candidate["stability"] = {
            "exact_equal": False, "maximum_absolute_difference": 100.0,
            "tolerance": 1000.0, "tolerance_basis": "because",
            "median_cosine": 0.1, "minimum_cosine": 0.05,
            "cosine_threshold": 0.0, "label_flip_cells": 0, "replicates": 2}
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "manifest_completeness")["result"],
                         "UNKNOWN")
        self.assertEqual(gate(report, "label_compatibility")["result"],
                         "UNKNOWN")
        self.assertEqual(gate(report, "label_rejection")["result"], "UNKNOWN")
        self.assertEqual(gate(report, "stability")["result"], "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_unknown_disposition_owner_waiver_expiry(self):
        candidate = new_cohort_candidate()
        candidate["dataset"].pop("assay")
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        items = remediation_items(report)
        item = next(i for i in items if i["gate"] == "manifest_completeness")
        self.assertEqual(item["disposition"]["owner"], "unassigned")
        self.assertTrue(item["disposition"]["blocking"])
        record = {
            "owner": "cohort owner", "requester": "study scientist",
            "approver": "quality owner", "waiver_status": "approved",
            "waiver_reason": "assay recorded in source system",
            "decided_on": "2020-12-01", "expiry": "2021-03-01",
            "artifact_id": "saved-embedding", "cohort_id": "new-cohort",
            "operation": "cohort_to_cohort",
            "report_run_id": "report-1"}
        from datetime import date
        waived = unknown_disposition(
            "manifest_completeness",
            {"manifest_completeness": record},
            today=date(2020, 12, 15))
        self.assertTrue(waived["waived"])
        self.assertFalse(waived["blocking"])
        self.assertEqual(waived["waiver_errors"], [])
        self.assertEqual(waived["requester"], "study scientist")
        self.assertEqual(waived["approver"], "quality owner")
        # Self approval is a label, not a control. It stays blocking.
        self_approved = unknown_disposition(
            "manifest_completeness",
            {"manifest_completeness": {
                **record, "approver": "Study Scientist"}},
            today=date(2020, 12, 15))
        self.assertFalse(self_approved["waived"])
        self.assertTrue(self_approved["blocking"])
        self.assertIn("requester and approver must differ",
                      self_approved["waiver_errors"])
        # A thin record with no reason or scope does not cover.
        thin = unknown_disposition("manifest_completeness", {
            "manifest_completeness": {
                "owner": "cohort owner", "waiver_status": "approved",
                "expiry": "2021-03-01"}})
        self.assertTrue(thin["blocking"])
        self.assertIn("missing requester", thin["waiver_errors"])
        self.assertIn("missing waiver_reason", thin["waiver_errors"])
        self.assertIn("missing report_run_id", thin["waiver_errors"])
        expired = unknown_disposition(
            "manifest_completeness",
            {"manifest_completeness": {
                **record, "decided_on": "1999-12-01",
                "expiry": "2000-01-01"}})
        self.assertTrue(expired["expired"])
        self.assertTrue(expired["blocking"])
        self.assertIn("waiver has expired", expired["waiver_errors"])
        # Scope fields must match the report the record is filed with.
        mismatched = unknown_disposition(
            "manifest_completeness",
            {"manifest_completeness": record},
            today=date(2020, 12, 15),
            report={"operation": "direct_embedding_comparison",
                    "run_id": "report-1",
                    "inputs": {
                        "reference_artifact_id": "saved-embedding",
                        "candidate_artifact_id": "new-cohort"}})
        self.assertTrue(mismatched["blocking"])
        self.assertIn("operation does not match the report",
                      mismatched["waiver_errors"])
        # Explain text prints the reason and both names, and a
        # covered gate still reads UNKNOWN, never PASS.
        filed = {**report, "unknown_dispositions": {
            "manifest_completeness": {
                **record,
                "artifact_id": report["inputs"][
                    "reference_artifact_id"],
                "cohort_id": report["inputs"][
                    "candidate_artifact_id"],
                "operation": report["operation"],
                "report_run_id": report["run_id"]}}}
        text = render_remediation(filed)
        self.assertIn("requester study scientist", text)
        self.assertIn("approver quality owner", text)
        self.assertIn(
            "Waiver reason: assay recorded in source system", text)
        # The filed record expired in 2021, so explain shows it
        # blocking, consistent with the UNKNOWN exit code.
        self.assertIn("blocking", text)
        self.assertNotIn("waived until expiry", text)
        self.assertNotEqual(filed["overall_disposition"], "PASS")


if __name__ == "__main__":
    unittest.main()
