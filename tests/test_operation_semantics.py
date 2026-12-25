"""Operation specific gate semantics.

Software fixtures only. These are not biological evidence. They encode
the review finding that PASS was unreachable for a genuinely new
cohort, that an upper bound truncation count cannot FAIL, and that
paperwork strings cannot buy PASS on the strengthened gates.
"""

import copy
import tempfile
import unittest
from pathlib import Path

from cellboundary.remediation import remediation_items, unknown_disposition
from cellboundary.transfer_preflight import run_preflight, validate_report

try:
    from test_adversarial_gates import complete_manifest, write_evidence_files
except ModuleNotFoundError:
    from tests.test_adversarial_gates import complete_manifest, write_evidence_files


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


def new_cohort_candidate():
    """Donor disjoint new cohort with a subset gene panel."""
    candidate = complete_manifest()
    candidate["artifact_id"] = "fixture-new-cohort"
    candidate["dataset"]["id"] = "fixture-new-cohort"
    candidate["dataset"]["version"] = "1"
    candidate["cells"]["ids"] = ["c5", "c6", "c7", "c8"]
    candidate["cells"]["donor_ids"] = ["d3", "d3", "d4", "d4"]
    candidate["cells"]["partitions"] = {
        "train": {"cell_ids": ["c5", "c6"], "donor_ids": ["d3"]},
        "test": {"cell_ids": ["c7", "c8"], "donor_ids": ["d4"]},
    }
    # Subset panel, reordered labels and new batch identifiers are
    # normal for a new cohort.
    candidate["genes"]["ids"] = ["ENSG1"]
    candidate["labels"]["vocabulary"] = ["B", "A"]
    candidate["batch"]["batch_by_group"] = {
        "b3": {"g1": 1, "g2": 1}, "b4": {"g1": 1, "g2": 1}}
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
        reference["dataset"] = {"organism": "human"}
        reference["truncation"] = {"sequence_limit": 10}
        candidate = new_cohort_candidate()
        # Candidate records the target checkpoint it will be checked
        # against. Without that, or strict observed checkpoint
        # metadata, the checkpoint gate stays UNKNOWN.
        candidate["artifact"] = {"kind": "expression_matrix", "shape": [4, 1]}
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
        candidate["truncation"].update(truncated_cells=1, label_flip_cells=1)
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_truncation_measured_without_prespecified_bound_unknown(self):
        candidate = new_cohort_candidate()
        candidate["truncation"].update(truncated_cells=1)
        candidate["truncation"].pop("prespecified_max_truncated_fraction")
        report = self.run_pair(complete_manifest(), candidate,
                               "cohort_to_cohort")
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")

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
        waived = unknown_disposition("manifest_completeness", {
            "manifest_completeness": {
                "owner": "cohort owner", "waiver_status": "approved",
                "waiver_reason": "assay recorded in source system",
                "expiry": "2999-01-01"}})
        self.assertTrue(waived["waived"])
        self.assertFalse(waived["blocking"])
        expired = unknown_disposition("manifest_completeness", {
            "manifest_completeness": {
                "owner": "cohort owner", "waiver_status": "approved",
                "expiry": "2000-01-01"}})
        self.assertTrue(expired["expired"])
        self.assertTrue(expired["blocking"])


if __name__ == "__main__":
    unittest.main()
