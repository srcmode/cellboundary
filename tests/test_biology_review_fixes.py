"""Regression tests for the biology review probes.

Software fixtures only. These are not biological evidence. Each test
names the probe it closes. UNKNOWN stays blocking throughout.
"""

import copy
import csv
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.manifest_builder import BuilderOptions, build_manifest
from cellboundary.transfer_preflight import run_preflight, validate_report

try:
    from test_adversarial_gates import complete_manifest, write_evidence_files
    from test_operation_semantics import new_cohort_candidate
except ModuleNotFoundError:
    from tests.test_adversarial_gates import complete_manifest, write_evidence_files
    from tests.test_operation_semantics import new_cohort_candidate


def gate(report, name):
    return next(item for item in report["gates"] if item["gate"] == name)


def resize(manifest, cells):
    """Resize a fixture manifest to a cell count, keeping it valid."""
    manifest["cells"]["ids"] = [f"c{i}" for i in range(cells)]
    manifest["cells"]["donor_ids"] = [f"d{i % 6 + 1}" for i in range(cells)]
    half = cells // 2
    manifest["cells"]["partitions"] = {
        "train": {"cell_ids": [f"c{i}" for i in range(half)],
                  "donor_ids": sorted({f"d{i % 6 + 1}" for i in range(half)})},
        "test": {"cell_ids": [f"c{i}" for i in range(half, cells)],
                 "donor_ids": sorted({f"d{i % 6 + 1}"
                                       for i in range(half, cells)})},
    }
    manifest["artifact"]["shape"] = [cells, 2]
    manifest["truncation"]["total_cells"] = cells
    manifest["labels"]["counts"] = {"A": half, "B": cells - half}
    manifest["cells"]["partition_by_label"] = {
        "train": {"A": half // 2, "B": half - half // 2},
        "test": {"A": half - half // 2,
                 "B": cells - half - (half - half // 2)}}
    return manifest


class BiologyReviewFixTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def run_pair(self, reference, candidate, operation="cohort_to_cohort"):
        return run_preflight(reference, candidate, operation=operation,
                             evidence_base=self.base)

    def cohort(self):
        return complete_manifest(), new_cohort_candidate()

    # Defect 1. Bounds have floors.

    def test_lax_bounds_100pct_trunc_flip_error_fails(self):
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            manifest["truncation"].update(
                truncated_cells=12, label_flip_cells=12,
                prespecified_max_truncated_fraction=1.0,
                prespecified_max_label_flip_fraction=1.0,
                count_mass_lost_fraction=0.99,
                marker_genes_lost_fraction=0.99)
            manifest["stability"] = {
                "exact_equal": False, "maximum_absolute_difference": 100.0,
                "tolerance": 1000.0, "tolerance_basis": "because",
                "label_flip_cells": 12, "any_replicate_flip_rate": 1.0,
                "replicates": 2, "perturbation": "gene_dropout_resampling",
                "prespecified_max_flip_rate": 1.0,
                "prespecified_max_tolerance": 1000.0,
                "flip_counts_by_label": {"A": 6, "B": 6}}
            manifest["labels"]["rejection"] = {
                "supported": True, "method": "coin flip", "threshold": 0.5,
                "coverage_fraction": 0.0, "accepted_error_rate": 1.0,
                "prespecified_max_error_rate": 1.0,
                "prespecified_min_coverage_fraction": 0.0}
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")
        self.assertEqual(gate(report, "stability")["result"], "FAIL")
        self.assertEqual(gate(report, "label_rejection")["result"], "FAIL")
        self.assertEqual(report["overall_disposition"], "FAIL")

    def test_weak_bound_with_small_measured_value_is_unknown(self):
        reference, candidate = self.cohort()
        candidate["truncation"]["prespecified_max_truncated_fraction"] = 1.0
        candidate["labels"]["rejection"]["prespecified_max_error_rate"] = 1.0
        candidate["labels"]["rejection"][
            "prespecified_min_coverage_fraction"] = 0.0
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")
        self.assertEqual(gate(report, "label_rejection")["result"], "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_truncation_below_cap_without_bound_is_unknown(self):
        reference, candidate = self.cohort()
        resize(reference, 100)
        resize(candidate, 100)
        for manifest in (reference, candidate):
            manifest["batch"]["batch_by_group"] = {
                "b1": {"g1": 25, "g2": 25}, "b2": {"g1": 25, "g2": 25}}
            manifest["batch"]["batch_by_label"] = {
                "b1": {"A": 25, "B": 25}, "b2": {"A": 25, "B": 25}}
            manifest["batch"]["batch_by_donor"] = {
                "b1": {"d1": 17, "d2": 17, "d3": 16},
                "b2": {"d3": 1, "d4": 17, "d5": 16, "d6": 16}}
            manifest["batch"]["batch_by_label_by_group"] = {
                batch: {"A": {"g1": 13, "g2": 12},
                        "B": {"g1": 12, "g2": 13}}
                for batch in ("b1", "b2")}
            manifest["labels"]["rejection"].update(
                accepted_error_counts_by_batch={"b1": 5, "b2": 4},
                accepted_counts_by_batch={"b1": 475, "b2": 475})
            manifest["truncation"]["sequence_limit"] = 50
        candidate["truncation"].update(
            truncated_cells=1, excess_genes_median=10,
            excess_genes_p95=10,
            truncated_counts_by_label={"A": 1, "B": 0},
            count_mass_lost_fraction=0.01,
            count_mass_lost_numerator=20000,
            marker_genes_lost_fraction=0.01,
            marker_genes_lost_numerator=1)
        candidate["truncation"].pop("prespecified_max_truncated_fraction")
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "truncation")["result"], "UNKNOWN")

    # Defect 2. Gene coverage denominators and values.

    def test_one_gene_panel_marker0_bound0_fails(self):
        reference, candidate = self.cohort()
        reference["genes"]["ids"] = [f"ENSG{i}" for i in range(20000)]
        candidate["genes"].update(
            ids=["ENSG0"], marker_coverage_fraction=0.0,
            expressed_coverage_fraction=0.0,
            min_reference_coverage_fraction=0.0,
            panel_selection_scope="banana")
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_checkpoint_one_gene_panel_and_matrix_width_fail(self):
        reference, candidate = self.cohort()
        for section in ("cells", "labels", "batch", "stability",
                        "pretraining_overlap", "artifact"):
            reference.pop(section)
        reference["dataset"] = {"organism": "human",
                                "taxon_id": "NCBITaxon:9606",
                                "genome_build": "GRCh38"}
        reference["truncation"] = {"sequence_limit": 2048}
        reference["genes"]["ids"] = [f"ENSG{i}" for i in range(20000)]
        candidate["genes"].update(
            ids=["ENSG0"], marker_coverage_fraction=0.0,
            expressed_coverage_fraction=0.0,
            min_reference_coverage_fraction=0.0)
        candidate["artifact"] = {"kind": "expression_matrix",
                                 "shape": [1000, 999]}
        report = self.run_pair(reference, candidate, "checkpoint_to_cohort")
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")
        self.assertEqual(gate(report, "artifact_compatibility")["result"],
                         "FAIL")

    def test_unresolved_mappings_and_training_vocabulary(self):
        reference, candidate = self.cohort()
        candidate["genes"]["unresolved_mappings"] = [
            f"UNRESOLVED{i}" for i in range(5000)]
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            manifest["model"]["training_vocabulary"] = "other-vocabulary"
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "gene_vocabulary")["result"], "FAIL")

    # Defect 3. Batch scoping, threshold and dilution.

    def test_batch_within_cohort_scope_cannot_pass_cross_cohort(self):
        reference, candidate = self.cohort()
        for manifest, batch_id, donor_start in (
                (reference, "b1", 1), (candidate, "b9", 11)):
            manifest["batch"]["claim_scope"] = "within_cohort"
            manifest["batch"]["batch_by_group"] = {
                batch_id: {"g1": 500, "g2": 500}}
            manifest["batch"]["batch_by_label"] = {
                batch_id: {"A": 500, "B": 500}}
            manifest["batch"]["batch_by_donor"] = {
                batch_id: {f"d{i}": 100
                           for i in range(donor_start, donor_start + 10)}}
            manifest["batch"]["batch_by_label_by_group"] = {
                batch_id: {"A": {"g1": 250, "g2": 250},
                           "B": {"g1": 250, "g2": 250}}}
            manifest["labels"]["rejection"].update(
                accepted_error_counts_by_batch={batch_id: 9},
                accepted_counts_by_batch={batch_id: 950})
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "batch_confounders")["result"],
                         "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_batch_74_26_is_unknown_and_dilution_fails(self):
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            resize(manifest, 100)
            manifest["batch"]["batch_by_group"] = {
                "b1": {"g1": 37, "g2": 13}, "b2": {"g1": 13, "g2": 37}}
            manifest["batch"]["batch_by_label"] = {
                "b1": {"A": 25, "B": 25}, "b2": {"A": 25, "B": 25}}
            manifest["batch"]["batch_by_donor"] = {
                "b1": {"d1": 17, "d2": 17, "d3": 16},
                "b2": {"d3": 1, "d4": 17, "d5": 16, "d6": 16}}
            manifest["batch"]["batch_by_label_by_group"] = {
                "b1": {"A": {"g1": 19, "g2": 6},
                       "B": {"g1": 18, "g2": 7}},
                "b2": {"A": {"g1": 6, "g2": 19},
                       "B": {"g1": 7, "g2": 18}}}
            manifest["labels"]["rejection"].update(
                accepted_error_counts_by_batch={"b1": 5, "b2": 4},
                accepted_counts_by_batch={"b1": 475, "b2": 475})
        report = self.run_pair(reference, candidate)
        batch = gate(report, "batch_confounders")
        self.assertAlmostEqual(
            batch["details"]["candidate"]["cramers_v"], 0.48, places=2)
        self.assertEqual(batch["result"], "UNKNOWN")
        # One group exclusive to one batch, diluted by crossed groups.
        reference, candidate = self.cohort()
        total = 1000 + 9 * 1000
        for manifest in (reference, candidate):
            resize(manifest, total)
            table = {"b1": {"g0": 999}, "b2": {"g0": 1}}
            for index in range(1, 10):
                table["b1"][f"g{index}"] = 500
                table["b2"][f"g{index}"] = 500
            manifest["batch"]["batch_by_group"] = table
            manifest["batch"]["batch_by_label"] = {
                "b1": {"A": 2749, "B": 2750},
                "b2": {"A": 2251, "B": 2250}}
            manifest["batch"]["batch_by_donor"] = {
                "b1": {"d1": 1667, "d2": 1667, "d3": 1667, "d4": 498},
                "b2": {"d4": 1169, "d5": 1666, "d6": 1666}}
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "batch_confounders")["result"], "FAIL")

    def test_batch_garbage_fields_unknown(self):
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            manifest["batch"].update(batch_field="banana",
                                     group_field="shoe_size",
                                     claim_scope="banana")
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "batch_confounders")["result"],
                         "UNKNOWN")

    # Defect 4. Pretraining tied to the dataset.

    def test_pretraining_garbage_accession_future_date_unknown(self):
        reference, candidate = self.cohort()
        candidate["pretraining_overlap"].update(
            corpus_name="x", corpus_version="x",
            accessions_checked=["NOT-THE-DATASET"],
            cutoff_date="2999-99-99", checked_by="me", method="looked")
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "pretraining_overlap")["result"],
                         "UNKNOWN")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    # Defect 5. Donor support, identity basis and namespace.

    def test_fit_scope_all_not_applicable_and_trust_me_unknown(self):
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            manifest["cells"]["fit_scope"] = {
                name: "not_applicable" for name in
                manifest["cells"]["fit_scope"]}
            manifest["cells"]["donor_identity_basis"] = "trust me"
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "donor_leakage")["result"], "UNKNOWN")

    def test_one_donor_per_partition_and_namespace_mismatch_unknown(self):
        reference, candidate = self.cohort()
        candidate["cells"]["donor_ids"] = ["d21"] * 500 + ["d22"] * 500
        candidate["cells"]["partitions"] = {
            "train": {"cell_ids": [f"c{i}" for i in range(1001, 1501)],
                      "donor_ids": ["d21"]},
            "test": {"cell_ids": [f"c{i}" for i in range(1501, 2001)],
                     "donor_ids": ["d22"]}}
        candidate["batch"]["batch_by_donor"] = {
            "b3": {"d21": 500}, "b4": {"d22": 500}}
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "donor_leakage")["result"], "UNKNOWN")
        reference, candidate = self.cohort()
        candidate["cells"]["donor_identity_namespace"] = "other-namespace"
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "donor_leakage")["result"], "UNKNOWN")

    # Defect 6. Labels identify, or they do not pass.

    def test_labels_same_ontology_excluded_novel_do_not_pass(self):
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            manifest["labels"]["ontology_ids"] = {
                "A": "CL:0000001", "B": "CL:0000001"}
            manifest["labels"]["definitions"] = {"A": "a cell", "B": "a cell"}
            manifest["labels"]["annotation_provenance"] = "vibes"
            manifest["labels"]["excluded"] = ["novel_malignant_state"]
            manifest["labels"]["excluded_scope"] = "we dropped it"
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "label_compatibility")["result"],
                         "FAIL")
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_checkpoint_candidate_labels_checked_against_head(self):
        reference, candidate = self.cohort()
        for section in ("cells", "labels", "batch", "stability",
                        "pretraining_overlap", "artifact"):
            reference.pop(section)
        reference["dataset"] = {"organism": "human",
                                "taxon_id": "NCBITaxon:9606",
                                "genome_build": "GRCh38"}
        reference["truncation"] = {"sequence_limit": 2048}
        candidate["labels"].update(
            vocabulary=["Z", "Y"],
            definitions={"Z": "invented Z", "Y": "invented Y"},
            ontology_ids={"Z": "CL:0000099", "Y": "CL:0000098"},
            counts={"Z": 500, "Y": 500})
        candidate["artifact"] = {"kind": "expression_matrix",
                                 "shape": [1000, 90]}
        report = self.run_pair(reference, candidate, "checkpoint_to_cohort")
        self.assertEqual(gate(report, "label_compatibility")["result"],
                         "FAIL")

    def test_prevalence_shift_and_granularity_mapping(self):
        reference, candidate = self.cohort()
        for manifest in (reference, candidate):
            resize(manifest, 100)
            manifest["batch"]["batch_by_group"] = {
                "b1": {"g1": 25, "g2": 25}, "b2": {"g1": 25, "g2": 25}}
            manifest["batch"]["batch_by_label"] = {
                "b1": {"A": 25, "B": 25}, "b2": {"A": 25, "B": 25}}
            manifest["batch"]["batch_by_donor"] = {
                "b1": {"d1": 17, "d2": 17, "d3": 16},
                "b2": {"d3": 1, "d4": 17, "d5": 16, "d6": 16}}
        reference["labels"]["counts"] = {"A": 99, "B": 1}
        candidate["labels"]["counts"] = {"A": 50, "B": 50}
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "label_compatibility")["result"],
                         "UNKNOWN")
        # Parent and child annotation with a recorded mapping is a
        # bounded granularity claim. The mapping edge does not
        # preserve ontology identifier or definition, so the gate
        # caps at UNKNOWN rather than passing the bound silently.
        reference, candidate = self.cohort()
        candidate["labels"].update(
            vocabulary=["CD4 T cell", "B"],
            definitions={"CD4 T cell": "fixture CD4 T cell",
                         "B": "fixture B"},
            ontology_ids={"CD4 T cell": "CL:0000624", "B": "CL:0000002"},
            counts={"CD4 T cell": 500, "B": 500},
            label_mapping={"CD4 T cell": "A", "B": "B"})
        candidate["batch"]["batch_by_label"] = {
            "b3": {"CD4 T cell": 250, "B": 250},
            "b4": {"CD4 T cell": 250, "B": 250}}
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "label_compatibility")["result"],
                         "UNKNOWN")

    # Defect 7. Inconsistent truncation and stability measurements.

    def test_truncation_inconsistent_measurements(self):
        reference, candidate = self.cohort()
        candidate["truncation"].update(
            count_mass_lost_fraction=0.99,
            marker_genes_lost_fraction=0.99)
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")
        reference, candidate = self.cohort()
        candidate["truncation"].update(
            sequence_limit=1, measurement_basis="no_truncation_possible")
        candidate["genes"]["ids"] = ["ENSG1", "ENSG2"]
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")
        reference, candidate = self.cohort()
        candidate["truncation"].update(
            truncated_cells=12, label_flip_cells=12,
            measurement_basis="upper_bound_pre_vocabulary")
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "truncation")["result"], "FAIL")

    def test_stability_inconsistent_measurements(self):
        reference, candidate = self.cohort()
        candidate["stability"] = {
            "exact_equal": False, "maximum_absolute_difference": 0.001,
            "tolerance": 0.01, "tolerance_basis": "fixture basis",
            "prespecified_max_tolerance": 0.01,
            "label_flip_cells": 3, "any_replicate_flip_rate": 0.001,
            "replicates": 2, "perturbation": "gene_dropout_resampling",
            "prespecified_max_flip_rate": 0.01,
            "flip_counts_by_label": {"A": 2, "B": 1}}
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "stability")["result"], "FAIL")
        for perturbation in ("banana", "gene_dropout_resampling"):
            reference, candidate = self.cohort()
            candidate["stability"]["perturbation"] = perturbation
            report = self.run_pair(reference, candidate)
            self.assertEqual(gate(report, "stability")["result"], "UNKNOWN",
                             perturbation)

    # Defect 8. Context and preprocessing.

    def test_context_difference_and_taxon_alias(self):
        reference, candidate = self.cohort()
        candidate["dataset"].update(tissue="lung tumour",
                                    assay="snRNA-seq", chemistry="5prime")
        report = self.run_pair(reference, candidate)
        manifest_gate = gate(report, "manifest_completeness")
        self.assertEqual(manifest_gate["result"], "UNKNOWN")
        self.assertTrue(any("measured" in finding
                            for finding in manifest_gate["findings"]))
        reference, candidate = self.cohort()
        candidate["dataset"]["organism"] = "Homo sapiens"
        report = self.run_pair(reference, candidate)
        self.assertEqual(gate(report, "manifest_completeness")["result"],
                         "PASS")
        self.assertEqual(report["overall_disposition"], "PASS")

    def test_preprocessing_parameters_differ_under_checkpoint_fails(self):
        reference, candidate = self.cohort()
        for section in ("cells", "labels", "batch", "stability",
                        "pretraining_overlap", "artifact"):
            reference.pop(section)
        reference["dataset"] = {"organism": "human",
                                "taxon_id": "NCBITaxon:9606",
                                "genome_build": "GRCh38"}
        reference["truncation"] = {"sequence_limit": 2048}
        candidate["preprocessing"]["steps"] = [
            "normalise to 100", "square root", "all genes",
            "regress cell cycle"]
        candidate["preprocessing"]["parameters"] = {
            "target_sum": 100, "transform": "square_root"}
        candidate["artifact"] = {"kind": "expression_matrix",
                                 "shape": [1000, 90]}
        report = self.run_pair(reference, candidate, "checkpoint_to_cohort")
        self.assertEqual(gate(report, "checkpoint")["result"], "FAIL")

    # Defect 9. The builder can emit a PASSable manifest pair.

    def test_builder_emits_manifest_pair_with_marker_denominator_gap(self):
        record_text = json.dumps({
            "builder": "builder fixture", "cell_count": 1000,
            "donor_count": 10, "label_count": 2,
            "genes": {"gene_count": 100}}) + "\n"
        pretraining_text = json.dumps({
            "kind": "pretraining_overlap",
            "subject_id": "builder-fixture",
            "measured": {"accession_ids": ["FIXTURE-ACC-1"],
                         "overlap_level": "none",
                         "checkpoint_sha256": "a" * 64}}) + "\n"
        (self.base / "build-record.json").write_text(record_text)
        (self.base / "pretraining-evidence.json").write_text(pretraining_text)

        def provenance(ref, text):
            return {
                "schema_version": "1.0", "ref": ref,
                "sha256": hashlib.sha256(text.encode()).hexdigest(),
                "created_at": "2020-01-01T00:00:00Z",
                "source_identity": "builder fixture",
                "software_name": "fixture", "software_version": "1",
                "dataset_id": "builder-fixture",
                "checkpoint_id": "fixture-model",
                "digest_origin": "supplied_by_source",
                "evidence_id": ref,
                "kind": ("pretraining_overlap"
                         if "pretraining" in ref else "build_record"),
                "subject_id": "builder-fixture",
            }

        def write_csv(name, cell_prefix, donor_prefix):
            path = self.base / name
            with path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(
                    ["cell_id", "donor_id", "cell_type", "batch",
                     "split", "n_genes"]
                    + [f"ENSG{i}" for i in range(1, 101)])
                for index in range(1000):
                    writer.writerow([
                        f"{cell_prefix}{index}",
                        f"{donor_prefix}{index // 100 + 1}",
                        "A" if index % 2 == 0 else "B",
                        "batch" if (index // 250) % 2 == 0 else "batch2",
                        "train" if index < 500 else "test",
                        2000] + [1] * 100)
            return path

        def options(accession, donor_prefix):
            return BuilderOptions(
                donor_column="donor_id", label_column="cell_type",
                batch_column="batch", partition_column="split",
                genes_per_cell_column="n_genes",
                artifact_kind="expression_matrix",
                hash_key=b"builder-fixture-key",
                dataset_id=f"dataset-{accession}", dataset_version="1",
                organism="human", dataset_provenance="builder fixture",
                assay="scRNA-seq", chemistry="3prime", tissue="blood",
                accession=accession, taxon_id="NCBITaxon:9606",
                genome_build="GRCh38",
                input_scale="raw_counts",
                preprocessing_steps=("fixture raw counts",),
                preprocessing_parameters={"normalisation": "none",
                                          "feature_selection": "all_genes"},
                model_id="fixture-model", model_version="1",
                model_architecture="fixture",
                checkpoint_sha256="a" * 64,
                training_vocabulary="fixture-v1",
                model_input_dimension=2,
                model_label_vocabulary=("A", "B"),
                gene_vocabulary_version="fixture-v1",
                label_mapping_version="fixture-v1",
                evidence_ref="build-record.json",
                evidence_records=(
                    provenance("build-record.json", record_text),
                    provenance(str(self.base / "pretraining-evidence.json"),
                               pretraining_text)),
                evidence_sidecar={
                    "fit_scope": {name: "train_only" for name in (
                        "preprocessing", "feature_selection", "integration",
                        "clustering", "labels", "head", "calibration",
                        "thresholds")},
                    "median_genes_per_cell_basis":
                        "transcriptome_detected_genes",
                    "dataset_release_date": "2019-06-01",
                    "marker_universe_size": 90,
                    "expressed_universe_size": 100,
                    "panel_provenance": "fixture panel record",
                    "panel_selection_scope": "frozen_external",
                    "marker_coverage_fraction": 0.95,
                    "expressed_coverage_fraction": 0.95,
                    "min_candidate_coverage_fraction": 0.9,
                    "min_reference_coverage_fraction": 0.8,
                    "min_marker_coverage_fraction": 0.8,
                    "min_expressed_coverage_fraction": 0.8,
                    "unmatched_policy": "drop unmatched genes and record count",
                    "ontology_ids": {"A": "CL:0000001", "B": "CL:0000002"},
                    "annotation_provenance": "marker_gating",
                    "excluded_labels": [],
                    "unlisted_labels": [],
                    "rejection": {
                        "supported": True, "method": "threshold",
                        "threshold": 0.5, "coverage_fraction": 0.95,
                        "coverage_numerator": 950,
                        "coverage_denominator": 1000,
                        "accepted_error_rate": 9 / 950,
                        "accepted_error_numerator": 9,
                        "accepted_error_denominator": 950,
                        "accepted_error_counts_by_label": {"A": 5, "B": 4},
                        "accepted_counts_by_label": {"A": 475, "B": 475},
                        "accepted_error_counts_by_donor": {
                            f"{donor_prefix}1": 5, f"{donor_prefix}2": 4},
                        "accepted_counts_by_donor": {
                            f"{donor_prefix}{i}": 95
                            for i in range(1, 11)},
                        "accepted_error_counts_by_batch": {
                            "batch": 5, "batch2": 4},
                        "accepted_counts_by_batch": {
                            "batch": 475, "batch2": 475},
                        "prespecified_max_error_rate": 0.05,
                        "prespecified_min_coverage_fraction": 0.9},
                    "truncation_record": {
                        "sequence_limit": 2048,
                        "rule": "top expressed genes by rank",
                        "truncated_cells": 0, "total_cells": 1000,
                        "label_flip_cells": 0, "excess_genes_median": 0,
                        "excess_genes_p95": 0, "total_counts": 2000000,
                        "measurement_basis":
                            "measured_after_vocabulary_mapping",
                        "prespecified_max_truncated_fraction": 0.05,
                        "prespecified_max_label_flip_fraction": 0.01,
                        "count_mass_lost_fraction": 0.0,
                        "count_mass_lost_numerator": 0,
                        "count_mass_lost_denominator": 2000000,
                        "prespecified_max_count_mass_lost_fraction": 0.05,
                        "marker_genes_lost_fraction": 0.0,
                        "marker_genes_lost_numerator": 0,
                        "marker_genes_lost_denominator": 90,
                        "prespecified_max_marker_genes_lost_fraction": 0.05},
                    "pretraining_record": {
                        "status": "evidence_no_overlap",
                        "corpus_name": "fixture corpus",
                        "corpus_version": "1",
                        "corpus_release_id": "fixture-corpus-2019.1",
                        "corpus_release_date": "2019-01-01",
                        "accessions_checked": [accession],
                        "cutoff_date": "2020-01-01",
                        "checked_by": "fixture checker",
                        "method": "accession list comparison",
                        "overlap_level": "none",
                        "donor_comparison": {
                            "candidate_donors_checked": 10,
                            "corpus_donors_checked": 1000,
                            "overlapping_donors": 0}},
                    "stability_record": {
                        "exact_equal": True,
                        "maximum_absolute_difference": 0.0,
                        "label_flip_cells": 0, "replicates": 2,
                        "perturbation": "cell_order_permutation",
                        "perturbation_magnitude": 0.0,
                        "prespecified_max_flip_rate": 0.01},
                },
                pretraining_evidence=self.base / "pretraining-evidence.json",
            )

        # Label definitions come from a file, as in real use.
        definitions = self.base / "definitions.json"
        definitions.write_text(
            '{"A": "fixture A", "B": "fixture B"}')
        reference_options = options("FIXTURE-ACC-1", "rd")
        reference_options.label_definitions = definitions
        candidate_options = options("FIXTURE-ACC-2", "cd")
        candidate_options.label_definitions = definitions
        # Gene mapping with every gene mapped records no unresolved
        # mappings, instead of leaving the field unknown.
        mapping = self.base / "mapping.csv"
        mapping.write_text(
            "source_id,target_id\n" + "".join(
                f"ENSG{i},ENSG{i}\n" for i in range(1, 101)))
        reference_options.gene_mapping = mapping
        candidate_options.gene_mapping = mapping

        reference, _ = build_manifest(
            write_csv("reference.csv", "r", "rd"), reference_options)
        candidate, _ = build_manifest(
            write_csv("candidate.csv", "c", "cd"), candidate_options)
        self.assertEqual(reference["labels"]["counts"], {"A": 500, "B": 500})
        self.assertIn("batch_by_label", reference["batch"])
        self.assertIn("batch_by_donor", reference["batch"])
        self.assertEqual(
            reference["cells"]["donor_identity_namespace"],
            candidate["cells"]["donor_identity_namespace"])
        report = self.run_pair(reference, candidate)
        # The builder has no option to record marker or expressed
        # coverage numerators and denominators, so the gene gate
        # caps at UNKNOWN. Every other gate passes on builder output.
        self.assertEqual(
            {item["gate"]: item["result"] for item in report["gates"]
             if item["result"] != "PASS"},
            {"gene_vocabulary": "UNKNOWN"})
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertEqual(validate_report(report), [])


if __name__ == "__main__":
    unittest.main()


class ContractVocabularyConsistencyTests(unittest.TestCase):
    def test_builtin_contracts_do_not_contradict_themselves(self):
        from cellboundary.checkpoint_registry import CHECKPOINTS
        for name, contract in CHECKPOINTS.items():
            version = contract.get("vocabulary_version")
            if version:
                self.assertEqual(
                    contract.get("training_vocabulary"), version, name)
