import tempfile
import unittest
from pathlib import Path

import numpy as np

from cellboundary.validation_checks import (
    EvidenceLevel,
    GateVerdict,
    check_experiment_artifacts,
    classify_exclusion,
    classify_overlap,
    embedding_parity,
    release_decision,
    tensor_loading_accounting,
)


class ValidationGateTests(unittest.TestCase):
    def test_overlap_classification_is_conservative(self):
        base = {
            "direct_manifest_match": False,
            "source_present_before_access": False,
            "matches_published_filters": False,
            "broad_similarity_only": False,
        }
        self.assertEqual(classify_overlap(base), EvidenceLevel.UNKNOWN)
        self.assertEqual(
            classify_overlap({**base, "broad_similarity_only": True}),
            EvidenceLevel.WEAK,
        )
        self.assertEqual(
            classify_overlap(
                {
                    **base,
                    "source_present_before_access": True,
                    "matches_published_filters": True,
                }
            ),
            EvidenceLevel.PROBABLE,
        )
        self.assertEqual(
            classify_overlap({**base, "direct_manifest_match": True}),
            EvidenceLevel.CONFIRMED,
        )

    def test_embedding_parity_identical_rows(self):
        values = np.array([[3.0, 4.0], [1.0, 0.0]])
        result = embedding_parity(values, values.copy())
        self.assertEqual(result["rows"], 2)
        self.assertAlmostEqual(result["median_cosine"], 1.0)
        self.assertAlmostEqual(result["maximum_absolute_difference"], 0.0)

    def test_embedding_parity_rejects_bad_inputs(self):
        with self.assertRaises(ValueError):
            embedding_parity(np.zeros((1, 2)), np.ones((1, 2)))
        with self.assertRaises(ValueError):
            embedding_parity(np.ones((2, 2)), np.ones((1, 2)))

    def test_artifact_gate_reports_missing_files(self):
        with tempfile.TemporaryDirectory() as folder:
            Path(folder, "metrics.json").write_text("{}")
            result = check_experiment_artifacts(folder)
            self.assertEqual(result.verdict, GateVerdict.FAIL)
            self.assertIn("analysis_report.md", result.missing)

    def test_probable_exclusion_is_separate_from_inclusion(self):
        result = classify_exclusion(
            {
                "complete_manifest_no_match": False,
                "published_filter_excludes": True,
                "absent_from_source_portal": True,
                "broad_similarity_only": False,
            }
        )
        self.assertEqual(result, EvidenceLevel.PROBABLE)

    def test_parity_reports_magnitude_difference(self):
        result = embedding_parity(np.array([[1.0, 0.0]]), np.array([[2.0, 0.0]]))
        self.assertAlmostEqual(result["median_cosine"], 1.0)
        self.assertAlmostEqual(result["maximum_raw_absolute_difference"], 1.0)
        self.assertAlmostEqual(result["maximum_norm_ratio"], 2.0)

    def test_empty_artifact_does_not_pass_presence_gate(self):
        with tempfile.TemporaryDirectory() as folder:
            Path(folder, "metrics.json").write_text("")
            result = check_experiment_artifacts(folder)
            self.assertIn("metrics.json", result.missing)

    def test_overlap_rejects_missing_and_non_boolean_evidence(self):
        with self.assertRaises(ValueError):
            classify_overlap({"direct_manifest_match": False})
        with self.assertRaises(TypeError):
            classify_overlap(
                {
                    "direct_manifest_match": "no",
                    "source_present_before_access": False,
                    "matches_published_filters": False,
                    "broad_similarity_only": False,
                }
            )

    def test_parity_rejects_non_finite_and_empty_embeddings(self):
        with self.assertRaises(ValueError):
            embedding_parity(np.array([[np.nan, 1.0]]), np.ones((1, 2)))
        with self.assertRaises(ValueError):
            embedding_parity(np.empty((0, 2)), np.empty((0, 2)))

    def test_tensor_loading_accounting_scope_is_explicit(self):
        result = tensor_loading_accounting(["a", "b"], ["a", "c"])
        self.assertFalse(result["complete"])
        self.assertEqual(result["missing"], ["b"])
        self.assertEqual(result["unexpected"], ["c"])
        self.assertIn("not numerical parity", result["scope"])

    def test_revision_precedence_over_limitations(self):
        result = release_decision(
            {
                "data": GateVerdict.PASS_WITH_LIMITATIONS,
                "audit": GateVerdict.REQUIRES_REVISION,
            },
            ["data", "audit"],
        )
        self.assertEqual(result, GateVerdict.REQUIRES_REVISION)

    def test_release_decision_is_conservative(self):
        self.assertEqual(
            release_decision({"data": GateVerdict.PASS}, ["data", "audit"]),
            GateVerdict.REQUIRES_REVISION,
        )
        self.assertEqual(
            release_decision(
                {
                    "data": GateVerdict.PASS_WITH_LIMITATIONS,
                    "audit": GateVerdict.PASS,
                },
                ["data", "audit"],
            ),
            GateVerdict.PASS_WITH_LIMITATIONS,
        )
        self.assertEqual(
            release_decision(
                {"data": GateVerdict.FAIL, "audit": GateVerdict.PASS},
                ["data", "audit"],
            ),
            GateVerdict.FAIL,
        )


    def test_tensor_accounting_rejects_vacuous_and_duplicate_names(self):
        with self.assertRaises(ValueError):
            tensor_loading_accounting([], [])
        with self.assertRaises(ValueError):
            tensor_loading_accounting(["a", "a"], ["a"])
        with self.assertRaises(ValueError):
            tensor_loading_accounting(["a"], ["a", "a"])
        with self.assertRaises(ValueError):
            tensor_loading_accounting(["a", " "], ["a"])
        with self.assertRaises(TypeError):
            tensor_loading_accounting("ab", ["a", "b"])

    def test_release_decision_rejects_invalid_verdicts(self):
        with self.assertRaises(TypeError):
            release_decision({"data": "BOGUS"}, ["data"])
        with self.assertRaises(TypeError):
            release_decision({"data": "FAIL"}, ["data"])
        with self.assertRaises(TypeError):
            release_decision({"d": GateVerdict.PASS}, "d")
        with self.assertRaises(ValueError):
            release_decision({"data": GateVerdict.PASS}, ["data", "data"])

    def test_embedding_parity_rejects_complex_and_bool(self):
        with self.assertRaises(ValueError):
            embedding_parity(np.array([[1 + 5j, 0]]), np.array([[1.0, 0.0]]))
        with self.assertRaises(ValueError):
            embedding_parity(np.array([[True, False]]), np.array([[1.0, 0.0]]))


if __name__ == "__main__":
    unittest.main()
