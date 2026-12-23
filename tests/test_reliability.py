import unittest

import numpy as np

from cellboundary.reliability import (
    assess_manifest,
    compare_manifests,
    embedding_repeatability,
    probability_stability,
)


class ReliabilityTests(unittest.TestCase):
    def test_manifest_missing_fields_block_pass(self):
        result = assess_manifest({"dataset_id": "x"})
        self.assertEqual(result["verdict"], "REQUIRES_REVISION")
        self.assertIn("checkpoint_sha256", result["missing_fields"])

    def test_manifest_difference_is_not_directly_comparable(self):
        left = {"model_id": "a", "embedding_dimension": 512}
        right = {"model_id": "b", "embedding_dimension": 256}
        result = compare_manifests(left, right)
        self.assertEqual(result["verdict"], "NOT_DIRECTLY_COMPARABLE")
        self.assertIn("embedding_dimension", result["differences"])

    def test_probability_stability_counts_flips(self):
        reference = np.array([[0.9, 0.1], [0.4, 0.6]])
        replicate = np.array([[0.8, 0.2], [0.7, 0.3]])
        result = probability_stability(reference, [replicate])
        self.assertEqual(result["cells_flipping_in_any_replicate"], 1)
        self.assertEqual(result["replicates"][0]["label_flip_rate"], 0.5)

    def test_probability_stability_rejects_bad_rows(self):
        with self.assertRaises(ValueError):
            probability_stability(
                np.array([[0.9, 0.9]]), [np.array([[0.5, 0.5]])]
            )

    def test_embedding_repeatability_exact(self):
        values = np.array([[1.0, 0.0], [0.0, 2.0]])
        result = embedding_repeatability(values, values.copy())
        self.assertTrue(result["exact_equal"])
        self.assertEqual(result["minimum_cosine"], 1.0)


if __name__ == "__main__":
    unittest.main()
