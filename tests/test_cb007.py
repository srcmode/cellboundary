import importlib.util, unittest
from pathlib import Path
import numpy as np

_spec = importlib.util.spec_from_file_location(
    "run_cb007", Path(__file__).resolve().parents[1] / "scripts" / "run_cb007.py")
cb007 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(cb007)

# Synthetic arrays only for software unit tests, never biological evidence.
class TestMarkerTokenMap(unittest.TestCase):
    def test_duplicate_symbol_genes_all_mapped(self):
        # Regression: CD79A/HLA-DRA style duplicates. First-column-only
        # lookup left the second gene's token undeleted.
        markers = {"b_cell": ["CD79A", "MS4A1"], "t_cell": ["TRAC", "CD3D"]}
        gene_ids = ["ENSG1", "ENSG2", "ENSG3", "ENSG4"]
        gene_names = ["CD79A", "CD79A", "MS4A1", "CD3D"]
        token = {"ENSG1": 10, "ENSG2": 20, "ENSG3": 30, "ENSG4": 40}
        toks, found = cb007.marker_token_map(markers, gene_ids, gene_names, token, {})
        self.assertEqual(toks["b_cell"], {10, 20, 30})
        self.assertEqual(found["b_cell"], ["CD79A", "MS4A1"])
        self.assertEqual(toks["t_cell"], {40})
        self.assertEqual(found["t_cell"], ["CD3D"])  # TRAC absent from panel
    def test_mapping_dictionary_applied_and_oov_skipped(self):
        markers = {"g": ["A", "B"]}
        toks, found = cb007.marker_token_map(
            markers, ["ENSG1", "ENSG2"], ["A", "B"],
            {"ENSG9": 7}, {"ENSG1": "ENSG9", "ENSG2": "ENSG404"})
        self.assertEqual(toks["g"], {7}); self.assertEqual(found["g"], ["A"])
    def test_rejects_misaligned_and_duplicate_symbols(self):
        with self.assertRaises(ValueError):
            cb007.marker_token_map({"g": ["A"]}, ["ENSG1"], ["A", "B"], {}, {})
        with self.assertRaises(ValueError):
            cb007.marker_token_map({"g": ["A", "A"]}, ["ENSG1"], ["A"], {}, {})

class TestDeletion(unittest.TestCase):
    def test_delete_tokens_removes_all_occurrences(self):
        seqs = [np.array([1, 2, 3, 2]), np.array([], dtype=np.int64)]
        out = cb007.delete_tokens(seqs, {2})
        self.assertEqual(out[0].tolist(), [1, 3]); self.assertEqual(out[1].tolist(), [])
    def test_random_matched_deletes_exact_count_keeps_markers(self):
        rng = np.random.default_rng(0)
        seqs = [np.array([10, 1, 2, 3, 4, 5]), np.array([1, 2, 3])]
        out = cb007.random_matched_delete(seqs, {10}, rng)
        self.assertEqual(len(out[0]), 5)          # one matched deletion
        self.assertIn(10, out[0].tolist())        # marker itself kept
        self.assertEqual(out[1].tolist(), [1, 2, 3])  # no markers, unchanged
    def test_random_matched_counts_duplicate_tokens_by_position(self):
        # Marker token repeats twice, non-marker value repeats: exactly two
        # positions must go. Value-set deletion used to remove every copy
        # of a chosen token and miss the matched count.
        rng = np.random.default_rng(1)
        seq = np.array([10, 10, 7, 7, 7, 7])
        out = cb007.random_matched_delete([seq], {10}, rng)[0]
        self.assertEqual(len(out), 4)
        self.assertEqual(out.tolist().count(10), 2)
        self.assertEqual(out.tolist().count(7), 2)
    def test_random_matched_impossible_raises_not_silent_noop(self):
        rng = np.random.default_rng(0)
        with self.assertRaises(ValueError):
            cb007.random_matched_delete([np.array([10, 10, 1])], {10}, rng)
    def test_random_matched_deterministic_under_seed(self):
        seqs = [np.arange(20)]
        a = cb007.random_matched_delete(seqs, {1, 2, 3}, np.random.default_rng(42))
        b = cb007.random_matched_delete(seqs, {1, 2, 3}, np.random.default_rng(42))
        self.assertEqual(a[0].tolist(), b[0].tolist())
        self.assertEqual(len(a[0]), 17)

class TestSpecificityContrast(unittest.TestCase):
    def setUp(self):
        self.per_label = {
            "CD4 T cells": {"baseline_recall": 1.0, "recall": 0.6},
            "CD8 T cells": {"baseline_recall": 0.9, "recall": 0.7},
            "B cells": {"baseline_recall": 1.0, "recall": 0.9},
            "NK cells": {"baseline_recall": 0.8, "recall": 0.8}}
        self.classes = list(self.per_label)
    def test_hand_computed(self):
        out = cb007.specificity_contrast(
            self.per_label, self.classes, ["CD4 T cells", "CD8 T cells"])
        self.assertAlmostEqual(out["target_recall_drop"], 0.3)
        self.assertAlmostEqual(out["nontarget_recall_drop"], 0.05)
        self.assertAlmostEqual(out["specificity"], 0.25)
    def test_rejects_bad_targets_and_missing_class(self):
        for targets in ([], ["CD4 T cells", "CD4 T cells"], ["Platelets"],
                        self.classes):
            with self.assertRaises(ValueError):
                cb007.specificity_contrast(self.per_label, self.classes, targets)
        incomplete = dict(self.per_label); del incomplete["NK cells"]
        with self.assertRaises(ValueError):
            cb007.specificity_contrast(incomplete, self.classes, ["CD4 T cells"])

if __name__ == "__main__":
    unittest.main()
