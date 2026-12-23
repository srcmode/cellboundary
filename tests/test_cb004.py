import unittest, sys
from pathlib import Path
import numpy as np
from scipy import sparse
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.geneformer import collapse_columns, tokenize_cells, pad_batch, mean_pool, MAX_LEN
# Synthetic arrays only for software unit tests, never biological evidence.
class TestCB004(unittest.TestCase):
    def test_collapse_sums_duplicates_and_drops_oov(self):
        X = sparse.csr_matrix(np.array([[1., 2., 3., 4.]]))
        Xc, kept, stats = collapse_columns(X, ["A", "A2", "B", "ZZZ"],
                                           {"A": 5, "B": 9}, {"A2": "A"})
        self.assertEqual(kept, ["A", "B"])
        self.assertEqual(Xc.toarray().tolist(), [[3.0, 3.0]])
        self.assertEqual(stats["collapsed_duplicate_columns"], 1)
    def test_rank_value_order_uses_median_scaling(self):
        # Gene A raw higher but median much larger, so B ranks first.
        X = sparse.csr_matrix(np.array([[100., 10.]]))
        seqs, stats = tokenize_cells(X, np.array([110.]), ["A", "B"],
                                     {"A": 5, "B": 9}, {"A": 100.0, "B": 1.0})
        self.assertEqual(seqs[0].tolist(), [9, 5])
    def test_truncation_and_empty(self):
        X = sparse.csr_matrix(np.array([[1., 1., 1.], [0., 0., 0.]]))
        seqs, stats = tokenize_cells(X, np.array([3., 0.]), ["A", "B", "C"],
                                     {"A": 1, "B": 2, "C": 3},
                                     {"A": 1., "B": 1., "C": 1.}, max_len=2)
        self.assertEqual(len(seqs[0]), 2); self.assertEqual(len(seqs[1]), 0)
        self.assertEqual(stats["truncated_cells"], 1); self.assertEqual(stats["empty_cells"], 1)
        self.assertEqual(MAX_LEN, 2048)
    def test_pad_and_mean_pool(self):
        ids, mask = pad_batch([np.array([3, 4]), np.array([5])])
        self.assertEqual(ids.tolist(), [[3, 4], [5, 0]])
        h = np.array([[[1., 3.], [3., 5.]], [[2., 2.], [9., 9.]]])
        self.assertEqual(mean_pool(h, mask).tolist(), [[2., 4.], [2., 2.]])
    def test_rejects_inputs_that_would_silently_corrupt_ranking(self):
        X = sparse.csr_matrix(np.array([[1., 2.]]))
        tok = {"A": 5, "B": 9}
        for med in ({"A": 0., "B": 1.}, {"A": -1., "B": 1.}, {"A": float("nan"), "B": 1.}):
            with self.assertRaises(ValueError):
                tokenize_cells(X, np.array([3.]), ["A", "B"], tok, med)
        with self.assertRaises(ValueError):
            tokenize_cells(X, np.array([3., 3.]), ["A", "B"], tok, {"A": 1., "B": 1.})
        with self.assertRaises(ValueError):
            tokenize_cells(X, np.array([3.]), ["A", "A"], tok, {"A": 1.})
        with self.assertRaises(ValueError):
            tokenize_cells(X, np.array([3.]), ["A", "B"], tok, {"A": 1., "B": 1.}, max_len=0)
        with self.assertRaises(ValueError):
            collapse_columns(X, ["A"], tok, {})
        with self.assertRaises(ValueError):
            collapse_columns(sparse.csr_matrix(np.array([[1., -2.]])), ["A", "B"], tok, {})
    def test_rejects_bad_pad_and_pool_inputs(self):
        with self.assertRaises(ValueError):
            pad_batch([])
        with self.assertRaises(ValueError):
            pad_batch([np.array([[1, 2]])])
        with self.assertRaises(ValueError):
            mean_pool(np.zeros((1, 2, 3)), np.array([[1, 2]]))
        with self.assertRaises(ValueError):
            mean_pool(np.zeros((1, 2, 3)), np.array([[1]]))
if __name__ == "__main__":
    unittest.main()
