import importlib.util, unittest
from pathlib import Path
import numpy as np
from scipy import sparse

_spec = importlib.util.spec_from_file_location(
    "run_cb006", Path(__file__).resolve().parents[1] / "scripts" / "run_cb006.py")
cb006 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(cb006)

# Synthetic arrays only for software unit tests, never biological evidence.
class TestIsgScore(unittest.TestCase):
    def test_hand_computed(self):
        # Totals 4 and 8; ISG15 shares 1/4 and 1/2 of 10000, MX1 absent.
        X = sparse.csr_matrix(np.array([[1., 3.], [4., 4.]]))
        score, found = cb006.isg_score(X, ["ISG15", "OTHER"])
        self.assertEqual(found, ["ISG15"])
        np.testing.assert_allclose(score, np.log1p([2500., 5000.]))
    def test_mean_over_found_genes_only(self):
        X = sparse.csr_matrix(np.array([[1., 3., 4.]]))
        score, found = cb006.isg_score(X, ["ISG15", "MX1", "OTHER"])
        self.assertEqual(found, ["ISG15", "MX1"])
        expected = np.mean(np.log1p([1 / 8 * 10000, 3 / 8 * 10000]))
        self.assertAlmostEqual(score[0], expected)
    def test_duplicate_symbol_columns_summed_not_last_wins(self):
        # Two Ensembl columns named ISG15: counts 3 + 1 of total 8.
        # Last-column-wins used to score only the second column.
        X = sparse.csr_matrix(np.array([[3., 1., 4.]]))
        score, found = cb006.isg_score(X, ["ISG15", "ISG15", "OTHER"])
        self.assertEqual(found, ["ISG15"])
        self.assertAlmostEqual(score[0], np.log1p(4 / 8 * 10000))
        # Column order must not change the score.
        X2 = sparse.csr_matrix(np.array([[1., 4., 3.]]))
        score2, _ = cb006.isg_score(X2, ["ISG15", "OTHER", "ISG15"])
        self.assertAlmostEqual(score[0], score2[0])
    def test_no_isg_gene_present_raises(self):
        with self.assertRaises(ValueError):
            cb006.isg_score(sparse.csr_matrix(np.array([[1., 2.]])), ["X", "Y"])
    def test_zero_count_row_scores_zero(self):
        X = sparse.csr_matrix(np.array([[0., 0.], [2., 2.]]))
        score, _ = cb006.isg_score(X, ["ISG15", "OTHER"])
        self.assertEqual(score[0], 0.0)
        self.assertAlmostEqual(score[1], np.log1p(5000.))
    def test_rejects_mismatch_negative_and_duplicate_request(self):
        with self.assertRaises(ValueError):
            cb006.isg_score(sparse.csr_matrix(np.ones((1, 3))), ["ISG15"])
        with self.assertRaises(ValueError):
            cb006.isg_score(sparse.csr_matrix(np.array([[-1., 2.]])),
                            ["ISG15", "OTHER"])
        with self.assertRaises(ValueError):
            cb006.isg_score(sparse.csr_matrix(np.ones((1, 1))), ["ISG15"],
                            genes=["ISG15", "ISG15"])

class TestShiftSummary(unittest.TestCase):
    def test_hand_computed(self):
        summary = cb006.shift_summary({
            ("d1", "a"): np.array([1., 0.]), ("d1", "b"): np.array([1., 0.]),
            ("d2", "a"): np.array([0., 1.]), ("d2", "b"): np.array([0., 1.])})
        np.testing.assert_allclose(summary["global_shift"], [0.5, 0.5])
        np.testing.assert_allclose(summary["global_dir"],
                                   np.array([1., 1.]) / np.sqrt(2))
        for value in summary["cosine_to_global"].values():
            self.assertAlmostEqual(value, 1 / np.sqrt(2))
        self.assertEqual(len(summary["donor_pairwise_cosines"]), 1)
        self.assertAlmostEqual(summary["donor_pairwise_cosines"][0], 0.0)
    def test_zero_stratum_cosine_is_zero_not_nan(self):
        summary = cb006.shift_summary({
            ("d1", "a"): np.array([0., 0.]), ("d2", "a"): np.array([2., 0.])})
        self.assertEqual(summary["cosine_to_global"][("d1", "a")], 0.0)
        self.assertEqual(summary["donor_pairwise_cosines"], [0.0])
        self.assertTrue(np.all(np.isfinite(summary["global_dir"])))
    def test_cancelling_shifts_raise(self):
        with self.assertRaises(ValueError):
            cb006.shift_summary({("d1", "a"): np.array([1., 0.]),
                                 ("d2", "a"): np.array([-1., 0.])})
    def test_rejects_empty_single_donor_and_bad_dims(self):
        with self.assertRaises(ValueError):
            cb006.shift_summary({})
        with self.assertRaises(ValueError):
            cb006.shift_summary({("d1", "a"): np.array([1., 0.])})
        with self.assertRaises(ValueError):
            cb006.shift_summary({("d1", "a"): np.array([1., 0.]),
                                 ("d2", "a"): np.array([1., 0., 0.])})
        with self.assertRaises(ValueError):
            cb006.shift_summary({("d1", "a"): np.array([np.nan, 0.]),
                                 ("d2", "a"): np.array([1., 0.])})
    def test_cosine_zero_and_opposite(self):
        self.assertEqual(cb006.cosine([0., 0.], [1., 0.]), 0.0)
        self.assertAlmostEqual(cb006.cosine([1., 0.], [-1., 0.]), -1.0)

if __name__ == "__main__":
    unittest.main()
