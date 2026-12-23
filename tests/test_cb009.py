import importlib.util, unittest
from pathlib import Path
import numpy as np
from scipy import sparse

_spec = importlib.util.spec_from_file_location(
    "run_cb009", Path(__file__).resolve().parents[1] / "scripts" / "run_cb009.py")
cb009 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(cb009)

# Synthetic arrays only for software unit tests, never biological evidence.
class TestConformalQuantile(unittest.TestCase):
    def test_hand_computed_order_statistic(self):
        # n=19, alpha=0.1: k=ceil(20*0.9)=18, so 18th smallest.
        # np.quantile(method="higher") at level 18/19 returned 19 (max).
        self.assertEqual(cb009.conformal_quantile(np.arange(1., 20.), 0.1), 18.0)
        self.assertEqual(cb009.conformal_quantile(np.arange(19., 0., -1.), 0.1), 18.0)
    def test_alpha_levels(self):
        scores = np.array([0.1, 0.4, 0.9])
        self.assertEqual(cb009.conformal_quantile(scores, 0.5), 0.4)   # k=2
        self.assertEqual(cb009.conformal_quantile(scores, 0.9), 0.1)   # k=1
        self.assertEqual(cb009.conformal_quantile(scores, 0.25), 0.9)  # k=3
    def test_alpha_too_small_for_n_gives_inf(self):
        # k=ceil(10*0.99)=10 > n=9: no finite 99% quantile exists.
        self.assertEqual(cb009.conformal_quantile(np.arange(9.), 0.01), np.inf)
    def test_rejects_bad_alpha_and_scores(self):
        for alpha in (0.0, 1.0, -0.1, 1.5, float("nan"), True):
            with self.assertRaises(ValueError):
                cb009.conformal_quantile(np.array([0.1, 0.2]), alpha)
        for scores in ([], [[0.1, 0.2]], [0.1, np.nan], [np.inf]):
            with self.assertRaises(ValueError):
                cb009.conformal_quantile(scores, 0.1)

class TestTemperature(unittest.TestCase):
    def test_identity_at_t1_and_direction(self):
        p = np.array([[0.9, 0.1], [0.6, 0.4]])
        np.testing.assert_allclose(cb009.temperature_scale(p, 1.0), p, atol=1e-12)
        hot = cb009.temperature_scale(p, 10.0)
        cold = cb009.temperature_scale(p, 0.1)
        self.assertLess(hot[0, 0], p[0, 0]); self.assertGreater(cold[0, 0], p[0, 0])
        np.testing.assert_allclose(hot.sum(1), 1.0)
    def test_rejects_bad_temperature_and_proba(self):
        p = np.array([[0.9, 0.1]])
        for T in (0.0, -1.0, float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                cb009.temperature_scale(p, T)
        for bad in (np.array([[0., 0.]]), np.array([[1.1, -0.1]]),
                    np.array([[np.nan, 0.5]]), np.empty((0, 2))):
            with self.assertRaises(ValueError):
                cb009.temperature_scale(bad, 1.0)
    def test_fit_temperature_recovers_direction(self):
        # Overconfident wrong-ish probabilities need T > 1.
        p = np.array([[0.99, 0.01]] * 8 + [[0.99, 0.01]] * 2)
        y = np.array([0] * 8 + [1] * 2)
        self.assertGreater(cb009.fit_temperature(p, y), 1.0)
        # Underconfident correct probabilities need T < 1.
        p2 = np.array([[0.6, 0.4]] * 20); y2 = np.zeros(20, dtype=int)
        self.assertLess(cb009.fit_temperature(p2, y2), 1.0)
    def test_fit_temperature_rejects_bad_labels(self):
        p = np.array([[0.9, 0.1], [0.8, 0.2]])
        # y=-1 used to wrap to the last class silently.
        for y in (np.array([-1, 0]), np.array([0, 2]), np.array([0]),
                  np.array([0.5, 1.0])):
            with self.assertRaises(ValueError):
                cb009.fit_temperature(p, y)

class TestNestedDonorSplits(unittest.TestCase):
    def setUp(self):
        self.donors = np.array(["d1", "d1", "d2", "d3", "d3", "d3", "d4"])
        self.splits = cb009.nested_donor_splits(self.donors)
    def test_outer_donor_never_in_calibration(self):
        self.assertEqual([s[0] for s in self.splits], ["d1", "d2", "d3", "d4"])
        for outer, te, tr, inner in self.splits:
            self.assertTrue(np.all(self.donors[te] == outer))
            self.assertTrue(np.all(self.donors[tr] != outer))
            val_all = np.concatenate([ite for _, _, ite in inner])
            self.assertEqual(sorted(val_all.tolist()), sorted(tr.tolist()))
            for held, itr, ite in inner:
                self.assertNotEqual(held, outer)
                self.assertTrue(np.all(self.donors[ite] == held))
                self.assertTrue(np.all(self.donors[itr] != held))
                self.assertTrue(np.all(self.donors[itr] != outer))
                self.assertFalse(set(itr.tolist()) & set(ite.tolist()))
    def test_rejects_too_few_donors(self):
        with self.assertRaises(ValueError):
            cb009.nested_donor_splits(np.array(["d1", "d2", "d2"]))

class TestFitPredict(unittest.TestCase):
    def setUp(self):
        self.d = {"y": np.array(["a", "a", "b", "b", "a", "b"]),
                  "emb": np.array([[0.], [0.1], [10.], [10.1], [0.2], [9.9]]),
                  "Xlog": sparse.csr_matrix(
                      np.array([[2., 0.], [2., 0.], [0., 2.], [0., 2.],
                                [2., 0.], [0., 2.]]))}
        self.tr = np.array([0, 1, 2, 3]); self.te = np.array([4, 5])
    def test_missing_class_zero_column_both_methods(self):
        for method in ("geneformer", "logistic"):
            p = cb009.fit_predict(method, self.d, self.tr, self.te,
                                  ["a", "b", "c"])
            self.assertEqual(p.shape, (2, 3))
            self.assertEqual(p[:, 2].tolist(), [0.0, 0.0])
            np.testing.assert_allclose(p.sum(1), 1.0)
            self.assertGreater(p[0, 0], p[0, 1])
            self.assertGreater(p[1, 1], p[1, 0])
    def test_unknown_method_rejected_not_logistic_fallback(self):
        with self.assertRaises(ValueError):
            cb009.fit_predict("geneformr", self.d, self.tr, self.te, ["a", "b"])
    def test_unknown_label_and_overlap_rejected(self):
        d = dict(self.d, y=np.array(["a", "a", "b", "b", "a", "z"]))
        with self.assertRaises(ValueError):
            cb009.fit_predict("geneformer", d, self.tr, self.te, ["a", "b"])
        with self.assertRaises(ValueError):
            cb009.fit_predict("geneformer", self.d, self.tr,
                              np.array([3, 4]), ["a", "b"])
        with self.assertRaises(ValueError):
            cb009.fit_predict("geneformer", self.d, self.tr,
                              np.array([4, 99]), ["a", "b"])

if __name__ == "__main__":
    unittest.main()
