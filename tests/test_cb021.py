import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "run_cb021", ROOT / "scripts" / "run_cb021_aida_reliability.py")
cb021 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cb021)


class TestCB021Primitives(unittest.TestCase):
    def test_conformal_quantile_corrected_rank(self):
        scores = np.arange(1, 101, dtype=float) / 100.0
        # n=100, alpha=0.10: k=ceil(101*0.9)=91, 91st smallest = 0.91.
        # np.quantile higher at k/n would give 0.92, one rank conservative.
        self.assertAlmostEqual(cb021.conformal_quantile(scores, 0.10), 0.91)
        self.assertAlmostEqual(cb021.conformal_quantile(scores, 0.05), 0.96)

    def test_conformal_quantile_infinite_when_k_above_n(self):
        self.assertEqual(cb021.conformal_quantile(np.array([0.1, 0.2]), 0.05),
                         float("inf"))

    def test_temperature_scale_identity_and_flattening(self):
        proba = np.array([[0.9, 0.1], [0.6, 0.4]])
        np.testing.assert_allclose(cb021.temperature_scale(proba, 1.0), proba, atol=1e-12)
        hot = cb021.temperature_scale(proba, 4.0)
        self.assertTrue(np.all(hot.max(1) < proba.max(1)))
        self.assertTrue(np.allclose(hot.sum(1), 1.0))
        self.assertTrue(np.array_equal(hot.argmax(1), proba.argmax(1)))

    def test_fit_temperature_recovers_overconfidence_direction(self):
        rng = np.random.default_rng(0)
        y = rng.integers(0, 2, 2000)
        p_true = np.where(y == 1, 0.75, 0.25)
        # Observed labels agree with the stated probability only 75 percent
        # of the time in expectation after flipping; use stated 0.99 instead.
        proba = np.column_stack([1 - np.where(y == 1, 0.99, 0.01),
                                 np.where(y == 1, 0.99, 0.01)])
        flip = rng.random(2000) < 0.25
        y_obs = np.where(flip, 1 - y, y)
        self.assertGreater(cb021.fit_temperature(proba, y_obs), 1.0)
        self.assertTrue(np.all((p_true > 0) & (p_true < 1)))

    def test_selective_ceil_retention_and_stable_ties(self):
        correct = np.array([True, False, True, False, True])
        score = np.array([0.9, 0.9, 0.8, 0.7, 0.6])
        rows = cb021.selective_rows(correct, score, [0.5])
        self.assertEqual(rows[0]["retained"], 3)  # ceil(0.5 * 5)
        self.assertAlmostEqual(rows[0]["selective_accuracy"], 2 / 3)

    def test_geometry_block_purity(self):
        rng = np.random.default_rng(1)
        emb = np.vstack([rng.normal(5, 0.01, (20, 4)), rng.normal(-5, 0.01, (20, 4))])
        y = np.array([0] * 20 + [1] * 20)
        pred = y.copy()
        feats = cb021.geometry_block(emb, y, pred, np.array([0, 39]),
                                     np.arange(40), 2, k=5)
        # Reference includes the test rows here only as a unit fixture;
        # production callers exclude the cell donor.
        self.assertTrue(np.all(feats[:, 0] == 1.0))
        self.assertTrue(np.all(np.isfinite(feats)))


if __name__ == "__main__":
    unittest.main()
