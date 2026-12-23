import importlib.util, unittest
from pathlib import Path
import numpy as np

_spec = importlib.util.spec_from_file_location(
    "run_cb005", Path(__file__).resolve().parents[1] / "scripts" / "run_cb005.py")
cb005 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(cb005)

# Synthetic arrays only for software unit tests, never biological evidence.
class TestDesign(unittest.TestCase):
    def test_intercept_and_drop_first_level(self):
        D = cb005.design([np.array(["b", "a", "b", "c"])])
        self.assertEqual(D.tolist(), [[1., 1., 0.], [1., 0., 0.],
                                      [1., 1., 0.], [1., 0., 1.]])
    def test_two_factors_and_single_level(self):
        D = cb005.design([np.array(["a", "b"]), np.array(["x", "x"])])
        self.assertEqual(D.tolist(), [[1., 0.], [1., 1.]])
    def test_list_input_accepted(self):
        self.assertEqual(cb005.design([["a", "b"]]).tolist(), [[1., 0.], [1., 1.]])
    def test_rejects_empty_and_mismatched(self):
        for bad in ([], [np.array([])], [np.array(["a"]), np.array(["a", "b"])],
                    [np.array([["a", "b"]])]):
            with self.assertRaises(ValueError):
                cb005.design(bad)

class TestSsExplained(unittest.TestCase):
    def test_hand_computed(self):
        # Group means 1 and 11, grand mean 6: total SS 104, explained 100.
        E = np.array([[0.], [2.], [10.], [12.]])
        ss, total = cb005.ss_explained(E, cb005.design([np.array(list("aabb"))]))
        self.assertAlmostEqual(total, 104.0); self.assertAlmostEqual(ss, 100.0)
    def test_intercept_only_explains_nothing(self):
        E = np.array([[0., 1.], [2., 3.], [10., 5.]])
        ss, total = cb005.ss_explained(E, np.ones((3, 1)))
        self.assertAlmostEqual(ss, 0.0); self.assertGreater(total, 0)
    def test_multivariate_trace(self):
        # Second column is exactly the group indicator scaled: SS adds.
        E = np.array([[0., 0.], [2., 0.], [10., 4.], [12., 4.]])
        ss, total = cb005.ss_explained(E, cb005.design([np.array(list("aabb"))]))
        self.assertAlmostEqual(total, 120.0); self.assertAlmostEqual(ss, 116.0)
    def test_rejects_bad_shapes_and_nonfinite(self):
        E = np.ones((3, 2))
        for bad_E, bad_D in ((np.ones(3), np.ones((3, 1))),
                             (E, np.ones((2, 1))),
                             (np.array([[np.nan, 1.]] * 3), np.ones((3, 1))),
                             (E, np.full((3, 1), np.inf))):
            with self.assertRaises(ValueError):
                cb005.ss_explained(bad_E, bad_D)

class TestVarianceDecomposition(unittest.TestCase):
    def test_hand_computed_orthogonal_effects(self):
        # Label effect 10, cohort effect 2, donor nested identical to cohort.
        E = np.array([[0.], [2.], [10.], [12.]])
        out = cb005.variance_decomposition(
            E, np.array(list("aabb")), np.array(list("xyxy")),
            np.array(["x:1", "y:1", "x:1", "y:1"]))
        self.assertAlmostEqual(out["total_ss"], 104.0)
        self.assertAlmostEqual(out["marginal_label"], 100 / 104)
        self.assertAlmostEqual(out["marginal_cohort"], 4 / 104)
        self.assertAlmostEqual(out["marginal_donor_within_cohort"], 4 / 104)
        seq = out["sequential_label_cohort_donor"]
        self.assertAlmostEqual(seq["label"], 100 / 104)
        self.assertAlmostEqual(seq["cohort"], 4 / 104)
        self.assertAlmostEqual(seq["donor_within_cohort"], 0.0)
        self.assertAlmostEqual(out["residual_after_all"], 0.0)
        self.assertAlmostEqual(out["unique_label"], 100 / 104)
        # Donor dummies span cohort, so each is redundant given the other.
        self.assertAlmostEqual(out["unique_cohort"], 0.0)
        self.assertAlmostEqual(out["unique_donor_within_cohort"], 0.0)
    def test_shares_sum_and_bounds(self):
        rng = np.random.default_rng(0)
        E = rng.normal(size=(24, 3))
        label = np.array(["a", "b"] * 12)
        cohort = np.array(["x"] * 12 + ["y"] * 12)
        donor = np.array([f"{c}:{i % 3}" for i, c in enumerate(cohort)])
        out = cb005.variance_decomposition(E, label, cohort, donor)
        seq = out["sequential_label_cohort_donor"]
        self.assertAlmostEqual(sum(seq.values()) + out["residual_after_all"], 1.0)
        for key, value in out.items():
            if isinstance(value, float) and key != "total_ss":
                self.assertGreaterEqual(value, 0.0); self.assertLessEqual(value, 1.0)
    def test_zero_total_ss_raises_not_divides_by_zero(self):
        with self.assertRaises(ValueError):
            cb005.variance_decomposition(
                np.ones((4, 2)), np.array(list("aabb")),
                np.array(list("xyxy")), np.array(list("abcd")))
    def test_mismatched_factor_length_rejected(self):
        with self.assertRaises(ValueError):
            cb005.variance_decomposition(
                np.ones((4, 2)) + np.arange(8).reshape(4, 2),
                np.array(list("aab")), np.array(list("xyxy")),
                np.array(list("abcd")))

class TestHeadFitPredict(unittest.TestCase):
    def setUp(self):
        self.embeddings_tr = np.array([[0.], [0.1], [10.], [10.1]])
        self.y_tr = np.array(["a", "a", "b", "b"])
    def test_missing_class_gets_zero_column(self):
        p = cb005.head_fit_predict(self.embeddings_tr, self.y_tr,
                                   np.array([[0.], [10.]]), ["a", "b", "c"])
        self.assertEqual(p.shape, (2, 3))
        self.assertEqual(p[:, 2].tolist(), [0.0, 0.0])
        np.testing.assert_allclose(p.sum(1), 1.0)
        self.assertGreater(p[0, 0], p[0, 1]); self.assertGreater(p[1, 1], p[1, 0])
    def test_class_order_respected_when_unsorted(self):
        p = cb005.head_fit_predict(self.embeddings_tr, self.y_tr,
                                   np.array([[0.], [10.]]), ["b", "a"])
        self.assertGreater(p[0, 1], p[0, 0]); self.assertGreater(p[1, 0], p[1, 1])
    def test_unknown_training_label_rejected_not_relabelled(self):
        # searchsorted used to train "b" rows as class "c" silently.
        with self.assertRaises(ValueError):
            cb005.head_fit_predict(self.embeddings_tr, np.array(["a", "b", "c", "c"]),
                                   np.array([[0.]]), ["a", "c"])
    def test_single_training_class_rejected(self):
        with self.assertRaises(ValueError):
            cb005.head_fit_predict(self.embeddings_tr, np.array(["a"] * 4),
                                   np.array([[0.]]), ["a", "b"])
    def test_rejects_bad_shapes_and_nonfinite(self):
        with self.assertRaises(ValueError):
            cb005.head_fit_predict(self.embeddings_tr, self.y_tr[:3],
                                   np.array([[0.]]), ["a", "b"])
        with self.assertRaises(ValueError):
            cb005.head_fit_predict(self.embeddings_tr, self.y_tr,
                                   np.array([[0., 1.]]), ["a", "b"])
        with self.assertRaises(ValueError):
            cb005.head_fit_predict(np.array([[np.inf]] * 4), self.y_tr,
                                   np.array([[0.]]), ["a", "b"])
        with self.assertRaises(ValueError):
            cb005.head_fit_predict(self.embeddings_tr, self.y_tr,
                                   np.array([[0.]]), ["a", "a"])

if __name__ == "__main__":
    unittest.main()
