import importlib.util, unittest
from pathlib import Path
import numpy as np

_spec = importlib.util.spec_from_file_location(
    "run_cb008", Path(__file__).resolve().parents[1] / "scripts" / "run_cb008.py")
cb008 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(cb008)

# Synthetic arrays only for software unit tests, never biological evidence.
# Layout: donor d1 has cell 0 (pred a, [1,0]) and an identical-embedding
# same-donor cell 1 labelled b. Donor d2 reference cells are a=[0,1],
# b=[2,0], b=[-1,0]. For cell 0 the same-donor twin must be excluded:
# neighbours (k=2) are b cos 1 and a cos 0; class centroids from d2 are
# a=[0,1], b=[0.5,0]; training centroid is [1/3,1/3].
EMB = np.array([[1., 0.], [1., 0.], [0., 1.], [2., 0.], [-1., 0.]])
Y = np.array(["a", "b", "a", "b", "b"])
PRED = np.array(["a", "b", "a", "b", "b"])
DONORS = np.array(["d1", "d1", "d2", "d2", "d2"])
CLASSES = ["a", "b"]

class TestGeometryFeatures(unittest.TestCase):
    def test_hand_computed_with_donor_exclusion(self):
        feats = cb008.geometry_features(EMB, Y, PRED, DONORS, CLASSES, k=2)
        purity, mean_cos, margin, own, norm, donor_cos = feats[0]
        self.assertAlmostEqual(purity, 0.5)
        self.assertAlmostEqual(mean_cos, 0.5)
        self.assertAlmostEqual(own, 0.0)          # cos to a-centroid [0,1]
        self.assertAlmostEqual(margin, 1.0)       # best other (b) cos 1 - own 0
        self.assertAlmostEqual(norm, 1.0)
        self.assertAlmostEqual(donor_cos, 1 / np.sqrt(2))
        self.assertTrue(np.all(np.isfinite(feats)))
    def test_true_label_not_used_for_test_cell(self):
        # Flipping cell 0's reference label changes other folds' reference
        # sets but cell 0's own features use pred + training donors only.
        emb = np.vstack([EMB, [[0., 1.]]])
        y = np.append(Y, "a"); pred = np.append(PRED, "a")
        donors = np.append(DONORS, "d1")
        y2 = y.copy(); y2[0] = "b"
        f1 = cb008.geometry_features(emb, y, pred, donors, CLASSES, k=2)
        f2 = cb008.geometry_features(emb, y2, pred, donors, CLASSES, k=2)
        np.testing.assert_allclose(f1[0], f2[0])
    def test_k_equal_to_reference_size(self):
        feats = cb008.geometry_features(EMB, Y, PRED, DONORS, CLASSES, k=2)
        # d2 cells have only the two d1 cells as reference; k=2 is exact.
        self.assertTrue(np.all(np.isfinite(feats)))
        emb3 = np.array([[1., 0.], [1., 0.], [0., 1.],
                         [0., 1.], [2., 0.], [-1., 0.]])
        y3 = np.array(["a", "b", "a", "a", "b", "b"])
        feats3 = cb008.geometry_features(
            emb3, y3, y3.copy(),
            np.array(["d1", "d1", "d1", "d2", "d2", "d2"]), CLASSES, k=3)
        self.assertAlmostEqual(feats3[0, 0], 1 / 3)   # a, b, b neighbours
        self.assertAlmostEqual(feats3[0, 1], 0.0)     # cos 1, 0, -1
    def test_k_out_of_range_rejected(self):
        for bad_k in (0, -1, 3, 2.5, True):
            with self.assertRaises(ValueError):
                cb008.geometry_features(EMB, Y, PRED, DONORS, CLASSES, k=bad_k)
    def test_zero_norm_embedding_rejected_not_nan(self):
        emb = EMB.copy(); emb[0] = 0.0
        with self.assertRaises(ValueError):
            cb008.geometry_features(emb, Y, PRED, DONORS, CLASSES, k=2)
    def test_absent_class_in_training_donors_rejected_not_nan(self):
        # Class c occurs only in d1, so holding d1 out leaves no c centroid.
        y = np.array(["a", "c", "a", "b", "b"])
        pred = np.array(["a", "c", "a", "b", "b"])
        with self.assertRaises(ValueError):
            cb008.geometry_features(EMB, y, pred, DONORS, ["a", "b", "c"], k=2)
    def test_zero_norm_centroid_rejected(self):
        # Training a-centroid for held-out d2 is mean([1,0],[-1,0]) = 0.
        emb = np.array([[1., 0.], [-1., 0.], [0., 1.],
                        [0., 1.], [1., 0.], [-1., 0.]])
        y = np.array(["a", "a", "b", "a", "b", "b"])
        donors = np.array(["d1", "d1", "d1", "d2", "d2", "d2"])
        with self.assertRaisesRegex(ValueError, "zero-norm"):
            cb008.geometry_features(emb, y, y.copy(), donors, CLASSES, k=2)
    def test_rejects_unknown_labels_and_mismatch(self):
        with self.assertRaises(ValueError):
            cb008.geometry_features(EMB, Y, np.array(["z"] * 5), DONORS,
                                    CLASSES, k=2)
        with self.assertRaises(ValueError):
            cb008.geometry_features(EMB, Y[:4], PRED, DONORS, CLASSES, k=2)
        with self.assertRaises(ValueError):
            cb008.geometry_features(EMB, Y, PRED, np.array(["d1"] * 5),
                                    CLASSES, k=2)
        with self.assertRaises(ValueError):
            cb008.geometry_features(np.array([[np.nan, 0.]] * 5), Y, PRED,
                                    DONORS, CLASSES, k=2)

if __name__ == "__main__":
    unittest.main()
