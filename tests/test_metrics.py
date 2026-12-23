import unittest, numpy as np, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from cellboundary.metrics import classification_metrics, expected_calibration_error
# Synthetic arrays are used only for software unit tests, never as biological evidence.
class TestMetrics(unittest.TestCase):
    def test_perfect(self):
        p=np.array([[.9,.1],[.2,.8]]); m=classification_metrics(np.array([0,1]),p)
        self.assertEqual(m["accuracy"],1.0); self.assertLess(m["ece"],0.2)
    def test_ece_bounds(self):
        e,_=expected_calibration_error(np.array([0,1]),np.array([[.5,.5],[.5,.5]]))
        self.assertGreaterEqual(e,0); self.assertLessEqual(e,1)
if __name__=="__main__": unittest.main()
class TestProbabilityValidation(unittest.TestCase):
    def test_zero_proba_rejected(self):
        with self.assertRaises(ValueError):
            classification_metrics(np.array([0,1]), np.zeros((2,2)))

class TestMetricInputValidation(unittest.TestCase):
    def test_ece_rejects_bad_bins(self):
        from cellboundary.metrics import expected_calibration_error as ece
        p=np.array([[.9,.1],[.2,.8]])
        for bad in (0,-3,2.5,True):
            with self.assertRaises(ValueError):
                ece(np.array([0,1]),p,bins=bad)
    def test_rejects_out_of_range_labels_and_mismatch(self):
        p=np.array([[.9,.1],[.2,.8]])
        for y in (np.array([0,2]),np.array([0,-1]),np.array([0]),np.array([0.5,1.0])):
            with self.assertRaises(ValueError):
                classification_metrics(y,p)
    def test_rejects_non_finite_and_out_of_range_probabilities(self):
        for p in (np.array([[np.nan,.1],[.2,.8]]),np.array([[1.2,-.2],[.2,.8]]),np.empty((0,2))):
            with self.assertRaises(ValueError):
                classification_metrics(np.array([0,1])[:len(p)],p)
    def test_brier_validates_too(self):
        from cellboundary.metrics import multiclass_brier
        with self.assertRaises(ValueError):
            multiclass_brier(np.array([0,5]),np.array([[.9,.1],[.2,.8]]))
        self.assertAlmostEqual(multiclass_brier(np.array([0,1]),np.array([[1.,0.],[0.,1.]])),0.0)
