import sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from run_cb017_leave_cohort_out import (AIDA_MAP, CLASSES7, EXCLUDED,
                                       donor_bootstrap_accuracy,
                                       paired_bootstrap_diff)
# Synthetic arrays only for software unit tests, never biological evidence.
class TestCB017Harmonization(unittest.TestCase):
    def test_seven_shared_classes_and_aida_map(self):
        self.assertEqual(len(CLASSES7), 7)
        self.assertEqual(set(AIDA_MAP.values()), set(CLASSES7))
        self.assertNotIn("Platelet", CLASSES7)
        self.assertEqual(set(EXCLUDED), {"kang", "wilk", "aida"})
    def test_donor_bootstrap_bounds(self):
        correct = np.array([True, True, False, True, False, False])
        donors = np.array(["a", "a", "a", "b", "b", "b"])
        ci = donor_bootstrap_accuracy(correct, donors, seed=1, n_boot=200)
        self.assertGreaterEqual(ci[0], 0.0); self.assertLessEqual(ci[1], 1.0)
        self.assertLessEqual(ci[0], ci[1])
    def test_paired_diff_identical_is_zero(self):
        correct = np.array([True, False, True, True])
        donors = np.array(["a", "a", "b", "b"])
        ci = paired_bootstrap_diff(correct, correct, donors, seed=1, n_boot=100)
        self.assertEqual(ci, [0.0, 0.0])
if __name__ == "__main__":
    unittest.main()
