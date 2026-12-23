import unittest, numpy as np, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.pilot import pilot_indices
# Synthetic arrays are used only for software unit tests, never as biological evidence.
class TestPilotIndices(unittest.TestCase):
    def test_caps_each_donor_label_group_deterministically(self):
        y = np.array([0, 0, 0, 1, 1]); donors = np.array(["a", "a", "a", "a", "b"])
        idx = pilot_indices(y, donors, cap=2, seed=7)
        self.assertEqual(idx.dtype, np.int64)
        self.assertEqual(len(idx), 4)
        np.testing.assert_array_equal(idx, pilot_indices(y, donors, cap=2, seed=7))
    def test_rejects_bad_cap_and_mismatched_inputs(self):
        y = np.array([0, 1]); donors = np.array(["a", "a"])
        for bad_cap in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                pilot_indices(y, donors, cap=bad_cap, seed=7)
        with self.assertRaises(ValueError):
            pilot_indices(y, donors[:1], cap=1, seed=7)
        with self.assertRaises(ValueError):
            pilot_indices(np.array([]), np.array([]), cap=1, seed=7)
if __name__ == "__main__":
    unittest.main()
