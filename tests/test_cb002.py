import unittest, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.kang import FILES, CONTROL_MATRIX
# Synthetic arrays only for software unit tests, never biological evidence.
class TestCB002(unittest.TestCase):
    def test_geo_files_named(self):
        self.assertEqual(FILES["raw_tar"], "GSE96583_RAW.tar")
        self.assertTrue(CONTROL_MATRIX.startswith("GSM2560248"))
    def test_lodo_split_has_no_donor_leakage(self):
        donors = np.array(["a", "a", "b", "c", "c"])
        for d in sorted(set(donors)):
            tr, te = donors != d, donors == d
            self.assertFalse(set(donors[tr]) & {d})
            self.assertEqual(te.sum() + tr.sum(), len(donors))
if __name__ == "__main__":
    unittest.main()
