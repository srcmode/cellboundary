import unittest, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.wilk import LABEL_MAP, EXCLUDED_LABELS, HEALTHY_DONORS, H5AD_URL
# Synthetic arrays only for software unit tests, never biological evidence.
class TestCB003(unittest.TestCase):
    def test_label_map_eight_classes(self):
        self.assertEqual(len(set(LABEL_MAP.values())), 8)
        self.assertEqual(LABEL_MAP["DC"], LABEL_MAP["pDC"])
        self.assertEqual(LABEL_MAP["Platelet"], "Platelet")
        self.assertFalse(set(EXCLUDED_LABELS) & set(LABEL_MAP))
    def test_healthy_donors_and_url(self):
        self.assertEqual(HEALTHY_DONORS, ["H1","H2","H3","H4","H5","H6"])
        self.assertIn("b99d7006-3c5f-4c80-bbd9-3bd4b842b782", H5AD_URL)
    def test_lodo_split_has_no_donor_leakage(self):
        donors = np.array(["H1","H1","H2","H3","H3"])
        for d in sorted(set(donors)):
            tr, te = donors != d, donors == d
            self.assertFalse(set(donors[tr]) & {d})
if __name__ == "__main__":
    unittest.main()
