import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellboundary.wilk import _categorical, _decode_categorical


class FakeH5:
    def __init__(self, data):
        self.data = data

    def __getitem__(self, key):
        return self.data[key]


class WilkCategoricalTests(unittest.TestCase):
    def test_valid_codes_and_missing(self):
        h = FakeH5({
            "obs/x/categories": np.array([b"A", b"B"]),
            "obs/x/codes": np.array([0, 1, -1]),
        })
        self.assertEqual(_categorical(h, "x").tolist(), ["A", "B", "NA"])

    def test_code_below_missing_sentinel_rejected(self):
        # Previously -2 silently became "NA".
        with self.assertRaises(ValueError):
            _decode_categorical(["A", "B"], np.array([0, -2]), "obs/x")

    def test_code_past_last_category_rejected(self):
        with self.assertRaises(ValueError):
            _decode_categorical(["A", "B"], np.array([2]), "obs/x")

    def test_missing_code_rejected_when_not_allowed(self):
        # Gene feature names previously wrapped -1 to the last category.
        with self.assertRaises(ValueError):
            _decode_categorical(["G1", "G2"], np.array([-1]),
                                 "var/feature_name", allow_missing=False)

    def test_float_and_2d_codes_rejected(self):
        with self.assertRaises(ValueError):
            _decode_categorical(["A"], np.array([0.0]), "obs/x")
        with self.assertRaises(ValueError):
            _decode_categorical(["A"], np.array([[0]]), "obs/x")

    def test_duplicate_categories_rejected(self):
        with self.assertRaises(ValueError):
            _decode_categorical(["A", "A"], np.array([0]), "obs/x")


if __name__ == "__main__":
    unittest.main()
