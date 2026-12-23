import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellboundary.benchmark import estimate_seconds, pilot_max_cells, storage_bytes


class BenchmarkTests(unittest.TestCase):
    def test_pilot_max_cells(self):
        self.assertEqual(pilot_max_cells(20, 8, 20), 3200)

    def test_estimate_seconds(self):
        self.assertAlmostEqual(estimate_seconds(100, 2.0, 0.25), 250.0)

    def test_storage_bytes(self):
        self.assertEqual(storage_bytes(10, 512), 20480)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            pilot_max_cells(0, 8, 20)
        with self.assertRaises(ValueError):
            estimate_seconds(10, 0)
        with self.assertRaises(ValueError):
            storage_bytes(10, -1)


if __name__ == "__main__":
    unittest.main()
