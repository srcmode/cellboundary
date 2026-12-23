import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def pins(name):
    out = {}
    for line in (ROOT / name).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        matched = False
        for sep in ("==", ">="):
            if sep in line:
                pkg, ver = line.split(sep, 1)
                out[pkg.strip().lower()] = (sep, ver.strip())
                matched = True
                break
        if not matched:
            raise AssertionError(f"unpinned requirement line: {line}")
    return out


class RequirementsPreflightTest(unittest.TestCase):
    def test_minimal_set_exact(self):
        self.assertEqual(
            set(pins("requirements-preflight.txt")),
            {"numpy", "pandas", "python-dateutil", "six", "pytz", "tzdata"},
        )

    def test_shared_pins_match_full_requirements(self):
        full = pins("requirements.txt")
        for pkg in ("numpy", "pandas"):
            self.assertEqual(pins("requirements-preflight.txt")[pkg], full[pkg])

    def test_companion_versions(self):
        got = pins("requirements-preflight.txt")
        self.assertEqual(got["python-dateutil"], ("==", "2.8.2"))
        self.assertEqual(got["six"], ("==", "1.16.0"))
        self.assertEqual(got["pytz"], ("==", "2024.1"))
        self.assertEqual(got["tzdata"], (">=", "2022.1"))

    def test_no_heavy_packages(self):
        heavy = {"torch", "transformers", "scipy", "scikit-learn", "h5py", "matplotlib"}
        self.assertFalse(heavy & set(pins("requirements-preflight.txt")))


if __name__ == "__main__":
    unittest.main()
