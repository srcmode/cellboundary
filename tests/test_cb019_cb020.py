import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cb019 = load("run_cb019", "scripts/run_cb019_cb007_corrected_marker_deletion.py")
cb020 = load("run_cb020", "scripts/run_cb020_cb009_corrected_conformal.py")


class TestCb019Helpers(unittest.TestCase):
    def test_historical_first_column_tokens_omits_duplicates(self):
        markers = {"g": ["A", "B"]}
        gene_ids = ["ENSG1", "ENSG2", "ENSG3"]
        gene_names = ["A", "A", "B"]
        token = {"ENSG1": 10, "ENSG2": 11, "ENSG3": 12}
        hist = cb019.historical_first_column_tokens(
            markers, gene_ids, gene_names, token, {})
        self.assertEqual(hist["g"], {10, 12})
        corrected, found = cb019.cb007.marker_token_map(
            markers, gene_ids, gene_names, token, {})
        self.assertEqual(corrected["g"], {10, 11, 12})
        self.assertEqual(found["g"], ["A", "B"])

    def test_diff(self):
        d = cb019.diff(0.9, 0.8)
        self.assertAlmostEqual(d["difference_corrected_minus_historical"], 0.1)
        self.assertAlmostEqual(d["abs_difference"], 0.1)


class TestCb020AuditQuantile(unittest.TestCase):
    def test_matches_fixed_conformal_quantile(self):
        rng = np.random.default_rng(7)
        for n in (9, 19, 20, 99, 100, 2567):
            scores = rng.random(n)
            self.assertEqual(
                cb020.audit_order_statistic(scores, 0.1),
                cb020.cb009.conformal_quantile(scores, 0.1))

    def test_exact_rank_not_one_more_conservative(self):
        scores = np.arange(1.0, 20.0)  # n=19, k=ceil(20*0.9)=18
        self.assertEqual(cb020.audit_order_statistic(scores, 0.1), 18.0)

    def test_inf_when_k_exceeds_n(self):
        self.assertEqual(
            cb020.audit_order_statistic(np.arange(9.0), 0.01), np.inf)


if __name__ == "__main__":
    unittest.main()
