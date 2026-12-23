import unittest

import numpy as np
import pandas as pd
from scipy import sparse

from cellboundary.aida import (
    lodo_probabilities,
    paired_donor_bootstrap,
    sample_cells,
    select_donors,
)


class AidaDesignTests(unittest.TestCase):
    def test_donor_selection_stratifies_country_and_is_deterministic(self):
        rows = []
        for country in ("A", "B"):
            for i in range(15):
                rows.append(
                    {
                        "donor_id": f"{country}{i:02d}",
                        "country": country,
                        "population_group": "P1" if i % 2 else "P2",
                        "potential_cells": 160,
                        "labels_present": 8,
                    }
                )
        first, record = select_donors(pd.DataFrame(rows), n_donors=20)
        second, _ = select_donors(pd.DataFrame(rows), n_donors=20)
        self.assertEqual(first, second)
        self.assertEqual(len(set(first)), 20)
        self.assertEqual(record["allocation_by_country"]["A"]["allocated"], 10)
        self.assertEqual(record["allocation_by_country"]["B"]["allocated"], 10)

    def test_sampling_cap_and_source_order(self):
        rows = []
        source = 1000
        for donor in ("D2", "D1"):
            for label in ("B", "A"):
                for _ in range(30):
                    rows.append(
                        {"source_row": source, "donor_id": donor, "broad_label": label}
                    )
                    source -= 1
        selected, record = sample_cells(pd.DataFrame(rows), cap=20)
        self.assertEqual(len(selected), 80)
        self.assertTrue(selected["source_row"].is_monotonic_increasing)
        self.assertEqual(record["maximum_cells"], 80)
        self.assertTrue(
            (selected.groupby(["donor_id", "broad_label"]).size() == 20).all()
        )

    def test_paired_bootstrap_materiality(self):
        y = np.array([0, 1] * 100)
        donors = np.repeat([f"D{i}" for i in range(20)], 10)
        first = np.eye(2)[y]
        second = np.full((200, 2), 0.5)
        result = paired_donor_bootstrap(y, first, second, donors, n_boot=100)
        self.assertEqual(result["decision"], "material_advantage")
        self.assertGreater(result["donor_bootstrap_95ci_diff"][0], 0)

    def test_rejects_corrupt_design_inputs(self):
        rows = [
            {
                "donor_id": f"D{i}",
                "country": "A",
                "population_group": "P",
                "potential_cells": 200,
                "labels_present": 9,
            }
            for i in range(5)
        ]
        with self.assertRaises(ValueError):
            select_donors(pd.DataFrame(rows), n_donors=0)
        with self.assertRaises(ValueError):
            select_donors(
                pd.DataFrame(rows), n_donors=2, country_allocation={"A": 2.9}
            )
        duplicate = pd.DataFrame(rows + [rows[0]])
        with self.assertRaises(ValueError):
            select_donors(duplicate, n_donors=2)
        meta = pd.DataFrame(
            {"source_row": [1, 2], "donor_id": ["D1", None], "broad_label": ["A", "A"]}
        )
        with self.assertRaises(ValueError):
            sample_cells(meta, cap=20)
        with self.assertRaises(ValueError):
            sample_cells(meta.dropna(), cap=0)

    def test_paired_bootstrap_rejects_invalid_probabilities_and_labels(self):
        donors = np.array(["D1", "D2"])
        with self.assertRaises(ValueError):
            paired_donor_bootstrap(
                np.array([0, 1]),
                np.array([[np.nan, 0.0], [0.0, 1.0]]),
                np.eye(2),
                donors,
                n_boot=10,
            )
        with self.assertRaises(ValueError):
            paired_donor_bootstrap(
                np.array([0, 5]), np.eye(2), np.eye(2), donors, n_boot=10
            )
        with self.assertRaises(ValueError):
            paired_donor_bootstrap(
                np.array([0, 1]), np.eye(2), np.eye(2), donors, n_boot=0
            )

    def test_lodo_probabilities_no_donor_leakage_shape(self):
        rng = np.random.default_rng(1)
        donors = np.repeat(["D1", "D2", "D3"], 20)
        y = np.tile(np.arange(2), 30)
        emb = rng.normal(size=(60, 4)) + y[:, None]
        counts = sparse.csr_matrix(rng.poisson(2, size=(60, 30)).astype(float))
        probabilities, folds = lodo_probabilities(
            {"scgpt": emb}, counts, y, donors, 2
        )
        self.assertEqual(set(probabilities), {"scgpt", "logistic"})
        for proba in probabilities.values():
            np.testing.assert_allclose(proba.sum(1), 1, atol=1e-6)
        for donor, fold in folds.items():
            self.assertNotIn(donor, fold["train_donors"])


if __name__ == "__main__":
    unittest.main()
