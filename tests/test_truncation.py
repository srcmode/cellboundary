import unittest

try:
    import numpy as np

    from cellboundary.truncation import (
        select_expression_stratified,
        select_random,
        select_top_expression,
    )
    MISSING = None
except ImportError as error:
    np = None
    select_expression_stratified = select_random = None
    select_top_expression = None
    MISSING = error.name


@unittest.skipIf(MISSING, f"NumPy not installed: {MISSING}")
class TruncationSelectionTests(unittest.TestCase):
    def test_top_expression_uses_vocab_id_tie_break(self):
        chosen = select_top_expression(
            np.array([2.0, 2.0, 1.0]), np.array([9, 3, 1]), limit=2
        )
        self.assertEqual(chosen.tolist(), [0, 1])

    def test_random_selection_is_seeded_and_unique(self):
        a = select_random(20, 5, np.random.default_rng(7))
        b = select_random(20, 5, np.random.default_rng(7))
        self.assertTrue(np.array_equal(a, b))
        self.assertEqual(len(np.unique(a)), 5)

    def test_stratified_selection_covers_bins_and_limit(self):
        normalized = np.arange(100, dtype=float)
        binned = np.repeat(np.arange(1, 11), 10)
        gene_ids = np.arange(100)
        chosen = select_expression_stratified(normalized, binned, gene_ids, limit=25)
        self.assertEqual(len(chosen), 25)
        self.assertEqual(len(np.unique(chosen)), 25)
        self.assertEqual(set(binned[chosen]), set(range(1, 11)))

    def test_selectors_reject_invalid_limits_and_inputs(self):
        normalized = np.array([3.0, 2.0, 1.0])
        gene_ids = np.array([1, 2, 3])
        for bad_limit in (-1, 0, True, 2.5):
            with self.assertRaises(ValueError):
                select_top_expression(normalized, gene_ids, limit=bad_limit)
            with self.assertRaises(ValueError):
                select_random(3, bad_limit, np.random.default_rng(1))
        with self.assertRaises(ValueError):
            select_top_expression(np.array([np.nan, 2.0, 1.0]), gene_ids, limit=2)
        with self.assertRaises(ValueError):
            select_top_expression(normalized, np.array([7, 7, 7]), limit=2)
        with self.assertRaises(ValueError):
            select_top_expression(normalized, np.array([1, 2]), limit=2)
        with self.assertRaises(ValueError):
            select_random(0, 1, np.random.default_rng(1))
        with self.assertRaises(ValueError):
            select_expression_stratified(
                normalized, np.array([1.5, 2.0, 3.0]), gene_ids, limit=2
            )
        with self.assertRaises(ValueError):
            select_expression_stratified(
                np.arange(10, dtype=float),
                np.arange(10),
                np.arange(10),
                limit=5,
            )


if __name__ == "__main__":
    unittest.main()
