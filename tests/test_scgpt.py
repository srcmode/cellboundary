"""scGPT encoder tests.

These need the optional foundation stack (torch, numpy, scipy),
which the core package and the current CI job do not install.
Without it the whole module skips cleanly instead of failing
collection. A skip here means the encoder path was not tested in
this environment, nothing more.
"""

import unittest

try:
    import numpy as np
    import torch
    from scipy import sparse

    from cellboundary.scgpt import (
        FlashStyleAttention, bin_expression, collapse_to_vocab)
    MISSING = None
except ImportError as error:
    np = torch = sparse = None
    FlashStyleAttention = bin_expression = collapse_to_vocab = None
    MISSING = error.name


@unittest.skipIf(MISSING, f"optional foundation stack not installed: {MISSING}")
class ScGPTTests(unittest.TestCase):
    def test_binning_is_deterministic_with_seed(self):
        values = np.array([0.1, 0.1, 0.2, 0.5, 1.0, 2.0])
        first = bin_expression(values, 51, np.random.default_rng(7))
        second = bin_expression(values, 51, np.random.default_rng(7))
        np.testing.assert_array_equal(first, second)
        self.assertGreaterEqual(first.min(), 1)
        self.assertLessEqual(first.max(), 50)

    def test_duplicate_symbols_are_summed(self):
        X = sparse.csr_matrix(np.array([[1, 2, 3, 4]], dtype=float))
        collapsed, symbols, info = collapse_to_vocab(
            X, ["CD3D", "CD3D", "MS4A1", "UNKNOWN"], {"CD3D": 2, "MS4A1": 1}
        )
        self.assertEqual(symbols, ["MS4A1", "CD3D"])
        np.testing.assert_array_equal(collapsed.toarray(), np.array([[3, 3]], dtype=float))
        self.assertEqual(info["duplicate_symbol_columns_collapsed"], 1)

    def test_binning_rejects_values_that_would_bin_silently(self):
        rng = np.random.default_rng(1)
        for values in (
            np.array([0.1, np.nan, 1.0]),
            np.array([0.1, np.inf, 1.0]),
            np.array([-5.0, 0.1, 1.0]),
            np.array([[0.1, 1.0]]),
        ):
            with self.assertRaises(ValueError):
                bin_expression(values, 51, rng)
        for n_bins in (0, 1, True, 51.0):
            with self.assertRaises(ValueError):
                bin_expression(np.array([0.1, 1.0]), n_bins, rng)

    def test_collapse_rejects_corrupt_counts_and_vocab(self):
        vocab = {"CD3D": 2, "MS4A1": 1}
        with self.assertRaises(ValueError):
            collapse_to_vocab(
                sparse.csr_matrix(np.array([[-1.0, 2.0]])), ["CD3D", "MS4A1"], vocab
            )
        with self.assertRaises(ValueError):
            collapse_to_vocab(
                sparse.csr_matrix(np.array([[np.nan, 2.0]])), ["CD3D", "MS4A1"], vocab
            )
        with self.assertRaises(ValueError):
            collapse_to_vocab(
                sparse.csr_matrix(np.ones((1, 2))),
                ["CD3D", "MS4A1"],
                {"CD3D": 1, "MS4A1": 1},
            )
        with self.assertRaises(ValueError):
            collapse_to_vocab(sparse.csr_matrix(np.ones((1, 3))), ["CD3D"], vocab)

    def test_attention_rejects_indivisible_heads(self):
        for d_model, nhead in ((10, 3), (16, 0), (0, 4), (16, True)):
            with self.assertRaises(ValueError):
                FlashStyleAttention(d_model, nhead)

    def test_attention_padding_mask_is_finite(self):
        attention = FlashStyleAttention(16, 4)
        x = torch.randn(2, 5, 16)
        mask = torch.tensor(
            [[False, False, False, True, True], [False, False, True, True, True]]
        )
        output = attention(x, key_padding_mask=mask)
        self.assertTrue(torch.isfinite(output).all())


if __name__ == "__main__":
    unittest.main()

@unittest.skipIf(MISSING, f"optional foundation stack not installed: {MISSING}")
class ScGPTCheckpointTests(unittest.TestCase):
    def test_global_row_indices_preserve_seeded_embedding(self):
        from cellboundary.scgpt import ScGPTEncoder, embed_collapsed_counts

        vocab = {"<pad>": 0, "<cls>": 1, "CD3D": 2, "MS4A1": 3, "LYZ": 4}
        config = {
            "embsize": 16,
            "dropout": 0.0,
            "nheads": 4,
            "d_hid": 16,
            "nlayers": 1,
            "pad_token": "<pad>",
            "pad_value": -2,
            "n_bins": 51,
        }
        torch.manual_seed(3)
        model = ScGPTEncoder(config, vocab).eval()
        X = sparse.csr_matrix(
            np.array([[5, 1, 2], [1, 8, 3], [4, 4, 9]], dtype=float)
        )
        symbols = ["CD3D", "MS4A1", "LYZ"]
        full, _, detected, retained = embed_collapsed_counts(
            X, symbols, model, vocab, config, batch_size=2, max_length=3,
            seed=11, row_indices=np.array([10, 11, 12]),
        )
        chunk, _, chunk_detected, chunk_retained = embed_collapsed_counts(
            X[1:], symbols, model, vocab, config, batch_size=2, max_length=3,
            seed=11, row_indices=np.array([11, 12]),
        )
        np.testing.assert_allclose(full[1:], chunk, rtol=0, atol=1e-6)
        np.testing.assert_array_equal(detected[1:], chunk_detected)
        np.testing.assert_array_equal(retained[1:], chunk_retained)
        with self.assertRaises(ValueError):
            embed_collapsed_counts(
                X, symbols, model, vocab, config, row_indices=np.array([1, 1, 2])
            )
