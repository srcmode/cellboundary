import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import numpy as np
except ImportError as error:
    raise unittest.SkipTest(
        f"optional scientific stack not installed: {error.name}")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.embedding import (
    EMBEDDING_WIDTH, embedding_cache_key, load_embeddingsedding_cache,
    load_model, save_embeddingsedding_cache)

# Synthetic arrays only for software unit tests, never biological evidence.


class TestEmbeddingCacheKey(unittest.TestCase):
    def setUp(self):
        self.seqs = [np.array([1, 2, 3]) for _ in range(150)]
        self.kept = [f"GENE{i}" for i in range(20)]
        self.shape = (150, 20)

    def test_identical_inputs_match(self):
        self.assertEqual(
            embedding_cache_key(self.seqs, self.kept, self.shape),
            embedding_cache_key(list(self.seqs), list(self.kept), self.shape),
        )

    def test_late_sequence_change_differs(self):
        changed = list(self.seqs)
        changed[149] = np.array([1, 2, 99])
        self.assertNotEqual(
            embedding_cache_key(self.seqs, self.kept, self.shape),
            embedding_cache_key(changed, self.kept, self.shape),
        )

    def test_late_kept_gene_change_differs(self):
        changed = list(self.kept)
        changed[19] = "OTHER"
        self.assertNotEqual(
            embedding_cache_key(self.seqs, self.kept, self.shape),
            embedding_cache_key(self.seqs, changed, self.shape),
        )

    def test_sequence_boundary_and_extra_differ(self):
        base = embedding_cache_key([np.array([1, 23])], self.kept, (1, 20))
        split = embedding_cache_key(
            [np.array([1]), np.array([23])], self.kept, (1, 20))
        extra = embedding_cache_key(
            [np.array([1, 23])], self.kept, (1, 20), cache_key_extra="delete")
        self.assertNotEqual(base, split)
        self.assertNotEqual(base, extra)

    def test_invalid_tokens_rejected_not_truncated(self):
        for bad in ([np.array([1.9, 2.0])], [np.array([-1, 2])],
                    [np.array([True, False])], [np.array([[1, 2]])]):
            with self.assertRaises(ValueError):
                embedding_cache_key(bad, self.kept, self.shape)

    def test_invalid_shape_and_genes_rejected(self):
        with self.assertRaises(ValueError):
            embedding_cache_key(self.seqs, self.kept, (150,))
        with self.assertRaises(ValueError):
            embedding_cache_key(self.seqs, self.kept, (150.0, 20))
        with self.assertRaises(ValueError):
            embedding_cache_key(self.seqs, [1, 2], self.shape)


class TestEmbeddingCacheFile(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "emb.npz"
        self.emb = np.arange(
            2 * EMBEDDING_WIDTH, dtype=np.float32).reshape(2, EMBEDDING_WIDTH)

    def tearDown(self):
        self.tmp.cleanup()

    def test_atomic_save_roundtrip_and_overwrite(self):
        save_embeddingsedding_cache(self.path, self.emb, "key1", 2)
        np.testing.assert_array_equal(
            load_embeddingsedding_cache(self.path, "key1", 2), self.emb)
        save_embeddingsedding_cache(self.path, self.emb + 1, "key2", 2)
        np.testing.assert_array_equal(
            load_embeddingsedding_cache(self.path, "key2", 2), self.emb + 1)
        self.assertEqual([p.name for p in Path(self.tmp.name).iterdir()],
                         ["emb.npz"])

    def test_mismatched_or_bad_cache_is_a_miss(self):
        save_embeddingsedding_cache(self.path, self.emb, "key1", 2)
        self.assertIsNone(load_embeddingsedding_cache(self.path, "other", 2))
        self.assertIsNone(load_embeddingsedding_cache(self.path, "key1", 3))
        bad = self.emb.copy()
        bad[0, 0] = np.nan
        np.savez_compressed(self.path, emb=bad, cache_key="key1")
        self.assertIsNone(load_embeddingsedding_cache(self.path, "key1", 2))
        np.savez_compressed(
            self.path, emb=np.zeros((2, 8), dtype=np.float32),
            cache_key="key1")
        self.assertIsNone(load_embeddingsedding_cache(self.path, "key1", 2))
        self.path.write_bytes(b"not an npz")
        self.assertIsNone(load_embeddingsedding_cache(self.path, "key1", 2))

    def test_save_rejects_bad_embeddings(self):
        with self.assertRaises(ValueError):
            save_embeddingsedding_cache(
                self.path, np.zeros((2, 8), dtype=np.float32), "key1", 2)
        bad = self.emb.copy()
        bad[0, 0] = np.inf
        with self.assertRaises(ValueError):
            save_embeddingsedding_cache(self.path, bad, "key1", 2)
        self.assertFalse(self.path.exists())


class TestOptionalFoundationStack(unittest.TestCase):
    def test_load_model_without_transformers_says_so_plainly(self):
        missing = [name for name in ("torch", "transformers", "safetensors")
                   if importlib.util.find_spec(name) is None]
        if not missing:
            self.skipTest(
                "foundation stack installed, checkpoint load needs "
                "local Geneformer weights and is not run in CI")
        with self.assertRaises(ImportError) as caught:
            load_model()
        self.assertIn("optional foundation", str(caught.exception))
        self.assertIn(missing[0], str(caught.exception))


if __name__ == "__main__":
    unittest.main()
