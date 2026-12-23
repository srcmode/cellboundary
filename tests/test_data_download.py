import sys, tempfile, unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary import data


class FakeResponse:
    def __init__(self, chunks, content_length=None, fail_after=None):
        self.chunks = list(chunks)
        self.headers = {}
        if content_length is not None:
            self.headers["Content-Length"] = str(content_length)
        self.fail_after = fail_after
        self.reads = 0

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def read(self, size=-1):
        if self.fail_after is not None and self.reads >= self.fail_after:
            raise ConnectionResetError("connection dropped mid download")
        self.reads += 1
        return self.chunks.pop(0) if self.chunks else b""


class TestAtomicDownload(unittest.TestCase):
    def test_interrupted_download_leaves_no_trusted_partial_file(self):
        with tempfile.TemporaryDirectory() as td:
            dest = Path(td) / "dataset.h5ad"
            broken = FakeResponse([b"partial"], fail_after=1)
            with mock.patch.object(data.urllib.request, "urlopen", return_value=broken):
                with self.assertRaises(RuntimeError):
                    data.download("https://example.invalid/dataset.h5ad", dest)
            self.assertFalse(dest.exists())
            self.assertEqual(list(Path(td).glob("*.part")), [])

    def test_truncated_body_against_content_length_uses_fallback(self):
        with tempfile.TemporaryDirectory() as td:
            dest = Path(td) / "dataset.h5ad"
            responses = [
                FakeResponse([b"short"], content_length=100),
                FakeResponse([b"complete-data"], content_length=13),
            ]
            with mock.patch.object(data.urllib.request, "urlopen", side_effect=responses):
                result = data.download(
                    "https://example.invalid/primary",
                    dest,
                    fallbacks=["https://example.invalid/fallback"],
                )
            self.assertEqual(result.read_bytes(), b"complete-data")
            self.assertEqual(data.download.last_url, "https://example.invalid/fallback")
            self.assertEqual(list(Path(td).glob("*.part")), [])

    def test_empty_body_is_an_error_not_a_cached_file(self):
        with tempfile.TemporaryDirectory() as td:
            dest = Path(td) / "dataset.h5ad"
            with mock.patch.object(
                data.urllib.request, "urlopen", return_value=FakeResponse([], content_length=0)
            ):
                with self.assertRaises(RuntimeError):
                    data.download("https://example.invalid/empty", dest)
            self.assertFalse(dest.exists())


class TestPbmcLoaderValidation(unittest.TestCase):
    def test_missing_label_code_does_not_wrap_to_last_category(self):
        import numpy as np

        with self.assertRaises(ValueError):
            data._decode_categories(["A", "B"], np.array([0, -1]))
        with self.assertRaises(ValueError):
            data._decode_categories(["A", "B"], np.array([0.0, 1.0]))
        self.assertEqual(
            list(data._decode_categories(["A", "B"], np.array([1, 0]))), ["B", "A"]
        )

    def test_duplicate_or_blank_barcodes_and_gene_ids_are_rejected(self):
        for values in (["c1", "c1"], ["c1", " "], []):
            with self.assertRaises(ValueError):
                data._require_unique_nonblank(values, "barcodes")

    def test_negative_or_nonfinite_counts_are_rejected(self):
        import numpy as np
        from scipy import sparse

        for values in ([1.0, -1.0], [1.0, np.nan], [1.0, np.inf]):
            with self.assertRaises(ValueError):
                data._require_valid_counts(sparse.csr_matrix([values]))
        data._require_valid_counts(sparse.csr_matrix([[0.0, 2.0]]))


if __name__ == "__main__":
    unittest.main()
