import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellboundary.kang import (
    _validate_barcodes,
    _validate_counts,
    _validate_genes,
    _validate_metadata,
    _validate_retained,
)


def metadata(**overrides):
    frame = pd.DataFrame(
        {
            "stim": ["ctrl", "stim"],
            "multiplets": ["singlet", "ambs"],
            "ind": [101, 102],
            "cell": ["B cells", "NK cells"],
        },
        index=["AAAC-1", "AAAG-1"],
    )
    for key, value in overrides.items():
        frame[key] = value
    return frame


class KangValidationTests(unittest.TestCase):
    def test_duplicate_and_blank_barcodes_rejected(self):
        # Duplicates previously passed the order check only by accident of
        # position and could silently join two cells to one identity.
        with self.assertRaises(ValueError):
            _validate_barcodes(["AAAC-1", "AAAC-1"], "barcodes")
        with self.assertRaises(ValueError):
            _validate_barcodes(["AAAC-1", " "], "barcodes")
        with self.assertRaises(ValueError):
            _validate_barcodes([], "barcodes")

    def test_duplicate_gene_ids_rejected_but_symbols_may_repeat(self):
        genes = pd.DataFrame(
            {"gene_id": ["ENSG1", "ENSG1"], "gene_symbol": ["A", "B"]})
        with self.assertRaises(ValueError):
            _validate_genes(genes)
        # The deposited table repeats symbols, so that must stay valid.
        _validate_genes(pd.DataFrame(
            {"gene_id": ["ENSG1", "ENSG2"], "gene_symbol": ["A", "A"]}))
        with self.assertRaises(ValueError):
            _validate_genes(pd.DataFrame(
                {"gene_id": ["ENSG1"], "gene_symbol": [np.nan]}))

    def test_negative_and_non_finite_counts_rejected(self):
        with self.assertRaises(ValueError):
            _validate_counts(sparse.csr_matrix(np.array([[1.0, -2.0]])), "Control")
        with self.assertRaises(ValueError):
            _validate_counts(sparse.csr_matrix(np.array([[np.nan]])), "Control")
        _validate_counts(sparse.csr_matrix(np.array([[0.0, 3.0]])), "Control")

    def test_unrecognised_metadata_values_rejected(self):
        # Unknown stim or multiplets values previously dropped cells
        # silently through the arm and singlet filters.
        _validate_metadata(metadata())
        with self.assertRaises(ValueError):
            _validate_metadata(metadata(stim=["ctrl", "treated"]))
        with self.assertRaises(ValueError):
            _validate_metadata(metadata(multiplets=["singlet", "triplet"]))
        with self.assertRaises(ValueError):
            _validate_metadata(metadata().drop(columns=["cell"]))
        duplicated = metadata()
        duplicated.index = ["AAAC-1", "AAAC-1"]
        with self.assertRaises(ValueError):
            _validate_metadata(duplicated)

    def test_blank_retained_label_or_donor_rejected(self):
        # Blank strings are not NaN, so they previously passed as labels.
        with self.assertRaises(ValueError):
            _validate_retained(
                pd.DataFrame({"label": [" "], "donor": ["101"]}), "control")
        with self.assertRaises(ValueError):
            _validate_retained(
                pd.DataFrame({"label": [], "donor": []}), "control")
        _validate_retained(
            pd.DataFrame({"label": ["B cells"], "donor": ["101"]}), "control")


if __name__ == "__main__":
    unittest.main()
