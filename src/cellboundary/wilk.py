"""Loader for Wilk et al. 2020 healthy-control PBMCs (CB-003).

Primary study: Wilk et al., Nature Medicine 2020, DOI 10.1038/s41591-020-0944-y,
GEO GSE150728. Six healthy donors (H1-H6), each profiled as its own Seq-Well
sample/library (no donor pooling before capture, unlike Kang GSE96583).
Counts and cell labels are taken from the CZ CELLxGENE Discover harmonized
h5ad (dataset version b99d7006-3c5f-4c80-bbd9-3bd4b842b782, CC BY 4.0),
using the integer ``raw/X`` slot only. The ``X`` slot holds SCTransform
residuals and is never used. Labels are the deposited ``cell_type_coarse``
annotations in that harmonized object; they are annotation-derived, not
sorted ground truth, and their exact upstream provenance (original authors
versus harmonizers) is not stated in the object, which is recorded as a
limitation in the experiment manifest.
"""
import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from .data import download, sha256

H5AD_URL = ("https://datasets.cellxgene.cziscience.com/"
            "b99d7006-3c5f-4c80-bbd9-3bd4b842b782.h5ad")
H5AD_FILE = "wilk_cellxgene_b99d7006.h5ad"
GEO_RAW_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE150nnn/"
               "GSE150728/suppl/GSE150728_RAW.tar")
GEO_RAW_FILE = "GSE150728_RAW.tar"
HEALTHY_DONORS = ["H1", "H2", "H3", "H4", "H5", "H6"]
# Pin and cap from the recorded experiment manifest. The cap sits
# above the recorded 201047155 bytes.
H5AD_SHA256 = "488cc9f4be95e95bab854ede5b00985f08bde78956258fbb7ecf0526312f05bd"
H5AD_MAX_BYTES = 320 * 1024 * 1024

# Deposited coarse label -> CB-003 class name. Seven names match CB-001/CB-002
# exactly. Platelet is kept as Platelet: it is megakaryocyte-lineage but is not
# identical to the Megakaryocytes cluster label used in CB-001/CB-002.
LABEL_MAP = {
    "B": "B cells",
    "CD14 Monocyte": "CD14+ Monocytes",
    "CD16 Monocyte": "FCGR3A+ Monocytes",
    "CD4 T": "CD4 T cells",
    "CD8 T": "CD8 T cells",
    "NK": "NK cells",
    "DC": "Dendritic cells",
    "pDC": "Dendritic cells",
    "Platelet": "Platelet",
}
EXCLUDED_LABELS = ["PB", "RBC", "Granulocyte", "gd T"]


def _decode(arr):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]


def _decode_categorical(cats, codes, field, allow_missing=True):
    if len(set(cats)) != len(cats):
        raise ValueError(f"Duplicate categories in {field}")
    codes = np.asarray(codes)
    if codes.ndim != 1 or not np.issubdtype(codes.dtype, np.integer):
        raise ValueError(f"Codes in {field} must be a 1D integer array")
    low = -1 if allow_missing else 0
    if codes.size and (codes.min() < low or codes.max() >= len(cats)):
        raise ValueError(
            f"Code out of range in {field}: valid {low} to {len(cats) - 1}, "
            f"observed {int(codes.min())} to {int(codes.max())}")
    return np.array([cats[c] if c >= 0 else "NA" for c in codes])


def _categorical(h, name):
    cats = _decode(h[f"obs/{name}/categories"][:])
    return _decode_categorical(cats, h[f"obs/{name}/codes"][:], f"obs/{name}")


def load_wilk_healthy(data_dir):
    data_dir = Path(data_dir)
    path = download(H5AD_URL, data_dir / H5AD_FILE, expected_sha256=H5AD_SHA256, max_bytes=H5AD_MAX_BYTES)
    with h5py.File(path, "r") as h:
        shape = tuple(int(s) for s in h["X"].attrs["shape"])
        X = sparse.csr_matrix(
            (h["raw/X/data"][:], h["raw/X/indices"][:], h["raw/X/indptr"][:]),
            shape=shape)
        donor = _categorical(h, "donor_id")
        sample = _categorical(h, "sample")
        disease = _categorical(h, "disease")
        coarse = _categorical(h, "cell_type_coarse")
        barcodes = _decode(h["obs/index"][:])
        gene_ids = _decode(h["var/_index"][:])
        name_cats = _decode(h["var/feature_name/categories"][:])
        name_codes = h["var/feature_name/codes"][:]
        gene_names = _decode_categorical(
            name_cats, name_codes, "var/feature_name",
            allow_missing=False).tolist()
        uns = {k: (_decode([h[f"uns/{k}"][()]])[0]
                   if h[f"uns/{k}"].dtype == object else str(h[f"uns/{k}"][()]))
               for k in h["uns"]}
    if X.shape != (len(barcodes), len(gene_ids)):
        raise ValueError(f"Matrix/barcode/gene mismatch {X.shape}")
    if len(set(gene_ids)) != len(gene_ids):
        raise ValueError("Duplicate Ensembl gene IDs in var index")
    if len(set(barcodes)) != len(barcodes):
        raise ValueError("Duplicate cell barcodes in obs index")
    if not np.all(np.isfinite(X.data)) or np.any(X.data < 0):
        raise ValueError("raw/X holds negative or non finite values; refusing to treat as counts")
    if not np.all(X.data == np.round(X.data)):
        raise ValueError("raw/X is not integer-valued; refusing to treat as counts")
    healthy = np.isin(donor, HEALTHY_DONORS)
    if not np.all(disease[healthy] == "normal"):
        raise ValueError("Healthy donor cells are not all disease=normal")
    unknown = sorted(set(coarse[healthy]) - set(LABEL_MAP) - set(EXCLUDED_LABELS))
    if unknown:
        raise ValueError(
            f"Unrecognised healthy cell_type_coarse labels would be dropped "
            f"silently: {unknown}")
    mapped = np.array([LABEL_MAP.get(c) for c in coarse], dtype=object)
    keep = healthy & np.array([m is not None for m in mapped])
    meta = pd.DataFrame({
        "barcode": np.array(barcodes)[keep],
        "donor": donor[keep],
        "sample": sample[keep],
        "label": mapped[keep],
        "label_deposited": coarse[keep],
    })
    X = X[keep].tocsr()
    meta["n_counts_raw"] = np.asarray(X.sum(1)).ravel()
    meta["n_genes_raw"] = np.asarray((X > 0).sum(1)).ravel()
    if meta["label"].isna().any() or (meta["n_counts_raw"] <= 0).any():
        raise ValueError("Missing label or empty cell after filtering")
    manifest = {
        "download_url": H5AD_URL,
        "file": path.name,
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
        "geo_primary_url": GEO_RAW_URL,
        "matrix_cells_before_filter": int(shape[0]),
        "matrix_genes": int(shape[1]),
        "healthy_cells_before_label_filter": int(healthy.sum()),
        "retained_cells": int(len(meta)),
        "excluded_healthy_cells_by_label": {
            lab: int(((coarse == lab) & healthy).sum())
            for lab in EXCLUDED_LABELS},
        "label_map": LABEL_MAP,
        "donors": sorted(meta["donor"].unique().tolist()),
        "cells_per_donor": meta.groupby("donor").size().sort_index()
        .astype(int).to_dict(),
        "label_counts": meta["label"].value_counts().sort_index()
        .astype(int).to_dict(),
        "donor_label_counts": {
            d: g["label"].value_counts().sort_index().astype(int).to_dict()
            for d, g in meta.groupby("donor")},
        "raw_counts_integer_verified": True,
        "raw_count_sum_percentiles": {
            str(q): float(np.percentile(meta["n_counts_raw"], q))
            for q in (0, 25, 50, 75, 100)},
        "uns": uns,
    }
    return X, meta["label"].values, meta, gene_names, gene_ids, manifest
