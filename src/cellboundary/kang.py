"""Loader for Kang et al. GSE96583 batch 2 control PBMCs (CB-002).

Real deposited UMI counts and author annotations from NCBI GEO. Donor identity
comes from demuxlet assignments deposited by the authors; cell labels are the
authors' deposited annotations. No data are generated or imputed here.
"""
import gzip, hashlib, io, tarfile
from pathlib import Path
import numpy as np, pandas as pd
from scipy.io import mmread
from .data import download, read_tar_member_bounded, sha256

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/"
FILES = {
    "raw_tar": "GSE96583_RAW.tar",
    "genes": "GSE96583_batch2.genes.tsv.gz",
    "metadata": "GSE96583_batch2.total.tsne.df.tsv.gz",
}
# Pins and caps from the recorded experiment manifest. Caps sit
# above the recorded sizes. Changed bytes fail closed.
FILE_PINS = {
    "raw_tar": ("e5d41a3248a813f99d68fd5c9eb9773de7f46a83680a67f4a02d683b8955fe80", 128 * 1024 * 1024),
    "genes": ("93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca", 4 * 1024 * 1024),
    "metadata": ("1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09", 4 * 1024 * 1024),
}
_MAX_MEMBER_COMPRESSED_BYTES = 128 * 1024 * 1024
_MAX_MEMBER_BYTES = 512 * 1024 * 1024


def _download_files(data_dir):
    return {
        key: download(
            BASE + name, data_dir / name,
            expected_sha256=FILE_PINS[key][0],
            max_bytes=FILE_PINS[key][1])
        for key, name in FILES.items()}


CONTROL_MATRIX = "GSM2560248_2.1.mtx.gz"
CONTROL_BARCODES = "GSM2560248_barcodes.tsv.gz"

# Deposited batch2 vocabularies. Anything outside these means the metadata
# file is not the deposited one, so fail loudly instead of silently
# dropping cells through the arm and singlet filters below.
_KNOWN_STIM = {"ctrl", "stim"}
_KNOWN_MULTIPLETS = {"singlet", "doublet", "ambs"}


def _validate_barcodes(barcodes, source):
    if not barcodes:
        raise ValueError(f"{source} contains no barcodes")
    if any(not isinstance(b, str) or not b.strip() for b in barcodes):
        raise ValueError(f"{source} contains a blank barcode")
    if len(set(barcodes)) != len(barcodes):
        raise ValueError(f"{source} contains duplicate barcodes")


def _validate_genes(genes):
    if genes.empty:
        raise ValueError("Gene table is empty")
    for column in ("gene_id", "gene_symbol"):
        values = genes[column]
        if values.isna().any() or (values.astype(str).str.strip() == "").any():
            raise ValueError(f"Gene table has a missing or blank {column}")
    # Symbols repeat in the deposited table, ids must not.
    if genes["gene_id"].duplicated().any():
        raise ValueError("Gene table contains duplicate gene_id values")


def _validate_counts(X, source):
    if X.shape[0] == 0 or X.shape[1] == 0:
        raise ValueError(f"{source} matrix is empty {X.shape}")
    if X.data.size and (not np.isfinite(X.data).all() or (X.data < 0).any()):
        raise ValueError(f"{source} matrix has negative or non finite counts")


def _validate_metadata(meta_all):
    required = {"stim", "multiplets", "ind", "cell"}
    missing = required - set(meta_all.columns)
    if missing:
        raise ValueError(f"Metadata is missing columns {sorted(missing)}")
    if meta_all.empty:
        raise ValueError("Metadata is empty")
    _validate_barcodes([str(b) for b in meta_all.index], "Metadata index")
    unknown_stim = set(meta_all["stim"].dropna().unique()) - _KNOWN_STIM
    if unknown_stim or meta_all["stim"].isna().any():
        raise ValueError(f"Metadata has unrecognised stim values {sorted(map(str, unknown_stim))}")
    unknown_mult = set(meta_all["multiplets"].dropna().unique()) - _KNOWN_MULTIPLETS
    if unknown_mult or meta_all["multiplets"].isna().any():
        raise ValueError(
            f"Metadata has unrecognised multiplets values {sorted(map(str, unknown_mult))}")


def _validate_retained(meta, source):
    if meta.empty:
        raise ValueError(f"{source} retains no singlet cells")
    for column in ("label", "donor"):
        values = meta[column]
        if values.isna().any() or (values.astype(str).str.strip() == "").any():
            raise ValueError(f"Missing or blank {column} among {source} singlets")


def _read_tar_member(tf, name):
    compressed = read_tar_member_bounded(
        tf, name, max_bytes=_MAX_MEMBER_COMPRESSED_BYTES)
    # Decompress with the output size capped while reading, so a
    # small gzip member cannot expand without bound in memory.
    with gzip.GzipFile(fileobj=io.BytesIO(compressed)) as handle:
        data = handle.read(_MAX_MEMBER_BYTES + 1)
    if len(data) > _MAX_MEMBER_BYTES:
        raise ValueError(
            f"tar member {name} expands above the "
            f"{_MAX_MEMBER_BYTES} byte cap")
    return data


def load_kang_control(data_dir):
    data_dir = Path(data_dir)
    paths = _download_files(data_dir)
    genes = pd.read_csv(paths["genes"], sep="\t", header=None, names=["gene_id", "gene_symbol"])
    _validate_genes(genes)
    meta_all = pd.read_csv(paths["metadata"], sep="\t", index_col=0)
    meta_all.index.name = "barcode"
    _validate_metadata(meta_all)
    with tarfile.open(paths["raw_tar"]) as tf:
        members = set(tf.getnames())
        for required in (CONTROL_MATRIX, CONTROL_BARCODES):
            if required not in members:
                raise ValueError(f"{required} missing from {FILES['raw_tar']}: {sorted(members)}")
        barcode_bytes = _read_tar_member(tf, CONTROL_BARCODES)
        matrix_bytes = _read_tar_member(tf, CONTROL_MATRIX)
    barcodes = barcode_bytes.decode().splitlines()
    _validate_barcodes(barcodes, CONTROL_BARCODES)
    X = mmread(io.BytesIO(matrix_bytes)).tocsr().T.tocsr()  # cells x genes
    if X.shape != (len(barcodes), len(genes)):
        raise ValueError(f"Matrix/barcode/gene mismatch {X.shape} {len(barcodes)} {len(genes)}")
    _validate_counts(X, "Control")
    ctrl = meta_all[meta_all["stim"] == "ctrl"]
    if list(ctrl.index) != barcodes:
        raise ValueError("Control metadata barcodes do not match matrix barcode order")
    keep_mask = (ctrl["multiplets"] == "singlet").values
    meta = ctrl.loc[keep_mask].reset_index().rename(columns={"ind": "donor", "cell": "label"})
    X = X[keep_mask].tocsr()
    _validate_retained(meta, "control")
    meta["donor"] = meta["donor"].astype(str)
    meta["n_counts_raw"] = np.asarray(X.sum(1)).ravel()
    meta["n_genes_raw"] = np.asarray((X > 0).sum(1)).ravel()
    manifest = {
        "download_urls": {k: BASE + v for k, v in FILES.items()},
        "files": {k: {"file": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)}
                  for k, p in paths.items()},
        "inner_files": {
            CONTROL_MATRIX: {"bytes_uncompressed": len(matrix_bytes),
                             "sha256_uncompressed": hashlib.sha256(matrix_bytes).hexdigest()},
            CONTROL_BARCODES: {"bytes_uncompressed": len(barcode_bytes),
                               "sha256_uncompressed": hashlib.sha256(barcode_bytes).hexdigest()},
        },
        "matrix_cells_before_filter": len(barcodes),
        "matrix_genes": int(len(genes)),
        "metadata_rows_batch2": int(len(meta_all)),
        "control_rows": int(len(ctrl)),
        "control_singlets_retained": int(len(meta)),
        "donors": sorted(meta["donor"].unique().tolist()),
        "cells_per_donor": meta.groupby("donor").size().sort_index().astype(int).to_dict(),
        "label_counts": meta["label"].value_counts().sort_index().astype(int).to_dict(),
        "donor_label_counts": {
            d: g["label"].value_counts().sort_index().astype(int).to_dict()
            for d, g in meta.groupby("donor")},
        "barcode_order_verified": True,
    }
    return X, meta["label"].values, meta, genes["gene_symbol"].tolist(), genes["gene_id"].tolist(), manifest


STIM_MATRIX = "GSM2560249_2.2.mtx.gz"
STIM_BARCODES = "GSM2560249_barcodes.tsv.gz"


def load_kang_stim(data_dir):
    """Kang batch2 IFN-beta stimulated arm (GSM2560249), singlet cells only.

    Deposited metadata barcodes for 313 stimulated cells carry a make.unique
    -11 suffix; replacing -11 with -1 makes metadata order match the matrix
    barcode order exactly (verified, asserted here).
    """
    data_dir = Path(data_dir)
    paths = _download_files(data_dir)
    genes = pd.read_csv(paths["genes"], sep="\t", header=None, names=["gene_id", "gene_symbol"])
    _validate_genes(genes)
    meta_all = pd.read_csv(paths["metadata"], sep="\t", index_col=0)
    meta_all.index.name = "barcode"
    _validate_metadata(meta_all)
    with tarfile.open(paths["raw_tar"]) as tf:
        members = set(tf.getnames())
        for required in (STIM_MATRIX, STIM_BARCODES):
            if required not in members:
                raise ValueError(f"{required} missing from {FILES['raw_tar']}: {sorted(members)}")
        barcode_bytes = _read_tar_member(tf, STIM_BARCODES)
        matrix_bytes = _read_tar_member(tf, STIM_MATRIX)
    barcodes = barcode_bytes.decode().splitlines()
    _validate_barcodes(barcodes, STIM_BARCODES)
    X = mmread(io.BytesIO(matrix_bytes)).tocsr().T.tocsr()
    if X.shape != (len(barcodes), len(genes)):
        raise ValueError(f"Stim matrix/barcode/gene mismatch {X.shape}")
    _validate_counts(X, "Stim")
    stim = meta_all[meta_all["stim"] == "stim"].copy()
    normalized = [b[:-3] + "-1" if b.endswith("-11") else b for b in stim.index]
    if normalized != barcodes:
        raise ValueError("Stim metadata barcodes do not match matrix order after -11 normalization")
    stim.index = barcodes
    stim.index.name = "barcode"
    keep_mask = ((stim["multiplets"] == "singlet") & stim["cell"].notna()
                 & stim["ind"].notna()).values
    meta = stim.loc[keep_mask].reset_index().rename(columns={"ind": "donor", "cell": "label"})
    X = X[keep_mask].tocsr()
    _validate_retained(meta, "stim")
    meta["donor"] = meta["donor"].astype(str)
    meta["n_counts_raw"] = np.asarray(X.sum(1)).ravel()
    meta["n_genes_raw"] = np.asarray((X > 0).sum(1)).ravel()
    manifest = {"matrix": STIM_MATRIX, "barcodes_file": STIM_BARCODES,
                "cells_before_filter": len(barcodes), "singlets_retained": int(len(meta)), "singlets_excluded_missing_label": int(((stim["multiplets"] == "singlet") & stim["cell"].isna()).sum()),
                "barcode_suffix_normalized_cells": int(sum(b.endswith("-11") for b in meta_all[meta_all["stim"] == "stim"].index)),
                "barcode_order_verified": True,
                "cells_per_donor": meta.groupby("donor").size().sort_index().astype(int).to_dict(),
                "label_counts": meta["label"].value_counts().sort_index().astype(int).to_dict()}
    return X, meta["label"].values, meta, genes["gene_symbol"].tolist(), genes["gene_id"].tolist(), manifest
