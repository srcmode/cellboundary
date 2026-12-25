"""Geneformer V1 rank-value tokenization (reimplementation of upstream logic).

Upstream reference: ctheodoris/Geneformer geneformer/tokenizer.py
TranscriptomeTokenizer(model_version="V1"): model_input_size=2048,
special_token=False (no CLS/EOS), gc30M dictionaries. Encoding per cell:
counts restricted to genes in the token dictionary (after Ensembl ID
collapsing via the mapping dictionary, summing duplicates), divided by
total cell counts (all genes), scaled by 10,000, divided by the gene's
non-zero median expression across Genecorpus-30M, ranked descending.
Cell embedding: mean of last-hidden states over non-pad tokens
(upstream EmbExtractor embeddings_mode="cell", V1 branch).
"""
import hashlib
import numbers
import os
import pickle
import stat
from pathlib import Path

import numpy as np
from scipy import sparse

MAX_LEN = 2048
PAD_ID = 0

# Pinned SHA-256 digests for the three upstream Geneformer V1
# dictionaries. These match the pins already recorded in
# scripts/prepare_cb024_r1.py. Pickle content is code execution, so a
# dictionary is only unpickled after its exact bytes match the pin.
# A different upstream release needs a deliberate pin update here after
# the new files have been obtained from a trusted source. There is no
# caller option to skip this check.
PINNED_DICTIONARY_SHA256 = {
    "geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl":
        "ab9dc40973fa5224d77b793e2fd114cacf3d08423ed9c4c49caf0ba9c7f218f1",
    "geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl":
        "b3b589bb5ec75040d05fc44dd6bf0184cf87f3c362cf158d196a6ed3b7fe5f39",
    "geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl":
        "eac0fb0b3007267871b6305ac0003ceba19d4f28d85686cb9067ecf142787869",
}
_MAX_DICTIONARY_BYTES = 128 * 1024 * 1024


def _load_pinned_dictionary(path, expected_sha256):
    """Unpickle one dictionary only after its bytes match the pin.

    The same bytes that were hashed are the bytes unpickled, so the
    file cannot be swapped between the check and the load.
    """
    path = Path(path)
    try:
        # Open without blocking and require a regular file, so a
        # FIFO or device at a dictionary path cannot hang the load
        # or stream without end.
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as error:
        raise ValueError(f"Geneformer dictionary could not be read: {path.name}") from error
    try:
        with os.fdopen(fd, "rb") as handle:
            if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
                raise ValueError(
                    f"Geneformer dictionary is not a regular file: {path.name}")
            data = handle.read(_MAX_DICTIONARY_BYTES + 1)
    except ValueError:
        raise
    except OSError as error:
        raise ValueError(f"Geneformer dictionary could not be read: {path.name}") from error
    if len(data) > _MAX_DICTIONARY_BYTES:
        raise ValueError(f"Geneformer dictionary exceeds the size cap: {path.name}")
    if hashlib.sha256(data).hexdigest() != expected_sha256:
        raise ValueError(
            "Geneformer dictionary SHA-256 does not match the pinned digest. "
            f"Refusing to unpickle {path.name}.")
    return pickle.loads(data)


def load_dictionaries(model_dir):
    """Load the three pinned Geneformer dictionaries from a directory.

    Each file must match its pinned SHA-256 before it is unpickled.
    Any mismatch, missing file, or oversized file fails closed and
    nothing from that file is executed.
    """
    model_dir = Path(model_dir)
    loaded = {
        name: _load_pinned_dictionary(model_dir / name, digest)
        for name, digest in PINNED_DICTIONARY_SHA256.items()
    }
    # The pin is the trust decision. Type checks after loading only
    # stop a wrong shaped dictionary from failing later in a less
    # clear place. They do not make an unpinned pickle safe.
    validators = {
        "geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl":
            lambda value: isinstance(value, numbers.Integral)
            and not isinstance(value, bool),
        "geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl":
            lambda value: isinstance(value, numbers.Real)
            and not isinstance(value, bool),
        "geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl":
            lambda value: isinstance(value, str),
    }
    for name, dictionary in loaded.items():
        if not isinstance(dictionary, dict) or not all(
                isinstance(key_name, str) and validators[name](value)
                for key_name, value in dictionary.items()):
            raise ValueError(
                f"Geneformer dictionary has unexpected types: {name}")
    token = loaded["geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl"]
    median = loaded["geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl"]
    mapping = loaded["geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl"]
    return token, median, mapping


def collapse_columns(X, gene_ids, token_dict, mapping_dict):
    """Sum counts of genes mapping to the same in-vocabulary Ensembl ID.

    Returns (X_collapsed csr, kept_gene_ids list, stats dict). Genes whose
    mapped ID is not in the token dictionary are dropped, matching upstream
    coding/miRNA restriction.
    """
    gene_ids = list(gene_ids)
    if X.ndim != 2 or len(gene_ids) != X.shape[1]:
        raise ValueError(f"gene_ids must match matrix columns; got {len(gene_ids)} ids for shape {X.shape}")
    data = X.data if sparse.issparse(X) else np.asarray(X)
    if data.size and (not np.all(np.isfinite(data)) or np.any(data < 0)):
        raise ValueError("counts must be finite and non-negative")
    target = {}
    for j, g in enumerate(gene_ids):
        mapped = mapping_dict.get(g, g)
        if mapped in token_dict:
            target.setdefault(mapped, []).append(j)
    kept = sorted(target, key=lambda g: token_dict[g])
    cols = [target[g] for g in kept]
    # Build collapse matrix
    rows, col_idx = [], []
    for new_j, olds in enumerate(cols):
        for old_j in olds:
            rows.append(old_j); col_idx.append(new_j)
    C = sparse.csr_matrix((np.ones(len(rows)), (rows, col_idx)),
                          shape=(X.shape[1], len(kept)))
    Xc = (X.tocsr() @ C).tocsr()
    stats = {"input_genes": int(X.shape[1]), "kept_genes": len(kept),
             "input_columns_mapped": int(len(rows)),
             "collapsed_duplicate_columns": int(len(rows) - len(kept))}
    return Xc, kept, stats


def tokenize_cells(X_counts, total_counts, kept_gene_ids, token_dict, median_dict,
                   max_len=MAX_LEN):
    """Rank-value encode each cell. Returns list of int64 token arrays."""
    if isinstance(max_len, bool) or int(max_len) != max_len or max_len < 1:
        raise ValueError(f"max_len must be a positive integer; got {max_len!r}")
    kept_gene_ids = list(kept_gene_ids)
    if len(set(kept_gene_ids)) != len(kept_gene_ids):
        raise ValueError("kept_gene_ids must be unique")
    if X_counts.ndim != 2 or X_counts.shape[1] != len(kept_gene_ids):
        raise ValueError(f"count columns must match kept genes; got shape {X_counts.shape} for {len(kept_gene_ids)} genes")
    total_counts = np.asarray(total_counts, dtype=np.float64)
    if total_counts.ndim != 1 or len(total_counts) != X_counts.shape[0]:
        raise ValueError(f"total_counts must be 1D with one value per cell; got {total_counts.shape} for {X_counts.shape[0]} cells")
    if not np.all(np.isfinite(total_counts)) or np.any(total_counts < 0):
        raise ValueError("total_counts must be finite and non-negative")
    data = X_counts.data if sparse.issparse(X_counts) else np.asarray(X_counts)
    if data.size and (not np.all(np.isfinite(data)) or np.any(data < 0)):
        raise ValueError("counts must be finite and non-negative")
    tokens = np.array([token_dict[g] for g in kept_gene_ids], dtype=np.int64)
    medians = np.array([median_dict[g] for g in kept_gene_ids], dtype=np.float64)
    if np.any(tokens <= PAD_ID):
        raise ValueError("token ids must be positive because 0 is the pad id")
    if not np.all(np.isfinite(medians)) or np.any(medians <= 0):
        raise ValueError("gene medians must be finite and positive")
    X = X_counts.tocsr()
    out, lengths, truncated = [], [], 0
    for i in range(X.shape[0]):
        row = X[i]
        if row.nnz == 0 or total_counts[i] <= 0:
            out.append(np.empty(0, dtype=np.int64)); lengths.append(0); continue
        scaled = row.data / total_counts[i] * 10000.0 / medians[row.indices]
        order = np.argsort(-scaled, kind="stable")
        seq = tokens[row.indices][order]
        if len(seq) > max_len:
            truncated += 1
            seq = seq[:max_len]
        out.append(seq.astype(np.int64)); lengths.append(len(seq))
    stats = {"cells": int(X.shape[0]), "empty_cells": int(sum(1 for l in lengths if l == 0)),
             "truncated_cells": int(truncated),
             "token_length_median": float(np.median(lengths)) if lengths else 0.0,
             "token_length_max": int(max(lengths)) if lengths else 0}
    return out, stats


def pad_batch(seqs):
    seqs = [np.asarray(s) for s in seqs]
    if not seqs:
        raise ValueError("seqs must contain at least one sequence")
    for s in seqs:
        if s.ndim != 1 or (s.size and (not np.all(np.isfinite(s)) or np.any(s < 0) or np.any(s != np.rint(s)))):
            raise ValueError("each sequence must be 1D non-negative integer token ids")
    maxlen = max(len(s) for s in seqs)
    ids = np.zeros((len(seqs), maxlen), dtype=np.int64)
    mask = np.zeros((len(seqs), maxlen), dtype=np.int64)
    for i, s in enumerate(seqs):
        ids[i, :len(s)] = s; mask[i, :len(s)] = 1
    return ids, mask


def mean_pool(last_hidden, mask):
    """Mean over non-pad tokens. last_hidden: (b, t, h) ndarray, mask (b, t)."""
    last_hidden = np.asarray(last_hidden); mask = np.asarray(mask)
    if last_hidden.ndim != 3 or mask.ndim != 2 or mask.shape != last_hidden.shape[:2]:
        raise ValueError(f"mask shape {mask.shape} must match hidden batch and length {last_hidden.shape[:2]}")
    if not np.all(np.isfinite(last_hidden)):
        raise ValueError("last_hidden must contain only finite values")
    if not np.all(np.isin(mask, (0, 1))):
        raise ValueError("mask must contain only 0 and 1")
    m = mask[:, :, None].astype(last_hidden.dtype)
    return (last_hidden * m).sum(1) / np.maximum(m.sum(1), 1)
