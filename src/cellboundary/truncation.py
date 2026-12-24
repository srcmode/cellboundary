"""Prespecified gene selection arms for CB011 truncation sensitivity.

This module is separate from the historical CB010 encoder path. It reuses
the CB010 model and binning function, preserves the original per cell
binning seed, and changes only which detected vocabulary genes are retained
for truncated cells.
"""

from __future__ import annotations

import numpy as np


def _validate_limit(limit):
    if isinstance(limit, bool) or not isinstance(limit, (int, np.integer)):
        raise ValueError("selection limit must be a positive integer")
    if limit < 1:
        raise ValueError("selection limit must be a positive integer")
    return int(limit)


def _validate_selection_inputs(normalized, gene_ids):
    normalized = np.asarray(normalized, dtype=float)
    gene_ids = np.asarray(gene_ids)
    if normalized.ndim != 1 or gene_ids.ndim != 1:
        raise ValueError("normalized expression and gene ids must be one dimensional")
    if len(normalized) == 0 or len(normalized) != len(gene_ids):
        raise ValueError("normalized expression and gene ids must match and be non empty")
    if not np.all(np.isfinite(normalized)) or np.any(normalized < 0):
        raise ValueError("normalized expression must be finite and non negative")
    if gene_ids.dtype.kind not in "iu" or np.any(gene_ids < 0):
        raise ValueError("gene ids must be non negative integers")
    if len(np.unique(gene_ids)) != len(gene_ids):
        raise ValueError("gene ids must be unique")
    return normalized, gene_ids


def select_top_expression(normalized, gene_ids, limit=1199):
    limit = _validate_limit(limit)
    normalized, gene_ids = _validate_selection_inputs(normalized, gene_ids)
    order = np.lexsort((gene_ids, -normalized))
    return np.sort(order[:limit])


def select_random(n_genes, limit, rng):
    limit = _validate_limit(limit)
    if isinstance(n_genes, bool) or not isinstance(n_genes, (int, np.integer)):
        raise ValueError("gene count must be a positive integer")
    if n_genes < 1:
        raise ValueError("gene count must be a positive integer")
    if not isinstance(rng, np.random.Generator):
        raise ValueError("rng must be a numpy random Generator")
    if n_genes <= limit:
        return np.arange(n_genes)
    return np.sort(rng.choice(n_genes, size=limit, replace=False))


def select_expression_stratified(normalized, binned, gene_ids, limit=1199):
    limit = _validate_limit(limit)
    normalized, gene_ids = _validate_selection_inputs(normalized, gene_ids)
    binned = np.asarray(binned)
    if binned.ndim != 1 or len(binned) != len(normalized):
        raise ValueError("binned expression must match normalized expression")
    if binned.dtype.kind not in "iu" or np.any(binned < 0):
        raise ValueError("binned expression must be non negative integers")
    n = len(normalized)
    if n <= limit:
        return np.arange(n)
    bins = np.unique(binned)
    if limit < len(bins):
        raise ValueError("stratified limit must cover every represented expression bin")
    counts = np.array([(binned == b).sum() for b in bins], dtype=float)
    raw_alloc = counts / counts.sum() * limit
    alloc = np.floor(raw_alloc).astype(int)
    # Every represented expression bin gets one gene when possible.
    alloc = np.maximum(alloc, 1)
    while alloc.sum() > limit:
        candidates = np.where(alloc > 1)[0]
        idx = candidates[np.argmax(alloc[candidates] - raw_alloc[candidates])]
        alloc[idx] -= 1
    remainders = raw_alloc - np.floor(raw_alloc)
    order = np.argsort(-remainders, kind="stable")
    pos = 0
    while alloc.sum() < limit:
        idx = order[pos % len(order)]
        if alloc[idx] < counts[idx]:
            alloc[idx] += 1
        pos += 1
        if pos > 10000:
            raise ValueError("stratified allocation failed")
    chosen = []
    for b, take in zip(bins, alloc):
        members = np.where(binned == b)[0]
        ranked = members[np.lexsort((gene_ids[members], -normalized[members]))]
        chosen.extend(ranked[:take].tolist())
    chosen = np.array(sorted(chosen), dtype=int)
    if len(chosen) != limit or len(np.unique(chosen)) != limit:
        raise ValueError("stratified selection did not return unique limit genes")
    return chosen


def embed_selected_cells(
    X,
    gene_names,
    pilot_indices,
    model,
    vocab,
    config,
    arm,
    cohort_code,
    batch_size=16,
    seed=20261220,
    replicate_seed=20261221,
    log=None,
):
    """Embed only supplied pilot rows under one selection arm.

    pilot_indices are positions in the original CB010 pilot arrays. They
    determine the historical binning seed exactly as CB010 did.
    Returns normalized embeddings, raw CLS norms, diagnostics.
    """
    try:
        import torch
        from .scgpt import bin_expression, collapse_to_vocab
    except ImportError as error:
        raise ImportError(
            "Embedding truncated cells needs the optional foundation "
            f"stack, and {error.name} is not installed. The gene "
            "selection helpers in this module need only NumPy.") from error
    collapsed, symbols, mapping = collapse_to_vocab(X, gene_names, vocab)
    gene_ids_all = np.array([vocab[s] for s in symbols], dtype=np.int64)
    pad_id = vocab[config["pad_token"]]
    cls_id = vocab["<cls>"]
    pad_value = float(config["pad_value"])
    limit = int(config.get("max_seq_len", config.get("max_length", 1200))) - 1
    embeddings = np.zeros((collapsed.shape[0], int(config["embsize"])), dtype=np.float32)
    raw_norms = np.zeros(collapsed.shape[0], dtype=np.float64)
    detected = np.zeros(collapsed.shape[0], dtype=int)
    retained = np.zeros(collapsed.shape[0], dtype=int)
    retained_mass = np.zeros(collapsed.shape[0], dtype=float)

    with torch.no_grad():
        for start in range(0, collapsed.shape[0], batch_size):
            stop = min(start + batch_size, collapsed.shape[0])
            sequences = []
            values_list = []
            for local_idx in range(start, stop):
                pilot_idx = int(pilot_indices[local_idx])
                row = collapsed[local_idx]
                nz = row.indices
                counts = row.data.astype(float)
                detected[local_idx] = len(nz)
                if len(nz) <= limit:
                    raise ValueError("CB011 new inference received a non truncated cell")
                normalized = np.log1p(counts / counts.sum() * 10000.0)
                rng = np.random.default_rng(seed + pilot_idx)
                binned = bin_expression(normalized, int(config["n_bins"]), rng)
                genes = gene_ids_all[nz]
                if arm == "top_expression":
                    chosen = select_top_expression(normalized, genes, limit)
                elif arm.startswith("random_replicate_"):
                    rep = int(arm.rsplit("_", 1)[1])
                    rep_rng = np.random.default_rng(
                        np.random.SeedSequence([replicate_seed, cohort_code, pilot_idx, rep])
                    )
                    chosen = select_random(len(genes), limit, rep_rng)
                elif arm == "expression_stratified":
                    chosen = select_expression_stratified(normalized, binned, genes, limit)
                elif arm == "full_length_exploratory":
                    chosen = np.arange(len(genes))
                else:
                    raise ValueError(f"unknown arm {arm}")
                retained[local_idx] = len(chosen)
                retained_mass[local_idx] = float(counts[chosen].sum() / counts.sum())
                sequences.append(np.concatenate([[cls_id], genes[chosen]]))
                values_list.append(
                    np.concatenate([[pad_value], binned[chosen].astype(float)])
                )
            seq_len = max(len(s) for s in sequences)
            gene_batch = np.full((stop - start, seq_len), pad_id, dtype=np.int64)
            value_batch = np.full((stop - start, seq_len), pad_value, dtype=np.float32)
            for i, (genes, values) in enumerate(zip(sequences, values_list)):
                gene_batch[i, : len(genes)] = genes
                value_batch[i, : len(values)] = values
            gene_tensor = torch.from_numpy(gene_batch)
            output = model(
                gene_tensor,
                torch.from_numpy(value_batch),
                gene_tensor.eq(pad_id),
            )
            cls = output[:, 0, :].cpu().numpy().astype(np.float64)
            norms = np.linalg.norm(cls, axis=1)
            if not np.all(np.isfinite(cls)) or np.any(norms == 0):
                raise ValueError("non finite or zero CB011 embedding")
            embeddings[start:stop] = (cls / norms[:, None]).astype(np.float32)
            raw_norms[start:stop] = norms
            if log:
                log(f"{arm} embedded {stop} of {collapsed.shape[0]} truncated cells")
    info = {
        **mapping,
        "arm": arm,
        "cells": int(collapsed.shape[0]),
        "detected_min": int(detected.min()),
        "detected_median": float(np.median(detected)),
        "detected_max": int(detected.max()),
        "retained_min": int(retained.min()),
        "retained_median": float(np.median(retained)),
        "retained_max": int(retained.max()),
        "retained_count_mass_median": float(np.median(retained_mass)),
        "raw_cls_norm_median": float(np.median(raw_norms)),
        "raw_cls_norm_min": float(raw_norms.min()),
        "raw_cls_norm_max": float(raw_norms.max()),
    }
    return embeddings, raw_norms, detected, retained, retained_mass, info
