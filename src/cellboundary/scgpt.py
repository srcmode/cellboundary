"""CPU inference for the released scGPT blood checkpoint.

This is a narrow reimplementation of the encoder path used by the
official scGPT cell embedding task. It exists because the official
package expects flash attention for the checkpoint parameter layout.
The mathematics follows the official gene encoder, continuous value
encoder, post norm transformer layers and CLS embedding.

Two stochastic official steps are made deterministic and disclosed in
experiment manifests. Tie spreading during expression binning uses a
seeded generator. Gene sampling above the sequence limit uses a seeded
generator per cell.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import stat
from pathlib import Path

import numpy as np
import torch
from scipy import sparse
from torch import nn


class GeneEncoder(nn.Module):
    def __init__(self, ntoken: int, d_model: int, padding_idx: int):
        super().__init__()
        self.embedding = nn.Embedding(ntoken, d_model, padding_idx=padding_idx)
        self.enc_norm = nn.LayerNorm(d_model)

    def forward(self, x):
        return self.enc_norm(self.embedding(x))


class ContinuousValueEncoder(nn.Module):
    def __init__(self, d_model: int, dropout: float):
        super().__init__()
        self.dropout = nn.Dropout(dropout)
        self.linear1 = nn.Linear(1, d_model)
        self.activation = nn.ReLU()
        self.linear2 = nn.Linear(d_model, d_model)
        self.norm = nn.LayerNorm(d_model)

    def forward(self, x):
        x = torch.clamp(x.unsqueeze(-1), max=512)
        x = self.activation(self.linear1(x))
        x = self.linear2(x)
        return self.dropout(self.norm(x))


class FlashStyleAttention(nn.Module):
    """Checkpoint compatible attention using ordinary PyTorch operations."""

    def __init__(self, d_model: int, nhead: int):
        super().__init__()
        if (
            isinstance(d_model, bool)
            or isinstance(nhead, bool)
            or not isinstance(d_model, int)
            or not isinstance(nhead, int)
            or d_model <= 0
            or nhead <= 0
            or d_model % nhead != 0
        ):
            raise ValueError("d_model must be a positive multiple of nhead")
        self.d_model = d_model
        self.nhead = nhead
        self.head_dim = d_model // nhead
        self.Wqkv = nn.Linear(d_model, 3 * d_model)
        self.out_proj = nn.Linear(d_model, d_model)

    def forward(self, x, key_padding_mask=None):
        batch, seq_len, _ = x.shape
        qkv = self.Wqkv(x).view(batch, seq_len, 3, self.nhead, self.head_dim)
        q = qkv[:, :, 0].transpose(1, 2)
        k = qkv[:, :, 1].transpose(1, 2)
        v = qkv[:, :, 2].transpose(1, 2)
        attn_mask = None
        if key_padding_mask is not None:
            # PyTorch boolean SDPA masks use True for positions that may
            # participate. Checkpoint padding masks use True for padding.
            attn_mask = ~key_padding_mask[:, None, None, :]
        out = nn.functional.scaled_dot_product_attention(
            q, k, v, attn_mask=attn_mask, dropout_p=0.0
        )
        out = out.transpose(1, 2).contiguous().view(batch, seq_len, self.d_model)
        return self.out_proj(out)


class EncoderLayer(nn.Module):
    def __init__(self, d_model: int, nhead: int, d_hid: int, dropout: float):
        super().__init__()
        self.self_attn = FlashStyleAttention(d_model, nhead)
        self.linear1 = nn.Linear(d_model, d_hid)
        self.dropout = nn.Dropout(dropout)
        self.linear2 = nn.Linear(d_hid, d_model)
        self.norm1 = nn.LayerNorm(d_model)
        self.norm2 = nn.LayerNorm(d_model)
        self.dropout1 = nn.Dropout(dropout)
        self.dropout2 = nn.Dropout(dropout)
        self.activation = nn.ReLU()

    def forward(self, src, src_key_padding_mask=None):
        src2 = self.self_attn(src, key_padding_mask=src_key_padding_mask)
        src = self.norm1(src + self.dropout1(src2))
        src2 = self.linear2(self.dropout(self.activation(self.linear1(src))))
        return self.norm2(src + self.dropout2(src2))


class TransformerEncoder(nn.Module):
    def __init__(self, layer: EncoderLayer, nlayers: int):
        super().__init__()
        self.layers = nn.ModuleList(
            [
                EncoderLayer(
                    layer.self_attn.d_model,
                    layer.self_attn.nhead,
                    layer.linear1.out_features,
                    layer.dropout.p,
                )
                for _ in range(nlayers)
            ]
        )

    def forward(self, src, src_key_padding_mask=None):
        output = src
        for layer in self.layers:
            output = layer(output, src_key_padding_mask=src_key_padding_mask)
        return output


class ScGPTEncoder(nn.Module):
    def __init__(self, config: dict, vocab: dict[str, int]):
        super().__init__()
        d_model = int(config["embsize"])
        self.encoder = GeneEncoder(len(vocab), d_model, vocab[config["pad_token"]])
        self.value_encoder = ContinuousValueEncoder(d_model, float(config["dropout"]))
        layer = EncoderLayer(
            d_model,
            int(config["nheads"]),
            int(config["d_hid"]),
            float(config["dropout"]),
        )
        self.transformer_encoder = TransformerEncoder(layer, int(config["nlayers"]))

    def forward(self, gene_ids, values, padding_mask):
        total = self.encoder(gene_ids) + self.value_encoder(values)
        return self.transformer_encoder(total, src_key_padding_mask=padding_mask)


_MAX_SCGPT_JSON_BYTES = 10 * 1024 * 1024


def _load_capped_json(path: Path):
    """Load a small JSON file under a cap, refusing duplicates.

    The checkpoint itself is loaded with weights_only=True and has
    no hash pin. That limit stays. These JSON files at least cannot
    force an unbounded allocation or hide a duplicate key.
    """
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as error:
        raise ValueError(f"scGPT metadata could not be read: {path.name}") from error
    with os.fdopen(fd, "rb") as handle:
        if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
            raise ValueError(f"scGPT metadata is not a regular file: {path.name}")
        raw = handle.read(_MAX_SCGPT_JSON_BYTES + 1)
    if len(raw) > _MAX_SCGPT_JSON_BYTES:
        raise ValueError(f"scGPT metadata exceeds the size cap: {path.name}")

    def reject_duplicates(pairs):
        data = {}
        for key, value in pairs:
            if key in data:
                raise ValueError(f"duplicate JSON key in {path.name}")
            data[key] = value
        return data

    def reject_constant(value):
        raise ValueError(f"non standard JSON constant in {path.name}")

    try:
        return json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant)
    except RecursionError as error:
        raise ValueError(f"scGPT metadata JSON is nested too deeply: {path.name}") from error
    except (ValueError, UnicodeDecodeError) as error:
        raise ValueError(f"scGPT metadata JSON could not be parsed: {path.name}") from error


def load_scgpt(model_dir: Path):
    model_dir = Path(model_dir)
    config = _load_capped_json(model_dir / "args.json")
    vocab = _load_capped_json(model_dir / "vocab.json")
    if not isinstance(config, dict):
        raise ValueError("scGPT args.json must be a JSON object")
    if not isinstance(vocab, dict) or not all(
            isinstance(key, str)
            and isinstance(value, int) and not isinstance(value, bool)
            for key, value in vocab.items()):
        raise ValueError("scGPT vocab.json must map gene names to integer token ids")
    model = ScGPTEncoder(config, vocab)
    state = torch.load(
        model_dir / "best_model.pt", map_location="cpu", weights_only=True
    )
    prefixes = ("encoder.", "value_encoder.", "transformer_encoder.")
    encoder_state = {k: v for k, v in state.items() if k.startswith(prefixes)}
    missing, unexpected = model.load_state_dict(encoder_state, strict=False)
    if missing or unexpected:
        raise ValueError(f"checkpoint mismatch missing={missing} unexpected={unexpected}")
    ignored = sorted(k for k in state if not k.startswith(prefixes))
    model.eval()
    info = {
        "checkpoint_tensors": len(state),
        "encoder_tensors_loaded": len(encoder_state),
        "ignored_non_encoder_tensors": ignored,
        "parameters_loaded": int(sum(p.numel() for p in model.parameters())),
        "vocab_size": len(vocab),
        "config": config,
    }
    return model, vocab, config, info


def digitize_deterministic(values: np.ndarray, bins: np.ndarray, rng: np.random.Generator):
    left = np.digitize(values, bins)
    right = np.digitize(values, bins, right=True)
    digits = rng.random(len(values)) * (right - left) + left
    return np.ceil(digits).astype(np.int64)


def bin_expression(values: np.ndarray, n_bins: int, rng: np.random.Generator):
    if isinstance(n_bins, bool) or not isinstance(n_bins, int) or n_bins < 2:
        raise ValueError("n_bins must be an integer of at least 2")
    values = np.asarray(values, dtype=float)
    if values.ndim != 1:
        raise ValueError("expression values must be one dimensional")
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("expression values must be finite and non negative")
    if len(values) == 0 or values.max() == 0:
        return np.zeros(len(values), dtype=np.int64)
    bins = np.quantile(values, np.linspace(0, 1, n_bins - 1))
    digits = digitize_deterministic(values, bins, rng)
    if digits.min() < 1 or digits.max() > n_bins - 1:
        raise ValueError("binned expression outside expected range")
    return digits


def collapse_to_vocab(X, gene_names: list[str], vocab: dict[str, int]):
    """Sum duplicate gene symbols and keep vocabulary genes only."""
    if len(set(vocab.values())) != len(vocab):
        raise ValueError("vocabulary token ids must be unique")
    if any(
        isinstance(token, bool) or not isinstance(token, int) or token < 0
        for token in vocab.values()
    ):
        raise ValueError("vocabulary token ids must be non negative integers")
    if X.ndim != 2 or X.shape[1] != len(gene_names):
        raise ValueError("count matrix columns must match gene_names")
    data = np.asarray(X.data if sparse.issparse(X) else X, dtype=float)
    if not np.all(np.isfinite(data)) or np.any(data < 0):
        raise ValueError("counts must be finite and non negative")
    symbol_to_columns: dict[str, list[int]] = {}
    for idx, symbol in enumerate(gene_names):
        if symbol in vocab:
            symbol_to_columns.setdefault(symbol, []).append(idx)
    symbols = sorted(symbol_to_columns, key=lambda symbol: vocab[symbol])
    rows = []
    cols = []
    data = []
    for out_idx, symbol in enumerate(symbols):
        for in_idx in symbol_to_columns[symbol]:
            rows.append(in_idx)
            cols.append(out_idx)
            data.append(1.0)
    transform = sparse.csr_matrix(
        (data, (rows, cols)), shape=(len(gene_names), len(symbols))
    )
    collapsed = (X @ transform).tocsr()
    info = {
        "input_gene_columns": len(gene_names),
        "unique_input_symbols": len(set(gene_names)),
        "vocab_gene_columns": int(sum(symbol in vocab for symbol in gene_names)),
        "unique_vocab_symbols_retained": len(symbols),
        "duplicate_symbol_columns_collapsed": int(
            sum(len(v) - 1 for v in symbol_to_columns.values())
        ),
    }
    return collapsed, symbols, info


def embed_collapsed_counts(
    collapsed,
    symbols: list[str],
    model: ScGPTEncoder,
    vocab: dict[str, int],
    config: dict,
    batch_size: int = 16,
    max_length: int = 1200,
    seed: int = 20261220,
    row_indices=None,
    log=None,
):
    """Embed vocabulary-collapsed counts preserving global row indices.

    Checkpointed callers pass the original selected-cell row index for
    every supplied row. Seeded binning and gene sampling therefore do
    not change when a run resumes from a later checkpoint.
    """
    for name, value, minimum in (
        ("batch_size", batch_size, 1),
        ("max_length", max_length, 2),
        ("seed", seed, 0),
    ):
        if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
            raise ValueError(f"{name} must be an integer of at least {minimum}")
    collapsed = collapsed.tocsr()
    if collapsed.shape[0] == 0:
        raise ValueError("no cells to embed")
    if collapsed.shape[1] != len(symbols):
        raise ValueError("collapsed columns must match symbols")
    if any(symbol not in vocab for symbol in symbols):
        raise ValueError("all collapsed symbols must be in vocabulary")
    if row_indices is None:
        row_indices = np.arange(collapsed.shape[0], dtype=np.int64)
    row_indices = np.asarray(row_indices)
    if row_indices.ndim != 1 or len(row_indices) != collapsed.shape[0]:
        raise ValueError("row_indices must have one entry per cell")
    if row_indices.dtype.kind not in "iu" or np.any(row_indices < 0):
        raise ValueError("row_indices must be non negative integers")
    if len(set(row_indices.tolist())) != len(row_indices):
        raise ValueError("row_indices must be unique")
    data = np.asarray(collapsed.data, dtype=float)
    if not np.all(np.isfinite(data)) or np.any(data < 0):
        raise ValueError("counts must be finite and non negative")

    gene_ids = np.array([vocab[symbol] for symbol in symbols], dtype=np.int64)
    pad_id = vocab[config["pad_token"]]
    cls_id = vocab["<cls>"]
    pad_value = float(config["pad_value"])
    n_bins = int(config["n_bins"])
    embeddings = np.zeros((collapsed.shape[0], int(config["embsize"])), dtype=np.float32)
    detected = np.zeros(collapsed.shape[0], dtype=np.int64)
    retained = np.zeros(collapsed.shape[0], dtype=np.int64)
    order = np.argsort(-np.diff(collapsed.indptr), kind="stable")

    with torch.no_grad():
        for start in range(0, collapsed.shape[0], batch_size):
            stop = min(start + batch_size, collapsed.shape[0])
            batch_rows = order[start:stop]
            sequences = []
            values_list = []
            for local_idx in batch_rows:
                row = collapsed[local_idx]
                nz = row.indices
                counts = row.data.astype(float)
                detected[local_idx] = len(nz)
                if len(nz) == 0:
                    raise ValueError(
                        f"cell {int(row_indices[local_idx])} has no vocabulary genes detected"
                    )
                if not np.all(np.isfinite(counts)) or np.any(counts <= 0):
                    raise ValueError(
                        f"cell {int(row_indices[local_idx])} has non positive counts"
                    )
                normalized = np.log1p(counts / counts.sum() * 10000.0)
                rng = np.random.default_rng(seed + int(row_indices[local_idx]))
                binned = bin_expression(normalized, n_bins, rng)
                genes = gene_ids[nz]
                if len(genes) > max_length - 1:
                    chosen = np.sort(
                        rng.choice(len(genes), size=max_length - 1, replace=False)
                    )
                    genes = genes[chosen]
                    binned = binned[chosen]
                retained[local_idx] = len(genes)
                sequences.append(np.concatenate([[cls_id], genes]))
                values_list.append(np.concatenate([[pad_value], binned.astype(float)]))
            seq_len = max(len(seq) for seq in sequences)
            gene_batch = np.full((stop - start, seq_len), pad_id, dtype=np.int64)
            value_batch = np.full((stop - start, seq_len), pad_value, dtype=np.float32)
            for i, (genes, values) in enumerate(zip(sequences, values_list)):
                gene_batch[i, : len(genes)] = genes
                value_batch[i, : len(values)] = values
            gene_tensor = torch.from_numpy(gene_batch)
            value_tensor = torch.from_numpy(value_batch)
            padding_mask = gene_tensor.eq(pad_id)
            output = model(gene_tensor, value_tensor, padding_mask)
            cls = output[:, 0, :].cpu().numpy()
            norms = np.linalg.norm(cls, axis=1, keepdims=True)
            if not np.all(np.isfinite(cls)) or np.any(norms == 0):
                raise ValueError("non finite or zero scGPT embedding")
            embeddings[batch_rows] = cls / norms
            if log and (stop == collapsed.shape[0] or stop % 256 < batch_size):
                log(f"embedded {stop} of {collapsed.shape[0]} cells")
    info = {
        "cells": int(collapsed.shape[0]),
        "embedding_dim": int(embeddings.shape[1]),
        "detected_vocab_genes_per_cell": {
            "min": int(np.min(detected)),
            "median": float(np.median(detected)),
            "max": int(np.max(detected)),
        },
        "retained_genes_per_cell": {
            "min": int(np.min(retained)),
            "median": float(np.median(retained)),
            "max": int(np.max(retained)),
        },
        "cells_sampled_to_max_length": int(
            np.sum(detected > max_length - 1)
        ),
        "preprocessing": "duplicate symbols summed, vocabulary genes only, total count normalize 10000, log1p, per cell quantile binning into 51 bins, CLS token, seeded gene sampling above 1199 detected vocabulary genes, CLS embedding L2 normalized",
        "seed": seed,
        "batch_size": batch_size,
        "max_length": max_length,
        "row_indices_sha256": hashlib.sha256(
            np.ascontiguousarray(row_indices, dtype=np.int64).tobytes()
        ).hexdigest(),
    }
    return embeddings, info, detected, retained


def embed_counts(
    X,
    gene_names: list[str],
    model: ScGPTEncoder,
    vocab: dict[str, int],
    config: dict,
    batch_size: int = 8,
    max_length: int = 1200,
    seed: int = 20261220,
    log=None,
):
    collapsed, symbols, mapping_info = collapse_to_vocab(X, gene_names, vocab)
    embeddings, info, _, _ = embed_collapsed_counts(
        collapsed,
        symbols,
        model,
        vocab,
        config,
        batch_size=batch_size,
        max_length=max_length,
        seed=seed,
        log=log,
    )
    return embeddings, {**mapping_info, **info}
