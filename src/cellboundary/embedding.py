"""Shared Geneformer embedding extraction with on-disk checkpointing."""
import hashlib, json, os, stat, tempfile, time
from pathlib import Path
import numpy as np

from .geneformer import collapse_columns, tokenize_cells, pad_batch, mean_pool, load_dictionaries

MODEL_DIR = Path(__file__).resolve().parents[2] / "data/raw/cb004"
EMBEDDING_WIDTH = 256


def _require_foundation_stack():
    """Import the optional foundation stack or say plainly it is absent.

    Geneformer extraction needs torch, transformers and safetensors.
    The core package and current CI do not install them, so absence
    is a clear optional-dependency error, not a broken install.
    """
    try:
        import torch
        from transformers import BertConfig, BertForMaskedLM
        from safetensors.torch import load_file
    except ImportError as error:
        raise ImportError(
            "Geneformer extraction needs the optional foundation "
            f"stack, and {error.name} is not installed. Install the "
            "foundation extra to run it. The core preflight checks "
            "do not need it.") from error
    return torch, BertConfig, BertForMaskedLM, load_file


def load_model(model_dir=MODEL_DIR):
    torch, BertConfig, BertForMaskedLM, load_file = (
        _require_foundation_stack())
    cfg = BertConfig.from_pretrained(str(Path(model_dir) / "Geneformer-V1-10M_config.json"))
    model = BertForMaskedLM(cfg)
    sd = load_file(str(Path(model_dir) / "Geneformer-V1-10M_model.safetensors"))
    incompatible = model.load_state_dict(sd, strict=False)
    # cls.predictions.decoder weight/bias are tied to word embeddings in
    # transformers and absent from the checkpoint by design; position_ids is
    # a buffer. Anything else missing/unexpected is a hard error.
    allowed_missing = {"cls.predictions.decoder.weight", "cls.predictions.decoder.bias"}
    if set(incompatible.missing_keys) - allowed_missing:
        raise RuntimeError(f"Missing weights: {incompatible.missing_keys}")
    if set(incompatible.unexpected_keys) - {"bert.embeddings.position_ids"}:
        raise RuntimeError(f"Unexpected weights: {incompatible.unexpected_keys}")
    model.eval()
    torch.set_num_threads(4)
    return model


def embed_sequences(model, seqs, batch_size=16, log=print):
    torch = _require_foundation_stack()[0]
    order = np.argsort([len(s) for s in seqs], kind="stable")
    emb = np.zeros((len(seqs), EMBEDDING_WIDTH), dtype=np.float32)
    t0 = time.time()
    for start in range(0, len(order), batch_size):
        idx = order[start:start + batch_size]
        ids, mask = pad_batch([seqs[i] for i in idx])
        with torch.no_grad():
            hidden = model.bert(input_ids=torch.tensor(ids),
                                attention_mask=torch.tensor(mask)).last_hidden_state.numpy()
        emb[idx] = mean_pool(hidden, mask).astype(np.float32)
        if start % (batch_size * 50) == 0:
            log(f"embedded {min(start + batch_size, len(order))}/{len(order)} "
                f"elapsed {time.time() - t0:.0f}s")
    if not np.isfinite(emb).all():
        raise RuntimeError("Non-finite embeddings")
    return emb, time.time() - t0


def _validated_tokens(seq):
    tokens = np.asarray(seq)
    if tokens.ndim != 1:
        raise ValueError("each sequence must be 1D token ids")
    # Reject floats and bools outright. Casting 1.9 to int64 would give it the
    # same cache key as token 1 and could reuse embeddings for other input.
    if tokens.dtype.kind not in "iu":
        raise ValueError("each sequence must contain integer token ids")
    if tokens.size and int(tokens.min()) < 0:
        raise ValueError("token ids must be non-negative")
    return tokens.astype(np.int64, copy=False)


def embedding_cache_key(seqs, kept_genes, shape, cache_key_extra=""):
    """Hash every token sequence and kept gene so distinct inputs that share
    a shape or a prefix can never reuse stale cached embeddings."""
    shape = tuple(shape)
    if len(shape) != 2 or any(
            isinstance(v, bool) or not isinstance(v, (int, np.integer)) or v < 0
            for v in shape):
        raise ValueError("shape must be two non-negative integers")
    kept_genes = list(kept_genes)
    if any(not isinstance(g, str) for g in kept_genes):
        raise ValueError("kept_genes must be strings")
    if not isinstance(cache_key_extra, str):
        raise ValueError("cache_key_extra must be a string")
    digest = hashlib.sha256()
    digest.update(json.dumps(
        {"shape": [int(v) for v in shape], "kept_genes": kept_genes,
         "extra": cache_key_extra}, sort_keys=True).encode())
    for seq in seqs:
        tokens = _validated_tokens(seq)
        digest.update(len(tokens).to_bytes(8, "little"))
        digest.update(tokens.tobytes())
    return digest.hexdigest()


def _validated_embeddings(emb, rows):
    emb = np.asarray(emb)
    if emb.ndim != 2 or emb.shape != (rows, EMBEDDING_WIDTH):
        raise ValueError(
            f"embeddings must have shape ({rows}, {EMBEDDING_WIDTH}); "
            f"got {emb.shape}")
    if emb.dtype.kind not in "fiu" or not np.isfinite(emb).all():
        raise ValueError("embeddings must be finite real numbers")
    return emb


def load_embeddingsedding_cache(artifact_pathath, key, rows):
    """Return cached embeddings only if the file is intact and matches.

    A corrupt, truncated, wrong width, non-finite or mismatched cache is a
    miss so the caller recomputes instead of trusting bad evidence.
    """
    try:
        # Bound the cache file by the embedding it claims to hold,
        # and never unpickle cache contents.
        cache_path = Path(artifact_pathath)
        if cache_path.is_symlink() or not cache_path.is_file():
            return None
        if cache_path.stat().st_size > rows * EMBEDDING_WIDTH * 8 + 10 * 1024 * 1024:
            return None
        with np.load(artifact_pathath, allow_pickle=False) as z:
            if str(z["cache_key"]) != key:
                return None
            return _validated_embeddings(z["emb"], rows)
    except Exception:
        return None


def save_embeddingsedding_cache(artifact_pathath, emb, key, rows):
    """Write the cache atomically so an interrupted run cannot leave a
    truncated file that a later run reads as a complete checkpoint."""
    emb = _validated_embeddings(emb, rows)
    artifact_pathath = Path(artifact_pathath)
    artifact_pathath.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=artifact_pathath.parent, prefix=artifact_pathath.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            np.savez_compressed(handle, emb=emb, cache_key=key)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, artifact_pathath)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except FileNotFoundError:
            pass
        raise


def embed_cohort(X, gene_ids, artifact_pathath, model=None, batch_size=16, log=print,
                 seq_transform=None, cache_key_extra=""):
    """Tokenize + embed all rows of X (counts), with npz checkpoint cache.

    seq_transform: optional callable(list_of_seqs, kept_gene_ids, token_dict)
    returning transformed seqs (for in-silico deletion experiments); its
    identity must be reflected in cache_key_extra.
    """
    artifact_pathath = Path(artifact_pathath)
    token, median, mapping = load_dictionaries(MODEL_DIR)
    Xc, kept, collapse_stats = collapse_columns(X, gene_ids, token, mapping)
    totals = np.asarray(X.sum(1)).ravel()
    seqs, tok_stats = tokenize_cells(Xc, totals, kept, token, median)
    if seq_transform is not None:
        seqs = seq_transform(seqs, kept, token)
    key = embedding_cache_key(seqs, kept, X.shape, cache_key_extra)
    if artifact_pathath.exists():
        cached = load_embeddingsedding_cache(artifact_pathath, key, X.shape[0])
        if cached is not None:
            log(f"embedding saved artifact found {artifact_pathath.name}")
            return cached, {"collapse": collapse_stats, "tokenization": tok_stats,
                            "artifacts": "hit", "cache_key": key, "kept_genes": kept}
        log(f"embedding cache unusable {artifact_pathath.name}; recomputing")
    if model is None:
        model = load_model()
    emb, secs = embed_sequences(model, seqs, batch_size=batch_size, log=log)
    save_embeddingsedding_cache(artifact_pathath, emb, key, X.shape[0])
    return emb, {"collapse": collapse_stats, "tokenization": tok_stats,
                 "artifacts": "miss", "cache_key": key, "kept_genes": kept,
                 "inference_seconds": secs}
