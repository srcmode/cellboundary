"""Shared Geneformer embedding extraction with on-disk checkpointing."""
import hashlib, json, os, stat, tempfile, time
from pathlib import Path
import numpy as np

from .geneformer import (
    PINNED_DICTIONARY_SHA256, collapse_columns, tokenize_cells,
    pad_batch, mean_pool, load_dictionaries)

MODEL_DIR = Path(__file__).resolve().parents[2] / "data/raw/cb004"
EMBEDDING_WIDTH = 256

# Pins recorded in the experiment model manifest for Geneformer
# V1 10M. A different checkpoint needs its own pins passed by the
# caller. There is no silent unpinned load path.
PINNED_GENEFORMER_SHA256 = {
    "Geneformer-V1-10M_config.json":
        "9cf69ca3bdb0215c4188b54c451b6f02adfe68b8f66011a57d0f32845133fd4b",
    "Geneformer-V1-10M_model.safetensors":
        "a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14",
}
_MAX_CONFIG_BYTES = 1024 * 1024
_MAX_MODEL_BYTES = 512 * 1024 * 1024


def _read_regular_file_capped(path, max_bytes, label):
    path = Path(path)
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as error:
        raise ValueError(f"{label} could not be read: {path.name}") from error
    with os.fdopen(fd, "rb") as handle:
        info = os.fstat(handle.fileno())
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{label} is not a regular file: {path.name}")
        if info.st_size > max_bytes:
            raise ValueError(
                f"{label} is {info.st_size} bytes, above the "
                f"{max_bytes} byte cap: {path.name}")
        data = handle.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise ValueError(f"{label} exceeds the size cap: {path.name}")
    return data


def _check_pin(name, pin):
    if not isinstance(pin, str) or len(pin) != 64 or any(
            char not in "0123456789abcdef" for char in pin):
        raise ValueError(f"pin for {name} must be 64 lower case hex characters")


def validate_geneformer_config(config):
    """Range check the BERT config before model allocation."""
    if not isinstance(config, dict):
        raise ValueError("Geneformer config must be a JSON object")

    def integer(name, low, high):
        value = config.get(name)
        if isinstance(value, bool) or not isinstance(value, int) \
                or not low <= value <= high:
            raise ValueError(
                f"Geneformer config {name} must be an integer "
                f"from {low} to {high}")
        return value

    hidden = integer("hidden_size", 1, 4096)
    integer("num_hidden_layers", 1, 64)
    heads = integer("num_attention_heads", 1, 64)
    integer("vocab_size", 1, 200000)
    integer("max_position_embeddings", 1, 16384)
    integer("intermediate_size", 1, 16384)
    if hidden % heads != 0:
        raise ValueError(
            "Geneformer config hidden_size must be a multiple of "
            "num_attention_heads")
    return config


def model_identity_digest(model_dir=MODEL_DIR, expected_sha256=None):
    """Digest binding model, config and dictionary identity.

    The embedding cache key includes this digest, so embeddings
    from one set of weights can never be reused for another.
    Returns None when a file is missing or does not match its
    pin, in which case no cache hit is allowed.
    """
    pins = dict(PINNED_GENEFORMER_SHA256)
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, dict) or set(expected_sha256) != set(pins):
            raise ValueError(
                "expected_sha256 must pin the Geneformer config and model files")
        pins = dict(expected_sha256)
    digest = hashlib.sha256()
    try:
        for name in sorted(pins):
            _check_pin(name, pins[name])
            cap = _MAX_CONFIG_BYTES if name.endswith(".json") else _MAX_MODEL_BYTES
            data = _read_regular_file_capped(
                Path(model_dir) / name, cap, "Geneformer model file")
            actual = hashlib.sha256(data).hexdigest()
            if actual != pins[name]:
                return None
            digest.update(name.encode())
            digest.update(bytes.fromhex(actual))
        for name in sorted(PINNED_DICTIONARY_SHA256):
            digest.update(name.encode())
            digest.update(bytes.fromhex(PINNED_DICTIONARY_SHA256[name]))
    except (OSError, ValueError):
        return None
    return digest.hexdigest()


def _require_foundation_stack():
    """Import the optional foundation stack or say plainly it is absent.

    Geneformer extraction needs torch, transformers and safetensors.
    The core package and current CI do not install them, so absence
    is a clear optional-dependency error, not a broken install.
    """
    try:
        import torch
        from transformers import BertConfig, BertForMaskedLM
        from safetensors.torch import load as load_safetensors_bytes
    except ImportError as error:
        raise ImportError(
            "Geneformer extraction needs the optional foundation "
            f"stack, and {error.name} is not installed. Install the "
            "foundation extra to run it. The core preflight checks "
            "do not need it.") from error
    return torch, BertConfig, BertForMaskedLM, load_safetensors_bytes


def load_model(model_dir=MODEL_DIR, expected_sha256=None,
               max_model_bytes=_MAX_MODEL_BYTES):
    """Load the pinned Geneformer weights from hashed bytes.

    Config ranges are checked before allocation, and the bytes
    hashed are the bytes handed to the safetensors loader.
    """
    torch, BertConfig, BertForMaskedLM, load_safetensors_bytes = (
        _require_foundation_stack())
    pins = dict(PINNED_GENEFORMER_SHA256)
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, dict) or set(expected_sha256) != set(pins):
            raise ValueError(
                "expected_sha256 must pin the Geneformer config and model files")
        pins = dict(expected_sha256)
    for name, pin in pins.items():
        _check_pin(name, pin)
    if isinstance(max_model_bytes, bool) or not isinstance(
            max_model_bytes, int) or max_model_bytes <= 0:
        raise ValueError("max_model_bytes must be a positive integer")
    config_name = "Geneformer-V1-10M_config.json"
    model_name = "Geneformer-V1-10M_model.safetensors"
    config_bytes = _read_regular_file_capped(
        Path(model_dir) / config_name, _MAX_CONFIG_BYTES,
        "Geneformer config")
    if hashlib.sha256(config_bytes).hexdigest() != pins[config_name]:
        raise ValueError(
            "Geneformer config SHA-256 does not match the pinned "
            "digest. Refusing to load it.")

    def reject_duplicates(pairs):
        data = {}
        for key, value in pairs:
            if key in data:
                raise ValueError("duplicate JSON key in Geneformer config")
            data[key] = value
        return data

    def reject_constant(value):
        raise ValueError("non standard JSON constant in Geneformer config")

    try:
        config = json.loads(
            config_bytes.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant)
    except (ValueError, UnicodeDecodeError, RecursionError) as error:
        raise ValueError("Geneformer config JSON could not be parsed") from error
    validate_geneformer_config(config)
    model_bytes = _read_regular_file_capped(
        Path(model_dir) / model_name, max_model_bytes,
        "Geneformer model")
    if hashlib.sha256(model_bytes).hexdigest() != pins[model_name]:
        raise ValueError(
            "Geneformer model SHA-256 does not match the pinned "
            "digest. Refusing to load it.")
    cfg = BertConfig.from_dict(config)
    model = BertForMaskedLM(cfg)
    sd = load_safetensors_bytes(model_bytes)
    incompatible = model.load_state_dict(sd, strict=False)
    # cls.predictions.decoder weight/bias are tied to word embeddings in
    # transformers and absent from the checkpoint by design. position_ids is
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


def embedding_cache_key(seqs, kept_genes, shape, cache_key_extra="",
                        model_digest=None):
    """Hash token sequences, kept genes and model identity.

    Distinct inputs that share a shape or a prefix can never reuse
    stale cached embeddings, and neither can the same input under
    different model weights, config or dictionaries.
    """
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
    if model_digest is not None:
        _check_pin("model_digest", model_digest)
    digest = hashlib.sha256()
    digest.update(json.dumps(
        {"shape": [int(v) for v in shape], "kept_genes": kept_genes,
         "extra": cache_key_extra,
         "model_digest": model_digest or ""}, sort_keys=True).encode())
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
                 seq_transform=None, cache_key_extra="",
                 model_dir=MODEL_DIR, model_digest=None):
    """Tokenize + embed all rows of X (counts), with npz checkpoint cache.

    seq_transform: optional callable(list_of_seqs, kept_gene_ids, token_dict)
    returning transformed seqs (for in-silico deletion experiments). Its
    identity must be reflected in cache_key_extra.
    """
    artifact_pathath = Path(artifact_pathath)
    token, median, mapping = load_dictionaries(model_dir)
    Xc, kept, collapse_stats = collapse_columns(X, gene_ids, token, mapping)
    totals = np.asarray(X.sum(1)).ravel()
    seqs, tok_stats = tokenize_cells(Xc, totals, kept, token, median)
    if seq_transform is not None:
        seqs = seq_transform(seqs, kept, token)
    if model_digest is None:
        model_digest = model_identity_digest(model_dir)
    if model is not None and model_digest is None:
        raise ValueError(
            "a caller supplied model needs model_digest naming its "
            "weights, config and dictionaries, so cached embeddings "
            "cannot be reused across models")
    key = embedding_cache_key(
        seqs, kept, X.shape, cache_key_extra, model_digest=model_digest)
    if model_digest is not None and artifact_pathath.exists():
        cached = load_embeddingsedding_cache(artifact_pathath, key, X.shape[0])
        if cached is not None:
            log(f"embedding saved artifact found {artifact_pathath.name}")
            return cached, {"collapse": collapse_stats, "tokenization": tok_stats,
                            "artifacts": "hit", "cache_key": key, "kept_genes": kept,
                            "model_digest": model_digest}
        log(f"embedding cache unusable {artifact_pathath.name}; recomputing")
    if model is None:
        if model_digest is None:
            raise ValueError(
                "Geneformer model files are missing or do not match "
                "the pinned digests. Refusing to embed or reuse cache.")
        model = load_model(model_dir)
    emb, secs = embed_sequences(model, seqs, batch_size=batch_size, log=log)
    save_embeddingsedding_cache(artifact_pathath, emb, key, X.shape[0])
    return emb, {"collapse": collapse_stats, "tokenization": tok_stats,
                 "artifacts": "miss", "cache_key": key, "kept_genes": kept,
                 "model_digest": model_digest,
                 "inference_seconds": secs}
