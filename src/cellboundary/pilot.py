"""Deterministic CB-004 pilot cell selection, shared by CB-005..CB-008."""
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]


def pilot_indices(y, donors, cap, seed):
    y = np.asarray(y); donors = np.asarray(donors)
    if isinstance(cap, bool) or int(cap) != cap or cap < 1:
        raise ValueError(f"cap must be a positive integer; got {cap!r}")
    if y.ndim != 1 or donors.ndim != 1 or len(y) != len(donors) or len(y) == 0:
        raise ValueError(
            f"y and donors must be non-empty 1D arrays of equal length; "
            f"got {y.shape} and {donors.shape}")
    rng = np.random.default_rng(seed)
    chosen = []
    for d in sorted(set(donors.tolist())):
        for lab in sorted(set(y.tolist())):
            idx = np.where((donors == d) & (y == lab))[0]
            if len(idx) > cap:
                idx = np.sort(rng.choice(idx, size=cap, replace=False))
            chosen.extend(idx.tolist())
    return np.sort(np.array(chosen, dtype=np.int64))


def load_pilot(cohort, cap=50, seed=20261220):
    """Returns dict with counts X (pilot rows), y, meta, gene_ids, gene_names,
    full-row indices, and Geneformer embeddings from CB-004 artifacts."""
    if cohort == "kang":
        from .kang import load_kang_control
        X, y, meta, gene_names, gene_ids, manifest = load_kang_control(ROOT / "data/raw/cb002")
    elif cohort == "wilk":
        from .wilk import load_wilk_healthy
        X, y, meta, gene_names, gene_ids, manifest = load_wilk_healthy(ROOT / "data/raw/cb003")
    else:
        raise ValueError(cohort)
    donors = meta["donor"].values.astype(str)
    idx = pilot_indices(y, donors, cap, seed)
    emb = np.load(ROOT / "experiments/CB-004/embeddings_pilot.npz")[cohort]
    if emb.shape[0] != len(idx):
        raise ValueError(f"Embedding/pilot mismatch {emb.shape} vs {len(idx)}")
    return {"X": X[idx], "y": y[idx], "meta": meta.iloc[idx].reset_index(drop=True),
            "donors": donors[idx], "gene_ids": gene_ids, "gene_names": gene_names,
            "idx": idx, "emb": emb, "manifest": manifest, "cohort": cohort}
