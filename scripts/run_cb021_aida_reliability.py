#!/usr/bin/env python3
"""CB021: AIDA reliability analysis of saved CB018 artifacts.

Post hoc exploratory. No foundation-model inference, no download, no new
selection. Linear heads are refit on saved frozen embeddings and saved
counts only to obtain honest nested-donor inner probabilities; outer
probabilities are the saved CB018 leave-one-donor-out probabilities.
Design frozen in docs/preregistrations/cb021_aida_reliability.md.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import platform
import resource
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize_scalar
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.experiment import log_normalize, select_genes  # noqa: E402
from cellboundary.metrics import classification_metrics, expected_calibration_error  # noqa: E402

CB018 = ROOT / "experiments" / "CB-018-cb015-corrected-b-sensitivity"
OUT = ROOT / "experiments" / "CB-021-aida-reliability"
PREREG = ROOT / "docs" / "preregistrations" / "cb021_aida_reliability.md"
PREREG_SHA256 = "c1921b890f8516eb29521afa9feddce553f1a21c2861488595007d26e0b64ca7"
INPUT_SHA256 = {
    "probabilities_full.npz": "d089dbd179fc281c0a3ff4fbbffab1337ea1503ffc348b033fdd6c8e76d3be31",
    "embeddings.npz": "885f80a2e57f5144e36a2967c19f3e91abbe1d4fa2fa4a5722746a7dfb2c7b14",
    "sampling_manifest.csv.gz": "efa60be1a12c15115255edb16f4e3cac9f15145f34da7c1cccaa405717c830c3",
    "selected_counts.npz": "c8020c131f6ff1e849252fd516677fe9d3293731ee79dbde955cc2ee6477d735",
}
METHODS = ["scgpt", "geneformer", "logistic"]
FOUNDATION = ["scgpt", "geneformer"]
GEOMETRY_FEATURES = ["knn_pred_purity", "knn_mean_cosine", "centroid_margin",
                     "pred_centroid_cosine", "embeddings_norm", "donor_centroid_cosine"]
GEOMETRY_SIGNS = {"knn_pred_purity": -1, "knn_mean_cosine": -1, "centroid_margin": 1,
                  "pred_centroid_cosine": -1, "embeddings_norm": 1, "donor_centroid_cosine": -1}
CFG = {"alpha_primary": 0.10, "alpha_secondary": 0.05, "knn_k": 15,
       "coverages": [0.50, 0.80, 0.90, 0.95], "bootstrap_replicates": 2000,
       "bootstrap_seed": 20261222, "temperature_log_bounds": [-2.0, 3.0],
       "mondrian_min_inner_cells": 20}

LOG_LINES: list[str] = []


def log(msg: str) -> None:
    line = f"{datetime.now(timezone.utc).isoformat()} {msg}"
    print(line, flush=True)
    LOG_LINES.append(line)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sanitize(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if np.isfinite(v) else ("inf" if v > 0 else "-inf" if v < 0 else None)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def write_json(name: str, obj) -> None:
    (OUT / name).write_text(json.dumps(sanitize(obj), indent=2, sort_keys=False) + "\n")


def temperature_scale(proba: np.ndarray, temperature: float) -> np.ndarray:
    proba = np.asarray(proba, dtype=np.float64)
    if not np.isfinite(temperature) or temperature <= 0:
        raise ValueError(f"temperature must be finite and positive; got {temperature!r}")
    logits = np.log(np.clip(proba, 1e-15, 1.0)) / temperature
    logits -= logits.max(1, keepdims=True)
    e = np.exp(logits)
    return e / e.sum(1, keepdims=True)


def fit_temperature(proba: np.ndarray, y_idx: np.ndarray) -> float:
    def nll(log_t: float) -> float:
        p = temperature_scale(proba, float(np.exp(log_t)))
        return float(-np.log(np.clip(p[np.arange(len(y_idx)), y_idx], 1e-15, 1.0)).mean())

    res = minimize_scalar(nll, bounds=tuple(CFG["temperature_log_bounds"]), method="bounded")
    if not res.success:
        raise RuntimeError(f"temperature optimization failed: {res.message}")
    return float(np.exp(res.x))


def conformal_quantile(scores: np.ndarray, alpha: float) -> float:
    """Finite-sample corrected split-conformal quantile.

    k-th smallest score with k = ceil((n + 1) * (1 - alpha)); infinity
    when k > n. Deliberately not np.quantile(method='higher'), which
    returns one rank more conservative.
    """
    scores = np.asarray(scores, dtype=np.float64)
    if scores.ndim != 1 or len(scores) == 0 or not np.all(np.isfinite(scores)):
        raise ValueError("scores must be a non-empty finite 1D array")
    if not 0 < alpha < 1:
        raise ValueError(f"alpha must lie in (0, 1); got {alpha!r}")
    n = len(scores)
    k = int(np.ceil((n + 1) * (1 - alpha) - 1e-12))
    if k > n:
        return float("inf")
    return float(np.sort(scores)[max(k, 1) - 1])


def selective_rows(correct: np.ndarray, score: np.ndarray, coverages) -> list[dict]:
    """Selective accuracy retaining highest scores; stable tie order is
    ascending row position, which is ascending selected_row_index."""
    order = np.argsort(-np.asarray(score, dtype=np.float64), kind="stable")
    ranked_correct = np.asarray(correct, dtype=bool)[order]
    rows = []
    for coverage in coverages:
        k = int(np.ceil(coverage * len(correct)))
        rows.append({"coverage_nominal": float(coverage), "retained": k,
                     "coverage_realized": k / len(correct),
                     "selective_accuracy": float(ranked_correct[:k].mean()),
                     "retained_errors": int((~ranked_correct[:k]).sum())})
    return rows


def risk_coverage(correct: np.ndarray, score: np.ndarray):
    order = np.argsort(-np.asarray(score, dtype=np.float64), kind="stable")
    ranked_correct = np.asarray(correct, dtype=bool)[order]
    cum_errors = np.cumsum(~ranked_correct)
    retained = np.arange(1, len(correct) + 1)
    risk = cum_errors / retained
    return retained, retained / len(correct), 1.0 - risk, risk, float(risk.mean())


def geometry_block(emb: np.ndarray, y_idx: np.ndarray, pred: np.ndarray,
                   test_idx: np.ndarray, ref_idx: np.ndarray, n_classes: int,
                   k: int = 15) -> np.ndarray:
    """CB-008 geometry features for test cells against a reference set.

    Reference labels are training-donor labels; the test cell contributes
    only its predicted label. Caller controls donor exclusion.
    """
    emb = np.asarray(emb, dtype=np.float64)
    norms = np.linalg.norm(emb, axis=1)
    if np.any(norms == 0):
        raise ValueError("zero-norm embedding has no cosine geometry")
    normed = emb / norms[:, None]
    if k > len(ref_idx):
        raise ValueError(f"k={k} exceeds reference size {len(ref_idx)}")
    sims = normed[test_idx] @ normed[ref_idx].T
    top = np.argsort(-sims, axis=1, kind="stable")[:, :k]
    neigh = ref_idx[top]
    feats = np.zeros((len(test_idx), len(GEOMETRY_FEATURES)))
    feats[:, 0] = (y_idx[neigh] == pred[test_idx][:, None]).mean(1)
    feats[:, 1] = np.take_along_axis(sims, top, axis=1).mean(1)
    centroids = []
    for c in range(n_classes):
        rows = emb[ref_idx][y_idx[ref_idx] == c]
        if len(rows) == 0:
            raise ValueError(f"class {c} absent from reference set")
        centroids.append(rows.mean(0))
    centroids = np.vstack(centroids)
    cnorms = np.linalg.norm(centroids, axis=1)
    if np.any(cnorms == 0):
        raise ValueError("zero-norm class centroid")
    csim = normed[test_idx] @ (centroids / cnorms[:, None]).T
    own = csim[np.arange(len(test_idx)), pred[test_idx]]
    masked = csim.copy()
    masked[np.arange(len(test_idx)), pred[test_idx]] = -np.inf
    feats[:, 2] = masked.max(1) - own
    feats[:, 3] = own
    feats[:, 4] = norms[test_idx]
    donor_centroid = emb[ref_idx].mean(0)
    dnorm = np.linalg.norm(donor_centroid)
    if dnorm == 0:
        raise ValueError("zero-norm reference centroid")
    feats[:, 5] = normed[test_idx] @ (donor_centroid / dnorm)
    if not np.all(np.isfinite(feats)):
        raise ValueError("non-finite geometry feature")
    return feats


def fit_head_predict(method: str, train_idx, test_idx, embeddings, xlog, y_idx, n_classes):
    proba = np.zeros((len(test_idx), n_classes))
    if method in FOUNDATION:
        emb = embeddings[method]
        scaler = StandardScaler().fit(emb[train_idx])
        clf = LogisticRegression(C=1.0, max_iter=1000, solver="lbfgs")
        clf.fit(scaler.transform(emb[train_idx]), y_idx[train_idx])
        proba[:, clf.classes_] = clf.predict_proba(scaler.transform(emb[test_idx]))
    elif method == "logistic":
        genes = select_genes(xlog[train_idx], 2000)
        clf = LogisticRegression(C=1.0, max_iter=300, tol=0.001, solver="lbfgs")
        clf.fit(xlog[train_idx][:, genes], y_idx[train_idx])
        proba[:, clf.classes_] = clf.predict_proba(xlog[test_idx][:, genes])
    else:
        raise ValueError(f"unknown method {method!r}")
    return proba


def bundle(y_idx, proba):
    out = classification_metrics(y_idx, proba)
    for key in [k for k in out if k.startswith("selective_accuracy_at_")]:
        del out[key]  # CB021 selective uses ceil retention, computed separately
    return out


def stratum_rows(frame: pd.DataFrame, group_col: str, per_method: dict) -> list[dict]:
    rows = []
    for method in METHODS:
        d = per_method[method]
        for value, idx in frame.groupby(group_col, sort=True).groups.items():
            idx = np.asarray(sorted(idx))
            y = d["y"][idx]
            row = {"method": method, group_col: str(value), "n": int(len(idx)),
                   "donors": int(frame["donor_id"].iloc[idx].nunique()),
                   "countries": int(frame["country"].iloc[idx].nunique()),
                   "accuracy": float(d["correct"][idx].mean()),
                   "error_rate": float(1 - d["correct"][idx].mean()),
                   "mean_confidence_raw": float(d["raw"][idx].max(1).mean()),
                   "mean_confidence_scaled": float(d["scaled"][idx].max(1).mean()),
                   "log_loss_raw": float(d["logloss_raw"][idx].mean()),
                   "log_loss_scaled": float(d["logloss_scaled"][idx].mean()),
                   "ece_raw": expected_calibration_error(y, d["raw"][idx])[0],
                   "ece_scaled": expected_calibration_error(y, d["scaled"][idx])[0],
                   "conformal90_coverage": float(d["covered90"][idx].mean()),
                   "conformal90_mean_set_size": float(d["set_size90"][idx].mean()),
                   "mondrian90_coverage": float(d["mondrian_covered"][idx].mean()),
                   "mondrian90_mean_set_size": float(d["mondrian_set_size"][idx].mean())}
            rows.append(row)
    return rows


def auroc_rank(error: np.ndarray, score: np.ndarray) -> float:
    error = np.asarray(error)
    n_pos = int(error.sum())
    n_neg = len(error) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(score)
    return float((ranks[error == 1].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def ece_fast(correct: np.ndarray, conf: np.ndarray) -> float:
    edges = np.linspace(0, 1, 11)
    bins = np.clip(np.searchsorted(edges, conf, side="left") - 1, 0, 9)
    n = len(conf)
    ece = 0.0
    counts = np.bincount(bins, minlength=10)
    conf_sum = np.bincount(bins, weights=conf, minlength=10)
    corr_sum = np.bincount(bins, weights=correct.astype(float), minlength=10)
    for b in range(10):
        if counts[b]:
            ece += (counts[b] / n) * abs(corr_sum[b] / counts[b] - conf_sum[b] / counts[b])
    return float(ece)


def main() -> None:
    started = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    if sha256(PREREG) != PREREG_SHA256:
        raise RuntimeError("preregistration hash does not match the registered hash")
    hashes_before = {name: sha256(CB018 / name) for name in INPUT_SHA256}
    for name, expected in INPUT_SHA256.items():
        if hashes_before[name] != expected:
            raise RuntimeError(f"CB018 input {name} hash mismatch before execution")
    log(f"CB021 start post hoc exploratory preregistration sha256 {PREREG_SHA256}")
    log("CB018 input hashes verified against preregistration")

    manifest = pd.read_csv(CB018 / "sampling_manifest.csv.gz")
    probabilities_npz = np.load(CB018 / "probabilities_full.npz", allow_pickle=False)
    embeddings_npz = np.load(CB018 / "embeddings.npz", allow_pickle=False)
    counts_npz = np.load(CB018 / "selected_counts.npz", allow_pickle=False)
    classes = [str(c) for c in probabilities_npz["classes"]]
    n_classes = len(classes)
    n = len(manifest)
    if not np.array_equal(manifest["selected_row_index"].values, np.arange(n)):
        raise RuntimeError("manifest selected_row_index is not 0..n-1 in order")
    for key in ["selected_row_index", "source_row"]:
        if not np.array_equal(probabilities_npz[key], manifest[key].values):
            raise RuntimeError(f"probabilities {key} misaligned with manifest")
        if not np.array_equal(embeddings_npz[key], manifest[key].values):
            raise RuntimeError(f"embeddings {key} misaligned with manifest")
    if str(probabilities_npz["fingerprint"]) != str(embeddings_npz["fingerprint"]):
        raise RuntimeError("probability and embedding fingerprints differ")
    y = np.array([classes.index(v) for v in manifest["broad_label"]], dtype=np.int64)
    if not np.array_equal(y, probabilities_npz["y_idx"]):
        raise RuntimeError("y_idx misaligned with manifest broad_label")
    donors = manifest["donor_id"].astype(str).values
    donor_levels = sorted(set(donors.tolist()))
    if len(donor_levels) != 20:
        raise RuntimeError(f"expected 20 donors, got {len(donor_levels)}")
    raw = {m: np.asarray(probabilities_npz[m], dtype=np.float64) for m in METHODS}
    embeddings = {m: np.asarray(embeddings_npz[m], dtype=np.float64) for m in FOUNDATION}
    for m in METHODS:
        if raw[m].shape != (n, n_classes) or not np.allclose(raw[m].sum(1), 1, atol=1e-6):
            raise RuntimeError(f"invalid saved probabilities for {m}")
    counts = sparse.csr_matrix(
        (counts_npz["data"], counts_npz["indices"], counts_npz["indptr"]),
        shape=tuple(int(v) for v in counts_npz["shape"]))
    if counts.shape[0] != n:
        raise RuntimeError("selected_counts row count misaligned")
    xlog = log_normalize(counts)
    log(f"loaded {n} cells {len(donor_levels)} donors {n_classes} classes "
        f"countries {sorted(set(manifest['country']))}")

    # Nested inner probabilities: one head per unordered donor pair.
    inner = {m: {outer: np.full((n, n_classes), np.nan) for outer in donor_levels}
             for m in METHODS}
    fold_pairs = []
    pairs = list(itertools.combinations(donor_levels, 2))
    for pi, (a, b) in enumerate(pairs):
        train_idx = np.where(~np.isin(donors, [a, b]))[0]
        fold_pairs.append({"excluded_donors": [a, b],
                           "train_donors": [d for d in donor_levels if d not in (a, b)],
                           "train_cells": int(len(train_idx))})
        a_idx = np.where(donors == a)[0]
        b_idx = np.where(donors == b)[0]
        for method in METHODS:
            # One fit per unordered pair predicts both held donors. The A
            # rows are inner validation when B is outer, and vice versa.
            both = fit_head_predict(method, train_idx, np.concatenate([a_idx, b_idx]),
                                    embeddings, xlog, y, n_classes)
            inner[method][b][a_idx] = both[:len(a_idx)]
            inner[method][a][b_idx] = both[len(a_idx):]
        if (pi + 1) % 25 == 0 or pi == 0:
            log(f"inner donor pairs {pi + 1}/{len(pairs)} elapsed {time.time() - started:.1f}s")
    for method in METHODS:
        for outer in donor_levels:
            block = inner[method][outer][donors != outer]
            if not np.all(np.isfinite(block)) or not np.allclose(block.sum(1), 1, atol=1e-6):
                raise RuntimeError(f"invalid inner probabilities {method} outer {outer}")
            if not np.all(np.isnan(inner[method][outer][donors == outer])):
                raise RuntimeError("inner probabilities leaked into outer donor rows")
    log("nested inner probabilities complete, outer rows empty by construction")

    # Temperature, conformal, selective per method.
    per_method: dict[str, dict] = {}
    calibration_records: dict[str, dict] = {}
    conformal_records: dict[str, dict] = {}
    selective_records: dict[str, dict] = {}
    risk_frames = []
    for method in METHODS:
        scaled = np.zeros_like(raw[method])
        temps, q90s, q95s, mondrian_qs, mondrian_fallback = {}, {}, {}, {}, {}
        set90 = np.zeros((n, n_classes), dtype=bool)
        set95 = np.zeros((n, n_classes), dtype=bool)
        mondrian_set = np.zeros((n, n_classes), dtype=bool)
        for outer in donor_levels:
            test_idx = np.where(donors == outer)[0]
            val_idx = np.where(donors != outer)[0]
            val_proba = inner[method][outer][val_idx]
            temperature = fit_temperature(val_proba, y[val_idx])
            temps[outer] = temperature
            scaled[test_idx] = temperature_scale(raw[method][test_idx], temperature)
            val_scaled = temperature_scale(val_proba, temperature)
            scores = 1.0 - val_scaled[np.arange(len(val_idx)), y[val_idx]]
            q90 = conformal_quantile(scores, CFG["alpha_primary"])
            q95 = conformal_quantile(scores, CFG["alpha_secondary"])
            q90s[outer], q95s[outer] = q90, q95
            set90[test_idx] = (1.0 - scaled[test_idx]) <= q90
            set95[test_idx] = (1.0 - scaled[test_idx]) <= q95
            q_by_class, fallback = {}, []
            for c in range(n_classes):
                class_scores = scores[y[val_idx] == c]
                if len(class_scores) >= CFG["mondrian_min_inner_cells"]:
                    q_by_class[c] = conformal_quantile(class_scores, CFG["alpha_primary"])
                else:
                    q_by_class[c] = q90
                    fallback.append(classes[c])
            mondrian_qs[outer] = {classes[c]: q_by_class[c] for c in range(n_classes)}
            mondrian_fallback[outer] = fallback
            for c in range(n_classes):
                mondrian_set[test_idx, c] = (1.0 - scaled[test_idx, c]) <= q_by_class[c]
        pred = raw[method].argmax(1)
        correct = pred == y
        if not np.array_equal(scaled.argmax(1), pred):
            log(f"WARNING {method} temperature scaling changed an argmax")
        d = {"y": y, "raw": raw[method], "scaled": scaled, "pred": pred, "correct": correct,
             "logloss_raw": -np.log(np.clip(raw[method][np.arange(n), y], 1e-15, 1)),
             "logloss_scaled": -np.log(np.clip(scaled[np.arange(n), y], 1e-15, 1)),
             "covered90": set90[np.arange(n), y], "set_size90": set90.sum(1),
             "covered95": set95[np.arange(n), y], "set_size95": set95.sum(1),
             "mondrian_covered": mondrian_set[np.arange(n), y],
             "mondrian_set_size": mondrian_set.sum(1),
             "set90": set90, "set95": set95, "mondrian_set": mondrian_set}
        per_method[method] = d
        calibration_records[method] = {
            "temperatures_by_outer_donor": temps,
            "temperature_summary": {"min": float(min(temps.values())),
                                    "median": float(np.median(list(temps.values()))),
                                    "max": float(max(temps.values()))},
            "raw": bundle(y, raw[method]), "temperature_scaled": bundle(y, scaled)}
        def conf_summary(covered, sizes):
            return {"empirical_coverage": float(covered.mean()),
                    "mean_set_size": float(sizes.mean()),
                    "median_set_size": float(np.median(sizes)),
                    "singleton_rate": float((sizes == 1).mean()),
                    "empty_rate": float((sizes == 0).mean()),
                    "set_size_distribution": {str(int(s)): int((sizes == s).sum())
                                              for s in sorted(set(sizes.tolist()))}}
        conformal_records[method] = {
            "conformal90": {**conf_summary(d["covered90"], d["set_size90"]),
                            "quantiles_by_outer_donor": q90s},
            "conformal95": {**conf_summary(d["covered95"], d["set_size95"]),
                            "quantiles_by_outer_donor": q95s},
            "mondrian90": {**conf_summary(d["mondrian_covered"], d["mondrian_set_size"]),
                           "quantiles_by_outer_donor_and_class": mondrian_qs,
                           "fallback_classes_by_outer_donor": mondrian_fallback}}
        selective_records[method] = {}
        for score_name, score in (("raw_confidence", raw[method].max(1)),
                                  ("scaled_confidence", scaled.max(1))):
            selective_records[method][score_name] = selective_rows(
                correct, score, CFG["coverages"])
            retained, cov, acc, risk, aurc = risk_coverage(correct, score)
            selective_records[method][score_name + "_aurc"] = aurc
            risk_frames.append(pd.DataFrame({
                "method": method, "score": score_name, "retained": retained,
                "coverage": cov, "selective_accuracy": acc, "selective_risk": risk}))
        log(f"{method} T median {calibration_records[method]['temperature_summary']['median']:.3f} "
            f"ECE {calibration_records[method]['raw']['ece']:.4f} to "
            f"{calibration_records[method]['temperature_scaled']['ece']:.4f} "
            f"conformal90 coverage {d['covered90'].mean():.4f} "
            f"mean set size {d['set_size90'].mean():.3f}")

    # Failure geometry, donor held out, foundation methods.
    geometry_records: dict[str, dict] = {}
    geometry_store: dict[str, dict] = {}
    for method in FOUNDATION:
        emb = embeddings[method]
        pred = per_method[method]["pred"]
        error = (~per_method[method]["correct"]).astype(int)
        conf = raw[method].max(1)
        entropy = -(raw[method] * np.log(np.clip(raw[method], 1e-15, 1))).sum(1)
        lodo_feats = np.zeros((n, len(GEOMETRY_FEATURES)))
        for donor in donor_levels:
            test_idx = np.where(donors == donor)[0]
            ref_idx = np.where(donors != donor)[0]
            lodo_feats[test_idx] = geometry_block(emb, y, pred, test_idx, ref_idx, n_classes,
                                                  CFG["knn_k"])
        meta_geo = np.zeros(n)
        meta_both = np.zeros(n)
        for outer in donor_levels:
            test_idx = np.where(donors == outer)[0]
            train_blocks, train_rows = [], []
            for held in donor_levels:
                if held == outer:
                    continue
                held_idx = np.where(donors == held)[0]
                ref_idx = np.where(~np.isin(donors, [outer, held]))[0]
                train_blocks.append(geometry_block(emb, y, pred, held_idx, ref_idx,
                                                   n_classes, CFG["knn_k"]))
                train_rows.append(held_idx)
            train_idx = np.concatenate(train_rows)
            train_feats = np.vstack(train_blocks)
            for target, use_conf in ((meta_geo, False), (meta_both, True)):
                x_train = np.column_stack([train_feats, conf[train_idx]]) if use_conf else train_feats
                x_test = (np.column_stack([lodo_feats[test_idx], conf[test_idx]])
                          if use_conf else lodo_feats[test_idx])
                scaler = StandardScaler().fit(x_train)
                clf = LogisticRegression(C=1.0, max_iter=1000)
                clf.fit(scaler.transform(x_train), error[train_idx])
                target[test_idx] = clf.predict_proba(scaler.transform(x_test))[:, 1]
        geometry_store[method] = {"features": lodo_feats, "meta_geometry": meta_geo,
                                  "meta_geometry_confidence": meta_both, "error": error,
                                  "confidence": conf, "entropy": entropy}
        conf_auroc = float(roc_auc_score(error, -conf))
        geometry_records[method] = {
            "n": int(n), "errors": int(error.sum()), "error_rate": float(error.mean()),
            "confidence_error_auroc": conf_auroc,
            "confidence_error_auprc": float(average_precision_score(error, -conf)),
            "entropy_error_auroc": float(roc_auc_score(error, entropy)),
            "entropy_error_auprc": float(average_precision_score(error, entropy)),
            "feature_error_auroc": {
                name: float(roc_auc_score(error, GEOMETRY_SIGNS[name] * lodo_feats[:, j]))
                for j, name in enumerate(GEOMETRY_FEATURES)},
            "geometry_only_meta_auroc": float(roc_auc_score(error, meta_geo)),
            "geometry_only_meta_auprc": float(average_precision_score(error, meta_geo)),
            "geometry_plus_confidence_meta_auroc": float(roc_auc_score(error, meta_both)),
            "geometry_plus_confidence_meta_auprc": float(average_precision_score(error, meta_both)),
            "geometry_plus_confidence_minus_confidence_auroc":
                float(roc_auc_score(error, meta_both) - conf_auroc)}
        selective_records[method]["geometry_plus_confidence_meta"] = selective_rows(
            per_method[method]["correct"], -meta_both, CFG["coverages"])
        retained, cov, acc, risk, aurc = risk_coverage(per_method[method]["correct"], -meta_both)
        selective_records[method]["geometry_plus_confidence_meta_aurc"] = aurc
        risk_frames.append(pd.DataFrame({
            "method": method, "score": "geometry_plus_confidence_meta",
            "retained": retained, "coverage": cov,
            "selective_accuracy": acc, "selective_risk": risk}))
        log(f"{method} geometry confidence AUROC {conf_auroc:.4f} geometry meta "
            f"{geometry_records[method]['geometry_only_meta_auroc']:.4f} combined "
            f"{geometry_records[method]['geometry_plus_confidence_meta_auroc']:.4f}")

    # Selective within country and donor at 90 percent, raw confidence.
    selective_strata = {}
    for method in METHODS:
        selective_strata[method] = {}
        for col in ("country", "donor_id"):
            selective_strata[method][col] = {}
            for value, idx in manifest.groupby(col, sort=True).groups.items():
                idx = np.asarray(sorted(idx))
                row = selective_rows(per_method[method]["correct"][idx],
                                     raw[method][idx].max(1), [0.90])[0]
                selective_strata[method][col][str(value)] = {"n": int(len(idx)), **row}

    # Donor bootstrap intervals.
    donor_cells = [np.where(donors == d)[0] for d in donor_levels]
    rng = np.random.default_rng(CFG["bootstrap_seed"])
    boot = {m: {k: [] for k in ("logloss_scaled_minus_raw", "ece_scaled_minus_raw",
                                "conformal90_coverage_minus_nominal",
                                "conformal90_mean_set_size",
                                "selective90_raw_minus_overall_accuracy")}
            for m in METHODS}
    boot_geo = {m: [] for m in FOUNDATION}
    for _ in range(CFG["bootstrap_replicates"]):
        chosen = rng.integers(0, len(donor_levels), len(donor_levels))
        idx = np.concatenate([donor_cells[c] for c in chosen])
        for method in METHODS:
            d = per_method[method]
            boot[method]["logloss_scaled_minus_raw"].append(
                float(d["logloss_scaled"][idx].mean() - d["logloss_raw"][idx].mean()))
            boot[method]["ece_scaled_minus_raw"].append(
                ece_fast(d["correct"][idx], d["scaled"][idx].max(1))
                - ece_fast(d["correct"][idx], d["raw"][idx].max(1)))
            boot[method]["conformal90_coverage_minus_nominal"].append(
                float(d["covered90"][idx].mean() - 0.90))
            boot[method]["conformal90_mean_set_size"].append(float(d["set_size90"][idx].mean()))
            k = int(np.ceil(0.90 * len(idx)))
            order = np.argsort(-d["raw"][idx].max(1), kind="stable")[:k]
            boot[method]["selective90_raw_minus_overall_accuracy"].append(
                float(d["correct"][idx][order].mean() - d["correct"][idx].mean()))
        for method in FOUNDATION:
            g = geometry_store[method]
            boot_geo[method].append(
                auroc_rank(g["error"][idx], g["meta_geometry_confidence"][idx])
                - auroc_rank(g["error"][idx], -g["confidence"][idx]))
    bootstrap_records = {}
    for method in METHODS:
        bootstrap_records[method] = {}
        for key, values in boot[method].items():
            arr = np.asarray(values, dtype=float)
            bootstrap_records[method][key] = {
                "replicates": int(np.isfinite(arr).sum()),
                "percentile_95_interval": [float(np.nanpercentile(arr, 2.5)),
                                           float(np.nanpercentile(arr, 97.5))]}
    for method in FOUNDATION:
        arr = np.asarray(boot_geo[method], dtype=float)
        bootstrap_records[method]["geometry_plus_confidence_minus_confidence_auroc"] = {
            "replicates": int(np.isfinite(arr).sum()),
            "percentile_95_interval": [float(np.nanpercentile(arr, 2.5)),
                                       float(np.nanpercentile(arr, 97.5))]}
    log("donor bootstrap complete")

    breakdowns = {}
    for col, name in (("country", "by_country"), ("donor_id", "by_donor"),
                      ("broad_label", "by_broad_label"), ("author_label", "by_author_label")):
        rows = stratum_rows(manifest, col, per_method)
        breakdowns[name] = rows
        pd.DataFrame(rows).to_csv(OUT / f"breakdown_{name}.csv", index=False)

    metrics = {
        "experiment_id": "CB-021",
        "status": "post hoc exploratory, not confirmatory",
        "preregistration_sha256": PREREG_SHA256,
        "cells": int(n), "donors": donor_levels, "classes": classes,
        "countries": sorted(set(manifest["country"].astype(str))),
        "config": CFG,
        "calibration": calibration_records,
        "conformal": conformal_records,
        "selective": selective_records,
        "selective_at_90_within_stratum_raw_confidence": selective_strata,
        "failure_geometry": geometry_records,
        "donor_bootstrap": bootstrap_records,
        "breakdowns": breakdowns,
    }
    write_json("metrics.json", metrics)
    write_json("config.json", CFG)
    write_json("fold_manifest.json", {
        "design": "outer donor saved CB018 probabilities; inner validation donor "
                  "probabilities from heads trained excluding outer and inner donors; "
                  "one fit per unordered donor pair predicts both donors",
        "donors": donor_levels, "pairs": fold_pairs})
    write_json("experiment_metadata.json", {
        "experiment_id": "CB-021",
        "title": "AIDA reliability analysis of CB018 saved artifacts",
        "status": "post hoc exploratory, not confirmatory",
        "preregistration_sha256": PREREG_SHA256,
        "source_experiment": "CB-018-cb015-corrected-b-sensitivity",
        "cells": int(n), "donors": len(donor_levels), "classes": classes,
        "new_foundation_inference": False, "download": False,
        "full_cohort_extraction": "NO_GO", "scope": "bounded pilot",
        "commit": "none, by instruction"})

    np.savez_compressed(
        OUT / "probabilities_full.npz",
        **{f"{m}_raw": raw[m] for m in METHODS},
        **{f"{m}_scaled": per_method[m]["scaled"] for m in METHODS},
        y_idx=y, classes=np.array(classes),
        selected_row_index=manifest["selected_row_index"].values,
        source_row=manifest["source_row"].values,
        fingerprint=str(probabilities_npz["fingerprint"]))
    np.savez_compressed(
        OUT / "inner_probabilities_full.npz",
        **{f"{m}__outer_{outer}": inner[m][outer]
           for m in METHODS for outer in donor_levels},
        y_idx=y, classes=np.array(classes),
        selected_row_index=manifest["selected_row_index"].values,
        source_row=manifest["source_row"].values)

    slug = {c: c.lower().replace(" ", "_").replace("/", "_") for c in classes}
    frame = manifest[["selected_row_index", "source_row", "barcode", "donor_id",
                      "country", "population_group", "author_label", "broad_label"]].copy()
    for method in METHODS:
        d = per_method[method]
        frame[f"{method}_pred"] = [classes[i] for i in d["pred"]]
        frame[f"{method}_correct"] = d["correct"]
        frame[f"{method}_conf_raw"] = d["raw"].max(1)
        frame[f"{method}_conf_scaled"] = d["scaled"].max(1)
        for c in range(n_classes):
            frame[f"{method}_prob_raw_{slug[classes[c]]}"] = d["raw"][:, c]
            frame[f"{method}_prob_scaled_{slug[classes[c]]}"] = d["scaled"][:, c]
        frame[f"{method}_conformal90_set_size"] = d["set_size90"]
        frame[f"{method}_conformal90_covered"] = d["covered90"]
        frame[f"{method}_conformal90_set"] = [
            "|".join(classes[c] for c in range(n_classes) if d["set90"][i, c])
            for i in range(n)]
        frame[f"{method}_conformal95_set_size"] = d["set_size95"]
        frame[f"{method}_conformal95_covered"] = d["covered95"]
        frame[f"{method}_mondrian90_set_size"] = d["mondrian_set_size"]
        frame[f"{method}_mondrian90_covered"] = d["mondrian_covered"]
        for score_name, score in (("raw", d["raw"].max(1)), ("scaled", d["scaled"].max(1))):
            rank = np.empty(n, dtype=int)
            rank[np.argsort(-score, kind="stable")] = np.arange(1, n + 1)
            frame[f"{method}_selective_rank_{score_name}_confidence"] = rank
    for method in FOUNDATION:
        g = geometry_store[method]
        for j, name in enumerate(GEOMETRY_FEATURES):
            frame[f"{method}_geometry_{name}"] = g["features"][:, j]
        frame[f"{method}_meta_geometry_score"] = g["meta_geometry"]
        frame[f"{method}_meta_geometry_confidence_score"] = g["meta_geometry_confidence"]
    frame.to_csv(OUT / "predictions_full_probabilities.csv.gz", index=False,
                 compression="gzip")
    pd.concat(risk_frames, ignore_index=True).to_csv(
        OUT / "risk_coverage_curves.csv.gz", index=False, compression="gzip")

    shutil.copyfile(PREREG, OUT / "preregistration.md")
    (OUT / "preregistration.sha256").write_text(f"{PREREG_SHA256}  preregistration.md\n")
    (OUT / "limitations.md").write_text(
        "# CB021 limitations\n\n"
        "Post hoc exploratory analysis of CB018 artifacts whose headline performance "
        "was already inspected, so no confirmatory claim follows. CB018 itself is a "
        "post hoc corrected B-map sensitivity on 20 donors with cap-20 sampling, "
        "author annotations as labels, and country confounded with donor, site, and "
        "population group. Inner calibration heads see 18 donors and outer heads 19. "
        "Donor shift breaks conformal exchangeability, so empirical coverage is "
        "descriptive transfer evidence, not a guarantee. Temperature scaling is one "
        "parameter per outer donor and cannot fix class-conditional miscalibration. "
        "Geometry meta-classifiers are linear and use predicted labels only. "
        "Small author-label and single-donor strata are descriptive only. One "
        "checkpoint per foundation model, frozen embeddings, linear heads, and "
        "official preprocessing equivalence is not claimed. Full-cohort extraction "
        "remains NO GO and claims remain bounded to this protocol.\n")

    def fmt_method(m: str) -> str:
        cal = calibration_records[m]
        conf = conformal_records[m]
        sel = {r["coverage_nominal"]: r for r in selective_records[m]["raw_confidence"]}
        line = (f"{m}: accuracy {cal['raw']['accuracy']:.4f}, ECE raw "
                f"{cal['raw']['ece']:.4f} scaled {cal['temperature_scaled']['ece']:.4f}, "
                f"log loss raw {cal['raw']['log_loss']:.4f} scaled "
                f"{cal['temperature_scaled']['log_loss']:.4f}, median T "
                f"{cal['temperature_summary']['median']:.3f} "
                f"(range {cal['temperature_summary']['min']:.3f} to "
                f"{cal['temperature_summary']['max']:.3f}), conformal90 coverage "
                f"{conf['conformal90']['empirical_coverage']:.4f} mean set size "
                f"{conf['conformal90']['mean_set_size']:.3f} singleton "
                f"{conf['conformal90']['singleton_rate']:.4f}, conformal95 coverage "
                f"{conf['conformal95']['empirical_coverage']:.4f} mean set size "
                f"{conf['conformal95']['mean_set_size']:.3f}, Mondrian90 coverage "
                f"{conf['mondrian90']['empirical_coverage']:.4f} mean set size "
                f"{conf['mondrian90']['mean_set_size']:.3f}, selective accuracy raw "
                f"confidence at 50/80/90/95 percent coverage "
                f"{sel[0.50]['selective_accuracy']:.4f}/"
                f"{sel[0.80]['selective_accuracy']:.4f}/"
                f"{sel[0.90]['selective_accuracy']:.4f}/"
                f"{sel[0.95]['selective_accuracy']:.4f}.")
        return line

    geo_lines = []
    for m in FOUNDATION:
        g = geometry_records[m]
        ci = bootstrap_records[m]["geometry_plus_confidence_minus_confidence_auroc"][
            "percentile_95_interval"]
        geo_lines.append(
            f"{m}: errors {g['errors']}/{g['n']}, confidence error AUROC "
            f"{g['confidence_error_auroc']:.4f}, geometry-only meta AUROC "
            f"{g['geometry_only_meta_auroc']:.4f}, geometry-plus-confidence meta AUROC "
            f"{g['geometry_plus_confidence_meta_auroc']:.4f}, difference versus "
            f"confidence {g['geometry_plus_confidence_minus_confidence_auroc']:+.4f} "
            f"with donor bootstrap 95 percent interval {ci[0]:+.4f} to {ci[1]:+.4f}. "
            f"Per-feature AUROCs are in metrics.json.")
    country_lines = []
    for row in breakdowns["by_country"]:
        country_lines.append(
            f"{row['method']} {row['country']}: n {row['n']}, donors {row['donors']}, "
            f"accuracy {row['accuracy']:.4f}, ECE raw {row['ece_raw']:.4f} scaled "
            f"{row['ece_scaled']:.4f}, conformal90 coverage "
            f"{row['conformal90_coverage']:.4f} mean set size "
            f"{row['conformal90_mean_set_size']:.3f}.")
    report = f"""# CB021 AIDA reliability analysis of CB018 artifacts

## Status
Post hoc exploratory. Not confirmatory and not a replication. CB018
headline performance was inspected before this design was frozen.
Preregistration docs/preregistrations/cb021_aida_reliability.md,
SHA256 {PREREG_SHA256}, frozen before any CB021 quantity was computed.
No new foundation-model inference, no download, no new selection.
Outer probabilities are the saved CB018 leave-one-donor-out
probabilities for {n} cells, 20 donors, 8 classes. Inner probabilities
come from linear heads refit on saved frozen embeddings and saved
counts, trained excluding both the outer and the inner donor, so
temperature and conformal calibration never see the outer donor.

## Calibration, conformal, selective results
{chr(10).join(fmt_method(m) for m in METHODS)}

Conformal quantiles use the finite-sample corrected order statistic
k = ceil((n + 1) * (1 - alpha)). Donor shift breaks exchangeability
between inner calibration donors and the outer donor, so coverage is
descriptive transfer evidence, not a guarantee. Full per-donor
temperatures and quantiles, set-size distributions, risk-coverage
curves, AURC, and donor bootstrap intervals are in metrics.json and
risk_coverage_curves.csv.gz.

## Failure geometry error detection
{chr(10).join(geo_lines)}

Geometry features follow CB-008 with k = 15, reference excluding the
cell donor, predicted label only. Meta-classifiers are strictly donor
held out, with training features recomputed excluding both the
training cell donor and the meta test donor.

## Per country breakdown
{chr(10).join(country_lines)}

Country is confounded with donor, site, and population group, so no
country effect is attributed causally. Per donor, per broad label, and
per author label breakdowns are in breakdown_by_donor.csv,
breakdown_by_broad_label.csv, and breakdown_by_author_label.csv, and
in metrics.json. Small strata are descriptive only.

## Interpretation and limitations
See limitations.md. Nothing here upgrades CB015 or CB018, establishes
clinical validity, or supports a coverage guarantee under donor shift.
Full-cohort extraction remains NO GO and publication remains local
within the bounded protocol scope.
"""
    (OUT / "analysis_report.md").write_text(report)

    hashes_after = {name: sha256(CB018 / name) for name in INPUT_SHA256}
    if hashes_after != hashes_before:
        raise RuntimeError("CB018 input hashes changed during execution")
    write_json("input_manifest.json", {
        "source_experiment": "CB-018-cb015-corrected-b-sensitivity",
        "inputs": {name: {"path": f"experiments/CB-018-cb015-corrected-b-sensitivity/{name}",
                          "sha256_before": hashes_before[name],
                          "sha256_after": hashes_after[name],
                          "sha256_preregistered": INPUT_SHA256[name]}
                   for name in INPUT_SHA256},
        "preregistration_sha256": PREREG_SHA256,
        "new_foundation_inference": False, "download": False})
    pip_freeze = subprocess.run([sys.executable, "-m", "pip", "freeze"],
                                capture_output=True, text=True, check=False).stdout.splitlines()
    environment = {"python": sys.version, "platform": platform.platform(),
                   "cpu_count": __import__("os").cpu_count(),
                   "peak_rss_gib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
                   "runtime_seconds": time.time() - started, "pip_freeze": pip_freeze}
    write_json("environment.json", environment)
    (OUT / "environment.txt").write_text(json.dumps(environment, indent=2) + "\n")
    log(f"CB021 execution complete in {time.time() - started:.1f}s")
    (OUT / "run.log").write_text("\n".join(LOG_LINES) + "\n")
    write_sha256sums()


def write_sha256sums() -> None:
    lines = []
    for path in sorted(p for p in OUT.rglob("*") if p.is_file()):
        if path.name == "sha256sums.txt":
            continue
        lines.append(f"{sha256(path)}  ./{path.relative_to(OUT)}")
    (OUT / "sha256sums.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
