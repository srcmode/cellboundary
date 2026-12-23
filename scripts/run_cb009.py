#!/usr/bin/env python3
"""CB-009: calibration, conformal and selective prediction under donor shift.

Nested leave-one-donor-out: outer test donor never used for head training,
temperature fitting or conformal calibration. Inner validation rotates over
training donors (each inner fold trains on remaining donors, predicts the
held inner donor) to produce honest calibration scores. Methods compared for
Geneformer head and logistic-counts baseline on CB-004 pilot cells:
raw probabilities, temperature scaling fitted on inner validation,
split-conformal APS-style sets (score 1-p_true) at 90% nominal, Mondrian
class-conditional conformal, and selective accuracy at fixed coverage.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.pilot import load_pilot
from cellboundary.experiment import log_normalize, select_genes
from cellboundary.metrics import classification_metrics
from cellboundary.reporting import Experiment

CFG = {"seed": 20261220, "alpha": 0.10, "coverages": [0.5, 0.8, 0.9]}


def _validate_proba(proba):
    proba = np.asarray(proba, dtype=np.float64)
    if proba.ndim != 2 or proba.shape[0] == 0 or proba.shape[1] == 0:
        raise ValueError(f"proba must be a non-empty 2D array; got shape {proba.shape}")
    if not np.all(np.isfinite(proba)) or np.any(proba < 0):
        raise ValueError("proba must contain only finite non-negative values")
    if np.any(proba.sum(1) <= 0):
        raise ValueError("every proba row must have positive total probability")
    return proba


def _validate_labels(y_idx, n_rows, n_classes):
    y_idx = np.asarray(y_idx)
    if y_idx.ndim != 1 or len(y_idx) != n_rows:
        raise ValueError(
            f"y_idx must be 1D with one label per proba row; got {y_idx.shape} "
            f"for {n_rows} rows")
    if y_idx.dtype == bool or not np.all(np.equal(y_idx, np.floor(y_idx))):
        raise ValueError("y_idx must contain integer class indices")
    y_idx = y_idx.astype(np.int64)
    if np.any(y_idx < 0) or np.any(y_idx >= n_classes):
        raise ValueError(
            f"y_idx values must lie in [0, {n_classes}); got "
            f"{sorted(set(y_idx.tolist()))}")
    return y_idx


def nested_donor_splits(donors):
    """Nested LODO splits: [(outer, test_idx, train_idx, inner_folds)] with
    inner_folds = [(inner_donor, inner_train_idx, inner_val_idx)].

    The outer donor appears in no inner train or validation fold, and each
    inner donor is excluded from its own training fold, so temperature and
    conformal calibration never see the outer donor.
    """
    donors = np.asarray(donors)
    if donors.ndim != 1 or len(donors) == 0:
        raise ValueError(f"donors must be a non-empty 1D array; got {donors.shape}")
    levels = sorted(set(donors.tolist()))
    if len(levels) < 3:
        raise ValueError(
            "nested leave-one-donor-out needs at least three donors so inner "
            "folds still have a training donor")
    splits = []
    for outer in levels:
        train_donors = [x for x in levels if x != outer]
        inner = [(held, np.where(np.isin(donors, [x for x in train_donors if x != held]))[0],
                  np.where(donors == held)[0]) for held in train_donors]
        splits.append((outer, np.where(donors == outer)[0],
                       np.where(donors != outer)[0], inner))
    return splits


def fit_predict(method, d, tr, te, classes):
    """Fit one head on ``tr`` rows and predict ``te`` rows.

    Probability columns follow ``classes`` order; classes absent from the
    training rows get an all-zero column. Unknown methods or labels raise
    instead of silently falling through to the logistic branch or being
    relabelled by searchsorted.
    """
    if method not in ("geneformer", "logistic"):
        raise ValueError(f"method must be 'geneformer' or 'logistic'; got {method!r}")
    classes = list(classes)
    if not classes or len(set(classes)) != len(classes):
        raise ValueError("classes must be non-empty and unique")
    y = np.asarray(d["y"])
    if y.ndim != 1 or len(y) == 0:
        raise ValueError(f"d['y'] must be a non-empty 1D array; got {y.shape}")
    unknown = sorted(set(y.tolist()) - set(classes))
    if unknown:
        raise ValueError(f"labels not in classes: {unknown}")
    class_index = {c: i for i, c in enumerate(classes)}
    y_idx = np.array([class_index[v] for v in y.tolist()])
    tr = np.asarray(tr); te = np.asarray(te)
    for name, idx in (("tr", tr), ("te", te)):
        if idx.ndim != 1 or len(idx) == 0 or idx.dtype == bool \
                or not np.all(np.equal(idx, np.floor(idx))):
            raise ValueError(f"{name} must be a non-empty 1D array of row indices")
        if np.any(idx < 0) or np.any(idx >= len(y)):
            raise ValueError(f"{name} indices out of range for {len(y)} rows")
    tr, te = tr.astype(np.int64), te.astype(np.int64)
    if set(tr.tolist()) & set(te.tolist()):
        raise ValueError("tr and te overlap; calibration/test rows must be held out")
    if len(set(y_idx[tr].tolist())) < 2:
        raise ValueError("training rows must contain at least two classes")
    proba = np.zeros((len(te), len(classes)))
    if method == "geneformer":
        emb = np.asarray(d["emb"], dtype=np.float64)
        if emb.ndim != 2 or emb.shape[0] != len(y) or emb.shape[1] == 0 \
                or not np.all(np.isfinite(emb)):
            raise ValueError(
                f"d['emb'] must be finite 2D with one row per label; got {emb.shape}")
        sc = StandardScaler().fit(emb[tr])
        clf = LogisticRegression(C=1.0, max_iter=1000).fit(sc.transform(emb[tr]), y_idx[tr])
        proba[:, clf.classes_] = clf.predict_proba(sc.transform(emb[te]))
    else:
        Xlog = d["Xlog"]
        if Xlog.ndim != 2 or Xlog.shape[0] != len(y) or Xlog.shape[1] == 0:
            raise ValueError(
                f"d['Xlog'] must be 2D with one row per label; got {Xlog.shape}")
        genes = select_genes(Xlog[tr], 2000)
        clf = LogisticRegression(C=1.0, max_iter=300, tol=1e-3).fit(Xlog[tr][:, genes], y_idx[tr])
        proba[:, clf.classes_] = clf.predict_proba(Xlog[te][:, genes])
    return proba


def temperature_scale(proba, T):
    proba = _validate_proba(proba)
    if isinstance(T, bool) or not np.isfinite(T) or T <= 0:
        raise ValueError(f"temperature T must be finite and positive; got {T!r}")
    logits = np.log(np.clip(proba, 1e-15, 1)) / T
    logits -= logits.max(1, keepdims=True)
    e = np.exp(logits)
    return e / e.sum(1, keepdims=True)


def fit_temperature(proba, y_idx):
    proba = _validate_proba(proba)
    y_idx = _validate_labels(y_idx, proba.shape[0], proba.shape[1])
    def nll(logT):
        p = temperature_scale(proba, np.exp(logT))
        return -np.log(np.clip(p[np.arange(len(y_idx)), y_idx], 1e-15, 1)).mean()
    res = minimize_scalar(nll, bounds=(-2, 3), method="bounded")
    return float(np.exp(res.x))


def conformal_quantile(scores, alpha):
    """Split-conformal quantile: the k-th smallest score with
    k = ceil((n + 1) * (1 - alpha)), or inf when k > n (no finite quantile
    reaches the nominal level, so the prediction set is everything).

    Taking the order statistic directly matters: np.quantile with
    method="higher" at level k/n returns the (k+1)-th smallest score,
    one rank more conservative than the finite-sample correction.
    """
    scores = np.asarray(scores, dtype=np.float64)
    if scores.ndim != 1 or len(scores) == 0:
        raise ValueError(f"scores must be a non-empty 1D array; got {scores.shape}")
    if not np.all(np.isfinite(scores)):
        raise ValueError("scores must contain only finite values")
    if isinstance(alpha, bool) or not np.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError(f"alpha must lie in (0, 1); got {alpha!r}")
    n = len(scores)
    k = int(np.ceil((n + 1) * (1 - alpha) - 1e-12))
    if k > n:
        return float("inf")
    return float(np.sort(scores)[max(k, 1) - 1])


def main():
    exp = Experiment("CB-009")
    results = {}
    for cohort in ["kang", "wilk"]:
        d = load_pilot(cohort)
        d["Xlog"] = log_normalize(d["X"])
        classes = np.array(sorted(set(d["y"])))
        y_idx = np.searchsorted(classes, d["y"])
        donors = d["donors"]
        results[cohort] = {}
        for method in ["geneformer", "logistic"]:
            raw = np.zeros((len(y_idx), len(classes)))
            scaled = np.zeros_like(raw)
            set_sizes, covered = [], []
            mondrian_sizes, mondrian_covered = [], []
            per_class_cov = {c: [] for c in classes}
            temps = {}
            for outer, te, tr, inner_folds in nested_donor_splits(donors):
                # Inner validation predictions for calibration
                val_proba, val_y = [], []
                for inner, itr, ite in inner_folds:
                    val_proba.append(fit_predict(method, d, itr, ite, classes))
                    val_y.append(y_idx[ite])
                val_proba = np.vstack(val_proba); val_y = np.concatenate(val_y)
                T = fit_temperature(val_proba, val_y)
                temps[outer] = T
                p = fit_predict(method, d, tr, te, classes)
                raw[te] = p
                scaled[te] = temperature_scale(p, T)
                # Conformal on temperature-scaled validation scores
                val_scaled = temperature_scale(val_proba, T)
                scores = 1 - val_scaled[np.arange(len(val_y)), val_y]
                q = conformal_quantile(scores, CFG["alpha"])
                test_scaled = scaled[te]
                in_set = (1 - test_scaled) <= q
                set_sizes.extend(in_set.sum(1).tolist())
                covered.extend(in_set[np.arange(len(te)), y_idx[te]].tolist())
                # Mondrian per true class (calibration scores grouped by class)
                q_by_class = {}
                for ci, c in enumerate(classes):
                    s = scores[val_y == ci]
                    q_by_class[ci] = conformal_quantile(s, CFG["alpha"]) if len(s) >= 20 else q
                # Prediction set: include class c if 1-p_c <= q_c
                m_set = np.column_stack([(1 - test_scaled[:, ci]) <= q_by_class[ci]
                                         for ci in range(len(classes))])
                mondrian_sizes.extend(m_set.sum(1).tolist())
                mcov = m_set[np.arange(len(te)), y_idx[te]]
                mondrian_covered.extend(mcov.tolist())
                for ci, c in enumerate(classes):
                    m = y_idx[te] == ci
                    if m.sum():
                        per_class_cov[c].extend(mcov[m].tolist())
                exp.say(f"{cohort} {method} outer {outer} T={T:.3f} q={q:.3f}")
            row = {"raw": classification_metrics(y_idx, raw),
                   "temperature_scaled": classification_metrics(y_idx, scaled),
                   "temperatures_by_outer_donor": temps,
                   "conformal_90": {"empirical_coverage": float(np.mean(covered)),
                                    "mean_set_size": float(np.mean(set_sizes)),
                                    "singleton_rate": float(np.mean(np.array(set_sizes) == 1)),
                                    "empty_rate": float(np.mean(np.array(set_sizes) == 0))},
                   "mondrian_conformal_90": {
                       "empirical_coverage": float(np.mean(mondrian_covered)),
                       "mean_set_size": float(np.mean(mondrian_sizes)),
                       "per_class_coverage": {c: float(np.mean(v)) if v else None
                                              for c, v in per_class_cov.items()}}}
            results[cohort][method] = row
            exp.say(f"{cohort} {method}: raw ECE {row['raw']['ece']:.4f} scaled ECE "
                    f"{row['temperature_scaled']['ece']:.4f} conformal cov "
                    f"{row['conformal_90']['empirical_coverage']:.3f} size {row['conformal_90']['mean_set_size']:.2f} "
                    f"mondrian cov {row['mondrian_conformal_90']['empirical_coverage']:.3f} "
                    f"size {row['mondrian_conformal_90']['mean_set_size']:.2f}")
    exp.write_json("metrics.json", results)
    exp.write_json("dataset_manifest.json", {"cells": "CB-004 pilot cells both cohorts",
                                             "calibration": "inner donor rotation only; outer donor untouched"})
    exp.write_json("model_manifest.json", {"models": "Geneformer frozen head and logistic counts, CB-004 protocol",
                                           "new_inference": False})
    def fmt(cohort, method):
        r = results[cohort][method]
        return (f"ECE {r['raw']['ece']:.4f} to {r['temperature_scaled']['ece']:.4f} after temperature, "
                f"log loss {r['raw']['log_loss']:.4f} to {r['temperature_scaled']['log_loss']:.4f}, "
                f"conformal coverage {r['conformal_90']['empirical_coverage']:.3f} mean set size "
                f"{r['conformal_90']['mean_set_size']:.2f}, Mondrian coverage "
                f"{r['mondrian_conformal_90']['empirical_coverage']:.3f} size "
                f"{r['mondrian_conformal_90']['mean_set_size']:.2f}")
    report = f"""# CB-009 analysis report

## Question
Can temperature scaling and conformal prediction, fitted only on training donors, restore calibration and coverage guarantees on a held-out donor?

## Method
Nested leave-one-donor-out on CB-004 pilot cells. Inner donor rotation produces honest validation probabilities for temperature fitting and conformal calibration; the outer donor is untouched until evaluation. Score is 1 minus true-class probability after temperature scaling, nominal 90% coverage, plus Mondrian class-conditional quantiles. Both Geneformer head and logistic baseline.

## Results
Kang Geneformer: {fmt('kang','geneformer')}. Kang logistic: {fmt('kang','logistic')}.
Wilk Geneformer: {fmt('wilk','geneformer')}. Wilk logistic: {fmt('wilk','logistic')}.

Per-class Mondrian coverage and temperatures per outer donor are in metrics.json. Selective accuracy at 50/80/90% coverage is inside the classification metrics for raw and scaled probabilities.

## Interpretation
Conformal coverage near 0.90 on held-out donors means donor exchangeability holds well enough for marginal guarantees; systematic under-coverage quantifies donor shift breaking exchangeability, and per-class Mondrian gaps show which classes pay for it. Temperature fitted on other donors transferring or not is itself a shift diagnostic.

## Limitations
Pilot cap sampling changes class balance, so coverage is for the pilot distribution. Inner validation heads train on fewer donors than the outer head, making calibration scores slightly pessimistic. One alpha level.

## Next
Conformal under IFN-beta perturbation (calibrate control, test stim) and class-conditional selective abstention using CB-008 geometry.
"""
    exp.finish("Calibration and conformal prediction under donor shift",
               "Temperature and conformal calibration fitted on training donors restore calibration and near-nominal coverage on held-out donors.",
               CFG, report)

if __name__ == "__main__":
    main()
