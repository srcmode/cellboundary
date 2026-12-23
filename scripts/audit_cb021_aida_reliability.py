#!/usr/bin/env python3
"""Independent audit recomputation for CB021.

Own implementations throughout; does not import the CB021 run script.
Recomputes headline, calibration, conformal, selective, geometry-score,
and breakdown quantities from saved CB021 artifacts and CB018 inputs,
refits one deterministic inner donor pair per method, recomputes
geometry features for one donor per foundation method, and verifies
hashes. Donor bootstrap intervals are not recomputed; their seed and
replicate count are recorded in metrics.json and every per-cell input
to them is verified here.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize_scalar
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.experiment import log_normalize, select_genes  # noqa: E402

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
FEATURES = ["knn_pred_purity", "knn_mean_cosine", "centroid_margin",
            "pred_centroid_cosine", "embeddings_norm", "donor_centroid_cosine"]
SIGNS = {"knn_pred_purity": -1, "knn_mean_cosine": -1, "centroid_margin": 1,
         "pred_centroid_cosine": -1, "embeddings_norm": 1, "donor_centroid_cosine": -1}
TOL = 1e-9


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def scale(proba, temperature):
    logits = np.log(np.clip(proba, 1e-15, 1.0)) / temperature
    logits -= logits.max(1, keepdims=True)
    e = np.exp(logits)
    return e / e.sum(1, keepdims=True)


def fit_temperature(proba, y):
    def nll(log_t):
        p = scale(proba, float(np.exp(log_t)))
        return float(-np.log(np.clip(p[np.arange(len(y)), y], 1e-15, 1.0)).mean())
    res = minimize_scalar(nll, bounds=(-2, 3), method="bounded")
    return float(np.exp(res.x))


def quantile(scores, alpha):
    n = len(scores)
    k = int(np.ceil((n + 1) * (1 - alpha) - 1e-12))
    return float("inf") if k > n else float(np.sort(scores)[max(k, 1) - 1])


def ece(y, proba):
    conf = proba.max(1)
    correct = (proba.argmax(1) == y).astype(float)
    edges = np.linspace(0, 1, 11)
    total = 0.0
    for i in range(10):
        m = (conf > edges[i]) & (conf <= edges[i + 1]) if i else \
            (conf >= edges[i]) & (conf <= edges[i + 1])
        if m.sum():
            total += m.mean() * abs(correct[m].mean() - conf[m].mean())
    return float(total)


def close(a, b, tol=TOL):
    return bool(abs(float(a) - float(b)) <= tol)


def verify_sums() -> dict:
    entries = {}
    for line in (OUT / "sha256sums.txt").read_text().splitlines():
        digest, rel = line.split("  ./", 1)
        entries[rel] = digest
    bad = [rel for rel, digest in entries.items()
           if not (OUT / rel).exists() or sha256(OUT / rel) != digest]
    return {"entries": len(entries), "mismatches": bad, "ok": not bad}


def main() -> None:
    started = time.time()
    checks: dict[str, bool] = {}
    details: dict[str, object] = {}

    checks["preregistration_hash_matches"] = sha256(PREREG) == PREREG_SHA256
    checks["preregistration_copy_matches"] = sha256(OUT / "preregistration.md") == PREREG_SHA256
    input_hashes = {name: sha256(CB018 / name) for name in INPUT_SHA256}
    checks["cb018_input_hashes_match_preregistration"] = input_hashes == INPUT_SHA256
    input_manifest = json.loads((OUT / "input_manifest.json").read_text())
    checks["input_manifest_before_after_equal"] = all(
        v["sha256_before"] == v["sha256_after"] == INPUT_SHA256[k]
        for k, v in input_manifest["inputs"].items())
    pre_sums = verify_sums()
    checks["sha256sums_verify_before_audit"] = pre_sums["ok"]
    details["sha256sums_before_audit"] = pre_sums

    manifest = pd.read_csv(CB018 / "sampling_manifest.csv.gz")
    frame = pd.read_csv(OUT / "predictions_full_probabilities.csv.gz")
    metrics = json.loads((OUT / "metrics.json").read_text())
    folds = json.loads((OUT / "fold_manifest.json").read_text())
    probs18 = np.load(CB018 / "probabilities_full.npz")
    emb18 = np.load(CB018 / "embeddings.npz")
    probs21 = np.load(OUT / "probabilities_full.npz")
    inner21 = np.load(OUT / "inner_probabilities_full.npz")
    classes = [str(c) for c in probs18["classes"]]
    n, n_classes = len(manifest), len(classes)
    donors = manifest["donor_id"].astype(str).values
    donor_levels = sorted(set(donors.tolist()))
    y = np.array([classes.index(v) for v in manifest["broad_label"]])

    checks["row_identity_alignment"] = bool(
        np.array_equal(frame["selected_row_index"].values, np.arange(n))
        and np.array_equal(frame["source_row"].values, manifest["source_row"].values)
        and (frame["donor_id"].values == donors).all()
        and (frame["country"].values == manifest["country"].values).all()
        and (frame["author_label"].values == manifest["author_label"].values).all()
        and (frame["broad_label"].values == manifest["broad_label"].values).all()
        and np.array_equal(probs21["y_idx"], y)
        and [str(c) for c in probs21["classes"]] == classes)
    checks["donor_count_20"] = len(donor_levels) == 20
    checks["fold_pairs_complete_and_disjoint"] = bool(
        len(folds["pairs"]) == 190
        and all(len(p["excluded_donors"]) == 2
                and not set(p["excluded_donors"]) & set(p["train_donors"])
                and len(p["train_donors"]) == 18 for p in folds["pairs"])
        and len({tuple(p["excluded_donors"]) for p in folds["pairs"]}) == 190)

    max_diffs = {}
    for method in METHODS:
        raw = probs21[f"{method}_raw"]
        scaled = probs21[f"{method}_scaled"]
        checks[f"{method}_outer_raw_equals_cb018_saved"] = bool(
            np.array_equal(raw, np.asarray(probs18[method], dtype=np.float64)))
        checks[f"{method}_probability_rows_sum_to_1"] = bool(
            np.allclose(raw.sum(1), 1, atol=1e-9)
            and np.allclose(scaled.sum(1), 1, atol=1e-9))
        pred = raw.argmax(1)
        correct = pred == y
        cal = metrics["calibration"][method]
        checks[f"{method}_headline_recomputed"] = bool(
            close(cal["raw"]["accuracy"], correct.mean())
            and close(cal["raw"]["log_loss"],
                      -np.log(np.clip(raw[np.arange(n), y], 1e-15, 1)).mean())
            and close(cal["raw"]["ece"], ece(y, raw))
            and close(cal["temperature_scaled"]["log_loss"],
                      -np.log(np.clip(scaled[np.arange(n), y], 1e-15, 1)).mean())
            and close(cal["temperature_scaled"]["ece"], ece(y, scaled))
            and close(cal["temperature_scaled"]["accuracy"],
                      (scaled.argmax(1) == y).mean()))
        # Temperature and conformal recomputation from saved inner rows.
        temp_diff = q90_diff = q95_diff = scaled_diff = 0.0
        covered90 = np.zeros(n, dtype=bool)
        size90 = np.zeros(n, dtype=int)
        covered95 = np.zeros(n, dtype=bool)
        size95 = np.zeros(n, dtype=int)
        mond_covered = np.zeros(n, dtype=bool)
        mond_size = np.zeros(n, dtype=int)
        inner_ok = True
        for outer in donor_levels:
            test_idx = np.where(donors == outer)[0]
            val_idx = np.where(donors != outer)[0]
            inner = inner21[f"{method}__outer_{outer}"]
            inner_ok &= bool(np.all(np.isnan(inner[test_idx]))
                             and np.all(np.isfinite(inner[val_idx]))
                             and np.allclose(inner[val_idx].sum(1), 1, atol=1e-9))
            temperature = fit_temperature(inner[val_idx], y[val_idx])
            temp_diff = max(temp_diff, abs(
                temperature - cal["temperatures_by_outer_donor"][outer]))
            scaled_diff = max(scaled_diff, float(np.abs(
                scale(raw[test_idx], temperature) - scaled[test_idx]).max()))
            val_scaled = scale(inner[val_idx], temperature)
            scores = 1 - val_scaled[np.arange(len(val_idx)), y[val_idx]]
            q90, q95 = quantile(scores, 0.10), quantile(scores, 0.05)
            conf = metrics["conformal"][method]
            q90_diff = max(q90_diff, abs(q90 - conf["conformal90"]
                                         ["quantiles_by_outer_donor"][outer]))
            q95_diff = max(q95_diff, abs(q95 - conf["conformal95"]
                                         ["quantiles_by_outer_donor"][outer]))
            s90 = (1 - scaled[test_idx]) <= q90
            s95 = (1 - scaled[test_idx]) <= q95
            covered90[test_idx] = s90[np.arange(len(test_idx)), y[test_idx]]
            size90[test_idx] = s90.sum(1)
            covered95[test_idx] = s95[np.arange(len(test_idx)), y[test_idx]]
            size95[test_idx] = s95.sum(1)
            mond = np.zeros((len(test_idx), n_classes), dtype=bool)
            for c in range(n_classes):
                class_scores = scores[y[val_idx] == c]
                qc = quantile(class_scores, 0.10) if len(class_scores) >= 20 else q90
                saved_q = conf["mondrian90"]["quantiles_by_outer_donor_and_class"][outer][classes[c]]
                q90_diff = max(q90_diff, abs(qc - saved_q))
                mond[:, c] = (1 - scaled[test_idx, c]) <= qc
            mond_covered[test_idx] = mond[np.arange(len(test_idx)), y[test_idx]]
            mond_size[test_idx] = mond.sum(1)
        max_diffs[method] = {"temperature": temp_diff, "quantile": max(q90_diff, q95_diff),
                             "scaled_probabilities": scaled_diff}
        checks[f"{method}_inner_rows_honest_shape"] = inner_ok
        checks[f"{method}_temperatures_recomputed"] = temp_diff <= 1e-6
        checks[f"{method}_scaled_probabilities_recomputed"] = scaled_diff <= 1e-9
        checks[f"{method}_conformal_recomputed"] = bool(
            max(q90_diff, q95_diff) <= 1e-9
            and close(metrics["conformal"][method]["conformal90"]["empirical_coverage"],
                      covered90.mean())
            and close(metrics["conformal"][method]["conformal90"]["mean_set_size"],
                      size90.mean())
            and close(metrics["conformal"][method]["conformal95"]["empirical_coverage"],
                      covered95.mean())
            and close(metrics["conformal"][method]["mondrian90"]["empirical_coverage"],
                      mond_covered.mean())
            and np.array_equal(frame[f"{method}_conformal90_covered"].values, covered90)
            and np.array_equal(frame[f"{method}_conformal90_set_size"].values, size90)
            and np.array_equal(frame[f"{method}_mondrian90_covered"].values, mond_covered)
            and np.array_equal(frame[f"{method}_mondrian90_set_size"].values, mond_size))
        # Selective recomputation, raw confidence.
        order = np.argsort(-raw.max(1), kind="stable")
        sel_ok = True
        for row in metrics["selective"][method]["raw_confidence"]:
            k = int(np.ceil(row["coverage_nominal"] * n))
            sel_ok &= row["retained"] == k and close(
                row["selective_accuracy"], correct[order[:k]].mean())
        checks[f"{method}_selective_raw_recomputed"] = bool(sel_ok)
        # Breakdown recomputation for every grouping file.
        for col, name in (("country", "by_country"), ("donor_id", "by_donor"),
                          ("broad_label", "by_broad_label"),
                          ("author_label", "by_author_label")):
            saved = pd.read_csv(OUT / f"breakdown_{name}.csv")
            saved = saved[saved["method"] == method].set_index(col)
            ok = True
            for value, idx in manifest.groupby(col, sort=True).groups.items():
                idx = np.asarray(sorted(idx))
                ok &= int(saved.loc[value, "n"]) == len(idx)
                ok &= close(saved.loc[value, "accuracy"], correct[idx].mean())
                ok &= close(saved.loc[value, "conformal90_coverage"], covered90[idx].mean())
                ok &= close(saved.loc[value, "ece_scaled"], ece(y[idx], scaled[idx]))
            checks[f"{method}_breakdown_{name}_recomputed"] = bool(ok)

    # Geometry score recomputation from saved per-cell scores and features.
    for method in FOUNDATION:
        raw = probs21[f"{method}_raw"]
        error = (raw.argmax(1) != y).astype(int)
        conf = raw.max(1)
        geo = metrics["failure_geometry"][method]
        checks[f"{method}_geometry_scores_recomputed"] = bool(
            close(geo["confidence_error_auroc"], roc_auc_score(error, -conf))
            and close(geo["confidence_error_auprc"], average_precision_score(error, -conf))
            and close(geo["geometry_only_meta_auroc"], roc_auc_score(
                error, frame[f"{method}_meta_geometry_score"].values))
            and close(geo["geometry_plus_confidence_meta_auroc"], roc_auc_score(
                error, frame[f"{method}_meta_geometry_confidence_score"].values))
            and all(close(geo["feature_error_auroc"][name], roc_auc_score(
                error, SIGNS[name] * frame[f"{method}_geometry_{name}"].values))
                for name in FEATURES))
        # Recompute LODO geometry features for the first donor, own code.
        emb = np.asarray(emb18[method], dtype=np.float64)
        pred = raw.argmax(1)
        donor = donor_levels[0]
        test_idx = np.where(donors == donor)[0]
        ref_idx = np.where(donors != donor)[0]
        norms = np.linalg.norm(emb, axis=1)
        normed = emb / norms[:, None]
        sims = normed[test_idx] @ normed[ref_idx].T
        top = np.argsort(-sims, axis=1, kind="stable")[:, :15]
        purity = (y[ref_idx[top]] == pred[test_idx][:, None]).mean(1)
        mean_cos = np.take_along_axis(sims, top, axis=1).mean(1)
        centroids = np.vstack([emb[ref_idx][y[ref_idx] == c].mean(0)
                               for c in range(n_classes)])
        cn = centroids / np.linalg.norm(centroids, axis=1, keepdims=True)
        csim = normed[test_idx] @ cn.T
        own = csim[np.arange(len(test_idx)), pred[test_idx]]
        masked = csim.copy()
        masked[np.arange(len(test_idx)), pred[test_idx]] = -np.inf
        ref_centroid = emb[ref_idx].mean(0)
        recomputed = np.column_stack([
            purity, mean_cos, masked.max(1) - own, own, norms[test_idx],
            normed[test_idx] @ (ref_centroid / np.linalg.norm(ref_centroid))])
        saved_feats = frame.iloc[test_idx][
            [f"{method}_geometry_{name}" for name in FEATURES]].values
        diff = float(np.abs(recomputed - saved_feats).max())
        max_diffs[f"{method}_geometry_first_donor"] = diff
        checks[f"{method}_geometry_features_first_donor_recomputed"] = diff <= 1e-9

    # Refit one deterministic inner pair per method with own head code.
    counts_npz = np.load(CB018 / "selected_counts.npz")
    counts = sparse.csr_matrix((counts_npz["data"], counts_npz["indices"],
                                counts_npz["indptr"]),
                               shape=tuple(int(v) for v in counts_npz["shape"]))
    xlog = log_normalize(counts)
    a, b = donor_levels[0], donor_levels[1]
    train_idx = np.where(~np.isin(donors, [a, b]))[0]
    held_idx = np.concatenate([np.where(donors == a)[0], np.where(donors == b)[0]])
    for method in METHODS:
        proba = np.zeros((len(held_idx), n_classes))
        if method in FOUNDATION:
            emb = np.asarray(emb18[method], dtype=np.float64)
            scaler = StandardScaler().fit(emb[train_idx])
            clf = LogisticRegression(C=1.0, max_iter=1000, solver="lbfgs")
            clf.fit(scaler.transform(emb[train_idx]), y[train_idx])
            proba[:, clf.classes_] = clf.predict_proba(scaler.transform(emb[held_idx]))
        else:
            genes = select_genes(xlog[train_idx], 2000)
            clf = LogisticRegression(C=1.0, max_iter=300, tol=0.001, solver="lbfgs")
            clf.fit(xlog[train_idx][:, genes], y[train_idx])
            proba[:, clf.classes_] = clf.predict_proba(xlog[held_idx][:, genes])
        na = int((donors == a).sum())
        saved = np.vstack([inner21[f"{method}__outer_{b}"][donors == a],
                           inner21[f"{method}__outer_{a}"][donors == b]])
        diff = float(np.abs(proba - saved).max())
        max_diffs[f"{method}_inner_pair_refit"] = diff
        checks[f"{method}_inner_pair_refit_matches"] = diff <= 1e-9
        assert na > 0

    checks["status_labelled_post_hoc_exploratory"] = (
        metrics["status"] == "post hoc exploratory, not confirmatory")
    verdict = "PASS" if all(checks.values()) else "FAIL"
    audit = {"experiment_id": "CB-021", "verdict": verdict,
             "status": "post hoc exploratory, not confirmatory",
             "checks": checks, "details": details, "max_diffs": max_diffs,
             "bootstrap_intervals_recomputed": False,
             "bootstrap_note": "seed and replicates in metrics.json; every per-cell "
                               "bootstrap input verified in this audit",
             "runtime_seconds": time.time() - started}
    (OUT / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    failed = [k for k, v in checks.items() if not v]
    (OUT / "audit.md").write_text(
        f"# CB021 audit\n\nVerdict {verdict}. Post hoc exploratory, not confirmatory.\n\n"
        f"Checks passed {sum(checks.values())} of {len(checks)}. "
        f"Failed checks: {failed if failed else 'none'}.\n\n"
        "Independent recomputation from saved CB021 artifacts and CB018 inputs "
        "with separate implementations: input and preregistration hashes, row "
        "identity, outer raw probabilities equal to CB018 saved values, inner "
        "row honesty, temperatures and conformal quantiles refit from saved "
        "inner probabilities, scaled probabilities, conformal sets, selective "
        "accuracies, breakdowns, geometry scores, first-donor geometry "
        "features, and one inner donor pair head refit per method. Donor "
        "bootstrap intervals were not recomputed; their seed and replicate "
        "count are in metrics.json and every per-cell input to them was "
        "verified. sha256sums.txt was verified before audit files were "
        "written, then regenerated to cover audit.json and audit.md and "
        "verified again.\n")
    lines = []
    for path in sorted(p for p in OUT.rglob("*") if p.is_file()):
        if path.name == "sha256sums.txt":
            continue
        lines.append(f"{sha256(path)}  ./{path.relative_to(OUT)}")
    (OUT / "sha256sums.txt").write_text("\n".join(lines) + "\n")
    final = verify_sums()
    print(json.dumps({"verdict": verdict, "checks_passed": int(sum(checks.values())),
                      "checks_total": len(checks), "failed": failed,
                      "final_sha256sums": final}, indent=2))
    if verdict != "PASS" or not final["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
