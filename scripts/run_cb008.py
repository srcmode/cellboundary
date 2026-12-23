#!/usr/bin/env python3
"""CB-008: failure geometry in Geneformer embedding space.

Do geometric features (kNN label purity among training donors, centroid
distance ratio, local density, embedding norm, donor-centroid distance)
identify annotation errors beyond softmax confidence, in both cohorts under
leave-one-donor-out? A meta-classifier combining geometry is itself trained
donor-held-out to avoid leakage.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.pilot import load_pilot
from cellboundary.reporting import Experiment

CFG = {"seed": 20261220, "knn_k": 15}
FEATURES = ["knn_pred_purity", "knn_mean_cosine", "centroid_margin", "pred_centroid_cosine",
            "embeddings_norm", "donor_centroid_cosine"]


def geometry_features(emb, y_ref, pred, donors, classes, k=None):
    """LODO deployable features: reference sets exclude the cell's donor and
    only the predicted label is used for the test cell, never its true label.
    y_ref holds training-donor reference labels for neighbours/centroids.

    Degenerate geometry raises instead of emitting NaN features: zero-norm
    embeddings or centroids have no cosine, and a class absent from a
    fold's training donors has no centroid to margin against.
    """
    emb = np.asarray(emb, dtype=np.float64)
    y_ref = np.asarray(y_ref); pred = np.asarray(pred); donors = np.asarray(donors)
    classes = list(classes)
    if k is None:
        k = CFG["knn_k"]
    if isinstance(k, bool) or int(k) != k or k < 1:
        raise ValueError(f"k must be a positive integer; got {k!r}")
    k = int(k)
    if emb.ndim != 2 or emb.shape[0] == 0 or emb.shape[1] == 0:
        raise ValueError(f"emb must be a non-empty 2D array; got shape {emb.shape}")
    n = emb.shape[0]
    for name, arr in (("y_ref", y_ref), ("pred", pred), ("donors", donors)):
        if arr.ndim != 1 or len(arr) != n:
            raise ValueError(
                f"{name} must be 1D with one entry per embedding row; "
                f"got {arr.shape} for {n} rows")
    if len(classes) < 2 or len(set(classes)) != len(classes):
        raise ValueError("classes must contain at least two unique labels")
    for name, arr in (("y_ref", y_ref), ("pred", pred)):
        unknown = sorted(set(arr.tolist()) - set(classes))
        if unknown:
            raise ValueError(f"{name} labels not in classes: {unknown}")
    if not np.all(np.isfinite(emb)):
        raise ValueError("emb must contain only finite values")
    norms = np.linalg.norm(emb, axis=1)
    if np.any(norms == 0):
        raise ValueError(
            f"zero-norm embeddings at rows {np.where(norms == 0)[0].tolist()} "
            f"have no cosine geometry")
    donor_levels = sorted(set(donors.tolist()))
    if len(donor_levels) < 2:
        raise ValueError("leave-one-donor-out geometry needs at least two donors")
    class_index = {c: i for i, c in enumerate(classes)}
    feats = np.zeros((n, len(FEATURES)))
    normed = emb / norms[:, None]
    for donor in donor_levels:
        te = np.where(donors == donor)[0]; tr = np.where(donors != donor)[0]
        if k > len(tr):
            raise ValueError(
                f"k={k} exceeds the {len(tr)} training-donor reference cells "
                f"available when donor {donor!r} is held out")
        sims = normed[te] @ normed[tr].T
        # Stable descending sort: neighbour ties break by reference order,
        # not by argpartition's unspecified selection.
        top = np.argsort(-sims, axis=1, kind="stable")[:, :k]
        for i, cell in enumerate(te):
            neigh = tr[top[i]]
            feats[cell, 0] = np.mean(y_ref[neigh] == pred[cell])
            feats[cell, 1] = np.mean(sims[i, top[i]])
        centroids = []
        for c in classes:
            rows = emb[tr][y_ref[tr] == c]
            if len(rows) == 0:
                raise ValueError(
                    f"class {c!r} is absent from training donors when donor "
                    f"{donor!r} is held out; its centroid is undefined")
            centroids.append(rows.mean(0))
        centroids = np.vstack(centroids)
        centroid_norms = np.linalg.norm(centroids, axis=1)
        if np.any(centroid_norms == 0):
            bad = [classes[i] for i in np.where(centroid_norms == 0)[0]]
            raise ValueError(
                f"zero-norm class centroids {bad} when donor {donor!r} is held out")
        cn = centroids / centroid_norms[:, None]
        csim = normed[te] @ cn.T
        pred_idx = np.array([class_index[p] for p in pred[te].tolist()])
        own = csim[np.arange(len(te)), pred_idx]
        masked = csim.copy()
        masked[np.arange(len(te)), pred_idx] = -np.inf
        best_other = masked.max(1)
        feats[te, 2] = best_other - own          # centroid_margin: higher = riskier
        feats[te, 3] = own
        feats[te, 4] = norms[te]
        donor_centroid = emb[tr].mean(0)
        if np.linalg.norm(donor_centroid) == 0:
            raise ValueError(
                f"training-donor centroid is zero when donor {donor!r} is held out")
        feats[te, 5] = normed[te] @ (donor_centroid / np.linalg.norm(donor_centroid))
    return feats


def main():
    exp = Experiment("CB-008")
    # CB-004 predictions for confidence comparator
    pred = pd.read_csv(Path(__file__).resolve().parents[1] /
                       "experiments/CB-004/predictions_lodo.csv.gz")
    results = {}
    for cohort in ["kang", "wilk"]:
        d = load_pilot(cohort)
        classes = np.array(sorted(set(d["y"])))
        p = pred[pred.cohort == cohort].reset_index(drop=True)
        assert (p["barcode"].values == d["meta"]["barcode"].values).all(), "prediction alignment"
        feats = geometry_features(d["emb"].astype(np.float64), d["y"],
                                  p["gf_pred"].values.astype(str), d["donors"], classes)
        error = (~p["gf_correct"].values).astype(int)
        conf = p["gf_conf"].values
        row = {"n": int(len(error)), "error_rate": float(error.mean()),
               "confidence_error_auroc": float(roc_auc_score(error, -conf)),
               "confidence_error_auprc": float(average_precision_score(error, -conf)),
               "feature_error_auroc": {}}
        # Direction: purity/own-cosine/density protective (negate), ratio risky.
        signs = {"knn_pred_purity": -1, "knn_mean_cosine": -1, "centroid_margin": 1,
                 "pred_centroid_cosine": -1, "embeddings_norm": 1, "donor_centroid_cosine": -1}
        for j, name in enumerate(FEATURES):
            row["feature_error_auroc"][name] = float(
                roc_auc_score(error, signs[name] * feats[:, j]))
        # Meta-classifier donor-held-out: train on other donors' features+conf
        Xmeta = np.column_stack([feats, conf])
        meta_score = np.zeros(len(error))
        for donor in sorted(set(d["donors"])):
            te = d["donors"] == donor; tr = ~te
            sc = StandardScaler().fit(Xmeta[tr])
            clf = LogisticRegression(C=1.0, max_iter=1000).fit(sc.transform(Xmeta[tr]), error[tr])
            meta_score[te] = clf.predict_proba(sc.transform(Xmeta[te]))[:, 1]
        row["geometry_plus_confidence_error_auroc"] = float(roc_auc_score(error, meta_score))
        row["geometry_plus_confidence_error_auprc"] = float(average_precision_score(error, meta_score))
        # Geometry only meta
        meta_g = np.zeros(len(error))
        for donor in sorted(set(d["donors"])):
            te = d["donors"] == donor; tr = ~te
            sc = StandardScaler().fit(feats[tr])
            clf = LogisticRegression(C=1.0, max_iter=1000).fit(sc.transform(feats[tr]), error[tr])
            meta_g[te] = clf.predict_proba(sc.transform(feats[te]))[:, 1]
        row["geometry_only_error_auroc"] = float(roc_auc_score(error, meta_g))
        # Intrinsic dimensionality per class (participation ratio of PCA spectrum)
        pr = {}
        for lab in classes:
            E = d["emb"][d["y"] == lab].astype(np.float64)
            E = E - E.mean(0)
            s = np.linalg.svd(E, compute_uv=False) ** 2
            pr[lab] = float((s.sum() ** 2) / (s ** 2).sum())
        row["class_participation_ratio"] = pr
        # Error rate by knn purity decile
        qs = np.quantile(feats[:, 0], np.linspace(0, 1, 11))
        row["error_by_purity_decile"] = [
            {"decile": i + 1, "purity_range": [float(qs[i]), float(qs[i + 1])],
             "error_rate": float(error[(feats[:, 0] >= qs[i]) &
                                       (feats[:, 0] <= qs[i + 1] if i == 9 else feats[:, 0] < qs[i + 1])].mean())}
            for i in range(10)]
        results[cohort] = row
        exp.say(f"{cohort}: conf AUROC {row['confidence_error_auroc']:.4f} "
                f"geometry {row['geometry_only_error_auroc']:.4f} "
                f"combined {row['geometry_plus_confidence_error_auroc']:.4f} "
                f"features {row['feature_error_auroc']}")
        out = pd.DataFrame(feats, columns=FEATURES)
        out.insert(0, "barcode", d["meta"]["barcode"].values)
        out["donor"] = d["donors"]; out["label"] = d["y"]
        out["error"] = error; out["confidence"] = conf; out["meta_score"] = meta_score
        out.to_csv(exp.out / f"geometry_{cohort}.csv.gz", index=False, compression="gzip")
    exp.write_json("metrics.json", results)
    exp.write_json("dataset_manifest.json",
                   {"cells": "CB-004 pilot cells both cohorts; errors from CB-004 LODO Geneformer head",
                    "reference_sets": "training donors only per fold; test-cell features use predicted label only, no true-label leakage"})
    exp.write_json("model_manifest.json",
                   {"model": "Geneformer V1-10M frozen CB-004 embeddings; no new inference",
                    "meta_classifier": "Logistic regression on geometry+confidence, donor-held-out"})
    K, W = results["kang"], results["wilk"]
    report = f"""# CB-008 analysis report

## Question
Is annotation failure geometrically structured in Geneformer embedding space, and do geometric features identify errors beyond softmax confidence under donor shift?

## Method
CB-004 pilot cells and LODO errors in both cohorts. Per fold, reference sets exclude the test donor: kNN (k=15) predicted-label purity and mean cosine among training-donor cells, predicted-class-versus-best-other centroid cosine margin. Test-cell true labels are never used in features, so the detector is deployable, embedding norm, cosine to training-donor centroid. Error-detection AUROC per feature, plus donor-held-out logistic meta-classifiers (geometry only; geometry plus confidence) versus confidence alone. Class intrinsic dimensionality via PCA participation ratio.

## Results
Kang: confidence AUROC {K['confidence_error_auroc']:.4f}, geometry only {K['geometry_only_error_auroc']:.4f}, combined {K['geometry_plus_confidence_error_auroc']:.4f}. Wilk: confidence {W['confidence_error_auroc']:.4f}, geometry only {W['geometry_only_error_auroc']:.4f}, combined {W['geometry_plus_confidence_error_auroc']:.4f}. Per-feature AUROCs and purity-decile error rates in metrics.json; error should concentrate in low-purity deciles if failure is geometric.

## Interpretation
Geometry that adds error detection beyond confidence in both cohorts is a deployable reliability signal: cells in label-mixed neighbourhoods or closer to a rival centroid can be abstained on even when softmax is confident. Failure to add beyond confidence means confidence already encodes the geometry. Either result is reported as found.

## Limitations
Errors are defined against annotation-derived labels; geometry features use predicted label only; reference neighbour and centroid labels come from training donors. Pilot cap sampling. Meta-classifier is linear.

## Next
Abstention policy evaluation at fixed coverage using predicted-label geometry, and replication on stim arm errors from CB-006.
"""
    exp.finish("Failure geometry in embedding space",
               "Geometric features identify donor-held-out annotation errors beyond confidence in both cohorts.",
               CFG, report)

if __name__ == "__main__":
    main()
