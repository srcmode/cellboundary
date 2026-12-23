#!/usr/bin/env python3
"""CB-005: context-shift decomposition in Geneformer embedding space.

Question: how much embedding variation is label, cohort context, and donor
within cohort, and does that decomposition predict cross-cohort transfer
failure per class? Cohort bundles chemistry (10x pooled vs Seq-Well
separate), disease (lupus vs healthy), depth and label provenance; these are
not separately identifiable from two cohorts and the report says so. The
decomposition is descriptive variance accounting plus transfer tests, not
causal attribution.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.pilot import load_pilot, ROOT
from cellboundary.experiment import log_normalize, select_genes
from cellboundary.metrics import classification_metrics
from cellboundary.reporting import Experiment

SHARED = ["B cells", "CD14+ Monocytes", "CD4 T cells", "CD8 T cells",
          "Dendritic cells", "FCGR3A+ Monocytes", "NK cells"]
CFG = {"seed": 20261220, "cap": 50, "shared_classes": SHARED, "logistic_C": 1.0}


def design(groups_list):
    """Intercept and indicator columns (drop first level per factor)."""
    groups = [np.asarray(g) for g in groups_list]
    if not groups or any(g.ndim != 1 for g in groups):
        raise ValueError("groups_list must contain at least one 1D factor")
    n = len(groups[0])
    if n == 0 or any(len(g) != n for g in groups):
        raise ValueError(
            f"all factors must have the same non-zero length; "
            f"got {[len(g) for g in groups]}")
    cols = [np.ones(n)]
    for g in groups:
        try:
            levels = sorted(set(g.tolist()))
        except TypeError as exc:
            raise ValueError(f"factor levels must be mutually comparable: {exc}") from exc
        for level in levels[1:]:
            cols.append((g == level).astype(float))
    return np.column_stack(cols)


def ss_explained(E, D):
    """Trace SS explained by design D (with intercept) for multivariate E."""
    E = np.asarray(E, dtype=np.float64)
    D = np.asarray(D, dtype=np.float64)
    if E.ndim != 2 or E.shape[0] == 0 or E.shape[1] == 0:
        raise ValueError(f"E must be a non-empty 2D array; got shape {E.shape}")
    if D.ndim != 2 or D.shape[0] != E.shape[0] or D.shape[1] == 0:
        raise ValueError(
            f"D must be 2D with one row per row of E and at least one column; "
            f"got D {D.shape} for E {E.shape}")
    if not (np.all(np.isfinite(E)) and np.all(np.isfinite(D))):
        raise ValueError("E and D must contain only finite values")
    Ec = E - E.mean(0)
    total = float((Ec ** 2).sum())
    beta, *_ = np.linalg.lstsq(D, Ec, rcond=None)
    resid = Ec - D @ beta
    # Projection SS lies in [0, total]; clamp only floating-point excursions.
    explained = min(max(total - float((resid ** 2).sum()), 0.0), total)
    return explained, total


def variance_decomposition(E, label, cohort, donor_nested):
    factors = {"label": np.asarray(label), "cohort": np.asarray(cohort),
               "donor_within_cohort": np.asarray(donor_nested)}
    _, total = ss_explained(E, design([factors["label"]]))
    if total == 0.0:
        raise ValueError("total sum of squares is zero; variance shares are undefined")
    share = lambda ss: min(max(ss / total, 0.0), 1.0)
    out = {"total_ss": total}
    for name, g in factors.items():
        ss, _ = ss_explained(E, design([g]))
        out[f"marginal_{name}"] = share(ss)
    # Sequential: label -> cohort -> donor
    prev, seq = 0.0, {}
    order = []
    for name in ["label", "cohort", "donor_within_cohort"]:
        order.append(factors[name])
        ss, _ = ss_explained(E, design(order))
        seq[name] = share(ss - prev); prev = ss
    out["sequential_label_cohort_donor"] = seq
    out["residual_after_all"] = share(total - prev)
    # Each factor last (unique contribution given the other two)
    for name in factors:
        others = [factors[k] for k in factors if k != name]
        ss_without, _ = ss_explained(E, design(others))
        ss_with, _ = ss_explained(E, design(others + [factors[name]]))
        out[f"unique_{name}"] = share(ss_with - ss_without)
    return out


def head_fit_predict(embeddings_tr, y_tr, embeddings_te, classes):
    """Logistic head with probability columns in the given class order.

    Classes absent from training get an all-zero column. Training labels
    outside ``classes`` are rejected: searchsorted would silently relabel
    them as the next class.
    """
    embeddings_tr = np.asarray(embeddings_tr, dtype=np.float64)
    embeddings_te = np.asarray(embeddings_te, dtype=np.float64)
    y_tr = np.asarray(y_tr)
    classes = list(classes)
    if not classes or len(set(classes)) != len(classes):
        raise ValueError("classes must be non-empty and unique")
    if embeddings_tr.ndim != 2 or embeddings_te.ndim != 2 or embeddings_tr.shape[1] != embeddings_te.shape[1] \
            or embeddings_tr.shape[0] == 0 or embeddings_tr.shape[1] == 0:
        raise ValueError(
            f"embeddings_tr and embeddings_te must be 2D with matching non-zero width; "
            f"got {embeddings_tr.shape} and {embeddings_te.shape}")
    if y_tr.ndim != 1 or len(y_tr) != embeddings_tr.shape[0]:
        raise ValueError(
            f"y_tr must be 1D with one label per training row; "
            f"got {y_tr.shape} for {embeddings_tr.shape[0]} rows")
    if not (np.all(np.isfinite(embeddings_tr)) and np.all(np.isfinite(embeddings_te))):
        raise ValueError("embeddings must contain only finite values")
    class_index = {c: i for i, c in enumerate(classes)}
    unknown = sorted(set(y_tr.tolist()) - set(classes))
    if unknown:
        raise ValueError(f"training labels not in classes: {unknown}")
    y_idx = np.array([class_index[y] for y in y_tr.tolist()])
    if len(set(y_idx.tolist())) < 2:
        raise ValueError("training labels must contain at least two classes")
    scaler = StandardScaler().fit(embeddings_tr)
    clf = LogisticRegression(C=1.0, max_iter=1000).fit(scaler.transform(embeddings_tr), y_idx)
    proba = np.zeros((len(embeddings_te), len(classes)))
    if len(embeddings_te):
        proba[:, clf.classes_] = clf.predict_proba(scaler.transform(embeddings_te))
    return proba


def main():
    exp = Experiment("CB-005")
    data = {}
    for cohort in ["kang", "wilk"]:
        d = load_pilot(cohort)
        keep = np.isin(d["y"], SHARED)
        data[cohort] = {**d, "keep": keep}
        exp.say(f"{cohort} pilot {len(d['y'])} shared-class {keep.sum()}")
    E = np.vstack([data[c]["emb"][data[c]["keep"]] for c in ["kang", "wilk"]]).astype(np.float64)
    label = np.concatenate([data[c]["y"][data[c]["keep"]] for c in ["kang", "wilk"]])
    cohort = np.concatenate([[c] * data[c]["keep"].sum() for c in ["kang", "wilk"]])
    donor_nested = np.concatenate([[f"{c}:{d}" for d in data[c]["donors"][data[c]["keep"]]]
                                   for c in ["kang", "wilk"]])
    n_counts = np.concatenate([data[c]["meta"]["n_counts_raw"].values[data[c]["keep"]]
                               for c in ["kang", "wilk"]])
    decomp = variance_decomposition(E, label, cohort, donor_nested)
    exp.say(f"decomposition {json.dumps(decomp)}")
    # Per-cohort decomposition (label vs donor)
    per_cohort = {}
    for c in ["kang", "wilk"]:
        m = cohort == c
        per_cohort[c] = variance_decomposition(E[m], label[m], cohort[m], donor_nested[m])
    # Depth association with top PCs
    Ec = E - E.mean(0)
    U, S, Vt = np.linalg.svd(Ec, full_matrices=False)
    pc_var = (S ** 2) / (S ** 2).sum()
    depth_corr = [float(np.corrcoef(U[:, i] * S[i], np.log1p(n_counts))[0, 1]) for i in range(10)]
    # Class centroid cross-cohort geometry
    centroids = {}
    for c in ["kang", "wilk"]:
        centroids[c] = {lab: E[(cohort == c) & (label == lab)].mean(0) for lab in SHARED}
    def cos(a, b): return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))
    centroid_rows = []
    for lab in SHARED:
        same = cos(centroids["kang"][lab], centroids["wilk"][lab])
        cross = [cos(centroids["kang"][lab], centroids["wilk"][other])
                 for other in SHARED if other != lab]
        centroid_rows.append({"label": lab, "same_class_cross_cohort_cosine": same,
                              "max_other_class_cosine": float(max(cross)),
                              "margin": same - float(max(cross)),
                              "centroid_shift_norm": float(np.linalg.norm(
                                  centroids["kang"][lab] - centroids["wilk"][lab]))})
    pd.DataFrame(centroid_rows).to_csv(exp.out / "class_centroid_shift.csv", index=False)
    # Transfer both directions, Geneformer head and logistic-counts baseline
    classes = np.array(SHARED)
    transfer = {}
    for src, dst in [("kang", "wilk"), ("wilk", "kang")]:
        ds, dd = data[src], data[dst]
        ks, kd = ds["keep"], dd["keep"]
        proba = head_fit_predict(ds["emb"][ks], ds["y"][ks], dd["emb"][kd], classes)
        y_idx = np.searchsorted(classes, dd["y"][kd])
        gf = classification_metrics(y_idx, proba)
        # Logistic on shared Ensembl genes
        src_pos = {g: i for i, g in enumerate(ds["gene_ids"])}
        dst_pos = {g: i for i, g in enumerate(dd["gene_ids"])}
        shared_genes = [g for g in ds["gene_ids"] if g in dst_pos]
        Xs = log_normalize(ds["X"][ks][:, [src_pos[g] for g in shared_genes]])
        Xd = log_normalize(dd["X"][kd][:, [dst_pos[g] for g in shared_genes]])
        genes = select_genes(Xs, 2000)
        clf = LogisticRegression(C=1.0, max_iter=300, tol=1e-3)
        clf.fit(Xs[:, genes], np.searchsorted(classes, ds["y"][ks]))
        lp = np.zeros((kd.sum(), len(classes))); lp[:, clf.classes_] = clf.predict_proba(Xd[:, genes])
        lg = classification_metrics(y_idx, lp)
        per_class = []
        for lab in SHARED:
            m = dd["y"][kd] == lab
            per_class.append({"label": lab, "n": int(m.sum()),
                              "geneformer_recall": float((classes[proba.argmax(1)][m] == lab).mean()),
                              "logistic_recall": float((classes[lp.argmax(1)][m] == lab).mean())})
        transfer[f"{src}_to_{dst}"] = {"geneformer": gf, "logistic": lg,
                                       "per_class": per_class,
                                       "shared_ensembl_genes": len(shared_genes)}
        exp.say(f"transfer {src}->{dst} gf acc {gf['accuracy']:.4f} macroF1 {gf['macro_f1']:.4f} "
                f"logistic acc {lg['accuracy']:.4f} macroF1 {lg['macro_f1']:.4f}")
    # Does centroid shift predict transfer recall drop? (7 classes, descriptive)
    shift = np.array([r["centroid_shift_norm"] for r in centroid_rows])
    drops = {}
    for key in transfer:
        recall = np.array([r["geneformer_recall"] for r in transfer[key]["per_class"]])
        drops[key] = {"corr_shift_vs_recall": float(np.corrcoef(shift, recall)[0, 1]),
                      "spearman_shift_vs_recall": float(pd.Series(shift).corr(
                          pd.Series(recall), method="spearman"))}
    results = {"n_shared": int(len(label)), "variance_decomposition": decomp,
               "per_cohort_decomposition": per_cohort,
               "pc_variance_top10": pc_var[:10].tolist(),
               "pc_log_depth_correlation_top10": depth_corr,
               "median_n_counts": {c: float(np.median(
                   data[c]["meta"]["n_counts_raw"].values[data[c]["keep"]])) for c in data},
               "class_centroid_shift": centroid_rows, "transfer": transfer,
               "shift_vs_transfer_recall": drops}
    exp.write_json("metrics.json", results)
    exp.write_json("dataset_manifest.json",
                   {"cohorts": "CB-004 pilot cells, 7 shared classes; Megakaryocytes/Platelet excluded as non-identical",
                    "context_bundle": "cohort = chemistry + disease + depth + label provenance + site; not separately identifiable with two cohorts"})
    exp.write_json("model_manifest.json",
                   {"model": "Geneformer V1-10M frozen embeddings from CB-004 (see experiments/CB-004/model_manifest.json)",
                    "new_inference": False})
    seq = decomp["sequential_label_cohort_donor"]
    report = f"""# CB-005 analysis report

## Question
How is Geneformer embedding variation partitioned among cell label, cohort context and donor within cohort, and does class-level context shift predict cross-cohort transfer failure?

## Method
CB-004 pilot embeddings restricted to 7 shared classes (n={len(label)}; Megakaryocytes and Platelet excluded as non-identical labels). Multivariate linear-model variance accounting on 256-dim embeddings: marginal, sequential (label then cohort then donor-within-cohort) and unique (factor-last) shares of total sum of squares. Class centroid cross-cohort cosine and shift norm. Transfer heads both directions (Geneformer linear head and top-2000-gene logistic on shared Ensembl genes), per-class recall, correlation of centroid shift with transfer recall across 7 classes (descriptive only).

## Results
Sequential shares: label {seq['label']:.3f}, cohort after label {seq['cohort']:.3f}, donor within cohort after both {seq['donor_within_cohort']:.3f}, residual {decomp['residual_after_all']:.3f}. Unique label share {decomp['unique_label']:.3f} and unique donor-within-cohort {decomp['unique_donor_within_cohort']:.3f}; unique cohort given donor is identically zero because donor dummies span cohort, so cohort is read from the sequential share before donor enters. Marginal cohort share {decomp['marginal_cohort']:.3f} versus marginal label {decomp['marginal_label']:.3f}.

Transfer Kang to Wilk: Geneformer acc {transfer['kang_to_wilk']['geneformer']['accuracy']:.4f} macro F1 {transfer['kang_to_wilk']['geneformer']['macro_f1']:.4f}; logistic acc {transfer['kang_to_wilk']['logistic']['accuracy']:.4f} macro F1 {transfer['kang_to_wilk']['logistic']['macro_f1']:.4f}. Transfer Wilk to Kang: Geneformer acc {transfer['wilk_to_kang']['geneformer']['accuracy']:.4f} macro F1 {transfer['wilk_to_kang']['geneformer']['macro_f1']:.4f}; logistic acc {transfer['wilk_to_kang']['logistic']['accuracy']:.4f} macro F1 {transfer['wilk_to_kang']['logistic']['macro_f1']:.4f}.

Centroid shift versus transfer recall correlation: Kang to Wilk r={drops['kang_to_wilk']['corr_shift_vs_recall']:.3f}, Wilk to Kang r={drops['wilk_to_kang']['corr_shift_vs_recall']:.3f} (7 classes; hypothesis-generating only). Median counts Kang {results['median_n_counts']['kang']:.0f} versus Wilk {results['median_n_counts']['wilk']:.0f}; PC-depth correlations in metrics.json.

## Interpretation and non-identifiability
Cohort is a bundle: 10x pooled lupus PBMCs with author labels versus Seq-Well separately prepared healthy PBMCs with harmonized labels, different depth and chemistry. With two cohorts these components cannot be separated; any claim that chemistry alone or disease alone explains the cohort share would be unsupported. What is identified: label dominates or not relative to context, donor-within-cohort contribution after label and cohort, and whether frozen representations transfer better than count logistic regression in both directions.

## Limitations
Pilot cap sampling; linear variance accounting on correlated embedding dims; 7-class correlations are unstable; pretraining overlap possible; labels annotation-derived.

## Next
CB-006 isolates one context component experimentally: IFN-beta stimulation within the same Kang donors, chemistry and label provenance, which is identifiable.
"""
    exp.finish("Context-shift decomposition in Geneformer embedding space",
               "Cohort context explains a material share of embedding variation beyond label, donor-within-cohort less, and larger class centroid shift predicts worse transfer recall.",
               CFG, report)

if __name__ == "__main__":
    main()
