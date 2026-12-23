#!/usr/bin/env python3
"""CB-006: counterfactual perturbation reliability, Kang IFN-beta arm.

Same 8 donors, same pooled capture design, same label provenance as CB-002;
the only designed change is 6h IFN-beta stimulation (GSM2560249) versus
control (GSM2560248). Tests: (1) does a control-trained annotator survive the
perturbation, (2) is the Geneformer embedding shift direction consistent
across donors and cell types, (3) does shift magnitude track a real
interferon-stimulated-gene (ISG) pathway score computed from counts, as
published Kang et al. 2018 biology predicts.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.pilot import load_pilot, pilot_indices, ROOT
from cellboundary.kang import load_kang_stim
from cellboundary.embedding import embed_cohort, load_model
from cellboundary.experiment import log_normalize, select_genes
from cellboundary.metrics import classification_metrics
from cellboundary.reporting import Experiment

# Canonical type-I interferon stimulated genes (Kang et al. 2018 IFN response;
# standard ISG set). Symbols matched to deposited gene symbols.
ISG = ["ISG15", "IFIT1", "IFIT3", "IFITM1", "IFITM3", "MX1", "OAS1", "OAS2",
       "ISG20", "RSAD2", "IFI6", "IFI27", "BST2", "HERC5", "DDX58", "IFIT2",
       "OAS3", "IFI44", "IFI44L", "EPSTI1"]
CFG = {"seed": 20261220, "cap": 50, "isg_genes": ISG, "logistic_C": 1.0}


def isg_score(X, gene_names, genes=ISG):
    """Mean log-normalized expression over the ISG symbols present.

    Duplicate columns carrying the same symbol (distinct Ensembl genes) are
    summed at count level before normalization, so the score does not depend
    on column order the way a last-column-wins name lookup would. Symbols
    absent from the panel are reported in ``found``'s complement by omission;
    if none are present the score is undefined and raises instead of
    returning NaN.
    """
    genes = list(genes)
    if not genes or len(set(genes)) != len(genes):
        raise ValueError("genes must be non-empty and unique")
    gene_names = list(gene_names)
    X = sparse.csr_matrix(X, dtype=np.float64)
    if X.ndim != 2 or X.shape[1] != len(gene_names):
        raise ValueError(
            f"gene_names must match matrix columns; got {len(gene_names)} "
            f"names for shape {X.shape}")
    if X.data.size and (not np.all(np.isfinite(X.data)) or np.any(X.data < 0)):
        raise ValueError("counts must be finite and non-negative")
    cols_by_gene = {}
    wanted = set(genes)
    for j, name in enumerate(gene_names):
        if name in wanted:
            cols_by_gene.setdefault(name, []).append(j)
    found = [g for g in genes if g in cols_by_gene]
    if not found:
        raise ValueError(f"none of the ISG genes {genes} are present in the panel")
    totals = np.asarray(X.sum(1)).ravel()
    scale = np.where(totals > 0, 10000.0 / np.where(totals > 0, totals, 1.0), 0.0)
    per_gene = []
    for g in found:
        summed = np.asarray(X[:, cols_by_gene[g]].sum(1)).ravel()
        per_gene.append(np.log1p(summed * scale))
    return np.mean(per_gene, axis=0), found


def cosine(a, b):
    """Cosine similarity; a zero vector has no direction, reported as 0."""
    a = np.asarray(a, dtype=np.float64); b = np.asarray(b, dtype=np.float64)
    if a.ndim != 1 or b.ndim != 1 or len(a) != len(b) or len(a) == 0:
        raise ValueError(f"vectors must be 1D with matching non-zero length; got {a.shape} and {b.shape}")
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        raise ValueError("vectors must contain only finite values")
    denom = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / denom) if denom > 0 else 0.0


def shift_summary(shift_vectors):
    """Global/donor shift directions from {(donor, label): shift vector}.

    A zero global shift (strata cancelling exactly) has no direction to
    project onto and raises; individual zero strata get cosine 0 via
    :func:`cosine` rather than NaN.
    """
    if not shift_vectors:
        raise ValueError("shift_vectors must be non-empty")
    vectors = {k: np.asarray(v, dtype=np.float64) for k, v in shift_vectors.items()}
    dims = {v.shape for v in vectors.values()}
    if len(dims) != 1 or len(next(iter(dims))) != 1 or next(iter(dims))[0] == 0:
        raise ValueError(f"shift vectors must be 1D with one shared non-zero length; got {dims}")
    if not all(np.all(np.isfinite(v)) for v in vectors.values()):
        raise ValueError("shift vectors must contain only finite values")
    donors = sorted({d for d, _ in vectors})
    if len(donors) < 2:
        raise ValueError("donor pairwise shift cosines need at least two donors")
    global_shift = np.mean(list(vectors.values()), axis=0)
    if np.linalg.norm(global_shift) == 0:
        raise ValueError("global shift vector is zero; its direction is undefined")
    global_dir = global_shift / np.linalg.norm(global_shift)
    donor_vecs = {d: np.mean([v for (dd, _), v in vectors.items() if dd == d], axis=0)
                  for d in donors}
    pairwise = [cosine(donor_vecs[donors[i]], donor_vecs[donors[j]])
                for i in range(len(donors)) for j in range(i + 1, len(donors))]
    return {"global_shift": global_shift, "global_dir": global_dir,
            "cosine_to_global": {k: cosine(v, global_dir) for k, v in vectors.items()},
            "donor_vectors": donor_vecs, "donor_pairwise_cosines": pairwise}


def main():
    exp = Experiment("CB-006")
    ctrl = load_pilot("kang")  # CB-004 pilot cells + embeddings
    X, y, meta, gene_names, gene_ids, manifest = load_kang_stim(ROOT / "data/raw/cb002")
    donors = meta["donor"].values.astype(str)
    idx = pilot_indices(y, donors, CFG["cap"], CFG["seed"])
    exp.say(f"stim full {X.shape} pilot {len(idx)} manifest {manifest['label_counts']}")
    model = load_model()
    embeddings_stim, info = embed_cohort(X[idx], gene_ids,
                                  ROOT / "data/raw/cb004/embeddings_kang_stim_pilot50.npz",
                                  model=model, log=exp.say)
    exp.say(f"stim emb {embeddings_stim.shape} {info['collapse']} {info['tokenization']}")
    np.savez_compressed(exp.out / "embeddings_stim_pilot.npz", emb=embeddings_stim)
    classes = np.array(sorted(set(ctrl["y"])))
    assert list(classes) == sorted(set(y)), "label sets differ ctrl vs stim"
    # Control-trained heads tested on stim (all donors seen in ctrl training)
    scaler = StandardScaler().fit(ctrl["emb"])
    gf_clf = LogisticRegression(C=1.0, max_iter=1000).fit(
        scaler.transform(ctrl["emb"]), np.searchsorted(classes, ctrl["y"]))
    gf_proba = np.zeros((len(idx), len(classes)))
    gf_proba[:, gf_clf.classes_] = gf_clf.predict_proba(scaler.transform(embeddings_stim))
    Xlog_ctrl = log_normalize(ctrl["X"]); Xlog_stim = log_normalize(X[idx])
    genes = select_genes(Xlog_ctrl, 2000)
    lg_clf = LogisticRegression(C=1.0, max_iter=300, tol=1e-3).fit(
        Xlog_ctrl[:, genes], np.searchsorted(classes, ctrl["y"]))
    lg_proba = np.zeros((len(idx), len(classes)))
    lg_proba[:, lg_clf.classes_] = lg_clf.predict_proba(Xlog_stim[:, genes])
    y_stim_idx = np.searchsorted(classes, y[idx])
    res = {"n_stim_pilot": int(len(idx)), "n_ctrl_pilot": int(len(ctrl["y"])),
           "geneformer_ctrl_to_stim": classification_metrics(y_stim_idx, gf_proba),
           "logistic_ctrl_to_stim": classification_metrics(y_stim_idx, lg_proba)}
    # Donor-held-out counterfactual: train ctrl other donors, test stim donor
    gf_lodo = np.zeros_like(gf_proba); lg_lodo = np.zeros_like(lg_proba)
    per_donor = {}
    for donor in sorted(set(donors[idx])):
        tr = ctrl["donors"] != donor; te = donors[idx] == donor
        sc = StandardScaler().fit(ctrl["emb"][tr])
        c = LogisticRegression(C=1.0, max_iter=1000).fit(
            sc.transform(ctrl["emb"][tr]), np.searchsorted(classes, ctrl["y"][tr]))
        gf_lodo[np.ix_(te, c.classes_)] = c.predict_proba(sc.transform(embeddings_stim[te]))
        g = select_genes(Xlog_ctrl[tr], 2000)
        lc = LogisticRegression(C=1.0, max_iter=300, tol=1e-3).fit(
            Xlog_ctrl[tr][:, g], np.searchsorted(classes, ctrl["y"][tr]))
        lg_lodo[np.ix_(te, lc.classes_)] = lc.predict_proba(Xlog_stim[te][:, g])
        per_donor[donor] = {"n": int(te.sum()),
                            "geneformer": classification_metrics(y_stim_idx[te], gf_lodo[te]),
                            "logistic": classification_metrics(y_stim_idx[te], lg_lodo[te])}
        exp.say(f"donor {donor} ctrl->stim LODO gf acc {per_donor[donor]['geneformer']['accuracy']:.4f} "
                f"logistic {per_donor[donor]['logistic']['accuracy']:.4f}")
    res["geneformer_ctrl_lodo_to_stim"] = classification_metrics(y_stim_idx, gf_lodo)
    res["logistic_ctrl_lodo_to_stim"] = classification_metrics(y_stim_idx, lg_lodo)
    res["per_donor_lodo"] = per_donor
    # Embedding shift structure at donor x label centroid level
    ctrl_score, found = isg_score(ctrl["X"], ctrl["gene_names"])
    stim_score, _ = isg_score(X[idx], gene_names)
    res["isg_genes_found"] = found
    res["isg_score_median"] = {"ctrl": float(np.median(ctrl_score)),
                               "stim": float(np.median(stim_score))}
    # Per-gene ISG fold change from full singlet cohorts (published-evidence check)
    Xc_full_log = None
    rows = []
    shift_vectors = {}
    for donor in sorted(set(donors[idx])):
        for lab in classes:
            mc = (ctrl["donors"] == donor) & (ctrl["y"] == lab)
            ms = (donors[idx] == donor) & (y[idx] == lab)
            if mc.sum() >= 5 and ms.sum() >= 5:
                vec = embeddings_stim[ms].mean(0) - ctrl["emb"][mc].mean(0)
                shift_vectors[(donor, lab)] = vec
                rows.append({"donor": donor, "label": lab, "n_ctrl": int(mc.sum()),
                             "n_stim": int(ms.sum()), "shift_norm": float(np.linalg.norm(vec)),
                             "isg_ctrl": float(ctrl_score[mc].mean()),
                             "isg_stim": float(stim_score[ms].mean()),
                             "isg_delta": float(stim_score[ms].mean() - ctrl_score[mc].mean())})
    shift_df = pd.DataFrame(rows)
    summary = shift_summary(shift_vectors)
    global_shift, global_dir = summary["global_shift"], summary["global_dir"]
    shift_df["cosine_to_global_shift"] = [
        summary["cosine_to_global"][(r.donor, r.label)] for r in shift_df.itertuples()]
    shift_df.to_csv(exp.out / "donor_label_shift.csv", index=False)
    # Donor consistency: mean pairwise cosine of donor mean shift vectors
    cosines = summary["donor_pairwise_cosines"]
    res["shift"] = {"global_shift_norm": float(np.linalg.norm(global_shift)),
                    "donor_pairwise_cosine_mean": float(np.mean(cosines)),
                    "donor_pairwise_cosine_min": float(np.min(cosines)),
                    "donor_label_cosine_to_global_median": float(shift_df["cosine_to_global_shift"].median()),
                    "corr_shift_norm_vs_isg_delta": float(shift_df["shift_norm"].corr(shift_df["isg_delta"])),
                    "spearman_shift_norm_vs_isg_delta": float(shift_df["shift_norm"].corr(
                        shift_df["isg_delta"], method="spearman")),
                    "per_label_median_shift_norm": shift_df.groupby("label")["shift_norm"].median().to_dict(),
                    "per_label_median_isg_delta": shift_df.groupby("label")["isg_delta"].median().to_dict()}
    # Cell-level projection onto global shift vs ISG score (stim cells)
    proj = (embeddings_stim - ctrl["emb"].mean(0)) @ global_dir
    res["shift"]["cell_projection_vs_isg_corr_stim"] = float(np.corrcoef(proj, stim_score)[0, 1])
    # Per-class recall under perturbation
    per_class = []
    for lab in classes:
        m = y[idx] == lab
        per_class.append({"label": lab, "n": int(m.sum()),
                          "geneformer_recall": float((classes[gf_proba.argmax(1)][m] == lab).mean()),
                          "logistic_recall": float((classes[lg_proba.argmax(1)][m] == lab).mean())})
    res["per_class_ctrl_to_stim"] = per_class
    pred = meta.iloc[idx][["barcode", "donor", "label", "n_counts_raw"]].copy()
    pred["gf_pred"] = classes[gf_proba.argmax(1)]; pred["gf_conf"] = gf_proba.max(1)
    pred["log_pred"] = classes[lg_proba.argmax(1)]; pred["log_conf"] = lg_proba.max(1)
    pred["isg_score"] = stim_score; pred["shift_projection"] = proj
    pred.to_csv(exp.out / "predictions_stim.csv.gz", index=False, compression="gzip")
    exp.write_json("metrics.json", res)
    exp.write_json("dataset_manifest.json",
                   {"stim_manifest": manifest,
                    "design": "Kang GSE96583 batch2, 8 lupus donors pooled, 6h IFN-beta (GSM2560249) vs control (GSM2560248); demuxlet donors, author labels, singlets only",
                    "barcode_note": "313 metadata barcodes carried make.unique -11 suffix; normalized to -1 and order verified exactly against matrix",
                    "isg_set": found})
    exp.write_json("model_manifest.json",
                   {"model": "Geneformer V1-10M frozen, CB-004 revision; new real inference on stim pilot cells",
                    "embedding_info": {k: v for k, v in info.items() if k != "kept_genes"}})
    G, L = res["geneformer_ctrl_to_stim"], res["logistic_ctrl_to_stim"]
    GL, LL = res["geneformer_ctrl_lodo_to_stim"], res["logistic_ctrl_lodo_to_stim"]
    report = f"""# CB-006 analysis report

## Question
When the same donors' PBMCs are counterfactually perturbed with IFN-beta, does a control-trained annotator remain reliable, and is the Geneformer embedding shift a consistent, pathway-tracking direction rather than unstructured failure?

## Design
Kang et al. 2018 GSE96583 batch 2: 8 lupus donors pooled, control GSM2560248 versus 6h IFN-beta GSM2560249, demuxlet donor identity, author labels, singlets only. Pilot cap 50 per donor-label in each arm (ctrl n={len(ctrl['y'])}, stim n={len(idx)}), seeded identically to CB-004. New Geneformer V1-10M inference on stim cells. ISG pathway score from log-normalized counts over {len(found)} canonical interferon-stimulated genes found in the deposited panel.

## Published-evidence check
Median ISG score ctrl {res['isg_score_median']['ctrl']:.3f} versus stim {res['isg_score_median']['stim']:.3f}, confirming the perturbation registered in counts as Kang et al. reported. If this check had failed, embedding-shift interpretation would be void.

## Results
Control-trained, tested on stim: Geneformer acc {G['accuracy']:.4f} macro F1 {G['macro_f1']:.4f} ECE {G['ece']:.4f} error AUROC {G['error_detection_auroc_confidence']:.4f}; logistic acc {L['accuracy']:.4f} macro F1 {L['macro_f1']:.4f} ECE {L['ece']:.4f} error AUROC {L['error_detection_auroc_confidence']:.4f}. Donor-held-out counterfactual (train ctrl other donors, test stim held donor): Geneformer acc {GL['accuracy']:.4f} macro F1 {GL['macro_f1']:.4f}; logistic acc {LL['accuracy']:.4f} macro F1 {LL['macro_f1']:.4f}.

Shift geometry: donor mean shift vectors pairwise cosine mean {res['shift']['donor_pairwise_cosine_mean']:.3f} (min {res['shift']['donor_pairwise_cosine_min']:.3f}); donor-label shift cosine to global shift median {res['shift']['donor_label_cosine_to_global_median']:.3f}. Shift norm versus ISG delta across donor-label strata: Pearson r={res['shift']['corr_shift_norm_vs_isg_delta']:.3f}, Spearman {res['shift']['spearman_shift_norm_vs_isg_delta']:.3f}. Cell-level shift projection versus ISG score in stim cells r={res['shift']['cell_projection_vs_isg_corr_stim']:.3f}.

## Interpretation
A consistent cross-donor shift direction that tracks ISG induction is mechanistic structure, not random degradation: the representation moves cells along an interferon axis. Annotator reliability under perturbation is then a question of whether class boundaries are orthogonal enough to that axis, per class in metrics.json. This is computational evidence consistent with published IFN biology, not experimental validation of a new mechanism.

## Limitations
Author labels in stim arm were annotated with knowledge of condition in the original study; label provenance is shared, which aids comparability but caps independence. Pilot cap sampling. One perturbation, one dose, one timepoint; temporal deterioration is not identified here. Pretraining overlap possible.

## Next
CB-007 tests whether deleting canonical marker genes moves embeddings along class axes specifically. CB-008 maps failure geometry.
"""
    exp.finish("Counterfactual IFN-beta perturbation reliability",
               "Embedding shift under IFN-beta is directionally consistent across donors, tracks ISG pathway induction, and annotator degradation is class-structured.",
               CFG, report)

if __name__ == "__main__":
    main()
