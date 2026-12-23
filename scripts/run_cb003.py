#!/usr/bin/env python3
"""CB-003: donor-held-out evaluation on Wilk et al. GSE150728 healthy PBMCs.

Primary protocol mirrors CB-001/CB-002 exactly (library-size log-normalization
to 10,000, top-2000 variance genes selected on training cells only, multinomial
logistic regression C=1.0 lbfgs, centroid baseline, test-only technical
downsampling, 500/100 gene panels, identical uncertainty metrics), with
leave-one-donor-out over 6 healthy donors whose Seq-Well libraries were
prepared per sample (no donor pooling before capture). Secondary analyses:
stratified random 5-fold within Wilk and cross-cohort transfer with CB-001
and CB-002 on the 7 shared classes matched by Ensembl gene ID (Platelet /
Megakaryocytes excluded from transfer as the labels are not identical).
"""
import json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from sklearn.model_selection import StratifiedKFold
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.data import load_pbmc3k
from cellboundary.kang import load_kang_control
from cellboundary.wilk import load_wilk_healthy
from cellboundary.experiment import log_normalize, select_genes, centroid_proba, downsample_counts
from cellboundary.metrics import classification_metrics

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-003"
CLASSES = None  # set in main from sorted Wilk labels


def write_json(p, obj):
    p.write_text(json.dumps(obj, indent=2, default=str) + "\n")


def fit_predict(Xlog_tr, y_tr, Xlog_te, config, top_genes=None):
    genes = select_genes(Xlog_tr, top_genes or config["top_genes"])
    clf = LogisticRegression(C=config["logistic_C"], max_iter=300, tol=1e-3, solver="lbfgs")
    clf.fit(Xlog_tr[:, genes], y_tr)
    # Align probability columns to the global class index (all classes present
    # in every training set here, but never assume it silently).
    proba = np.zeros((Xlog_te.shape[0], len(CLASSES)))
    proba[:, clf.classes_] = clf.predict_proba(Xlog_te[:, genes])
    return proba, genes, clf


def main():
    global CLASSES
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.time(); log = []
    def say(s): print(s, flush=True); log.append(s)
    config = json.loads((ROOT / "configs/cb003.json").read_text())
    say(f"CB-003 started {datetime.now(timezone.utc).isoformat()}")
    X, y, meta, gene_names, gene_ids, manifest = load_wilk_healthy(ROOT / "data/raw/cb003")
    CLASSES = np.array(sorted(set(y)))
    y_idx = np.searchsorted(CLASSES, y)
    donors = meta["donor"].values
    say(f"Wilk healthy retained {X.shape}; donors {sorted(set(donors))}; labels {manifest['label_counts']}")
    Xlog = log_normalize(X)
    n, k = len(y), len(CLASSES)

    # ---- Primary: leave-one-donor-out, CB-001 protocol ----
    proba = np.zeros((n, k)); cent = np.zeros((n, k))
    stress = {str(f): np.zeros((n, k)) for f in config["downsample_fractions"]}
    panels = {str(p): np.zeros((n, k)) for p in config["panel_sizes"]}
    per_donor = {}
    for di, donor in enumerate(sorted(set(donors))):
        te = np.where(donors == donor)[0]; tr = np.where(donors != donor)[0]
        assert not set(donors[tr]) & {donor}, "donor leakage"
        proba[te], genes, clf = fit_predict(Xlog[tr], y_idx[tr], Xlog[te], config)
        cent[te] = centroid_proba(Xlog[tr][:, genes], y_idx[tr], Xlog[te][:, genes], list(range(k)))
        for f in config["downsample_fractions"]:
            Xs = downsample_counts(X[te], f, np.random.default_rng(config["seed"] + 100 * di + int(f * 100)))
            stress[str(f)][te] = clf.predict_proba(log_normalize(Xs)[:, genes])
        for p in config["panel_sizes"]:
            g = genes[:p]
            m = LogisticRegression(C=config["logistic_C"], max_iter=300, tol=1e-3, solver="lbfgs")
            m.fit(Xlog[tr][:, g], y_idx[tr])
            pp = np.zeros((len(te), k)); pp[:, m.classes_] = m.predict_proba(Xlog[te][:, g])
            panels[str(p)][te] = pp
        per_donor[donor] = {"n": int(len(te)), **classification_metrics(y_idx[te], proba[te])}
        say(f"LODO donor {donor}: n={len(te)} acc={per_donor[donor]['accuracy']:.4f} "
            f"macroF1={per_donor[donor]['macro_f1']:.4f} ECE={per_donor[donor]['ece']:.4f} "
            f"errAUROC={per_donor[donor].get('error_detection_auroc_confidence', float('nan')):.4f}")

    results = {"lodo_pooled": classification_metrics(y_idx, proba),
               "lodo_centroid_pooled": classification_metrics(y_idx, cent),
               "lodo_downsampling_pooled": {f: classification_metrics(y_idx, v) for f, v in stress.items()},
               "lodo_panel_pooled": {p: classification_metrics(y_idx, v) for p, v in panels.items()},
               "per_donor": per_donor}
    donor_keys = ["accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier", "ece",
                  "error_detection_auroc_confidence", "selective_accuracy_at_0.80_coverage"]
    results["donor_level_summary"] = {
        key: {"mean": float(np.mean([per_donor[d][key] for d in per_donor])),
              "sd": float(np.std([per_donor[d][key] for d in per_donor], ddof=1)),
              "min": float(np.min([per_donor[d][key] for d in per_donor])),
              "max": float(np.max([per_donor[d][key] for d in per_donor]))}
        for key in donor_keys}
    # Donor-cluster bootstrap: resample donors with replacement, pool their cells.
    rng = np.random.default_rng(config["seed"]); donor_list = sorted(set(donors)); boots = []
    for _ in range(config["bootstrap_donors"]):
        chosen = rng.choice(donor_list, size=len(donor_list), replace=True)
        idx = np.concatenate([np.where(donors == d)[0] for d in chosen])
        mm = classification_metrics(y_idx[idx], proba[idx])
        boots.append([mm["accuracy"], mm["macro_f1"], mm.get("error_detection_auroc_confidence", np.nan), mm["ece"]])
    boots = np.array(boots)
    results["donor_bootstrap_95ci"] = {
        name: [float(np.nanpercentile(boots[:, i], 2.5)), float(np.nanpercentile(boots[:, i], 97.5))]
        for i, name in enumerate(["accuracy", "macro_f1", "error_auroc", "ece"])}

    # ---- Comparator: stratified random 5-fold within Wilk (donors mixed) ----
    rand = np.zeros((n, k))
    skf = StratifiedKFold(5, shuffle=True, random_state=config["seed"])
    for tr, te in skf.split(X, y_idx):
        rand[te], _, _ = fit_predict(Xlog[tr], y_idx[tr], Xlog[te], config)
    results["random5fold_pooled"] = classification_metrics(y_idx, rand)
    say(f"Random 5-fold acc={results['random5fold_pooled']['accuracy']:.4f} vs LODO pooled "
        f"acc={results['lodo_pooled']['accuracy']:.4f}")

    # ---- Cross-cohort transfer on 7 shared classes by Ensembl ID ----
    # Platelet (Wilk) and Megakaryocytes (CB-001/CB-002) are not identical
    # labels, so both are excluded from every transfer analysis.
    shared_classes = [c for c in CLASSES if c != "Platelet"]
    def transfer(Xtr_raw, ytr, ids_tr, Xte_raw, yte, ids_te):
        pos_tr = {g: i for i, g in enumerate(ids_tr)}
        pos_te = {g: i for i, g in enumerate(ids_te)}
        shared = [g for g in ids_tr if g in pos_te]
        mtr = np.isin(ytr, shared_classes); mte = np.isin(yte, shared_classes)
        ytr_i = np.array([shared_classes.index(v) for v in ytr[mtr]])
        yte_i = np.array([shared_classes.index(v) for v in yte[mte]])
        Xtr = log_normalize(Xtr_raw[mtr][:, [pos_tr[g] for g in shared]])
        Xte = log_normalize(Xte_raw[mte][:, [pos_te[g] for g in shared]])
        genes = select_genes(Xtr, config["top_genes"])
        clf = LogisticRegression(C=config["logistic_C"], max_iter=300, tol=1e-3, solver="lbfgs")
        clf.fit(Xtr[:, genes], ytr_i)
        proba = np.zeros((int(mte.sum()), len(shared_classes)))
        proba[:, clf.classes_] = clf.predict_proba(Xte[:, genes])
        return classification_metrics(yte_i, proba), proba, mte, len(shared)

    X1, y1, meta1, names1, ids1, man1 = load_pbmc3k(ROOT / "data/raw")
    XK, yK, metaK, namesK, idsK, manK = load_kang_control(ROOT / "data/raw/cb002")
    t1, p_t1, m_t1, shared1 = transfer(X1, y1, ids1, X, y, gene_ids)
    results["transfer_cb001_to_wilk_pooled_7class"] = t1
    results["transfer_cb001_to_wilk_per_donor_7class"] = {
        d: {"n": int(((donors == d) & m_t1).sum()),
            **classification_metrics(
                np.array([shared_classes.index(v) for v in y[m_t1 & (donors == d)]]),
                p_t1[donors[m_t1] == d])}
        for d in donor_list}
    t2, _, _, shared2 = transfer(XK, yK, idsK, X, y, gene_ids)
    results["transfer_cb002kang_to_wilk_pooled_7class"] = t2
    t3, _, _, shared3 = transfer(X, y, gene_ids, X1, y1, ids1)
    results["transfer_wilk_to_cb001_7class"] = t3
    t4, _, _, shared4 = transfer(X, y, gene_ids, XK, yK, idsK)
    results["transfer_wilk_to_cb002kang_7class"] = t4
    results["transfer_shared_ensembl_genes"] = {
        "cb001_wilk": shared1, "kang_wilk": shared2,
        "wilk_cb001": shared3, "wilk_kang": shared4,
        "shared_classes": shared_classes}
    say(f"Transfer CB001->Wilk acc={t1['accuracy']:.4f} macroF1={t1['macro_f1']:.4f}; "
        f"Kang->Wilk acc={t2['accuracy']:.4f} macroF1={t2['macro_f1']:.4f}; "
        f"Wilk->CB001 acc={t3['accuracy']:.4f}; Wilk->Kang acc={t4['accuracy']:.4f}")

    # ---- Reference numbers for side-by-side comparison ----
    cb001 = json.loads((ROOT / "experiments/CB-001/metrics.json").read_text())
    cb002 = json.loads((ROOT / "experiments/CB-002/metrics.json").read_text())
    keep = ["accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier", "ece",
            "error_detection_auroc_confidence", "error_detection_auprc_confidence",
            "selective_accuracy_at_0.50_coverage", "selective_accuracy_at_0.80_coverage"]
    results["comparison"] = {
        "cb001_random5fold_oof_1donor_8class": {key: cb001["logistic_oof"][key] for key in keep},
        "cb002_lodo_pooled_8lupus_pooled_8class": {key: cb002["lodo_pooled"][key] for key in keep},
        "cb002_random5fold_pooled": {key: cb002["random5fold_pooled"][key] for key in keep},
        "cb003_lodo_pooled_6healthy_separate_8class": {key: results["lodo_pooled"][key] for key in keep},
        "cb003_random5fold_pooled": {key: results["random5fold_pooled"][key] for key in keep},
        "transfer_cb001_to_wilk_7class": {key: t1[key] for key in keep},
        "transfer_kang_to_wilk_7class": {key: t2[key] for key in keep},
        "transfer_wilk_to_cb001_7class": {key: t3[key] for key in keep},
        "transfer_wilk_to_kang_7class": {key: t4[key] for key in keep},
    }

    # ---- Per-class, depth, predictions, confusion ----
    pred = CLASSES[proba.argmax(1)]; conf = proba.max(1)
    entropy = -(proba * np.log(np.clip(proba, 1e-15, 1))).sum(1)
    per = []
    for c in CLASSES:
        m = y == c
        per.append({"label": c, "n": int(m.sum()), "recall": float((pred[m] == y[m]).mean()),
                    "mean_confidence": float(conf[m].mean()), "mean_entropy": float(entropy[m].mean()),
                    "median_n_counts": float(np.median(meta.loc[m, "n_counts_raw"]))})
    results["per_class_lodo"] = per
    pd.DataFrame(per).to_csv(OUT / "per_class.csv", index=False)
    cm = confusion_matrix(y, pred, labels=CLASSES)
    pd.DataFrame(cm, index=CLASSES, columns=CLASSES).to_csv(OUT / "confusion_matrix.csv")
    pred_df = meta[["barcode", "donor", "sample", "label", "label_deposited",
                    "n_counts_raw", "n_genes_raw"]].copy()
    pred_df["predicted_label"] = pred; pred_df["confidence"] = conf
    pred_df["entropy"] = entropy; pred_df["correct"] = (pred == y)
    for i, c in enumerate(CLASSES):
        pred_df[f"prob_{c}"] = proba[:, i]
    pred_df.to_csv(OUT / "predictions_lodo.csv.gz", index=False, compression="gzip")
    pd.DataFrame([{"donor": d, "n": per_donor[d]["n"],
                   **{key: per_donor[d][key] for key in donor_keys}} for d in donor_list]
                 ).to_csv(OUT / "per_donor.csv", index=False)
    qs = np.quantile(meta["n_counts_raw"], [0, .25, .5, .75, 1]); depth = []
    for i in range(4):
        m = ((meta["n_counts_raw"].values >= qs[i]) &
             (meta["n_counts_raw"].values <= qs[i + 1] if i == 3 else meta["n_counts_raw"].values < qs[i + 1]))
        depth.append({"quartile": i + 1, "n": int(m.sum()), "count_range": [float(qs[i]), float(qs[i + 1])],
                      "accuracy": float((pred[m] == y[m]).mean()), "mean_confidence": float(conf[m].mean())})
    results["depth_quartiles_lodo"] = depth

    # Plots: calibration (LODO vs random vs transfer), per-donor accuracy.
    plt.figure(figsize=(6, 5)); plt.plot([0, 1], [0, 1], "--", label="perfect")
    for label, mm in [("LODO", results["lodo_pooled"]), ("random 5-fold", results["random5fold_pooled"]),
                      ("CB001->Wilk 7class", t1)]:
        cal = mm["calibration_bins"]
        plt.plot([r["mean_confidence"] for r in cal], [r["accuracy"] for r in cal], "o-", label=label)
    plt.xlabel("Mean confidence"); plt.ylabel("Accuracy"); plt.legend(); plt.tight_layout()
    plt.savefig(OUT / "calibration.png", dpi=200); plt.close()
    plt.figure(figsize=(7, 4))
    plt.bar(donor_list, [per_donor[d]["accuracy"] for d in donor_list], label="LODO accuracy")
    plt.bar(donor_list, [results["transfer_cb001_to_wilk_per_donor_7class"][d]["accuracy"]
                         for d in donor_list], alpha=0.5, label="CB001->donor accuracy (7 class)")
    plt.ylim(0, 1); plt.xlabel("Held-out donor"); plt.ylabel("Accuracy"); plt.legend(); plt.tight_layout()
    plt.savefig(OUT / "per_donor_accuracy.png", dpi=200); plt.close()
    order = np.argsort(-conf); cum = np.cumsum(pred[order] == y[order]) / np.arange(1, n + 1)
    plt.figure(figsize=(6, 5)); plt.plot(np.arange(1, n + 1) / n, cum)
    plt.xlabel("Coverage (most confident first)"); plt.ylabel("Selective accuracy (LODO)")
    plt.tight_layout(); plt.savefig(OUT / "selective_accuracy.png", dpi=200); plt.close()

    geo_tar = ROOT / "data/raw/cb003/GSE150728_RAW.tar"
    from cellboundary.data import sha256 as _sha256
    dataset_manifest = {**manifest,
        "dataset_id": "Wilk et al. 2020 healthy controls H1-H6, GEO GSE150728, via CZ CELLxGENE Discover dataset version b99d7006-3c5f-4c80-bbd9-3bd4b842b782",
        "original_source": "NCBI Gene Expression Omnibus GSE150728 (primary); CZ CELLxGENE Discover harmonized h5ad (counts and labels as used here)",
        "dataset_page": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150728",
        "collection_page": "https://cellxgene.cziscience.com/collections/b9fc3d70-5a72-4479-a046-c2cc1ab19efc",
        "publication": "Wilk et al., Nature Medicine 2020, A single-cell atlas of the peripheral immune response in patients with severe COVID-19",
        "doi": "10.1038/s41591-020-0944-y", "pmid": "32514174",
        "harmonization_publication_doi": "10.1016/j.isci.2021.103115",
        "licence": "CZ CELLxGENE Discover data are distributed under CC BY 4.0; raw data are not redistributed in this repository; cite Wilk et al. 2020 and the CELLxGENE dataset version. GEO data use follows the GEO disclaimer.",
        "access_date": datetime.now(timezone.utc).date().isoformat(),
        "biological_context": "PBMCs from 6 healthy control donors (H1-H6), each profiled as its own Seq-Well sample/library; no donor pooling before capture. COVID-19 donor cells in the same object were excluded.",
        "annotations": "Deposited cell_type_coarse labels in the CELLxGENE harmonized object, mapped to 8 classes (DC and pDC merged as Dendritic cells; Platelet kept distinct from CB-001/CB-002 Megakaryocytes). PB, RBC, Granulocyte and gd T cells excluded.",
        "filtering": "Healthy donors H1-H6 only (disease=normal verified); mapped labels only; no additional QC filter applied",
        "preprocessing": "Integer raw/X counts only (X slot is SCTransform residuals and was not used); library-size normalization to 10,000 and log1p inside experiment; gene selection inside training donors only",
        "geo_primary_archive": {"file": geo_tar.name, "bytes": geo_tar.stat().st_size,
                                "sha256": _sha256(geo_tar),
                                "members": "13 per-sample RDS count matrices (GSM4557327-GSM4557339), including 6 healthy HIP samples; downloaded and hashed for provenance, not parsed for counts"},
        "known_data_issues": [
            "CELLxGENE object is a harmonized secondary version (is_primary_data=false); exact upstream provenance of cell_type_coarse (original authors versus harmonizers) is not stated in the object",
            "Labels are annotation-derived, not independently sorted ground truth",
            "Seq-Well depth is low (median raw UMI about 1500) and chemistry differs from CB-001/CB-002 10x data, so cross-cohort transfer mixes chemistry and study with donor shift",
            "Platelet class is very small in healthy donors and is not identical to CB-001/CB-002 Megakaryocytes; it is excluded from transfer analyses",
            "Donor H4 composition is NK-dominated relative to other healthy donors; donor-level results must be read with per-donor label counts"],
        "transfer_cohorts": {"cb001_raw_sha256": man1["raw_sha256"], "cb001_label_sha256": man1["label_sha256"],
                             "kang_files": manK["files"]}}
    model_manifest = {"primary_model": "Multinomial logistic regression on log-normalized counts",
        "implementation": "scikit-learn LogisticRegression lbfgs", "config": config,
        "protocol": "Identical to CB-001/CB-002; split is leave-one-donor-out over 6 healthy separately prepared libraries; gene selection and fitting use training donors only",
        "baseline": "Nearest class centroid with cosine similarity and temperature-scaled softmax (temperature factor 10)",
        "foundation_model_executed": False}
    metadata = {"experiment_id": "CB-003",
        "title": "Donor-held-out uncertainty in healthy multi-donor PBMCs with separately prepared libraries",
        "hypothesis": "Confidence and entropy continue to identify annotation errors for an unseen healthy donor when libraries are prepared separately per donor, but accuracy, calibration and failure structure differ from the pooled lupus cohort (CB-002) because library batch effects are no longer removed by pooling.",
        "started_utc": datetime.now(timezone.utc).isoformat(), "runtime_seconds": time.time() - start,
        "seed": config["seed"], "hardware": "CPU only; see environment.txt",
        "splits": "Leave-one-donor-out over 6 healthy donors (primary); stratified random 5-fold comparator; cross-cohort transfer on 7 shared classes"}
    write_json(OUT / "dataset_manifest.json", dataset_manifest)
    write_json(OUT / "model_manifest.json", model_manifest)
    write_json(OUT / "experiment_metadata.json", metadata)
    write_json(OUT / "metrics.json", results)
    env = [f"python={sys.version}", f"platform={platform.platform()}", f"cpu_count={os.cpu_count()}"]
    try: env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as e: env.append(str(e))
    (OUT / "environment.txt").write_text("\n".join(env))

    L, R = results["lodo_pooled"], results["random5fold_pooled"]
    C1 = cb001["logistic_oof"]; C2 = cb002["lodo_pooled"]; ds = results["donor_level_summary"]
    worst = min(per_donor, key=lambda d: per_donor[d]["accuracy"])
    best = max(per_donor, key=lambda d: per_donor[d]["accuracy"])
    per_sorted = sorted(per, key=lambda r: r["recall"])
    off = [(cm[i, j], CLASSES[i], CLASSES[j]) for i in range(k) for j in range(k) if i != j]
    off.sort(reverse=True)
    down = results["lodo_downsampling_pooled"]; panel = results["lodo_panel_pooled"]
    report = f"""# CB-003 analysis report

## Question
Does the CB-001/CB-002 uncertainty protocol survive donor shift in healthy donors whose libraries were prepared separately, rather than pooled before capture as in Kang (CB-002) or drawn from one donor as in CB-001?

## Data and labels
Wilk et al. 2020 (Nature Medicine, DOI 10.1038/s41591-020-0944-y), GEO GSE150728 healthy controls H1-H6, each profiled as its own Seq-Well sample/library. Counts and labels come from the CZ CELLxGENE Discover harmonized h5ad (dataset version b99d7006-3c5f-4c80-bbd9-3bd4b842b782, CC BY 4.0), integer raw/X slot only; the X slot (SCTransform residuals) was not used. The GEO primary archive (13 per-sample RDS matrices including 6 healthy HIP samples) was downloaded and hashed for provenance. Deposited cell_type_coarse labels were mapped to 8 classes with DC and pDC merged as Dendritic cells and Platelet kept distinct from CB-001/CB-002 Megakaryocytes; PB, RBC, Granulocyte and gd T cells were excluded. Retained: {n} cells. Labels are annotation-derived, not sorted ground truth, and the harmonized object's label provenance is not fully stated.

## Execution
Leave-one-donor-out over 6 healthy donors with the identical CB-001/CB-002 protocol: library-size log-normalization to 10,000, top-2000 variance genes selected on training donors only, multinomial logistic regression (C=1.0, lbfgs), centroid baseline, test-only downsampling to 50%/25%, 500/100-gene panels, identical uncertainty metrics. Comparators: stratified random 5-fold within Wilk, and cross-cohort transfer with CB-001 and CB-002 on the 7 shared classes matched by Ensembl gene ID (Platelet/Megakaryocytes excluded). CPU only. Runtime {time.time()-start:.0f}s.

## Results
LODO pooled accuracy {L['accuracy']:.4f}, balanced accuracy {L['balanced_accuracy']:.4f}, macro F1 {L['macro_f1']:.4f}, log loss {L['log_loss']:.4f}, Brier {L['brier']:.4f}, ECE {L['ece']:.4f}. Confidence error-detection AUROC {L['error_detection_auroc_confidence']:.4f}, AUPRC {L['error_detection_auprc_confidence']:.4f}. Selective accuracy at 80% coverage {L['selective_accuracy_at_0.80_coverage']:.4f}, at 50% {L['selective_accuracy_at_0.50_coverage']:.4f}.

Donor-level accuracy mean {ds['accuracy']['mean']:.4f} (SD {ds['accuracy']['sd']:.4f}, range {ds['accuracy']['min']:.4f} donor {worst} to {ds['accuracy']['max']:.4f} donor {best}). Donor-bootstrap 95% intervals: accuracy {results['donor_bootstrap_95ci']['accuracy'][0]:.4f}-{results['donor_bootstrap_95ci']['accuracy'][1]:.4f}, macro F1 {results['donor_bootstrap_95ci']['macro_f1'][0]:.4f}-{results['donor_bootstrap_95ci']['macro_f1'][1]:.4f}, error AUROC {results['donor_bootstrap_95ci']['error_auroc'][0]:.4f}-{results['donor_bootstrap_95ci']['error_auroc'][1]:.4f}, ECE {results['donor_bootstrap_95ci']['ece'][0]:.4f}-{results['donor_bootstrap_95ci']['ece'][1]:.4f}. With 6 donors these intervals are coarse.

Random 5-fold within Wilk (donors mixed) accuracy {R['accuracy']:.4f}, macro F1 {R['macro_f1']:.4f}, ECE {R['ece']:.4f}, error AUROC {R['error_detection_auroc_confidence']:.4f}. For context CB-002 LODO (8 lupus donors, pooled capture) was accuracy {C2['accuracy']:.4f}, macro F1 {C2['macro_f1']:.4f}, ECE {C2['ece']:.4f}, error AUROC {C2['error_detection_auroc_confidence']:.4f}; CB-001 (one healthy donor, random splits) was accuracy {C1['accuracy']:.4f}, macro F1 {C1['macro_f1']:.4f}, ECE {C1['ece']:.4f}, error AUROC {C1['error_detection_auroc_confidence']:.4f}. These cohorts differ in chemistry, depth, disease and label provenance, so differences must not be attributed to pooling alone.

Cross-cohort transfer on 7 shared classes: CB-001 to Wilk accuracy {t1['accuracy']:.4f}, macro F1 {t1['macro_f1']:.4f}, ECE {t1['ece']:.4f}; Kang to Wilk accuracy {t2['accuracy']:.4f}, macro F1 {t2['macro_f1']:.4f}, ECE {t2['ece']:.4f}; Wilk to CB-001 accuracy {t3['accuracy']:.4f}, macro F1 {t3['macro_f1']:.4f}; Wilk to Kang accuracy {t4['accuracy']:.4f}, macro F1 {t4['macro_f1']:.4f}. Transfer mixes chemistry (Seq-Well versus 10x), depth, disease and study effects.

Centroid LODO accuracy {results['lodo_centroid_pooled']['accuracy']:.4f}, macro F1 {results['lodo_centroid_pooled']['macro_f1']:.4f}, ECE {results['lodo_centroid_pooled']['ece']:.4f}. Downsampling accuracy at 100%/50%/25% was {down['1.0']['accuracy']:.4f}/{down['0.5']['accuracy']:.4f}/{down['0.25']['accuracy']:.4f} with ECE {down['1.0']['ece']:.4f}/{down['0.5']['ece']:.4f}/{down['0.25']['ece']:.4f}. Panel accuracy at 2000/500/100 genes was {panel['2000']['accuracy']:.4f}/{panel['500']['accuracy']:.4f}/{panel['100']['accuracy']:.4f}.

## Failure structure
Weakest classes by LODO recall: {per_sorted[0]['label']} {per_sorted[0]['recall']:.4f} (n={per_sorted[0]['n']}, mean confidence {per_sorted[0]['mean_confidence']:.4f}), {per_sorted[1]['label']} {per_sorted[1]['recall']:.4f} (n={per_sorted[1]['n']}), {per_sorted[2]['label']} {per_sorted[2]['recall']:.4f} (n={per_sorted[2]['n']}). Strongest: {per_sorted[-1]['label']} {per_sorted[-1]['recall']:.4f} (n={per_sorted[-1]['n']}). Largest confusion pairs: {off[0][1]} predicted as {off[0][2]} ({off[0][0]} cells), {off[1][1]} as {off[1][2]} ({off[1][0]}), {off[2][1]} as {off[2][2]} ({off[2][0]}). Full per-class, per-donor, depth and confusion results are in metrics.json, per_class.csv, per_donor.csv and confusion_matrix.csv. Donor H4 is NK-dominated relative to the other healthy donors, so pooled metrics weight its composition heavily; donor-mean metrics in metrics.json are the safer summary.

## Interpretation
This experiment tests whether uncertainty signals and annotation accuracy generalize to an unseen healthy donor when each donor library is prepared separately. It does not establish clinical validity, biological mechanism, or foundation-model performance. Agreement with deposited annotations measures annotation reproducibility under shift, not truth.

## Limitations
Six healthy donors from one Seq-Well study; harmonized secondary object with incompletely stated label provenance; low Seq-Well depth; Platelet class very small and not identical to CB-001/CB-002 Megakaryocytes; excluded coarse labels (PB, RBC, Granulocyte, gd T) mean the 8-class task is a subset of the deposited annotation; donor bootstrap with 6 donors is coarse; cross-cohort comparisons confound chemistry, depth, disease and label provenance with pooling and donor shift.

## Next experiment
Geneformer V1-10M CPU pilot embeddings under these identical donor splits (CB-002 and CB-003), with exact revision, licence and weights recorded, compared against this logistic protocol.
"""
    (OUT / "analysis_report.md").write_text(report)
    say(f"Completed in {time.time()-start:.1f}s LODO acc={L['accuracy']:.4f} macroF1={L['macro_f1']:.4f} ECE={L['ece']:.4f}")
    (OUT / "run.log").write_text("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
