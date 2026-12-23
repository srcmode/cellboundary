#!/usr/bin/env python3
"""CB016: preregistered clean rerun of CB-003 (see
docs/preregistrations/cb016_cb003_clean_rerun.md).

Computation mirrors scripts/run_cb003.py exactly: same Wilk loader, config,
seeds, splits, gene selection, models, downsampling, panels, bootstrap,
random 5-fold comparator, and cross-cohort transfer. Permitted deviations
are output location, experiment identity, and additional saved artifacts
(full probabilities for every arm, fold manifest, reproduction comparison,
hashes). Historical CB-003 artifacts are read only for comparison.
"""
import hashlib, json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from sklearn.model_selection import StratifiedKFold
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.data import load_pbmc3k, sha256
from cellboundary.kang import load_kang_control
from cellboundary.wilk import load_wilk_healthy
from cellboundary.experiment import log_normalize, select_genes, centroid_proba, downsample_counts
from cellboundary.metrics import classification_metrics

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-016-cb003-clean-rerun"
HIST = ROOT / "experiments/CB-003"
PREREG = ROOT / "docs/preregistrations/cb016_cb003_clean_rerun.md"
CLASSES = None


def write_json(p, obj):
    p.write_text(json.dumps(obj, indent=2, default=str) + "\n")


def fit_predict(Xlog_tr, y_tr, Xlog_te, config, top_genes=None):
    genes = select_genes(Xlog_tr, top_genes or config["top_genes"])
    clf = LogisticRegression(C=config["logistic_C"], max_iter=300, tol=1e-3, solver="lbfgs")
    clf.fit(Xlog_tr[:, genes], y_tr)
    proba = np.zeros((Xlog_te.shape[0], len(CLASSES)))
    proba[:, clf.classes_] = clf.predict_proba(Xlog_te[:, genes])
    return proba, genes, clf


def main():
    global CLASSES
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "metrics.json").exists():
        raise SystemExit("CB016 metrics already exist; refusing to overwrite a completed rerun")
    start = time.time(); log = []
    def say(s): print(s, flush=True); log.append(s)
    config = json.loads((ROOT / "configs/cb003.json").read_text())
    say(f"CB016 clean rerun of CB-003 started {datetime.now(timezone.utc).isoformat()}")
    say(f"preregistration sha256 {sha256(PREREG)}")
    say(f"config sha256 {sha256(ROOT / 'configs/cb003.json')}")
    X, y, meta, gene_names, gene_ids, manifest = load_wilk_healthy(ROOT / "data/raw/cb003")
    CLASSES = np.array(sorted(set(y)))
    y_idx = np.searchsorted(CLASSES, y)
    donors = meta["donor"].values
    say(f"Wilk healthy retained {X.shape}; donors {sorted(set(donors))}; labels {manifest['label_counts']}")
    Xlog = log_normalize(X)
    n, k = len(y), len(CLASSES)

    proba = np.zeros((n, k)); cent = np.zeros((n, k))
    stress = {str(f): np.zeros((n, k)) for f in config["downsample_fractions"]}
    panels = {str(p): np.zeros((n, k)) for p in config["panel_sizes"]}
    per_donor = {}; fold_manifest = []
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
        fold_manifest.append({
            "held_out_donor": donor, "train_donors": sorted(set(donors[tr])),
            "n_train": int(len(tr)), "n_test": int(len(te)),
            "selected_gene_indices": [int(g) for g in genes],
            "selected_gene_ensembl_ids": [str(gene_ids[g]) for g in genes],
            "selected_gene_names": [str(gene_names[g]) for g in genes]})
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

    rand = np.zeros((n, k))
    skf = StratifiedKFold(5, shuffle=True, random_state=config["seed"])
    for tr, te in skf.split(X, y_idx):
        rand[te], _, _ = fit_predict(Xlog[tr], y_idx[tr], Xlog[te], config)
    results["random5fold_pooled"] = classification_metrics(y_idx, rand)
    say(f"Random 5-fold acc={results['random5fold_pooled']['accuracy']:.4f} vs LODO pooled "
        f"acc={results['lodo_pooled']['accuracy']:.4f}")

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
        proba_t = np.zeros((int(mte.sum()), len(shared_classes)))
        proba_t[:, clf.classes_] = clf.predict_proba(Xte[:, genes])
        return classification_metrics(yte_i, proba_t), proba_t, mte, len(shared)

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
    t2, p_t2, m_t2, shared2 = transfer(XK, yK, idsK, X, y, gene_ids)
    results["transfer_cb002kang_to_wilk_pooled_7class"] = t2
    t3, p_t3, m_t3, shared3 = transfer(X, y, gene_ids, X1, y1, ids1)
    results["transfer_wilk_to_cb001_7class"] = t3
    t4, p_t4, m_t4, shared4 = transfer(X, y, gene_ids, XK, yK, idsK)
    results["transfer_wilk_to_cb002kang_7class"] = t4
    results["transfer_shared_ensembl_genes"] = {
        "cb001_wilk": shared1, "kang_wilk": shared2,
        "wilk_cb001": shared3, "wilk_kang": shared4,
        "shared_classes": shared_classes}
    say(f"Transfer CB001->Wilk acc={t1['accuracy']:.4f} macroF1={t1['macro_f1']:.4f}; "
        f"Kang->Wilk acc={t2['accuracy']:.4f} macroF1={t2['macro_f1']:.4f}; "
        f"Wilk->CB001 acc={t3['accuracy']:.4f}; Wilk->Kang acc={t4['accuracy']:.4f}")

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

    np.savez_compressed(
        OUT / "probabilities_full.npz",
        classes=CLASSES, barcode=meta["barcode"].values, donor=donors, label=y,
        lodo_logistic=proba, lodo_centroid=cent,
        downsample_1_0=stress["1.0"], downsample_0_5=stress["0.5"], downsample_0_25=stress["0.25"],
        panel_2000=panels["2000"], panel_500=panels["500"], panel_100=panels["100"],
        random5fold=rand, shared_classes=np.array(shared_classes),
        transfer_cb001_to_wilk=p_t1, transfer_cb001_to_wilk_mask=m_t1,
        transfer_kang_to_wilk=p_t2, transfer_kang_to_wilk_mask=m_t2,
        transfer_wilk_to_cb001=p_t3, transfer_wilk_to_cb001_mask=m_t3,
        transfer_wilk_to_kang=p_t4, transfer_wilk_to_kang_mask=m_t4)

    # ---- Preregistered reproduction comparison against historical CB-003 ----
    hist_metrics = json.loads((HIST / "metrics.json").read_text())
    hist_pred = pd.read_csv(HIST / "predictions_lodo.csv.gz")
    order_identical = bool(len(hist_pred) == n
                           and (hist_pred["barcode"].values == meta["barcode"].values).all()
                           and (hist_pred["label"].values == y).all()
                           and (hist_pred["donor"].values == donors).all())
    hist_proba = hist_pred[[f"prob_{c}" for c in CLASSES]].values if order_identical else None
    prob_diff = np.abs(proba - hist_proba) if order_identical else None
    hist_acc = hist_metrics["lodo_pooled"]["accuracy"]
    acc_diff = abs(results["lodo_pooled"]["accuracy"] - hist_acc)
    if order_identical and acc_diff <= 1e-12 and float(prob_diff.max()) <= 1e-6:
        verdict = "exact_reproduction"
    elif order_identical and acc_diff <= 0.001:
        verdict = "reproduced_within_tolerance"
    else:
        verdict = "failure_to_reproduce"
    secondary = {}
    for arm in ["lodo_pooled", "lodo_centroid_pooled", "random5fold_pooled",
                "transfer_cb001_to_wilk_pooled_7class", "transfer_cb002kang_to_wilk_pooled_7class",
                "transfer_wilk_to_cb001_7class", "transfer_wilk_to_cb002kang_7class"]:
        secondary[arm] = {key: {"cb016": results[arm][key], "cb003_historical": hist_metrics[arm][key],
                                "abs_diff": abs(results[arm][key] - hist_metrics[arm][key])}
                          for key in keep if key in results[arm] and key in hist_metrics[arm]}
    comparison = {
        "verdict": verdict,
        "preregistration": "docs/preregistrations/cb016_cb003_clean_rerun.md",
        "preregistration_sha256": sha256(PREREG),
        "historical_experiment": "experiments/CB-003",
        "historical_metrics_sha256": sha256(HIST / "metrics.json"),
        "historical_predictions_sha256": sha256(HIST / "predictions_lodo.csv.gz"),
        "headline": {"cb016_accuracy": results["lodo_pooled"]["accuracy"],
                     "cb003_historical_accuracy": hist_acc,
                     "abs_diff": acc_diff,
                     "cb016_correct_cells": int((pred == y).sum()),
                     "cb003_historical_correct_cells": int(hist_pred["correct"].sum()),
                     "n_cells": int(n)},
        "barcode_label_donor_order_identical": order_identical,
        "probability_max_abs_diff": float(prob_diff.max()) if order_identical else None,
        "probability_mean_abs_diff": float(prob_diff.mean()) if order_identical else None,
        "prediction_agreement": float((pred == hist_pred["predicted_label"].values).mean()) if order_identical else None,
        "secondary_metric_comparison": secondary,
    }
    write_json(OUT / "reproduction_comparison.json", comparison)
    say(f"Reproduction verdict {verdict}: CB016 acc={results['lodo_pooled']['accuracy']:.10f} "
        f"historical acc={hist_acc:.10f} abs_diff={acc_diff:.3e} "
        f"max_prob_diff={comparison['probability_max_abs_diff']}")

    geo_tar = ROOT / "data/raw/cb003/GSE150728_RAW.tar"
    dataset_manifest = {**manifest,
        "experiment_id": "CB-016-cb003-clean-rerun",
        "rerun_of": "CB-003",
        "dataset_id": "Wilk et al. 2020 healthy controls H1-H6, GEO GSE150728, via CZ CELLxGENE Discover dataset version b99d7006-3c5f-4c80-bbd9-3bd4b842b782",
        "licence": "CZ CELLxGENE Discover data are distributed under CC BY 4.0; raw data are not redistributed in this repository; cite Wilk et al. 2020 and the CELLxGENE dataset version. GEO data use follows the GEO disclaimer.",
        "input_files": {
            "wilk_h5ad_sha256": manifest["sha256"],
            "geo_primary_archive": {"file": geo_tar.name, "bytes": geo_tar.stat().st_size,
                                    "sha256": sha256(geo_tar)} if geo_tar.exists() else None,
            "transfer_cb001_raw_sha256": man1["raw_sha256"],
            "transfer_cb001_label_sha256": man1["label_sha256"],
            "transfer_kang_files": manK["files"]},
        "known_data_issues": [
            "CELLxGENE object is a harmonized secondary version; exact upstream provenance of cell_type_coarse is not stated in the object",
            "Labels are annotation-derived, not independently sorted ground truth",
            "Platelet class is very small and not identical to CB-001/CB-002 Megakaryocytes; excluded from transfer",
            "Donor H4 composition is NK-dominated; donor-level results must be read with per-donor label counts"]}
    model_manifest = {"primary_model": "Multinomial logistic regression on log-normalized counts",
        "implementation": "scikit-learn LogisticRegression lbfgs", "config": config,
        "config_sha256": sha256(ROOT / "configs/cb003.json"),
        "protocol": "Identical to CB-003 as preregistered; leave-one-donor-out over 6 healthy separately prepared libraries; gene selection and fitting use training donors only",
        "baseline": "Nearest class centroid with cosine similarity and temperature-scaled softmax (temperature factor 10)",
        "foundation_model_executed": False,
        "script": "scripts/run_cb016_cb003_clean_rerun.py",
        "script_sha256": sha256(Path(__file__)),
        "historical_script_sha256": sha256(ROOT / "scripts/run_cb003.py")}
    metadata = {"experiment_id": "CB-016-cb003-clean-rerun",
        "title": "Preregistered clean rerun of CB-003 donor-held-out Wilk evaluation",
        "preregistration": "docs/preregistrations/cb016_cb003_clean_rerun.md",
        "preregistration_sha256": sha256(PREREG),
        "repository_commit_at_registration": "f37243f1e09cda978144d9bc4bfec4534c466a39",
        "started_utc": datetime.fromtimestamp(start, timezone.utc).isoformat(),
        "runtime_seconds": time.time() - start,
        "seed": config["seed"], "hardware": "CPU only; see environment.txt",
        "splits": "Leave-one-donor-out over 6 healthy donors (primary); stratified random 5-fold comparator; cross-cohort transfer on 7 shared classes",
        "reproduction_verdict": verdict}
    write_json(OUT / "dataset_manifest.json", dataset_manifest)
    write_json(OUT / "model_manifest.json", model_manifest)
    write_json(OUT / "experiment_metadata.json", metadata)
    write_json(OUT / "fold_manifest.json", fold_manifest)
    write_json(OUT / "metrics.json", results)
    env = [f"python={sys.version}", f"platform={platform.platform()}", f"cpu_count={os.cpu_count()}"]
    try: env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as e: env.append(str(e))
    (OUT / "environment.txt").write_text("\n".join(env))

    L = results["lodo_pooled"]; R = results["random5fold_pooled"]
    ds = results["donor_level_summary"]
    report = f"""# CB016 clean rerun of CB-003: analysis report

## Question
Does a clean rerun of the frozen CB-003 design from the same on disk Wilk
data reproduce the historical headline LODO pooled accuracy 0.9147?
Preregistration: docs/preregistrations/cb016_cb003_clean_rerun.md
(SHA256 {sha256(PREREG)}), registered before execution. Historical CB-003
artifacts were not modified.

## Verdict
{verdict}. CB016 LODO pooled accuracy {L['accuracy']:.10f} against
historical {hist_acc:.10f}, absolute difference {acc_diff:.3e}. Correct
cells {int((pred == y).sum())} of {n} against historical
{int(hist_pred['correct'].sum())} of {len(hist_pred)}. Barcode, label and
donor order identical: {order_identical}. Maximum absolute per cell
probability difference {comparison['probability_max_abs_diff']}, mean
{comparison['probability_mean_abs_diff']}, prediction agreement
{comparison['prediction_agreement']}. Full comparison in
reproduction_comparison.json.

## Results
LODO pooled accuracy {L['accuracy']:.4f}, balanced accuracy
{L['balanced_accuracy']:.4f}, macro F1 {L['macro_f1']:.4f}, log loss
{L['log_loss']:.4f}, Brier {L['brier']:.4f}, ECE {L['ece']:.4f}. Confidence
error detection AUROC {L['error_detection_auroc_confidence']:.4f}, AUPRC
{L['error_detection_auprc_confidence']:.4f}. Selective accuracy at 80
percent coverage {L['selective_accuracy_at_0.80_coverage']:.4f}, at 50
percent {L['selective_accuracy_at_0.50_coverage']:.4f}. Donor level
accuracy mean {ds['accuracy']['mean']:.4f} (SD {ds['accuracy']['sd']:.4f},
range {ds['accuracy']['min']:.4f} to {ds['accuracy']['max']:.4f}). Random
5 fold accuracy {R['accuracy']:.4f}. Transfer accuracy CB001 to Wilk
{t1['accuracy']:.4f}, Kang to Wilk {t2['accuracy']:.4f}, Wilk to CB001
{t3['accuracy']:.4f}, Wilk to Kang {t4['accuracy']:.4f} on 7 shared
classes. Centroid, downsampling, panel, per donor, per class, depth and
bootstrap results are in metrics.json with full probabilities for every
arm in probabilities_full.npz.

## Interpretation and limitations
This is a reproducibility check of a frozen pipeline on annotation
derived Wilk labels (14974 retained healthy cells, 6 donors, Seq-Well).
Reproduction does not validate the labels, clinical utility, or any
foundation model claim. The harmonized CELLxGENE object label provenance
is incompletely stated, Platelet is very small and distinct from
Megakaryocytes, donor H4 is NK dominated, and cross cohort transfer mixes
chemistry, depth, disease and label provenance. Runtime
{time.time()-start:.0f}s on CPU.
"""
    (OUT / "analysis_report.md").write_text(report)
    say(f"Completed in {time.time()-start:.1f}s LODO acc={L['accuracy']:.4f} verdict={verdict}")
    (OUT / "run.log").write_text("\n".join(log) + "\n")
    lines = []
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name != "sha256sums.txt":
            lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}")
    (OUT / "sha256sums.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
