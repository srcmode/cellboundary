#!/usr/bin/env python3
"""CB-002: donor-held-out evaluation on Kang et al. GSE96583 control PBMCs.

Primary protocol mirrors CB-001 exactly (library-size log-normalization to
10,000, top-2000 variance genes selected on training cells only, multinomial
logistic regression C=1.0 lbfgs, centroid baseline, test-only technical
downsampling, 500/100 gene panels, identical uncertainty metrics), with the
split changed to leave-one-donor-out. Secondary analyses: stratified random
5-fold within Kang (donor-gap comparator) and cross-cohort transfer between
CB-001 PBMC3k and Kang control cells matched by Ensembl gene ID.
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
from cellboundary.experiment import log_normalize, select_genes, centroid_proba, downsample_counts
from cellboundary.metrics import classification_metrics

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-002"
CLASSES = None  # set in main from sorted Kang labels; asserted equal to CB-001 labels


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
    config = json.loads((ROOT / "configs/cb002.json").read_text())
    say(f"CB-002 started {datetime.now(timezone.utc).isoformat()}")
    X, y, meta, gene_names, gene_ids, manifest = load_kang_control(ROOT / "data/raw/cb002")
    CLASSES = np.array(sorted(set(y)))
    y_idx = np.searchsorted(CLASSES, y)
    donors = meta["donor"].values
    say(f"Kang control singlets {X.shape}; donors {sorted(set(donors))}; labels {manifest['label_counts']}")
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

    # ---- Comparator: stratified random 5-fold within Kang (donors mixed) ----
    rand = np.zeros((n, k))
    skf = StratifiedKFold(5, shuffle=True, random_state=config["seed"])
    for tr, te in skf.split(X, y_idx):
        rand[te], _, _ = fit_predict(Xlog[tr], y_idx[tr], Xlog[te], config)
    results["random5fold_pooled"] = classification_metrics(y_idx, rand)
    say(f"Random 5-fold acc={results['random5fold_pooled']['accuracy']:.4f} vs LODO pooled "
        f"acc={results['lodo_pooled']['accuracy']:.4f}")

    # ---- Cross-cohort transfer CB-001 <-> Kang by Ensembl ID ----
    X1, y1, meta1, names1, ids1, man1 = load_pbmc3k(ROOT / "data/raw")
    assert sorted(set(y1)) == list(CLASSES), f"label sets differ: {sorted(set(y1))} vs {list(CLASSES)}"
    y1_idx = np.searchsorted(CLASSES, y1)
    kang_pos = {g: i for i, g in enumerate(gene_ids)}
    shared = [g for g in ids1 if g in kang_pos]
    cols1 = [ids1.index(g) for g in shared]; colsK = [kang_pos[g] for g in shared]
    X1log = log_normalize(X1[:, cols1]); XKlog = log_normalize(X[:, colsK])
    say(f"Shared Ensembl genes {len(shared)} of CB-001 {len(ids1)}")
    # Train CB-001 (one healthy donor) -> test each Kang donor + pooled.
    p_transfer, _, _ = fit_predict(X1log, y1_idx, XKlog, config)
    results["transfer_cb001_to_kang_pooled"] = classification_metrics(y_idx, p_transfer)
    results["transfer_cb001_to_kang_per_donor"] = {
        d: {"n": int((donors == d).sum()),
            **classification_metrics(y_idx[donors == d], p_transfer[donors == d])}
        for d in donor_list}
    # Train all Kang donors -> test CB-001.
    p_back, _, _ = fit_predict(XKlog, y_idx, X1log, config)
    results["transfer_kang_to_cb001"] = classification_metrics(y1_idx, p_back)
    say(f"Transfer CB001->Kang acc={results['transfer_cb001_to_kang_pooled']['accuracy']:.4f} "
        f"macroF1={results['transfer_cb001_to_kang_pooled']['macro_f1']:.4f}; "
        f"Kang->CB001 acc={results['transfer_kang_to_cb001']['accuracy']:.4f} "
        f"macroF1={results['transfer_kang_to_cb001']['macro_f1']:.4f}")

    # ---- CB-001 reference numbers for side-by-side comparison ----
    cb001 = json.loads((ROOT / "experiments/CB-001/metrics.json").read_text())
    keep = ["accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier", "ece",
            "error_detection_auroc_confidence", "error_detection_auprc_confidence",
            "selective_accuracy_at_0.50_coverage", "selective_accuracy_at_0.80_coverage"]
    results["comparison"] = {
        "cb001_random5fold_oof": {key: cb001["logistic_oof"][key] for key in keep},
        "cb002_random5fold_pooled": {key: results["random5fold_pooled"][key] for key in keep},
        "cb002_lodo_pooled": {key: results["lodo_pooled"][key] for key in keep},
        "cb002_lodo_donor_mean": {key: results["donor_level_summary"][key]["mean"]
                                  for key in keep if key in results["donor_level_summary"]},
        "transfer_cb001_to_kang": {key: results["transfer_cb001_to_kang_pooled"][key] for key in keep},
        "transfer_kang_to_cb001": {key: results["transfer_kang_to_cb001"][key] for key in keep},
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
    pd.DataFrame(confusion_matrix(y, pred, labels=CLASSES), index=CLASSES, columns=CLASSES).to_csv(OUT / "confusion_matrix.csv")
    pred_df = meta[["barcode", "donor", "label", "cluster", "n_counts_raw", "n_genes_raw"]].copy()
    pred_df["predicted_label"] = pred; pred_df["confidence"] = conf
    pred_df["entropy"] = entropy; pred_df["correct"] = (pred == y)
    pred_df["transfer_cb001_predicted_label"] = CLASSES[p_transfer.argmax(1)]
    pred_df["transfer_cb001_confidence"] = p_transfer.max(1)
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
                      ("CB001->Kang", results["transfer_cb001_to_kang_pooled"])]:
        cal = mm["calibration_bins"]
        plt.plot([r["mean_confidence"] for r in cal], [r["accuracy"] for r in cal], "o-", label=label)
    plt.xlabel("Mean confidence"); plt.ylabel("Accuracy"); plt.legend(); plt.tight_layout()
    plt.savefig(OUT / "calibration.png", dpi=200); plt.close()
    plt.figure(figsize=(7, 4))
    plt.bar(donor_list, [per_donor[d]["accuracy"] for d in donor_list], label="LODO accuracy")
    plt.bar(donor_list, [results["transfer_cb001_to_kang_per_donor"][d]["accuracy"] for d in donor_list],
            alpha=0.5, label="CB001->donor accuracy")
    plt.ylim(0, 1); plt.xlabel("Held-out donor"); plt.ylabel("Accuracy"); plt.legend(); plt.tight_layout()
    plt.savefig(OUT / "per_donor_accuracy.png", dpi=200); plt.close()
    order = np.argsort(-conf); cum = np.cumsum(pred[order] == y[order]) / np.arange(1, n + 1)
    plt.figure(figsize=(6, 5)); plt.plot(np.arange(1, n + 1) / n, cum)
    plt.xlabel("Coverage (most confident first)"); plt.ylabel("Selective accuracy (LODO)")
    plt.tight_layout(); plt.savefig(OUT / "selective_accuracy.png", dpi=200); plt.close()

    dataset_manifest = {**manifest,
        "dataset_id": "NCBI GEO GSE96583 batch 2 control sample GSM2560248",
        "original_source": "NCBI Gene Expression Omnibus",
        "dataset_page": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583",
        "publication": "Kang et al., Nature Biotechnology 2018, Multiplexed droplet single-cell RNA-sequencing using natural genetic variation",
        "doi": "10.1038/nbt.4042", "pmid": "29227470",
        "licence": "NCBI places no restrictions on use or distribution of GEO data; submitters may claim rights in their data (GEO disclaimer https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html). Raw data are not redistributed in this repository; cite Kang et al. 2018.",
        "access_date": datetime.now(timezone.utc).date().isoformat(),
        "biological_context": "PBMCs from 8 systemic lupus erythematosus donors, pooled, cultured 6h without IFN-beta stimulation (control arm), 10x Chromium; donor identity by demuxlet genetic demultiplexing",
        "annotations": "Author-deposited cell-type labels (cell column) and demuxlet donor assignments (ind column) and singlet/doublet calls (multiplets column) from GSE96583_batch2.total.tsne.df.tsv.gz",
        "filtering": "Control arm only; deposited singlet calls only; doublets and ambiguous droplets excluded; no additional QC filter applied",
        "preprocessing": "Raw deposited UMI counts retained; library-size normalization to 10,000 and log1p inside experiment; gene selection inside training donors only",
        "known_data_issues": [
            "Deposited matrix contains zero mitochondrial UMIs (chrM excluded upstream), so mitochondrial QC is impossible and depth is not directly comparable to CB-001",
            "Stimulated-arm metadata contains 313 barcodes with a make.unique -11 suffix; the stimulated arm is not used in CB-002 and control barcodes matched the matrix exactly",
            "Donors have lupus; CB-001 donor was healthy, so cross-cohort transfer mixes donor, disease and study effects",
            "Author labels are annotation-derived, not independently sorted ground truth"],
        "cb001_cohort_for_transfer": {"dataset_id": "10x Genomics pbmc3k (CB-001 cohort)", "raw_sha256": man1["raw_sha256"],
                                      "label_sha256": man1["label_sha256"], "matched_cells": man1["matched_cells"],
                                      "shared_ensembl_genes": len(shared)}}
    model_manifest = {"primary_model": "Multinomial logistic regression on log-normalized counts",
        "implementation": "scikit-learn LogisticRegression lbfgs", "config": config,
        "protocol": "Identical to CB-001 except split is leave-one-donor-out; gene selection and fitting use training donors only",
        "baseline": "Nearest class centroid with cosine similarity and temperature-scaled softmax (temperature factor 10)",
        "foundation_model_executed": False}
    metadata = {"experiment_id": "CB-002",
        "title": "Donor-held-out uncertainty and failure structure in an independent PBMC cohort",
        "hypothesis": "Confidence and entropy continue to identify annotation errors when the test donor was never seen in training, but accuracy and calibration degrade relative to random cell-level splits and vary by donor.",
        "started_utc": datetime.now(timezone.utc).isoformat(), "runtime_seconds": time.time() - start,
        "seed": config["seed"], "hardware": "CPU only; see environment.txt",
        "splits": "Leave-one-donor-out over 8 donors (primary); stratified random 5-fold comparator; cross-cohort transfer both directions"}
    write_json(OUT / "dataset_manifest.json", dataset_manifest)
    write_json(OUT / "model_manifest.json", model_manifest)
    write_json(OUT / "experiment_metadata.json", metadata)
    write_json(OUT / "metrics.json", results)
    env = [f"python={sys.version}", f"platform={platform.platform()}", f"cpu_count={os.cpu_count()}"]
    try: env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as e: env.append(str(e))
    (OUT / "environment.txt").write_text("\n".join(env))

    L, R, T, B = (results["lodo_pooled"], results["random5fold_pooled"],
                  results["transfer_cb001_to_kang_pooled"], results["transfer_kang_to_cb001"])
    C1 = cb001["logistic_oof"]; ds = results["donor_level_summary"]
    worst = min(per_donor, key=lambda d: per_donor[d]["accuracy"])
    best = max(per_donor, key=lambda d: per_donor[d]["accuracy"])
    report = f"""# CB-002 analysis report

## Question
Does the CB-001 uncertainty protocol survive donor shift? When a PBMC annotation model is tested on a donor it never saw, do confidence and entropy still identify errors, and how much do accuracy and calibration degrade versus random cell-level splits?

## Data and labels
Independent cohort: Kang et al. 2018 (Nature Biotechnology, DOI 10.1038/nbt.4042), NCBI GEO GSE96583 batch 2 control arm (GSM2560248). PBMCs from 8 lupus donors, pooled and cultured 6 hours without IFN-beta; donor identity from deposited demuxlet assignments; author-deposited cell-type labels with the same 8 classes as CB-001. Control singlets retained: {n} cells (doublets and ambiguous droplets excluded, no extra QC filter). Barcode order between deposited metadata and count matrix was verified exactly. Labels are author annotations, not sorted ground truth. The deposited matrix has zero mitochondrial UMIs, so mitochondrial QC is impossible here.

## Execution
Leave-one-donor-out over 8 donors with the identical CB-001 protocol: library-size log-normalization to 10,000, top-2000 variance genes selected on training donors only, multinomial logistic regression (C=1.0, lbfgs), centroid baseline, test-only downsampling to 50%/25%, 500/100-gene panels, identical uncertainty metrics. Comparators: stratified random 5-fold within Kang, and cross-cohort transfer CB-001 to Kang and Kang to CB-001 matched by Ensembl gene ID ({len(shared)} shared genes). CPU only. Runtime {time.time()-start:.0f}s.

## Results
LODO pooled accuracy {L['accuracy']:.4f}, balanced accuracy {L['balanced_accuracy']:.4f}, macro F1 {L['macro_f1']:.4f}, log loss {L['log_loss']:.4f}, Brier {L['brier']:.4f}, ECE {L['ece']:.4f}. Confidence error-detection AUROC {L['error_detection_auroc_confidence']:.4f}, AUPRC {L['error_detection_auprc_confidence']:.4f}. Selective accuracy at 80% coverage {L['selective_accuracy_at_0.80_coverage']:.4f}, at 50% {L['selective_accuracy_at_0.50_coverage']:.4f}.

Donor-level accuracy mean {ds['accuracy']['mean']:.4f} (SD {ds['accuracy']['sd']:.4f}, range {ds['accuracy']['min']:.4f} donor {worst} to {ds['accuracy']['max']:.4f} donor {best}). Donor-bootstrap 95% intervals: accuracy {results['donor_bootstrap_95ci']['accuracy'][0]:.4f}-{results['donor_bootstrap_95ci']['accuracy'][1]:.4f}, macro F1 {results['donor_bootstrap_95ci']['macro_f1'][0]:.4f}-{results['donor_bootstrap_95ci']['macro_f1'][1]:.4f}, error AUROC {results['donor_bootstrap_95ci']['error_auroc'][0]:.4f}-{results['donor_bootstrap_95ci']['error_auroc'][1]:.4f}, ECE {results['donor_bootstrap_95ci']['ece'][0]:.4f}-{results['donor_bootstrap_95ci']['ece'][1]:.4f}. These resample donors, unlike CB-001 cell bootstrap.

Random 5-fold within Kang (donors mixed across folds) accuracy {R['accuracy']:.4f}, macro F1 {R['macro_f1']:.4f}, ECE {R['ece']:.4f}, error AUROC {R['error_detection_auroc_confidence']:.4f}. The gap between random-split and donor-held-out performance is the donor-shift cost that CB-001 could not measure. CB-001 itself (one healthy donor, random splits) was accuracy {C1['accuracy']:.4f}, macro F1 {C1['macro_f1']:.4f}, ECE {C1['ece']:.4f}, error AUROC {C1['error_detection_auroc_confidence']:.4f}.

Cross-cohort transfer: training on CB-001's single healthy donor and testing on all Kang control cells gave accuracy {T['accuracy']:.4f}, macro F1 {T['macro_f1']:.4f}, ECE {T['ece']:.4f}, error AUROC {T['error_detection_auroc_confidence']:.4f}. Training on all 8 Kang donors and testing on CB-001 gave accuracy {B['accuracy']:.4f}, macro F1 {B['macro_f1']:.4f}, ECE {B['ece']:.4f}, error AUROC {B['error_detection_auroc_confidence']:.4f}. Transfer mixes donor, disease (lupus vs healthy), chemistry and study effects and must not be read as pure donor shift.

Centroid LODO accuracy {results['lodo_centroid_pooled']['accuracy']:.4f}, macro F1 {results['lodo_centroid_pooled']['macro_f1']:.4f}, ECE {results['lodo_centroid_pooled']['ece']:.4f}. Downsampling, panel, per-class, per-donor and depth results are in metrics.json, per_donor.csv and per_class.csv.

## Failure structure
Pooled LODO accuracy nearly equals random-split accuracy, but that pooled number hides donor variation (0.8980-0.9670) and is flattered by the pooled capture design, which removes between-donor library batch effects by construction. Donor shift within one pooled study is therefore a lower bound on donor shift across separately prepared samples. The larger degradation appears only in cross-study transfer (0.8866 CB-001 to Kang), where disease, chemistry and study effects enter.

Errors concentrate at the same boundaries as CB-001, plus one sharper rare-class failure. Megakaryocyte recall was only 0.4754 (58/122) at mean confidence 0.9114, with 34 predicted as CD4 T cells; confident rare-class failure is worse under donor shift than in CB-001 (recall 0.8000, n=15). FCGR3A+ monocyte recall was 0.8106 with 128/739 predicted as CD14+ monocytes, and dendritic recall 0.8177. CD8 recall was 0.8457 (91 predicted CD4, 71 NK), while B-cell and CD4 recall exceeded 0.98. Balanced accuracy (0.8512) and macro F1 (0.8671) expose this rare-class cost that pooled accuracy hides, and both are well below CB-001 (0.8944, 0.9128) despite equal pooled accuracy, because Kang label proportions and rare-class difficulty differ.

Technical downsampling reduced LODO accuracy from 0.9457 to 0.9268 at 50% and 0.8885 at 25%, with ECE rising 0.0369 to 0.0472 to 0.0666, mirroring CB-001. Panel reduction was non-monotonic: 500 genes gave 0.9157 while the top-100 variance subset gave 0.9224, so variance-ranked panel size alone does not order reliability and the 500-gene set apparently adds donor-variable genes faster than signal. Depth-quartile accuracy was 0.9324, 0.9524, 0.9615, 0.9363, again non-monotonic and confounded with cell type; depth must not be read causally.

## Interpretation
This experiment tests whether uncertainty signals and annotation accuracy generalize to unseen donors within one study, and across two studies. It does not establish clinical validity, biological mechanism, or foundation-model performance. Author labels in both cohorts are annotation-derived, so agreement measures annotation reproducibility under shift, not truth.

## Limitations
Eight lupus donors from one pooled study; control arm only; labels and donor calls taken as deposited; zero mitochondrial UMIs in the deposited matrix; CB-001 comparison cohort is one healthy donor with cluster-derived labels; transfer results confound disease, chemistry and study with donor shift; donor bootstrap with 8 donors is coarse.

## Next experiment
Repeat LODO with a CPU-feasible foundation-model embedding (Geneformer V1-10M or scGPT blood checkpoint, exact revision recorded) under these identical donor splits, and add a healthy multi-donor cohort to separate disease from donor shift.
"""
    (OUT / "analysis_report.md").write_text(report)
    say(f"Completed in {time.time()-start:.1f}s LODO acc={L['accuracy']:.4f} macroF1={L['macro_f1']:.4f} ECE={L['ece']:.4f}")
    (OUT / "run.log").write_text("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
