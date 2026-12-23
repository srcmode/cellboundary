#!/usr/bin/env python3
"""CB-004: Geneformer V1-10M CPU pilot embeddings vs logistic baseline.

Identical leave-one-donor-out folds to CB-002 (Kang GSE96583 ctrl, 8 donors)
and CB-003 (Wilk GSE150728 healthy, 6 donors). Pilot cells: stratified cap
per donor-label stratum (seeded), same cells for Geneformer head and for the
recomputed CB-002/CB-003 logistic protocol. Full-cohort logistic numbers from
CB-002/CB-003 are reported as reference only, never as the paired comparator.
"""
import hashlib, json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.kang import load_kang_control
from cellboundary.wilk import load_wilk_healthy
from cellboundary.experiment import log_normalize, select_genes, centroid_proba
from cellboundary.metrics import classification_metrics
from cellboundary.embedding import embed_cohort, load_model, MODEL_DIR
from cellboundary.data import sha256

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-004"
CFG = json.loads((ROOT / "configs/cb004.json").read_text())


def pilot_indices(y, donors, cap, seed):
    rng = np.random.default_rng(seed)
    chosen = []
    for d in sorted(set(donors)):
        for lab in sorted(set(y)):
            idx = np.where((donors == d) & (y == lab))[0]
            if len(idx) > cap:
                idx = np.sort(rng.choice(idx, size=cap, replace=False))
            chosen.extend(idx.tolist())
    return np.sort(np.array(chosen))


def lodo(emb, Xlog, y, donors, classes, config):
    y_idx = np.searchsorted(classes, y); n, k = len(y), len(classes)
    gf = np.zeros((n, k)); base = np.zeros((n, k)); cent = np.zeros((n, k))
    per = {}
    for donor in sorted(set(donors)):
        te = np.where(donors == donor)[0]; tr = np.where(donors != donor)[0]
        assert not set(donors[tr]) & {donor}
        scaler = StandardScaler().fit(emb[tr])
        clf = LogisticRegression(C=config["logistic_C"], max_iter=1000, solver="lbfgs")
        clf.fit(scaler.transform(emb[tr]), y_idx[tr])
        gf[np.ix_(te, clf.classes_)] = clf.predict_proba(scaler.transform(emb[te]))
        cent[te] = centroid_proba(emb[tr], y_idx[tr], emb[te], list(range(k)))
        genes = select_genes(Xlog[tr], config["top_genes"])
        b = LogisticRegression(C=config["logistic_C"], max_iter=300, tol=1e-3, solver="lbfgs")
        b.fit(Xlog[tr][:, genes], y_idx[tr])
        base[np.ix_(te, b.classes_)] = b.predict_proba(Xlog[te][:, genes])
        per[donor] = {"n": int(len(te)),
                      "geneformer": classification_metrics(y_idx[te], gf[te]),
                      "logistic": classification_metrics(y_idx[te], base[te])}
    return y_idx, gf, base, cent, per


def paired_stats(y_idx, gf, base, donors, seed, n_boot=2000):
    gf_ok = (gf.argmax(1) == y_idx); base_ok = (base.argmax(1) == y_idx)
    # McNemar exact-ish via binomial on discordant pairs
    from scipy.stats import binomtest
    b = int((gf_ok & ~base_ok).sum()); c = int((base_ok & ~gf_ok).sum())
    p = float(binomtest(min(b, c), b + c, 0.5).pvalue) if b + c else 1.0
    rng = np.random.default_rng(seed); donor_list = sorted(set(donors)); diffs = []
    for _ in range(n_boot):
        chosen = rng.choice(donor_list, size=len(donor_list), replace=True)
        idx = np.concatenate([np.where(donors == d)[0] for d in chosen])
        diffs.append(gf_ok[idx].mean() - base_ok[idx].mean())
    return {"accuracy_diff_geneformer_minus_logistic": float(gf_ok.mean() - base_ok.mean()),
            "donor_bootstrap_95ci_diff": [float(np.percentile(diffs, 2.5)),
                                          float(np.percentile(diffs, 97.5))],
            "mcnemar_discordant_geneformer_only_correct": b,
            "mcnemar_discordant_logistic_only_correct": c,
            "mcnemar_binomial_p": p}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.time(); log = []
    def say(s): print(s, flush=True); log.append(str(s))
    say(f"CB-004 started {datetime.now(timezone.utc).isoformat()}")
    model = load_model()
    say(f"Geneformer V1-10M loaded params={sum(p.numel() for p in model.parameters())} CPU")
    cohorts = {}
    loaders = {"kang": (load_kang_control, ROOT / "data/raw/cb002", "CB-002"),
               "wilk": (load_wilk_healthy, ROOT / "data/raw/cb003", "CB-003")}
    results = {}; pred_frames = []; embeddings_store = {}
    for name, (loader, data_dir, ref) in loaders.items():
        X, y, meta, gene_names, gene_ids, manifest = loader(data_dir)
        donors = meta["donor"].values.astype(str)
        idx = pilot_indices(y, donors, CFG["cap_per_donor_label"], CFG["seed"])
        say(f"{name}: full {X.shape} pilot {len(idx)} donors {sorted(set(donors))}")
        emb, info = embed_cohort(X[idx], gene_ids,
                                 ROOT / f"data/raw/cb004/embeddings_{name}_pilot{CFG['cap_per_donor_label']}.npz",
                                 model=model, batch_size=CFG["batch_size"], log=say)
        say(f"{name}: emb {emb.shape} norm mean {np.linalg.norm(emb,axis=1).mean():.3f} "
            f"collapse {info['collapse']} tok {info['tokenization']}")
        classes = np.array(sorted(set(y)))
        Xlog = log_normalize(X[idx])
        y_idx, gf, base, cent, per = lodo(emb, Xlog, y[idx], donors[idx], classes, CFG)
        ref_metrics = json.loads((ROOT / f"experiments/{ref}/metrics.json").read_text())
        res = {"n_pilot": int(len(idx)), "n_full": int(len(y)),
               "classes": classes.tolist(),
               "pilot_cells_per_donor": pd.Series(donors[idx]).value_counts().sort_index().astype(int).to_dict(),
               "pilot_label_counts": pd.Series(y[idx]).value_counts().sort_index().astype(int).to_dict(),
               "embedding_info": {k: v for k, v in info.items() if k != "kept_genes"},
               "geneformer_lodo": classification_metrics(y_idx, gf),
               "logistic_lodo_same_cells": classification_metrics(y_idx, base),
               "geneformer_centroid_lodo": classification_metrics(y_idx, cent),
               "paired": paired_stats(y_idx, gf, base, donors[idx], CFG["seed"]),
               "per_donor": per,
               f"{ref.lower().replace('-','')}_full_cohort_logistic_reference":
                   {k: ref_metrics["lodo_pooled"][k] for k in
                    ["accuracy", "balanced_accuracy", "macro_f1", "log_loss", "ece",
                     "error_detection_auroc_confidence"]}}
        results[name] = res
        for method, proba in [("geneformer", gf), ("logistic", base)]:
            m = res["geneformer_lodo"] if method == "geneformer" else res["logistic_lodo_same_cells"]
            say(f"{name} {method}: acc={m['accuracy']:.4f} bal={m['balanced_accuracy']:.4f} "
                f"macroF1={m['macro_f1']:.4f} ECE={m['ece']:.4f} errAUROC={m['error_detection_auroc_confidence']:.4f}")
        say(f"{name} paired diff {res['paired']}")
        df = meta.iloc[idx][["barcode", "donor", "label", "n_counts_raw", "n_genes_raw"]].copy()
        df.insert(0, "cohort", name); df["row_index_full"] = idx
        df["gf_pred"] = classes[gf.argmax(1)]; df["gf_conf"] = gf.max(1)
        df["gf_correct"] = df["gf_pred"] == df["label"]
        df["log_pred"] = classes[base.argmax(1)]; df["log_conf"] = base.max(1)
        df["log_correct"] = df["log_pred"] == df["label"]
        pred_frames.append(df); embeddings_store[name] = emb
        cohorts[name] = {"dataset_manifest_ref": f"experiments/{ref}/dataset_manifest.json",
                         "full_shape": list(X.shape), "pilot_barcodes_sha256":
                         hashlib.sha256("\n".join(df["barcode"].astype(str)).encode()).hexdigest()}
    pd.concat(pred_frames).to_csv(OUT / "predictions_lodo.csv.gz", index=False, compression="gzip")
    np.savez_compressed(OUT / "embeddings_pilot.npz", **embeddings_store)
    model_files = {}
    for p in sorted(MODEL_DIR.iterdir()):
        if p.is_file() and p.suffix in (".json", ".safetensors", ".pkl", ".md"):
            model_files[p.name] = {"bytes": p.stat().st_size, "sha256": sha256(p)}
    model_manifest = {"repo": CFG["model_repo"], "revision": CFG["model_revision"],
        "subfolder": CFG["model_subfolder"], "licence": CFG["licence"],
        "licence_source": "HF model card cardData.license=apache-2.0 and tags license:apache-2.0 at pinned revision",
        "weights_file": "Geneformer-V1-10M/model.safetensors", "files": model_files,
        "architecture": "BertForMaskedLM hidden 256 layers 6 heads 4 vocab 25426 max_len 2048 relu",
        "parameters": int(sum(p.numel() for p in model.parameters())),
        "tokenization": "V1 rank-value encoding gc30M dictionaries, no CLS/EOS, median-scaled, truncate 2048",
        "pooling": CFG["pooling"], "head": "StandardScaler(train donors)+LogisticRegression C=1.0 lbfgs",
        "foundation_model_executed": True, "hardware": "CPU only 4 threads, no GPU",
        "known_pretraining_overlap": "Genecorpus-30M may contain PBMC datasets overlapping these cohorts; donor-held-out head training does not remove pretraining exposure. Treat as transfer representation evaluation, not decontaminated generalization."}
    dataset_manifest = {"cohorts": cohorts,
        "sampling": f"Seeded stratified cap {CFG['cap_per_donor_label']} per donor-label stratum, seed {CFG['seed']}; identical cells and donor folds for both methods",
        "splits": "Leave-one-donor-out identical donor folds to CB-002 (8 Kang donors) and CB-003 (6 Wilk donors)"}
    metadata = {"experiment_id": "CB-004",
        "title": "Geneformer V1-10M frozen embeddings vs logistic baseline under identical donor-held-out splits",
        "hypothesis": "Frozen Geneformer embeddings improve donor-held-out annotation and error detection over top-2000-gene logistic regression on identical pilot cells, with cohort-dependent gains.",
        "started_utc": datetime.now(timezone.utc).isoformat(), "runtime_seconds": time.time() - start,
        "config": CFG}
    for fname, obj in [("metrics.json", results), ("model_manifest.json", model_manifest),
                       ("dataset_manifest.json", dataset_manifest),
                       ("experiment_metadata.json", metadata)]:
        (OUT / fname).write_text(json.dumps(obj, indent=2, default=str) + "\n")
    env = [f"python={sys.version}", f"platform={platform.platform()}", f"cpu_count={os.cpu_count()}"]
    try: env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as e: env.append(str(e))
    (OUT / "environment.txt").write_text("\n".join(env))
    K, W = results["kang"], results["wilk"]
    def line(r, method):
        m = r["geneformer_lodo"] if method == "gf" else r["logistic_lodo_same_cells"]
        return (f"acc {m['accuracy']:.4f}, balanced {m['balanced_accuracy']:.4f}, macro F1 {m['macro_f1']:.4f}, "
                f"log loss {m['log_loss']:.4f}, ECE {m['ece']:.4f}, error AUROC {m['error_detection_auroc_confidence']:.4f}")
    report = f"""# CB-004 analysis report

## Question
Do frozen Geneformer V1-10M embeddings beat the CB-002/CB-003 logistic protocol when both are trained and tested on identical pilot cells under identical leave-one-donor-out folds?

## Model execution
Real inference, CPU only. Hugging Face ctheodoris/Geneformer revision {CFG['model_revision']}, Geneformer-V1-10M/model.safetensors (SHA-256 in model_manifest.json), Apache-2.0 per model card at that revision. V1 rank-value tokenization with gc30M token/median/mapping dictionaries, no CLS/EOS, truncation 2048, mean pooling over non-pad last-hidden states. {model_manifest['parameters']} parameters. Pilot cap {CFG['cap_per_donor_label']} cells per donor-label stratum, seed {CFG['seed']}: Kang n={K['n_pilot']} of {K['n_full']}, Wilk n={W['n_pilot']} of {W['n_full']}. Head: StandardScaler on training donors plus logistic regression C=1.0. Baseline: identical CB-002/CB-003 protocol (log-normalize 10k, top-2000 variance genes on training donors, logistic C=1.0) recomputed on the same pilot cells.

## Results
Kang Geneformer: {line(K,'gf')}. Kang logistic same cells: {line(K,'log')}. Paired accuracy difference {K['paired']['accuracy_diff_geneformer_minus_logistic']:+.4f}, donor-bootstrap 95% CI [{K['paired']['donor_bootstrap_95ci_diff'][0]:+.4f}, {K['paired']['donor_bootstrap_95ci_diff'][1]:+.4f}], McNemar discordant {K['paired']['mcnemar_discordant_geneformer_only_correct']} vs {K['paired']['mcnemar_discordant_logistic_only_correct']}, p={K['paired']['mcnemar_binomial_p']:.3g}.

Wilk Geneformer: {line(W,'gf')}. Wilk logistic same cells: {line(W,'log')}. Paired accuracy difference {W['paired']['accuracy_diff_geneformer_minus_logistic']:+.4f}, donor-bootstrap 95% CI [{W['paired']['donor_bootstrap_95ci_diff'][0]:+.4f}, {W['paired']['donor_bootstrap_95ci_diff'][1]:+.4f}], McNemar discordant {W['paired']['mcnemar_discordant_geneformer_only_correct']} vs {W['paired']['mcnemar_discordant_logistic_only_correct']}, p={W['paired']['mcnemar_binomial_p']:.3g}.

Full-cohort logistic references (not paired): CB-002 acc {K['cb002_full_cohort_logistic_reference']['accuracy']:.4f}, CB-003 acc {W['cb003_full_cohort_logistic_reference']['accuracy']:.4f}. Pilot sampling is label-balanced by cap, so pilot accuracy is not comparable to full-cohort accuracy; only the paired same-cell contrast is interpretable.

## Interpretation
See metrics.json per-donor tables. Any gain is a frozen-representation transfer result. Genecorpus-30M pretraining may include PBMC data overlapping these cohorts, so donor-held-out head training does not establish decontaminated generalization. Labels remain annotation-derived in both cohorts.

## Limitations
Pilot cap subsamples common classes; rare classes are retained near-fully, shifting class balance. One foundation model, one pooling, linear head only, no fine-tuning. Kang donors have lupus and pooled capture; Wilk healthy separately prepared Seq-Well; cohort contrast confounds disease, chemistry, depth and label provenance. Runtime {time.time()-start:.0f}s on CPU.

## Next experiments
CB-005 decomposes context shift in embedding space (label vs donor vs cohort). CB-006 tests counterfactual IFN-beta perturbation reliability on Kang stimulated arm. CB-007 tests mechanistic marker/pathway consistency under in-silico deletion. CB-008 maps failure geometry.
"""
    (OUT / "analysis_report.md").write_text(report)
    say(f"Completed in {time.time()-start:.1f}s")
    (OUT / "run.log").write_text("\n".join(log) + "\n")

if __name__ == "__main__":
    main()
