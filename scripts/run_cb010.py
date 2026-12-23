#!/usr/bin/env python3
"""CB010 scGPT blood frozen embeddings under CB004 identical pilot design."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.data import sha256
from cellboundary.experiment import centroid_proba, log_normalize, select_genes
from cellboundary.kang import load_kang_control
from cellboundary.metrics import classification_metrics
from cellboundary.scgpt import embed_counts, load_scgpt
from cellboundary.wilk import load_wilk_healthy

OUT = ROOT / "experiments/CB-010"
MODEL_DIR = ROOT / "data/raw/cb010"
CFG = json.loads((ROOT / "configs/cb010.json").read_text(encoding="utf-8"))


def pilot_indices(y, donors, cap, seed):
    rng = np.random.default_rng(seed)
    chosen = []
    for donor in sorted(set(donors)):
        for label in sorted(set(y)):
            idx = np.where((donors == donor) & (y == label))[0]
            if len(idx) > cap:
                idx = np.sort(rng.choice(idx, size=cap, replace=False))
            chosen.extend(idx.tolist())
    return np.sort(np.array(chosen))


def lodo(emb, xlog, y, donors, classes):
    y_idx = np.searchsorted(classes, y)
    n, k = len(y), len(classes)
    scgpt = np.zeros((n, k))
    base = np.zeros((n, k))
    cent = np.zeros((n, k))
    per = {}
    for donor in sorted(set(donors)):
        test = np.where(donors == donor)[0]
        train = np.where(donors != donor)[0]
        if set(donors[train]) & {donor}:
            raise ValueError("donor leakage in fold")
        scaler = StandardScaler().fit(emb[train])
        clf = LogisticRegression(C=CFG["logistic_C"], max_iter=1000, solver="lbfgs")
        clf.fit(scaler.transform(emb[train]), y_idx[train])
        scgpt[np.ix_(test, clf.classes_)] = clf.predict_proba(
            scaler.transform(emb[test])
        )
        cent[test] = centroid_proba(emb[train], y_idx[train], emb[test], list(range(k)))
        genes = select_genes(xlog[train], CFG["top_genes"])
        baseline = LogisticRegression(
            C=CFG["logistic_C"], max_iter=300, tol=1e-3, solver="lbfgs"
        )
        baseline.fit(xlog[train][:, genes], y_idx[train])
        base[np.ix_(test, baseline.classes_)] = baseline.predict_proba(
            xlog[test][:, genes]
        )
        per[donor] = {
            "n": int(len(test)),
            "scgpt": classification_metrics(y_idx[test], scgpt[test]),
            "logistic": classification_metrics(y_idx[test], base[test]),
        }
    return y_idx, scgpt, base, cent, per


def paired_stats(y_idx, first, second, donors, seed, n_boot=2000):
    first_ok = first.argmax(1) == y_idx
    second_ok = second.argmax(1) == y_idx
    return paired_correctness(first_ok, second_ok, donors, seed, n_boot)


def paired_correctness(first_ok, second_ok, donors, seed, n_boot=2000):
    b = int((first_ok & ~second_ok).sum())
    c = int((second_ok & ~first_ok).sum())
    p = float(binomtest(min(b, c), b + c, 0.5).pvalue) if b + c else 1.0
    rng = np.random.default_rng(seed)
    donor_list = sorted(set(donors))
    diffs = []
    for _ in range(n_boot):
        chosen = rng.choice(donor_list, size=len(donor_list), replace=True)
        idx = np.concatenate([np.where(donors == donor)[0] for donor in chosen])
        diffs.append(first_ok[idx].mean() - second_ok[idx].mean())
    return {
        "accuracy_diff_first_minus_second": float(first_ok.mean() - second_ok.mean()),
        "donor_bootstrap_95ci_diff": [
            float(np.percentile(diffs, 2.5)),
            float(np.percentile(diffs, 97.5)),
        ],
        "mcnemar_discordant_first_only_correct": b,
        "mcnemar_discordant_second_only_correct": c,
        "mcnemar_binomial_p": p,
    }


def cached_embeddings(name, X, gene_names, barcodes, model, vocab, config, say):
    fingerprint = hashlib.sha256(
        json.dumps(
            {
                "config": CFG,
                "barcodes": barcodes,
                "checkpoint_sha256": sha256(MODEL_DIR / "best_model.pt"),
                "vocab_sha256": sha256(MODEL_DIR / "vocab.json"),
                "encoder_code_sha256": sha256(ROOT / "src/cellboundary/scgpt.py"),
                "gene_names_sha256": hashlib.sha256(
                    "\n".join(gene_names).encode()
                ).hexdigest(),
                "counts_sha256": hashlib.sha256(
                    X.tocsr().indices.tobytes()
                    + X.tocsr().indptr.tobytes()
                    + X.tocsr().data.tobytes()
                ).hexdigest(),
            },
            sort_keys=True,
        ).encode()
    ).hexdigest()
    cache = MODEL_DIR / f"embeddings_{name}_pilot{CFG['cap_per_donor_label']}.npz"
    if cache.exists():
        stored = np.load(cache, allow_pickle=False)
        if str(stored["fingerprint"]) == fingerprint:
            say(f"{name} embeddings loaded from verified cache")
            return stored["embeddings"], json.loads(str(stored["info"]))
        say(f"{name} embedding cache fingerprint mismatch and will be rebuilt")
    emb, info = embed_counts(
        X,
        gene_names,
        model,
        vocab,
        config,
        batch_size=CFG["batch_size"],
        max_length=CFG["max_length"],
        seed=CFG["seed"],
        log=lambda message: say(f"{name} {message}"),
    )
    np.savez_compressed(
        cache,
        embeddings=emb,
        fingerprint=np.array(fingerprint),
        info=np.array(json.dumps(info, sort_keys=True)),
    )
    return emb, info


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.time()
    started = datetime.now(timezone.utc).isoformat()
    log = []

    def say(message):
        print(message, flush=True)
        log.append(str(message))

    say(f"CB010 started {started}")
    model, vocab, config, model_info = load_scgpt(MODEL_DIR)
    say(
        f"scGPT blood loaded parameters {model_info['parameters_loaded']} "
        f"encoder tensors {model_info['encoder_tensors_loaded']}"
    )
    loaders = {
        "kang": (load_kang_control, ROOT / "data/raw/cb002", "CB-002"),
        "wilk": (load_wilk_healthy, ROOT / "data/raw/cb003", "CB-003"),
    }
    cb004_predictions = pd.read_csv(ROOT / "experiments/CB-004/predictions_lodo.csv.gz")
    cb004_metrics = json.loads((ROOT / "experiments/CB-004/metrics.json").read_text())
    results = {}
    pred_frames = []
    embeddings_store = {}
    cohorts = {}

    for name, (loader, data_dir, ref) in loaders.items():
        X, y, meta, gene_names, gene_ids, manifest = loader(data_dir)
        donors = meta["donor"].values.astype(str)
        idx = pilot_indices(y, donors, CFG["cap_per_donor_label"], CFG["seed"])
        pilot_meta = meta.iloc[idx].copy()
        barcodes = pilot_meta["barcode"].astype(str).tolist()
        cb004_cohort = cb004_predictions[cb004_predictions["cohort"] == name]
        if barcodes != cb004_cohort["barcode"].astype(str).tolist():
            raise ValueError(f"{name} pilot barcodes do not match CB004")
        say(f"{name} full {X.shape} pilot {len(idx)} donors {sorted(set(donors))}")
        emb, embeddings_info = cached_embeddings(
            name, X[idx], gene_names, barcodes, model, vocab, config, say
        )
        classes = np.array(sorted(set(y)))
        xlog = log_normalize(X[idx])
        y_idx, scgpt, base, cent, per = lodo(
            emb, xlog, y[idx], donors[idx], classes
        )
        geneformer_correct = cb004_cohort["gf_correct"].values.astype(bool)
        scgpt_correct = scgpt.argmax(1) == y_idx
        result = {
            "n_pilot": int(len(idx)),
            "n_full": int(len(y)),
            "classes": classes.tolist(),
            "pilot_cells_per_donor": pilot_meta["donor"]
            .value_counts()
            .sort_index()
            .astype(int)
            .to_dict(),
            "pilot_label_counts": pilot_meta["label"]
            .value_counts()
            .sort_index()
            .astype(int)
            .to_dict(),
            "embedding_info": embeddings_info,
            "scgpt_lodo": classification_metrics(y_idx, scgpt),
            "logistic_lodo_same_cells": classification_metrics(y_idx, base),
            "scgpt_centroid_lodo": classification_metrics(y_idx, cent),
            "paired_scgpt_minus_logistic": paired_stats(
                y_idx, scgpt, base, donors[idx], CFG["seed"]
            ),
            "paired_scgpt_minus_geneformer_correctness": paired_correctness(
                scgpt_correct, geneformer_correct, donors[idx], CFG["seed"]
            ),
            "geneformer_cb004_same_cells": {
                key: cb004_metrics[name]["geneformer_lodo"][key]
                for key in (
                    "accuracy",
                    "balanced_accuracy",
                    "macro_f1",
                    "log_loss",
                    "ece",
                    "error_detection_auroc_confidence",
                )
            },
            "per_donor": per,
        }
        results[name] = result
        for method, metrics in (
            ("scgpt", result["scgpt_lodo"]),
            ("logistic", result["logistic_lodo_same_cells"]),
        ):
            say(
                f"{name} {method} acc {metrics['accuracy']:.4f} "
                f"balanced {metrics['balanced_accuracy']:.4f} "
                f"macroF1 {metrics['macro_f1']:.4f} ECE {metrics['ece']:.4f} "
                f"errAUROC {metrics['error_detection_auroc_confidence']:.4f}"
            )
        say(f"{name} paired scGPT minus logistic {result['paired_scgpt_minus_logistic']}")
        df = pilot_meta[["barcode", "donor", "label", "n_counts_raw", "n_genes_raw"]].copy()
        df.insert(0, "cohort", name)
        df["row_index_full"] = idx
        df["scgpt_pred"] = classes[scgpt.argmax(1)]
        df["scgpt_conf"] = scgpt.max(1)
        df["scgpt_correct"] = df["scgpt_pred"] == df["label"]
        df["log_pred"] = classes[base.argmax(1)]
        df["log_conf"] = base.max(1)
        df["log_correct"] = df["log_pred"] == df["label"]
        df["geneformer_pred_cb004"] = cb004_cohort["gf_pred"].values
        df["geneformer_correct_cb004"] = geneformer_correct
        pred_frames.append(df)
        embeddings_store[name] = emb
        cohorts[name] = {
            "dataset_manifest_ref": f"experiments/{ref}/dataset_manifest.json",
            "full_shape": list(X.shape),
            "pilot_barcodes_sha256": hashlib.sha256(
                "\n".join(barcodes).encode()
            ).hexdigest(),
            "pilot_matches_cb004_barcodes": True,
        }

    predictions = pd.concat(pred_frames, ignore_index=True)
    predictions.to_csv(OUT / "predictions_lodo.csv.gz", index=False, compression="gzip")
    np.savez_compressed(OUT / "embeddings_pilot.npz", **embeddings_store)

    model_files = {}
    for path in sorted(MODEL_DIR.iterdir()):
        if path.is_file() and path.name in {"args.json", "best_model.pt", "vocab.json", "README.md"}:
            model_files[path.name] = {
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
    model_manifest = {
        "repo": CFG["model_repo"],
        "revision": CFG["model_revision"],
        "licence": CFG["licence"],
        "licence_source": "Model card in downloaded README states MIT and original bowang lab scGPT source",
        "files": model_files,
        "architecture": "12 transformer layers, 8 heads, embedding 512, feedforward 512, vocab 36574, max length 1200",
        "parameters_loaded": model_info["parameters_loaded"],
        "checkpoint_tensors": model_info["checkpoint_tensors"],
        "encoder_tensors_loaded": model_info["encoder_tensors_loaded"],
        "ignored_non_encoder_tensors": model_info["ignored_non_encoder_tensors"],
        "tokenization": "gene symbols mapped to checkpoint vocabulary, duplicate symbols summed, CLS token prepended",
        "preprocessing": "total count normalize 10000, log1p, per cell quantile binning into 51 bins, seeded deterministic tie spreading and gene sampling",
        "pooling": CFG["pooling"],
        "head": "StandardScaler on training donors plus LogisticRegression C 1.0",
        "foundation_model_executed": True,
        "hardware": "CPU only, no GPU",
        "implementation_note": "Narrow CPU encoder reimplementation follows official scGPT gene encoder continuous value encoder post norm transformer and CLS embedding because checkpoint attention layout expects flash attention in the official package",
        "known_pretraining_overlap": "scGPT blood pretraining used blood and bone marrow cells from CELLxGENE and may overlap these PBMC cohorts. Donor held out head training does not remove pretraining exposure.",
    }
    dataset_manifest = {
        "cohorts": cohorts,
        "sampling": f"Seeded stratified cap {CFG['cap_per_donor_label']} per donor label stratum with seed {CFG['seed']}. Pilot barcodes verified identical to CB004.",
        "splits": "Leave one donor out identical to CB004 Kang and Wilk donor folds",
    }
    runtime = time.time() - start
    metadata = {
        "experiment_id": "CB-010",
        "title": "scGPT blood frozen embeddings versus logistic and Geneformer under identical donor held out splits",
        "hypothesis": "Frozen scGPT blood embeddings improve donor held out annotation accuracy calibration or error detection over logistic regression and Geneformer on identical pilot cells.",
        "started_utc": started,
        "runtime_seconds": runtime,
        "seed": CFG["seed"],
        "hardware": "CPU only",
        "config": CFG,
    }
    for filename, obj in (
        ("metrics.json", results),
        ("model_manifest.json", model_manifest),
        ("dataset_manifest.json", dataset_manifest),
        ("experiment_metadata.json", metadata),
    ):
        (OUT / filename).write_text(json.dumps(obj, indent=2, default=str) + "\n")

    env = [
        f"python {sys.version}",
        f"platform {platform.platform()}",
        f"cpu_count {os.cpu_count()}",
    ]
    try:
        env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as exc:
        env.append(str(exc))
    (OUT / "environment.txt").write_text("\n".join(env))

    def line(result, key):
        metrics = result[key]
        return (
            f"accuracy {metrics['accuracy']:.4f}, balanced accuracy {metrics['balanced_accuracy']:.4f}, "
            f"macro F1 {metrics['macro_f1']:.4f}, log loss {metrics['log_loss']:.4f}, "
            f"ECE {metrics['ece']:.4f}, error AUROC {metrics['error_detection_auroc_confidence']:.4f}"
        )

    kang = results["kang"]
    wilk = results["wilk"]
    report = f"""# CB010 analysis report

## Question
Do frozen scGPT blood embeddings beat logistic regression and Geneformer when all methods use identical pilot cells and leave one donor out folds?

## Model execution
Real CPU inference used perturblab scgpt blood revision {CFG['model_revision']} with checkpoint hashes in model_manifest.json. The encoder has 12 layers 8 heads embedding width 512 and vocabulary 36574. Duplicate gene symbols were summed. Vocabulary genes were total count normalized to 10000 and log transformed. Expression was binned per cell into 51 quantile bins. A CLS token was prepended and its L2 normalized final embedding was used. Gene sampling above 1199 detected vocabulary genes and bin tie spreading used seeded deterministic generators. Pilot cap was {CFG['cap_per_donor_label']} cells per donor label stratum with seed {CFG['seed']}. Kang used {kang['n_pilot']} of {kang['n_full']} cells. Wilk used {wilk['n_pilot']} of {wilk['n_full']} cells. Pilot barcodes were verified identical to CB004.

## Results
Kang scGPT {line(kang, 'scgpt_lodo')}. Kang logistic same cells {line(kang, 'logistic_lodo_same_cells')}. Kang Geneformer CB004 accuracy {kang['geneformer_cb004_same_cells']['accuracy']:.4f} and ECE {kang['geneformer_cb004_same_cells']['ece']:.4f}. Paired scGPT minus logistic accuracy difference was {kang['paired_scgpt_minus_logistic']['accuracy_diff_first_minus_second']:+.4f} with donor bootstrap 95 percent interval {kang['paired_scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to {kang['paired_scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f}. Paired scGPT minus Geneformer accuracy difference was {kang['paired_scgpt_minus_geneformer_correctness']['accuracy_diff_first_minus_second']:+.4f}.

Wilk scGPT {line(wilk, 'scgpt_lodo')}. Wilk logistic same cells {line(wilk, 'logistic_lodo_same_cells')}. Wilk Geneformer CB004 accuracy {wilk['geneformer_cb004_same_cells']['accuracy']:.4f} and ECE {wilk['geneformer_cb004_same_cells']['ece']:.4f}. Paired scGPT minus logistic accuracy difference was {wilk['paired_scgpt_minus_logistic']['accuracy_diff_first_minus_second']:+.4f} with donor bootstrap 95 percent interval {wilk['paired_scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to {wilk['paired_scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f}. Paired scGPT minus Geneformer accuracy difference was {wilk['paired_scgpt_minus_geneformer_correctness']['accuracy_diff_first_minus_second']:+.4f}.

## Interpretation
The paired same cell contrast is the interpretable result. Pilot sampling changes class balance so pilot accuracy is not comparable with full cohort accuracy. A gain would show frozen representation transfer under donor held out head training. It would not prove decontaminated generalization because scGPT blood pretraining may overlap these PBMC cohorts.

## Limitations
One checkpoint one pooling method and one linear head were tested. No fine tuning was performed. Labels remain annotation derived. Kang and Wilk differ in disease chemistry depth donor capture and label provenance. Deterministic seeded tie spreading and gene sampling differ from stochastic official inference. Runtime was {runtime:.0f} seconds on CPU.

## Next experiment
Audit CB010 independently from saved predictions. Then test full cohort embedding extraction or a pretraining overlap audit before claiming broader reliability.
"""
    (OUT / "analysis_report.md").write_text(report)
    say(f"Completed in {runtime:.1f} seconds")
    (OUT / "run.log").write_text("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
