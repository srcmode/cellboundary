#!/usr/bin/env python3
"""CB015 gated AIDA unseen pilot embedding and evaluation."""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import platform
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.aida import fingerprint_payload, lodo_probabilities, metric_bundle
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.scgpt import collapse_to_vocab, embed_collapsed_counts, load_scgpt

OUT = ROOT / "experiments/CB-015-aida-unseen-pilot"
DATA = ROOT / "data/raw/cb015"
CHECKPOINTS = DATA / "checkpoints"
CHUNK = 256
BATCH = 16


def rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str) + "\n")


def atomic_npz(path, **arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            np.savez_compressed(handle, **arrays)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise


def load_inputs():
    manifest = pd.read_csv(OUT / "sampling_manifest.csv.gz")
    data_manifest = json.loads((OUT / "data_manifest.json").read_text())
    counts = sparse.load_npz(DATA / "selected_counts.npz").tocsr()
    var = json.loads((DATA / "selected_var.json").read_text())
    if counts.shape[0] != len(manifest):
        raise ValueError("counts and manifest row mismatch")
    if sha256(DATA / "selected_counts.npz") != data_manifest["selected_counts_sha256"]:
        raise ValueError("selected counts hash mismatch")
    if sha256(OUT / "sampling_manifest.csv.gz") != data_manifest["sampling_manifest_sha256"]:
        raise ValueError("sampling manifest hash mismatch")
    if sha256(DATA / "selected_var.json") != data_manifest["selected_var_sha256"]:
        raise ValueError("selected var hash mismatch")
    if sha256(OUT / "donor_label_amendment.json") != data_manifest["donor_label_amendment_sha256"]:
        raise ValueError("donor label amendment hash mismatch")
    if not np.array_equal(manifest["selected_row_index"].values, np.arange(len(manifest))):
        raise ValueError("selected row index not contiguous")
    if not manifest["source_row"].is_monotonic_increasing:
        raise ValueError("manifest extraction order mismatch")
    if manifest["donor_id"].nunique() != 20:
        raise ValueError("manifest donor count mismatch")
    if set(manifest["broad_label"]) != set(data_manifest["classes"]):
        raise ValueError("manifest class set mismatch")
    if counts.shape != tuple(data_manifest["selected_counts_shape"]):
        raise ValueError("counts shape mismatch")
    if counts.shape[1] != len(var["gene_names"]) or counts.shape[1] != len(var["gene_ids"]):
        raise ValueError("counts gene dimension mismatch")
    if counts.nnz and (
        not np.all(np.isfinite(counts.data))
        or np.any(counts.data < 0)
        or not np.all(counts.data == np.rint(counts.data))
    ):
        raise ValueError("selected counts are not nonnegative integers")
    if len(manifest) < 256:
        raise ValueError("selected cells below runtime gate size")
    return manifest, data_manifest, counts, var["gene_names"], var["gene_ids"]


def base_fingerprint(data_manifest):
    return fingerprint_payload(
        {
            "asset_sha256": data_manifest["asset_sha256"],
            "selected_counts_sha256": data_manifest["selected_counts_sha256"],
            "sampling_manifest_sha256": data_manifest["sampling_manifest_sha256"],
            "donor_label_amendment_sha256": data_manifest["donor_label_amendment_sha256"],
            "protocol_sha256": "8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664",
            "amendment01_sha256": "55b14538d4543d6ef660f46f6b4005c4cbfe6427ed2f643c80a54fc6c5614e83",
            "scgpt_checkpoint_sha256": sha256(ROOT / "data/raw/cb010/best_model.pt"),
            "scgpt_vocab_sha256": sha256(ROOT / "data/raw/cb010/vocab.json"),
            "geneformer_weights_sha256": sha256(
                ROOT / "data/raw/cb004/Geneformer-V1-10M_model.safetensors"
            ),
            "selected_var_sha256": data_manifest["selected_var_sha256"],
            "classes": data_manifest["classes"],
            "scgpt_args_sha256": sha256(ROOT / "data/raw/cb010/args.json"),
            "geneformer_config_sha256": sha256(
                ROOT / "data/raw/cb004/Geneformer-V1-10M_config.json"
            ),
            "geneformer_dictionary_sha256": {
                name: sha256(ROOT / "data/raw/cb004" / name)
                for name in (
                    "geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl",
                    "geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl",
                    "geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl",
                )
            },
            "code_sha256": {
                name: sha256(ROOT / "src/cellboundary" / name)
                for name in ("scgpt.py", "geneformer.py", "embedding.py", "aida.py", "metrics.py", "experiment.py")
            },
            "runner_sha256": sha256(Path(__file__)),
            "batch_size": BATCH,
            "chunk_size": CHUNK,
            "model_seed": 20261220,
            "torch_threads": 4,
            "python": sys.version,
        }
    )


def checkpoint_path(model, start, stop):
    return CHECKPOINTS / f"{model}_{start:04d}_{stop:04d}.npz"


def load_checkpoint(model, start, stop, fingerprint, width):
    path = checkpoint_path(model, start, stop)
    if not path.exists():
        return None
    try:
        with np.load(path, allow_pickle=False) as stored:
            if str(stored["fingerprint"]) != fingerprint:
                return None
            emb = stored["embeddings"]
            rows = stored["row_indices"]
            if emb.shape != (stop - start, width):
                return None
            if not np.array_equal(rows, np.arange(start, stop)):
                return None
            if not np.all(np.isfinite(emb)):
                return None
            detected = stored["detected"]
            retained = stored["retained_or_token_length"]
            info = json.loads(str(stored["info"]))
            if detected.shape != (stop - start,) or retained.shape != (stop - start,):
                return None
            if np.any(detected < 0) or np.any(retained < 0):
                return None
            if model == "scgpt":
                if not np.allclose(np.linalg.norm(emb, axis=1), 1, atol=1e-5):
                    return None
                if np.any(retained > 1199):
                    return None
            if model == "geneformer" and np.any(retained > 2048):
                return None
            if start == 0 and float(info.get("gate_elapsed_seconds", 0)) <= 0:
                return None
            return {
                "embeddings": emb.copy(),
                "detected": detected.copy(),
                "retained_or_token_length": retained.copy(),
                "info": info,
                "artifacts": "hit",
                "checkpoint_sha256": sha256(path),
            }
    except Exception:
        return None


def save_checkpoint(model, start, stop, fingerprint, emb, detected, retained, info):
    path = checkpoint_path(model, start, stop)
    atomic_npz(
        path,
        embeddings=np.asarray(emb, dtype=np.float32),
        row_indices=np.arange(start, stop, dtype=np.int64),
        detected=np.asarray(detected, dtype=np.int64),
        retained_or_token_length=np.asarray(retained, dtype=np.int64),
        fingerprint=np.array(fingerprint),
        info=np.array(json.dumps(info, sort_keys=True, default=str)),
    )
    return sha256(path)


def run_scgpt(counts, gene_names, fingerprint, max_cells, say):
    import torch
    torch.set_num_threads(4)
    load_started = time.perf_counter()
    model, vocab, config, model_info = load_scgpt(ROOT / "data/raw/cb010")
    model_load_seconds = time.perf_counter() - load_started
    collapse_started = time.perf_counter()
    collapsed, symbols, mapping_info = collapse_to_vocab(counts[:max_cells], gene_names, vocab)
    collapse_seconds = time.perf_counter() - collapse_started
    chunks = []
    first_elapsed = None
    total_started = time.perf_counter()
    for start in range(0, min(max_cells, counts.shape[0]), CHUNK):
        stop = min(start + CHUNK, max_cells, counts.shape[0])
        cached = load_checkpoint("scgpt", start, stop, fingerprint, 512)
        if cached is not None:
            say(f"scGPT checkpoint hit {start} {stop}")
            chunks.append(cached)
            if start == 0:
                first_elapsed = float(cached["info"]["gate_elapsed_seconds"])
            continue
        chunk_started = time.perf_counter()
        emb, info, detected, retained = embed_collapsed_counts(
            collapsed[start:stop],
            symbols,
            model,
            vocab,
            config,
            batch_size=BATCH,
            max_length=1200,
            seed=20261220,
            row_indices=np.arange(start, stop),
            log=lambda message: say(f"scGPT {start} {message}"),
        )
        elapsed = time.perf_counter() - chunk_started
        gate_elapsed = elapsed + (collapse_seconds if start == 0 else 0.0)
        info = {
            **info,
            "mapping": mapping_info,
            "collapse_seconds_gate_or_full_selected": collapse_seconds,
            "model_load_seconds": model_load_seconds,
            "chunk_elapsed_seconds": elapsed,
            "gate_elapsed_seconds": gate_elapsed,
            "peak_rss_gib_after": rss_gib(),
        }
        digest = save_checkpoint(
            "scgpt", start, stop, fingerprint, emb, detected, retained, info
        )
        if start == 0:
            info["gate_elapsed_seconds"] = time.perf_counter() - chunk_started + collapse_seconds
            digest = save_checkpoint(
                "scgpt", start, stop, fingerprint, emb, detected, retained, info
            )
            first_elapsed = info["gate_elapsed_seconds"]
        say(f"scGPT checkpoint saved {start} {stop} {elapsed:.1f}s rss {rss_gib():.3f} GiB")
        chunks.append(
            {
                "embeddings": emb,
                "detected": detected,
                "retained_or_token_length": retained,
                "info": info,
                "artifacts": "miss",
                "checkpoint_sha256": digest,
            }
        )
    result = {
        "embeddings": np.vstack([chunk["embeddings"] for chunk in chunks]),
        "detected": np.concatenate([chunk["detected"] for chunk in chunks]),
        "retained": np.concatenate(
            [chunk["retained_or_token_length"] for chunk in chunks]
        ),
        "first_256_elapsed_seconds": first_elapsed,
        "collapse_seconds": collapse_seconds,
        "wall_seconds_this_process": time.perf_counter() - total_started,
        "model_info": {
            key: model_info[key]
            for key in (
                "checkpoint_tensors", "encoder_tensors_loaded",
                "ignored_non_encoder_tensors", "parameters_loaded", "vocab_size",
            )
        },
        "mapping_info": mapping_info,
        "chunks": [
            {
                "artifacts": chunk["artifacts"],
                "checkpoint_sha256": chunk["checkpoint_sha256"],
                "info": chunk["info"],
            }
            for chunk in chunks
        ],
        "peak_rss_gib": rss_gib(),
        "model_load_seconds": model_load_seconds,
    }
    del model, collapsed
    gc.collect()
    return result


def run_geneformer(counts, gene_ids, fingerprint, max_cells, say):
    load_started = time.perf_counter()
    model = load_geneformer()
    model_load_seconds = time.perf_counter() - load_started
    token_dict, median_dict, mapping_dict = load_dictionaries(ROOT / "data/raw/cb004")
    collapse_started = time.perf_counter()
    collapsed, kept, collapse_stats = collapse_columns(
        counts[:max_cells], gene_ids, token_dict, mapping_dict
    )
    collapse_seconds = time.perf_counter() - collapse_started
    totals = np.asarray(counts.sum(1)).ravel()
    chunks = []
    first_elapsed = None
    total_started = time.perf_counter()
    for start in range(0, min(max_cells, counts.shape[0]), CHUNK):
        stop = min(start + CHUNK, max_cells, counts.shape[0])
        cached = load_checkpoint("geneformer", start, stop, fingerprint, 256)
        if cached is not None:
            say(f"Geneformer checkpoint hit {start} {stop}")
            chunks.append(cached)
            if start == 0:
                first_elapsed = float(cached["info"]["gate_elapsed_seconds"])
            continue
        chunk_started = time.perf_counter()
        seqs, tok_stats = tokenize_cells(
            collapsed[start:stop], totals[start:stop], kept, token_dict, median_dict
        )
        if any(len(seq) == 0 for seq in seqs):
            raise ValueError("Geneformer empty token sequence in selected cells")
        emb, inference_seconds = embed_sequences(
            model, seqs, batch_size=BATCH, log=lambda message: say(f"Geneformer {start} {message}")
        )
        elapsed = time.perf_counter() - chunk_started
        gate_elapsed = elapsed + (collapse_seconds if start == 0 else 0.0)
        detected = np.diff(collapsed[start:stop].indptr).astype(np.int64)
        token_lengths = np.array([len(seq) for seq in seqs], dtype=np.int64)
        info = {
            "collapse": collapse_stats,
            "tokenization": tok_stats,
            "collapse_seconds_gate_or_full_selected": collapse_seconds,
            "model_load_seconds": model_load_seconds,
            "inference_seconds": inference_seconds,
            "chunk_elapsed_seconds": elapsed,
            "gate_elapsed_seconds": gate_elapsed,
            "peak_rss_gib_after": rss_gib(),
        }
        digest = save_checkpoint(
            "geneformer", start, stop, fingerprint, emb, detected, token_lengths, info
        )
        if start == 0:
            info["gate_elapsed_seconds"] = time.perf_counter() - chunk_started + collapse_seconds
            digest = save_checkpoint(
                "geneformer", start, stop, fingerprint, emb, detected, token_lengths, info
            )
            first_elapsed = info["gate_elapsed_seconds"]
        say(f"Geneformer checkpoint saved {start} {stop} {elapsed:.1f}s rss {rss_gib():.3f} GiB")
        chunks.append(
            {
                "embeddings": emb,
                "detected": detected,
                "retained_or_token_length": token_lengths,
                "info": info,
                "artifacts": "miss",
                "checkpoint_sha256": digest,
            }
        )
    result = {
        "embeddings": np.vstack([chunk["embeddings"] for chunk in chunks]),
        "detected": np.concatenate([chunk["detected"] for chunk in chunks]),
        "token_lengths": np.concatenate(
            [chunk["retained_or_token_length"] for chunk in chunks]
        ),
        "first_256_elapsed_seconds": first_elapsed,
        "collapse_seconds": collapse_seconds,
        "wall_seconds_this_process": time.perf_counter() - total_started,
        "collapse_stats": collapse_stats,
        "chunks": [
            {
                "artifacts": chunk["artifacts"],
                "checkpoint_sha256": chunk["checkpoint_sha256"],
                "info": chunk["info"],
            }
            for chunk in chunks
        ],
        "peak_rss_gib": rss_gib(),
        "model_load_seconds": model_load_seconds,
    }
    del model, collapsed
    gc.collect()
    return result


def gate_record(manifest, scgpt, geneformer, fingerprint):
    n = len(manifest)
    scgpt_hours = scgpt["first_256_elapsed_seconds"] / 256 * n * 1.25 / 3600
    geneformer_hours = geneformer["first_256_elapsed_seconds"] / 256 * n * 1.25 / 3600
    cb012 = json.loads(
        (ROOT / "experiments/CB-012-runtime-benchmark/metrics.json").read_text()
    )["head_and_baseline_timing_saved_artifacts"]
    head_seconds = 0.0
    head_detail = {}
    for stage in ("scgpt_head", "geneformer_head", "logistic_top2000_baseline"):
        per_fold = max(
            cb012[cohort][stage]["wall_seconds"] / cb012[cohort][stage]["folds"]
            for cohort in cb012
        )
        projected = per_fold * 20 * 1.25
        head_detail[stage] = {
            "max_measured_seconds_per_fold_cb012": per_fold,
            "projected_20_folds_with_25pct_overhead_seconds": projected,
        }
        head_seconds += projected
    load_overhead_seconds = scgpt.get("model_load_seconds", 0) + geneformer.get("model_load_seconds", 0)
    combined = scgpt_hours + geneformer_hours + (head_seconds + load_overhead_seconds) / 3600
    peak = max(scgpt["peak_rss_gib"], geneformer["peak_rss_gib"], rss_gib())
    checks = {
        "scgpt_projection_le_6h": scgpt_hours <= 6,
        "geneformer_projection_le_3h": geneformer_hours <= 3,
        "combined_projection_le_8h": combined <= 8,
        "peak_rss_le_4_gib": peak <= 4,
    }
    return {
        "experiment_id": "CB-015",
        "gate_utc": datetime.now(timezone.utc).isoformat(),
        "selected_cells": n,
        "first_cells": 256,
        "formula": "elapsed preprocessing plus inference seconds divided by 256 times selected cells times 1.25 divided by 3600",
        "scgpt_first_256_elapsed_seconds": scgpt["first_256_elapsed_seconds"],
        "geneformer_first_256_elapsed_seconds": geneformer["first_256_elapsed_seconds"],
        "scgpt_projected_hours": scgpt_hours,
        "geneformer_projected_hours": geneformer_hours,
        "head_projection_seconds": head_seconds,
        "model_load_overhead_seconds": load_overhead_seconds,
        "fingerprint": fingerprint,
        "protocol_sha256": "8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664",
        "amendment01_sha256": "55b14538d4543d6ef660f46f6b4005c4cbfe6427ed2f643c80a54fc6c5614e83",
        "first_256_detected_genes_median": float(manifest["detected_genes_raw"].iloc[:256].median()),
        "all_selected_detected_genes_median": float(manifest["detected_genes_raw"].median()),
        "head_projection_detail": head_detail,
        "combined_projected_hours": combined,
        "peak_rss_gib": peak,
        "checks": checks,
        "decision": "PASS" if all(checks.values()) else "ABORT_OR_REDUCE_CAP_BEFORE_PERFORMANCE",
        "performance_inspected": False,
    }


def evaluate(manifest, data_manifest, counts, scgpt, geneformer, fingerprint, say):
    classes = data_manifest["classes"]
    y_idx = np.array([classes.index(label) for label in manifest["broad_label"]])
    started = time.perf_counter()
    probabilities, folds = lodo_probabilities(
        {"scgpt": scgpt["embeddings"], "geneformer": geneformer["embeddings"]},
        counts,
        y_idx,
        manifest["donor_id"].values,
        len(classes),
    )
    head_seconds = time.perf_counter() - started
    metrics = metric_bundle(manifest, classes, probabilities)
    metrics["head_and_baseline_wall_seconds"] = head_seconds
    metrics["folds"] = folds
    metrics["selected_cells"] = int(len(manifest))
    metrics["donors"] = int(manifest["donor_id"].nunique())
    metrics["classes"] = classes
    write_json(OUT / "metrics.json", metrics)

    atomic_npz(
        OUT / "embeddings.npz",
        scgpt=scgpt["embeddings"],
        geneformer=geneformer["embeddings"],
        selected_row_index=np.arange(len(manifest)),
        fingerprint=np.array(fingerprint),
    )
    atomic_npz(
        OUT / "probabilities_full.npz",
        **probabilities,
        y_idx=y_idx,
        classes=np.array(classes),
        selected_row_index=np.arange(len(manifest)),
        fingerprint=np.array(fingerprint),
    )
    frame = manifest.copy()
    frame["scgpt_detected_vocab_genes"] = scgpt["detected"]
    frame["scgpt_retained_genes"] = scgpt["retained"]
    frame["scgpt_truncated"] = scgpt["detected"] > 1199
    frame["geneformer_detected_vocab_genes"] = geneformer["detected"]
    frame["geneformer_token_length"] = geneformer["token_lengths"]
    frame["geneformer_truncated"] = geneformer["detected"] > 2048
    for method, proba in probabilities.items():
        frame[f"{method}_pred"] = [classes[i] for i in proba.argmax(1)]
        frame[f"{method}_conf"] = proba.max(1)
        frame[f"{method}_correct"] = frame[f"{method}_pred"] == frame["broad_label"]
        for idx, label in enumerate(classes):
            safe = label.lower().replace(" ", "_").replace("+", "plus")
            frame[f"{method}_prob_{safe}"] = proba[:, idx]
    frame.to_csv(
        OUT / "predictions_full_probabilities.csv.gz",
        index=False,
        compression="gzip",
    )
    return metrics, probabilities


def write_manifests(manifest, data_manifest, scgpt, geneformer, gate, metrics, fingerprint):
    model_manifest = {
        "scgpt": {
            "repo": "perturblab/scgpt-blood",
            "revision": "f750d986",
            "licence": "MIT",
            "checkpoint_sha256": sha256(ROOT / "data/raw/cb010/best_model.pt"),
            "vocab_sha256": sha256(ROOT / "data/raw/cb010/vocab.json"),
            "pooling": "CLS L2 normalized",
            "preprocessing": "CB010 frozen pipeline seed 20261220 plus selected row index",
            "mapping_info": scgpt["mapping_info"],
            "model_info": scgpt["model_info"],
            "detected_vocab_genes": {
                "min": int(scgpt["detected"].min()),
                "median": float(np.median(scgpt["detected"])),
                "max": int(scgpt["detected"].max()),
                "truncated_cells": int(np.sum(scgpt["detected"] > 1199)),
            },
        },
        "geneformer": {
            "repo": "ctheodoris/Geneformer",
            "revision": "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5",
            "subfolder": "Geneformer-V1-10M",
            "licence": "Apache-2.0",
            "weights_sha256": sha256(
                ROOT / "data/raw/cb004/Geneformer-V1-10M_model.safetensors"
            ),
            "pooling": "mean non pad last hidden",
            "preprocessing": "CB004 frozen V1 rank value tokenization truncation 2048",
            "collapse_stats": geneformer["collapse_stats"],
            "token_lengths": {
                "min": int(geneformer["token_lengths"].min()),
                "median": float(np.median(geneformer["token_lengths"])),
                "max": int(geneformer["token_lengths"].max()),
                "truncated_cells": int(np.sum(geneformer["detected"] > 2048)),
            },
        },
        "fingerprint": fingerprint,
        "runtime_gate": gate,
        "checkpoint_chunks": {
            "scgpt": scgpt["chunks"],
            "geneformer": geneformer["chunks"],
        },
    }
    write_json(OUT / "model_manifest.json", model_manifest)
    metadata = {
        "experiment_id": "CB-015",
        "title": "AIDA bounded unseen cohort donor held out pilot",
        "protocol_sha256": "8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664",
        "amendment01_sha256": "55b14538d4543d6ef660f46f6b4005c4cbfe6427ed2f643c80a54fc6c5614e83",
        "selected_cells": int(len(manifest)),
        "donors": int(manifest["donor_id"].nunique()),
        "classes": data_manifest["classes"],
        "full_cohort_extraction": "NO_GO",
        "scope": "bounded pilot",
    }
    write_json(OUT / "experiment_metadata.json", metadata)
    env = {
        "python": sys.version,
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "peak_rss_gib": rss_gib(),
        "thread_env": {
            key: os.environ.get(key)
            for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
        },
    }
    try:
        env["pip_freeze"] = subprocess.check_output(
            [sys.executable, "-m", "pip", "freeze"], text=True
        ).splitlines()
    except Exception as exc:
        env["pip_freeze_error"] = str(exc)
    write_json(OUT / "environment.json", env)
    (OUT / "environment.txt").write_text(json.dumps(env, indent=2) + "\n")

    def line(method):
        m = metrics["methods"][method]
        return (
            f"accuracy {m['accuracy']:.4f}, balanced accuracy {m['balanced_accuracy']:.4f}, "
            f"macro F1 {m['macro_f1']:.4f}, log loss {m['log_loss']:.4f}, "
            f"Brier {m['brier']:.4f}, ECE {m['ece']:.4f}, "
            f"error AUROC {m['error_detection_auroc_confidence']:.4f}, "
            f"error AUPRC {m['error_detection_auprc_confidence']:.4f}"
        )

    paired = metrics["paired"]
    report = f"""# CB015 AIDA bounded unseen cohort pilot

## Question
Do frozen scGPT blood and Geneformer V1-10M representations improve donor held out PBMC annotation over logistic regression on a bounded AIDA Data Freeze v2 pilot with no evidence of public availability before model corpus cutoffs.

## Design
Exact pinned AIDA asset SHA256 {data_manifest['asset_sha256']}. Twenty healthy donors were selected by the hashed donor label amendment before sampling or performance inspection. Cap was 20 cells per donor broad label. Selected cells {len(manifest)}. Classes were {', '.join(data_manifest['classes'])}. Identical cells and leave one donor out folds were used for every method. Full probabilities are saved.

Runtime gate decision {gate['decision']}. scGPT projected {gate['scgpt_projected_hours']:.3f} hours. Geneformer projected {gate['geneformer_projected_hours']:.3f} hours. Combined projected {gate['combined_projected_hours']:.3f} hours. Peak gate RSS {gate['peak_rss_gib']:.3f} GiB.

## Results
scGPT {line('scgpt')}.

Geneformer {line('geneformer')}.

Logistic {line('logistic')}.

Paired scGPT minus logistic accuracy difference {paired['scgpt_minus_logistic']['accuracy_diff_first_minus_second']:+.4f} with donor bootstrap 95 percent interval {paired['scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to {paired['scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f}. Decision {paired['scgpt_minus_logistic']['decision']}.

Paired Geneformer minus logistic accuracy difference {paired['geneformer_minus_logistic']['accuracy_diff_first_minus_second']:+.4f} with donor bootstrap 95 percent interval {paired['geneformer_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to {paired['geneformer_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f}. Decision {paired['geneformer_minus_logistic']['decision']}.

Per donor, per country, per label, confusion matrices, calibration bins, selective accuracy, prediction agreement, confidence saturation, and McNemar counts are in metrics.json.

## Interpretation
This is bounded transfer evidence for sampled AIDA donors under the frozen protocol only. It does not prove universal unseen cohort generalization, clinical utility, ancestry generalization, official preprocessing equivalence, or absence of private pretraining exposure.

## Limitations
Private pre-release sharing cannot be excluded. Author annotations remain label provenance. Country, site, batch, age, sex, population group, depth, and detected genes remain confounders. Pilot cap changes class balance. One checkpoint per model, frozen embeddings, and linear heads were tested. Official Tier 2 preprocessing equivalence is not claimed. Full cohort extraction remains NO GO.
"""
    (OUT / "analysis_report.md").write_text(report)
    (OUT / "limitations.md").write_text(
        "# CB015 limitations\n\n"
        "Private pre-release sharing cannot be excluded. Safe claim is no evidence of public availability before scGPT blood and Geneformer V1 corpus cutoffs. "
        "Author annotation provenance, country and batch confounding, pilot class balance, frozen embeddings, linear heads, and preprocessing non equivalence limit claims. "
        "Full cohort extraction remains NO GO.\n"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=("gate", "pilot"), required=True)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    CHECKPOINTS.mkdir(parents=True, exist_ok=True)
    log_path = OUT / f"{args.stage}_run.log"
    log = []

    def say(message):
        line = f"{datetime.now(timezone.utc).isoformat()} {message}"
        print(line, flush=True)
        log.append(line)
        log_path.write_text("\n".join(log) + "\n")

    if shutil.disk_usage(ROOT).free < 5 * 1024**3:
        raise ValueError("free storage below 5 GiB")
    manifest, data_manifest, counts, gene_names, gene_ids = load_inputs()
    fingerprint = base_fingerprint(data_manifest)
    existing_gate = None
    if args.stage == "pilot":
        gate_path = OUT / "runtime_gate.json"
        if not gate_path.exists():
            raise ValueError("pilot requires prior runtime gate artifact")
        existing_gate = json.loads(gate_path.read_text())
        if (
            existing_gate.get("decision") != "PASS"
            or existing_gate.get("fingerprint") != fingerprint
            or existing_gate.get("selected_cells") != len(manifest)
            or existing_gate.get("protocol_sha256") != "8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664"
        ):
            raise ValueError("existing runtime gate does not match pilot inputs")
    say(f"CB015 {args.stage} started cells {len(manifest)} fingerprint {fingerprint}")
    max_cells = 256 if args.stage == "gate" else len(manifest)
    scgpt = run_scgpt(counts, gene_names, fingerprint, max_cells, say)
    geneformer = run_geneformer(counts, gene_ids, fingerprint, max_cells, say)
    gate = gate_record(manifest, scgpt, geneformer, fingerprint)
    if args.stage == "gate":
        write_json(OUT / "runtime_gate.json", gate)
    else:
        gate = existing_gate
    say(f"runtime gate {gate['decision']} scGPT {gate['scgpt_projected_hours']:.3f}h Geneformer {gate['geneformer_projected_hours']:.3f}h combined {gate['combined_projected_hours']:.3f}h RSS {gate['peak_rss_gib']:.3f} GiB")
    if gate["decision"] != "PASS":
        raise SystemExit("runtime gate failed before performance inspection")
    if args.stage == "gate":
        print(json.dumps(gate, indent=2))
        return
    metrics, _ = evaluate(
        manifest, data_manifest, counts, scgpt, geneformer, fingerprint, say
    )
    if rss_gib() > 4:
        raise ValueError("peak RSS exceeds 4 GiB after evaluation")
    write_manifests(
        manifest, data_manifest, scgpt, geneformer, gate, metrics, fingerprint
    )
    say("CB015 pilot complete")
    print(
        json.dumps(
            {
                "gate": gate,
                "methods": {
                    method: {
                        key: metrics["methods"][method][key]
                        for key in (
                            "accuracy", "balanced_accuracy", "macro_f1",
                            "log_loss", "brier", "ece",
                            "error_detection_auroc_confidence",
                        )
                    }
                    for method in metrics["methods"]
                },
                "paired": metrics["paired"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
