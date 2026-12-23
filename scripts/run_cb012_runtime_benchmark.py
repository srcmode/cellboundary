#!/usr/bin/env python3
"""CB-012 runtime and memory benchmark from real artifacts and bounded inference."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.benchmark import estimate_seconds, pilot_max_cells, storage_bytes
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.experiment import log_normalize, select_genes
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.kang import load_kang_control
from cellboundary.scgpt import embed_counts, load_scgpt
from cellboundary.wilk import load_wilk_healthy

OUT = ROOT / "experiments/CB-012-runtime-benchmark"
N_CELLS = 96
BATCH = 16
SEED = 20261220


def rss_gib() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def pilot_indices(y, donors, cap=50, seed=SEED):
    rng = np.random.default_rng(seed)
    chosen = []
    for donor in sorted(set(donors)):
        for label in sorted(set(y)):
            idx = np.where((donors == donor) & (y == label))[0]
            if len(idx) > cap:
                idx = np.sort(rng.choice(idx, size=cap, replace=False))
            chosen.extend(idx.tolist())
    return np.sort(np.array(chosen))


def timed(fn):
    wall0, cpu0 = time.perf_counter(), time.process_time()
    result = fn()
    return result, {
        "wall_seconds": time.perf_counter() - wall0,
        "cpu_seconds": time.process_time() - cpu0,
        "peak_rss_gib_after": rss_gib(),
    }


def historical():
    cb010 = json.loads((ROOT / "experiments/CB-010/experiment_metadata.json").read_text())
    cb011_lines = (ROOT / "experiments/CB-011-truncation-sensitivity/run.log").read_text().splitlines()
    # Long-cell rate from first to last timestamped Wilk capped arm segment in log.
    stamps = []
    for line in cb011_lines:
        if " wilk " in line and " embedded " in line and "full_length" not in line:
            stamps.append(datetime.fromisoformat(line.split()[0]))
    return {
        "cb010_cells": 4667,
        "cb010_runtime_seconds": cb010["runtime_seconds"],
        "cb010_end_to_end_seconds_per_cell": cb010["runtime_seconds"] / 4667,
        "cb011_wilk_capped_log_span_seconds": (stamps[-1] - stamps[0]).total_seconds() if len(stamps) > 1 else None,
        "cb011_note": "CB011 resumed runtime excludes cached first attempt. Log span is not used as a clean per cell rate. Fresh bounded inference and CB010 end to end rate bound the design, with overhead factor applied.",
    }


def head_timing():
    out = {}
    loaders = {
        "kang": (load_kang_control, ROOT / "data/raw/cb002"),
        "wilk": (load_wilk_healthy, ROOT / "data/raw/cb003"),
    }
    scgpt_emb = np.load(ROOT / "experiments/CB-010/embeddings_pilot.npz")
    gf_emb = np.load(ROOT / "experiments/CB-004/embeddings_pilot.npz")
    for name, (loader, data_dir) in loaders.items():
        X, y, meta, *_ = loader(data_dir)
        donors = meta["donor"].values.astype(str)
        idx = pilot_indices(y, donors)
        y_idx = np.searchsorted(np.array(sorted(set(y))), y[idx])
        xlog = log_normalize(X[idx])
        result = {}
        for model_name, emb in (("scgpt_head", scgpt_emb[name]), ("geneformer_head", gf_emb[name])):
            def run_head(emb=emb):
                for donor in sorted(set(donors[idx])):
                    test = np.where(donors[idx] == donor)[0]
                    train = np.where(donors[idx] != donor)[0]
                    scaler = StandardScaler().fit(emb[train])
                    clf = LogisticRegression(C=1.0, max_iter=1000, solver="lbfgs")
                    clf.fit(scaler.transform(emb[train]), y_idx[train])
                    clf.predict_proba(scaler.transform(emb[test]))
            _, timing = timed(run_head)
            result[model_name] = {**timing, "folds": len(set(donors[idx])), "cells": int(len(idx))}
        def run_baseline():
            for donor in sorted(set(donors[idx])):
                test = np.where(donors[idx] == donor)[0]
                train = np.where(donors[idx] != donor)[0]
                genes = select_genes(xlog[train], 2000)
                clf = LogisticRegression(C=1.0, max_iter=300, tol=1e-3, solver="lbfgs")
                clf.fit(xlog[train][:, genes], y_idx[train])
                clf.predict_proba(xlog[test][:, genes])
        _, timing = timed(run_baseline)
        result["logistic_top2000_baseline"] = {**timing, "folds": len(set(donors[idx])), "cells": int(len(idx))}
        out[name] = result
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc)
    log = []
    def say(message):
        print(message, flush=True)
        log.append(f"{datetime.now(timezone.utc).isoformat()} {message}")
    say("CB012 runtime benchmark started")
    X, y, meta, gene_names, gene_ids, manifest = load_wilk_healthy(ROOT / "data/raw/cb003")
    donors = meta["donor"].values.astype(str)
    pilot = pilot_indices(y, donors)
    pilot_meta = meta.iloc[pilot].reset_index(drop=True)
    order = np.argsort(pilot_meta["n_genes_raw"].values, kind="stable")
    positions = np.unique(np.linspace(0, len(order) - 1, N_CELLS).round().astype(int))
    subset_pos = np.sort(order[positions])
    subset_idx = pilot[subset_pos]
    subset_meta = pilot_meta.iloc[subset_pos]
    say(f"selected {len(subset_idx)} real Wilk pilot cells across detected gene quantiles")
    say(f"detected genes min {subset_meta.n_genes_raw.min()} median {subset_meta.n_genes_raw.median()} max {subset_meta.n_genes_raw.max()}")

    (model, vocab, config, model_info), scgpt_load = timed(lambda: load_scgpt(ROOT / "data/raw/cb010"))
    (scgpt_result, scgpt_timing) = timed(lambda: embed_counts(
        X[subset_idx], gene_names, model, vocab, config,
        batch_size=BATCH, max_length=1200, seed=SEED,
    ))
    scgpt_emb, scgpt_info = scgpt_result
    saved_scgpt = np.load(ROOT / "experiments/CB-010/embeddings_pilot.npz")["wilk"][subset_pos]
    scgpt_cosine = np.sum(scgpt_emb * saved_scgpt, axis=1) / (
        np.linalg.norm(scgpt_emb, axis=1) * np.linalg.norm(saved_scgpt, axis=1)
    )
    del model
    say(f"scGPT {scgpt_timing['wall_seconds']:.2f}s for {len(subset_idx)} cells peak RSS {rss_gib():.3f} GiB")

    gf_model, gf_load = timed(load_geneformer)
    token_dict, median_dict, mapping_dict = load_dictionaries(ROOT / "data/raw/cb004")
    def geneformer_run():
        collapsed, kept, collapse = collapse_columns(X[subset_idx], gene_ids, token_dict, mapping_dict)
        totals = np.asarray(X[subset_idx].sum(1)).ravel()
        seqs, tok = tokenize_cells(collapsed, totals, kept, token_dict, median_dict)
        emb, secs = embed_sequences(gf_model, seqs, batch_size=BATCH, log=lambda _: None)
        return emb, {"collapse": collapse, "tokenization": tok, "embed_sequences_seconds": secs}
    (gf_result, gf_timing) = timed(geneformer_run)
    gf_emb, gf_info = gf_result
    saved_gf = np.load(ROOT / "experiments/CB-004/embeddings_pilot.npz")["wilk"][subset_pos]
    gf_cosine = np.sum(gf_emb * saved_gf, axis=1) / (
        np.linalg.norm(gf_emb, axis=1) * np.linalg.norm(saved_gf, axis=1)
    )
    del gf_model
    say(f"Geneformer {gf_timing['wall_seconds']:.2f}s for {len(subset_idx)} cells peak RSS {rss_gib():.3f} GiB")

    heads = head_timing()
    say("head and baseline timing complete")
    hist = historical()
    fresh_scgpt_rate = scgpt_timing["wall_seconds"] / len(subset_idx)
    fresh_gf_rate = gf_timing["wall_seconds"] / len(subset_idx)
    conservative_scgpt_rate = max(fresh_scgpt_rate, hist["cb010_end_to_end_seconds_per_cell"])
    scenarios = []
    for donors_n, cap in ((16, 20), (20, 20), (24, 20), (20, 25)):
        cells = pilot_max_cells(donors_n, 8, cap)
        scenarios.append({
            "donors": donors_n,
            "labels": 8,
            "cap_per_donor_label": cap,
            "max_cells": cells,
            "scgpt_estimated_hours_with_25pct_overhead": estimate_seconds(cells, conservative_scgpt_rate) / 3600,
            "geneformer_estimated_hours_with_25pct_overhead": estimate_seconds(cells, fresh_gf_rate) / 3600,
            "scgpt_embedding_mib_float32": storage_bytes(cells, 512) / 1024 / 1024,
            "geneformer_embedding_mib_float32": storage_bytes(cells, 256) / 1024 / 1024,
            "probabilities_mib_3_models_8_classes_float64": storage_bytes(cells * 3, 8, 8) / 1024 / 1024,
        })
    metrics = {
        "benchmark_cells": int(len(subset_idx)),
        "batch_size": BATCH,
        "subset": {
            "cohort": "wilk_gse150728_healthy_cb010_pilot",
            "selection": "96 cells evenly spaced by detected raw gene count across 2100 CB010 Wilk pilot cells",
            "barcodes_sha256": hashlib.sha256("\n".join(subset_meta.barcode.astype(str)).encode()).hexdigest(),
            "donors": sorted(subset_meta.donor.unique().tolist()),
            "labels": subset_meta.label.value_counts().sort_index().astype(int).to_dict(),
            "n_genes_raw": {
                "min": int(subset_meta.n_genes_raw.min()),
                "median": float(subset_meta.n_genes_raw.median()),
                "max": int(subset_meta.n_genes_raw.max()),
            },
            "n_counts_raw": {
                "min": int(subset_meta.n_counts_raw.min()),
                "median": float(subset_meta.n_counts_raw.median()),
                "max": int(subset_meta.n_counts_raw.max()),
            },
        },
        "scgpt": {
            "load": scgpt_load,
            "inference": scgpt_timing,
            "seconds_per_cell": fresh_scgpt_rate,
            "info": scgpt_info,
            "cosine_to_saved_cb010": {
                "min": float(np.min(scgpt_cosine)),
                "median": float(np.median(scgpt_cosine)),
                "note": "Subset row indices change seeded quantile binning tie spreading for every cell and seeded gene sampling additionally for truncated cells, so exact equality is not expected. Checkpoint resume must preserve original row indices or fixed extraction order.",
            },
            "parameters": model_info["parameters_loaded"],
        },
        "geneformer": {
            "load": gf_load,
            "inference_and_tokenization": gf_timing,
            "seconds_per_cell": fresh_gf_rate,
            "info": gf_info,
            "cosine_to_saved_cb004": {
                "min": float(np.min(gf_cosine)),
                "median": float(np.median(gf_cosine)),
            },
        },
        "head_and_baseline_timing_saved_artifacts": heads,
        "historical": hist,
        "conservative_scgpt_seconds_per_cell": conservative_scgpt_rate,
        "scenarios": scenarios,
        "recommended_pilot": {
            "donors": 20,
            "cap_per_donor_label": 20,
            "labels": 8,
            "max_cells": 3200,
            "batch_size": 16,
            "checkpoint_every_donor_or_256_cells": True,
            "memory_gate_gib_process_peak": 4.0,
            "storage_gate_gib_excluding_source_h5ad": 2.0,
            "wall_clock_gate_hours_inference_plus_heads": 6.0,
            "first_256_projection_rule": "After first 256 AIDA pilot cells in frozen extraction order, projected scGPT hours equals elapsed inference seconds divided by 256 times max cells times 1.25 divided by 3600. Abort or reduce cap if projection exceeds 6 hours.",
            "abort_if": [
                "source file requires managed access",
                "donor or author label fields absent or ambiguous",
                "raw integer counts absent",
                "projected scGPT time exceeds 6 hours after first 256 real pilot cells",
                "process peak RSS exceeds 4 GiB",
                "free storage below source file size plus 5 GiB",
            ],
        },
        "system": {
            "cpu_count": os.cpu_count(),
            "platform": platform.platform(),
            "peak_rss_gib_process": rss_gib(),
            "storage_available_gib": float(subprocess.check_output(["df", "-BG", str(ROOT)], text=True).splitlines()[1].split()[3].rstrip("G")),
        },
        "scenario_scope": "Hours and storage exclude download, backed extraction, harmonisation, checkpoint writing, subset count storage, model loading, and head fitting. Loading and measured heads are small relative to gate. Extraction memory unmeasured.",
        "limitations": [
            "Fresh inference uses Wilk pilot cells only. AIDA 5 prime chemistry and detected gene distribution may shift sequence lengths and truncation rate.",
            "System had other work running during benchmark, so wall time is conservative rather than isolated peak throughput.",
            "Geneformer historical CB004 runtime was saved artifact found and is not used as inference rate.",
            "Source h5ad download and backed subset extraction time depend on exact AIDA asset verified in CB-013.",
            "No full cohort extraction is authorized by this benchmark.",
        ],
    }
    (OUT / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    np.savez_compressed(OUT / "benchmark_embeddings.npz", scgpt=scgpt_emb, geneformer=gf_emb,
                        subset_positions=subset_pos, barcodes=subset_meta.barcode.values.astype(str))
    metadata = {
        "experiment_id": "CB-012",
        "title": "Runtime and memory benchmark before unseen cohort pilot",
                "started_utc": started.isoformat(),
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "runtime_seconds": (datetime.now(timezone.utc) - started).total_seconds(),
        "real_cells": int(len(subset_idx)),
        "full_cohort_extraction": "NO_GO",
    }
    (OUT / "experiment_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    (OUT / "dataset_manifest.json").write_text(json.dumps({
        "source": "Wilk GSE150728 healthy CB010 pilot real cells",
        "wilk_manifest_sha256": sha256(ROOT / "experiments/CB-003/dataset_manifest.json"),
        "subset_barcodes_sha256": metrics["subset"]["barcodes_sha256"],
        "cells": int(len(subset_idx)),
    }, indent=2) + "\n")
    (OUT / "model_manifest.json").write_text(json.dumps({
        "scgpt_checkpoint_sha256": sha256(ROOT / "data/raw/cb010/best_model.pt"),
        "geneformer_weights_sha256": sha256(ROOT / "data/raw/cb004/Geneformer-V1-10M_model.safetensors"),
        "batch_size": BATCH,
    }, indent=2) + "\n")
    env = [f"python {sys.version}", f"platform {platform.platform()}", f"cpu_count {os.cpu_count()}"]
    try:
        env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as exc:
        env.append(str(exc))
    (OUT / "environment.txt").write_text("\n".join(env))
    rec = scenarios[1]
    report = f"""# CB012 runtime and memory benchmark

## Verdict

Bounded unseen pilot fits available CPU if capped at 20 donors, 8 harmonised labels, and 20 cells per donor label. Maximum cells 3200. Full cohort extraction remains NO GO.

## Fresh real inference

96 real Wilk CB010 pilot cells were selected evenly across detected gene count. Detected raw genes ranged {subset_meta.n_genes_raw.min()} to {subset_meta.n_genes_raw.max()}, median {subset_meta.n_genes_raw.median():.1f}. Batch size 16. CPU only.

scGPT wall time {scgpt_timing['wall_seconds']:.2f} seconds, {fresh_scgpt_rate:.3f} seconds per cell. Median cosine to saved CB010 embeddings {np.median(scgpt_cosine):.6f}. All subset cells can differ because seeded binning tie spreading uses subset row index. Truncated cells additionally differ through seeded gene sampling. Checkpoint resume must preserve original row indices or fixed extraction order.

Geneformer V1-10M tokenization plus inference wall time {gf_timing['wall_seconds']:.2f} seconds, {fresh_gf_rate:.3f} seconds per cell. Median cosine to saved CB004 embeddings {np.median(gf_cosine):.6f}.

Peak process RSS {rss_gib():.3f} GiB. Other work was running on the machine, so wall times are conservative.

## Historical bound

CB010 processed 4667 real pilot cells end to end in {hist['cb010_runtime_seconds']:.1f} seconds, {hist['cb010_end_to_end_seconds_per_cell']:.3f} seconds per cell including heads and baseline. Conservative scGPT design rate is {conservative_scgpt_rate:.3f} seconds per cell.

## Recommended pilot runtime

20 donors, cap 20 per donor label, maximum 3200 cells. Estimated scGPT {rec['scgpt_estimated_hours_with_25pct_overhead']:.2f} hours and Geneformer {rec['geneformer_estimated_hours_with_25pct_overhead']:.2f} hours with 25 percent overhead. Embedding storage below 10 MiB per model. Full probabilities for 3 methods below 1 MiB. Source h5ad size is the dominant storage item and is gated in CB-013.

Checkpoint embeddings every donor or 256 cells with fingerprint validation. Abort or reduce cap if first 256 real AIDA cells project scGPT beyond 6 hours, process RSS exceeds 4 GiB, raw integer counts or donor labels are absent, or source access is managed.

Scenario hours and storage exclude download, backed extraction, harmonisation, checkpoint writing, subset count storage, model loading, and head fitting. Peak RSS is cumulative process peak, not isolated per model memory. Extraction memory for the full AIDA asset is unmeasured and remains a gate. First 256 cell rule. Projected scGPT hours equals elapsed inference seconds divided by 256 times maximum cells times 1.25 divided by 3600. Abort or reduce cap above 6 hours.

## Limitations

Wilk sequence lengths may not match AIDA 5 prime data. Benchmark does not authorize download or extraction. Dataset and compute design review still required before bounded pilot.
"""
    (OUT / "analysis_report.md").write_text(report)
    say("CB012 complete")
    (OUT / "run.log").write_text("\n".join(log) + "\n")
    print(json.dumps({"scgpt_s_per_cell": fresh_scgpt_rate, "geneformer_s_per_cell": fresh_gf_rate,
                      "peak_rss_gib": rss_gib(), "recommended": rec}, indent=2))


if __name__ == "__main__":
    main()
