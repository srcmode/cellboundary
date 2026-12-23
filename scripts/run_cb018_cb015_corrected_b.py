#!/usr/bin/env python3
"""CB018 post hoc corrected B-map sensitivity for CB015.

Design frozen in docs/preregistrations/cb018_cb015_corrected_b_sensitivity.md
before selection or performance inspection. Stages: prepare, embed, evaluate.
CB015 artifacts are read-only inputs.
"""
from __future__ import annotations

import argparse
import gc
import gzip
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

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from cellboundary.aida import fingerprint_payload, lodo_probabilities, metric_bundle, sample_cells
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.scgpt import collapse_to_vocab, embed_collapsed_counts, load_scgpt
import prepare_cb015_aida as cb015_prepare

OUT = ROOT / "experiments/CB-018-cb015-corrected-b-sensitivity"
CB015 = ROOT / "experiments/CB-015-aida-unseen-pilot"
DATA015 = ROOT / "data/raw/cb015"
ASSET = DATA015 / "f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad"
PREREG = ROOT / "docs/preregistrations/cb018_cb015_corrected_b_sensitivity.md"
CHECKPOINTS = OUT / "checkpoints"
DEADLINE = datetime(2026, 12, 22, 1, 10, tzinfo=timezone.utc)
B_ADDITIONS = {"memory_B_IGHMhi": "B cells", "memory_B_IGHMlo": "B cells"}
LOG = []


def say(message):
    line = f"{datetime.now(timezone.utc).isoformat()} {message}"
    print(line, flush=True)
    LOG.append(line)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "run.log").write_text("\n".join(LOG) + "\n")


def rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def atomic_write(path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise


def write_json(path, obj):
    atomic_write(path, (json.dumps(obj, indent=2, default=str) + "\n").encode())


def write_csv_gzip(path, frame):
    raw = frame.to_csv(index=False).encode()
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            with gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as gz:
                gz.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise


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


def cb015_hashes():
    paths = [
        CB015 / "sampling_manifest.csv.gz",
        CB015 / "embeddings.npz",
        CB015 / "data_manifest.json",
        CB015 / "label_map.json",
        DATA015 / "selected_counts.npz",
        DATA015 / "selected_var.json",
    ]
    return {str(p.relative_to(ROOT)): sha256(p) for p in paths}


def complete_config():
    config = json.loads((CB015 / "config.json").read_text())
    for label in B_ADDITIONS:
        if label in config["author_label_map"]:
            raise ValueError(f"{label} already in CB015 map, premise false")
    config["author_label_map"] = {**config["author_label_map"], **B_ADDITIONS}
    return config


def prepare():
    if (OUT / "sampling_manifest.csv.gz").exists():
        raise ValueError("CB018 sampling manifest already exists, refusing overwrite")
    if shutil.disk_usage(ROOT).free < 5 * 1024**3:
        raise ValueError("free storage below 5 GiB")
    started = time.time()
    hashes_before = cb015_hashes()
    config = complete_config()
    classes = cb015_prepare.validate_config(config)
    say("prepare started, verifying pinned asset and loading metadata")
    meta, gene_ids, gene_names, acquisition, inventory = cb015_prepare.load_metadata(config)
    eligible, proof = cb015_prepare.eligible_frames(meta, config, classes)
    data_manifest015 = json.loads((CB015 / "data_manifest.json").read_text())
    donors = data_manifest015["selected_donors"]
    if len(donors) != 20 or classes != data_manifest015["classes"]:
        raise ValueError("donor or class mismatch against CB015")
    manifest015 = pd.read_csv(CB015 / "sampling_manifest.csv.gz")
    if len(manifest015) != 2900 or manifest015["donor_id"].nunique() != 20:
        raise ValueError("CB015 manifest shape mismatch")

    pool = eligible[eligible["donor_id"].isin(donors)].copy()
    b_pool = pool[pool["broad_label"].eq("B cells")].sort_values("source_row", kind="stable")
    if set(b_pool["author_label"]) - set(config["author_label_map"]):
        raise ValueError("B pool author label outside complete map")
    b_selected, b_sampling = sample_cells(b_pool, cap=20, seed=20261221)
    say(f"B pool {len(b_pool)} cells, B selected {len(b_selected)} cells")

    cb015_by_source = manifest015.set_index("source_row")
    non_b = manifest015[manifest015["broad_label"].ne("B cells")].copy()
    b_overlap_sources = sorted(set(b_selected["source_row"]) & set(manifest015.loc[manifest015["broad_label"].eq("B cells"), "source_row"]))
    retained = pd.concat([non_b, manifest015[manifest015["source_row"].isin(b_overlap_sources)]], ignore_index=True)
    retained["retained_from_cb015"] = True
    retained["cb015_selected_row_index"] = retained["selected_row_index"].astype(int)
    retained["preprocessing_row_index"] = retained["cb015_selected_row_index"]

    new_b = b_selected[~b_selected["source_row"].isin(b_overlap_sources)].copy()
    new_b = new_b.sort_values("source_row", kind="stable").reset_index(drop=True)
    # Build new rows with exactly the CB015 manifest columns plus CB018 fields.
    base_columns = list(manifest015.columns)
    new_rows = pd.DataFrame({col: new_b[col] if col in new_b else np.nan for col in base_columns})
    new_rows["retained_from_cb015"] = False
    new_rows["cb015_selected_row_index"] = -1
    new_rows["preprocessing_row_index"] = 2900 + np.arange(len(new_rows))

    manifest = pd.concat([retained, new_rows], ignore_index=True)
    manifest = manifest.sort_values("source_row", kind="stable").reset_index(drop=True)
    manifest["selected_row_index"] = np.arange(len(manifest))
    if manifest["source_row"].duplicated().any():
        raise ValueError("duplicate source rows in CB018 manifest")
    if manifest["preprocessing_row_index"].duplicated().any():
        raise ValueError("duplicate preprocessing row indices")
    if sorted(manifest["donor_id"].unique()) != sorted(donors):
        raise ValueError("CB018 donor set mismatch")
    caps = manifest.groupby(["donor_id", "broad_label"]).size()
    if int(caps.max()) > 20:
        raise ValueError("cap 20 violated")
    if set(manifest["broad_label"]) != set(classes):
        raise ValueError("class set mismatch")

    # Counts: retained rows from CB015 extraction, new rows from pinned asset.
    counts015 = sparse.load_npz(DATA015 / "selected_counts.npz").tocsr()
    var015 = json.loads((DATA015 / "selected_var.json").read_text())
    if var015["gene_ids"] != gene_ids or var015["gene_names"] != gene_names:
        raise ValueError("gene identity mismatch against CB015 var")
    retained_mask = manifest["retained_from_cb015"].values.astype(bool)
    counts = sparse.lil_matrix((len(manifest), len(gene_ids)), dtype=np.float64)
    retained_positions = np.where(retained_mask)[0]
    counts[retained_positions] = counts015[manifest.loc[retained_mask, "cb015_selected_row_index"].values.astype(int)]
    new_positions = np.where(~retained_mask)[0]
    new_source_rows = manifest.loc[~retained_mask, "source_row"].values.astype(int)
    with h5py.File(ASSET, "r") as handle:
        raw = handle["raw/X"]
        indptr_all = raw["indptr"][:]
        starts, stops = indptr_all[new_source_rows], indptr_all[new_source_rows + 1]
        lengths = (stops - starts).astype(np.int64)
        indptr = np.zeros(len(new_source_rows) + 1, dtype=np.int64)
        indptr[1:] = np.cumsum(lengths)
        indices = np.empty(int(indptr[-1]), dtype=np.int32)
        data = np.empty(int(indptr[-1]), dtype=np.float64)
        for i, (start, stop) in enumerate(zip(starts, stops)):
            if stop > start:
                indices[indptr[i]:indptr[i + 1]] = raw["indices"][int(start):int(stop)]
                data[indptr[i]:indptr[i + 1]] = raw["data"][int(start):int(stop)]
    new_counts = sparse.csr_matrix((data, indices, indptr), shape=(len(new_source_rows), len(gene_ids)))
    counts[new_positions] = new_counts
    counts = counts.tocsr()
    counts.sum_duplicates()
    counts.eliminate_zeros()
    if not np.all(np.isfinite(counts.data)) or np.any(counts.data < 0) or not np.all(counts.data == np.rint(counts.data)):
        raise ValueError("counts are not nonnegative integers")
    # Retained count rows must be byte-identical in content to CB015 rows.
    check = counts[retained_positions] - counts015[manifest.loc[retained_mask, "cb015_selected_row_index"].values.astype(int)]
    if check.nnz and np.any(check.data != 0):
        raise ValueError("retained count rows differ from CB015")
    manifest["detected_genes_raw"] = np.diff(counts.indptr)
    manifest["total_counts_raw"] = np.asarray(counts.sum(1)).ravel()
    if np.any(manifest["detected_genes_raw"].values == 0):
        raise ValueError("selected cell with zero detected genes")
    # Retained manifest metadata must match CB015 exactly on identity fields.
    for _, row in manifest[retained_mask].iterrows():
        ref = cb015_by_source.loc[row["source_row"]]
        for field in ("barcode", "donor_id", "author_label", "broad_label", "sample_id", "library_id"):
            if str(row[field]) != str(ref[field]):
                raise ValueError(f"retained identity mismatch {field} source_row {row['source_row']}")

    n_new = int((~retained_mask).sum())
    # CB015 first-256 rates with 25 percent overhead, plus heads/audit buffer.
    proj_scgpt = 478.44992241299997 / 256 * n_new * 1.25
    proj_gf = 223.81604623299972 / 256 * n_new * 1.25
    proj_total = proj_scgpt + proj_gf + 900  # heads, audit re-embed, IO buffer
    now = datetime.now(timezone.utc)
    feasible = now.timestamp() + proj_total < DEADLINE.timestamp()
    feasibility = {
        "experiment_id": "CB-018",
        "status": "post hoc exploratory sensitivity, not confirmatory",
        "preregistration": str(PREREG.relative_to(ROOT)),
        "preregistration_sha256": sha256(PREREG),
        "checked_utc": now.isoformat(),
        "window_deadline_utc": "2026-12-22T01:20:00+00:00",
        "audit_buffer_deadline_utc": DEADLINE.isoformat(),
        "selected_cells": int(len(manifest)),
        "retained_from_cb015": int(retained_mask.sum()),
        "new_b_cells": n_new,
        "b_pool_cells_20_donors": int(len(b_pool)),
        "b_selected_cells": int(len(b_selected)),
        "b_overlap_with_cb015": int(len(b_overlap_sources)),
        "projected_scgpt_new_seconds": proj_scgpt,
        "projected_geneformer_new_seconds": proj_gf,
        "projected_total_seconds_including_buffer": proj_total,
        "full_rerun_projected_hours_cb015_gate": 2.8286604199962033,
        "full_rerun_feasible_in_window": False,
        "reuse_design_feasible": bool(feasible),
        "cb015_hashes_before": hashes_before,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    write_json(OUT / "feasibility.json", feasibility)
    if not feasible:
        write_json(OUT / "blocker.json", {"blocker": "projected completion after audit-buffer deadline", "feasibility": feasibility})
        say("BLOCKED projected completion after deadline, stopping")
        raise SystemExit(2)

    columns = base_columns + ["retained_from_cb015", "cb015_selected_row_index", "preprocessing_row_index"]
    write_csv_gzip(OUT / "sampling_manifest.csv.gz", manifest[columns])
    counts_path = OUT / "selected_counts.npz"
    fd, tmp = tempfile.mkstemp(dir=OUT, prefix="selected_counts.", suffix=".npz")
    os.close(fd)
    try:
        sparse.save_npz(tmp, counts)
        os.replace(tmp, counts_path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise
    write_json(OUT / "selected_var.json", {"gene_ids": gene_ids, "gene_names": gene_names})
    write_json(OUT / "label_map.json", {"author_label_map": config["author_label_map"], "classes": classes,
                                        "additions_vs_cb015": B_ADDITIONS})
    b_author = manifest[manifest["broad_label"].eq("B cells")]["author_label"].value_counts().sort_index()
    data_manifest = {
        "experiment_id": "CB-018",
        "status": "post hoc exploratory sensitivity, not confirmatory",
        "asset_sha256": acquisition["local_sha256"],
        "asset_bytes": acquisition["local_bytes"],
        "dataset_id": acquisition["pinned"]["dataset_id"],
        "dataset_version_id": acquisition["pinned"]["dataset_version_id"],
        "selected_cells": int(len(manifest)),
        "selected_donors": donors,
        "classes": classes,
        "selected_counts_path": str(counts_path.relative_to(ROOT)),
        "selected_counts_sha256": sha256(counts_path),
        "selected_counts_shape": list(counts.shape),
        "selected_counts_nnz": int(counts.nnz),
        "selected_var_sha256": sha256(OUT / "selected_var.json"),
        "sampling_manifest_sha256": sha256(OUT / "sampling_manifest.csv.gz"),
        "preregistration_sha256": sha256(PREREG),
        "b_sampling": b_sampling,
        "b_pool_author_label_counts_20_donors": b_pool["author_label"].value_counts().sort_index().astype(int).to_dict(),
        "b_selected_author_label_counts": b_author.astype(int).to_dict(),
        "cells_per_donor": manifest["donor_id"].value_counts().sort_index().astype(int).to_dict(),
        "cells_per_label": manifest["broad_label"].value_counts().sort_index().astype(int).to_dict(),
        "retained_from_cb015": int(retained_mask.sum()),
        "new_b_cells": n_new,
        "excluded_author_label_counts_complete_map": proof["excluded_author_label_counts"],
        "peak_rss_gib": rss_gib(),
        "runtime_seconds": time.time() - started,
        "performance_inspected": False,
    }
    write_json(OUT / "data_manifest.json", data_manifest)
    say(f"prepare complete cells {len(manifest)} retained {int(retained_mask.sum())} new B {n_new} "
        f"B author counts {b_author.to_dict()}")
    print(json.dumps(feasibility, indent=2))


def load_cb018():
    manifest = pd.read_csv(OUT / "sampling_manifest.csv.gz")
    data_manifest = json.loads((OUT / "data_manifest.json").read_text())
    counts = sparse.load_npz(OUT / "selected_counts.npz").tocsr()
    var = json.loads((OUT / "selected_var.json").read_text())
    if sha256(OUT / "selected_counts.npz") != data_manifest["selected_counts_sha256"]:
        raise ValueError("CB018 counts hash mismatch")
    if sha256(OUT / "sampling_manifest.csv.gz") != data_manifest["sampling_manifest_sha256"]:
        raise ValueError("CB018 manifest hash mismatch")
    if counts.shape[0] != len(manifest) or counts.shape[1] != len(var["gene_names"]):
        raise ValueError("CB018 counts shape mismatch")
    if not np.array_equal(manifest["selected_row_index"].values, np.arange(len(manifest))):
        raise ValueError("selected_row_index not contiguous")
    if manifest["preprocessing_row_index"].duplicated().any():
        raise ValueError("duplicate preprocessing row index")
    return manifest, data_manifest, counts, var["gene_names"], var["gene_ids"]


def embed_fingerprint(manifest, data_manifest):
    return fingerprint_payload({
        "preregistration_sha256": sha256(PREREG),
        "sampling_manifest_sha256": data_manifest["sampling_manifest_sha256"],
        "selected_counts_sha256": data_manifest["selected_counts_sha256"],
        "scgpt_checkpoint_sha256": sha256(ROOT / "data/raw/cb010/best_model.pt"),
        "scgpt_vocab_sha256": sha256(ROOT / "data/raw/cb010/vocab.json"),
        "geneformer_weights_sha256": sha256(ROOT / "data/raw/cb004/Geneformer-V1-10M_model.safetensors"),
        "new_source_rows": manifest.loc[~manifest["retained_from_cb015"].astype(bool), "source_row"].astype(int).tolist(),
        "new_preprocessing_row_indices": manifest.loc[~manifest["retained_from_cb015"].astype(bool), "preprocessing_row_index"].astype(int).tolist(),
        "code_sha256": {name: sha256(ROOT / "src/cellboundary" / name)
                        for name in ("scgpt.py", "geneformer.py", "embedding.py", "aida.py")},
        "runner_sha256": sha256(Path(__file__)),
        "batch_size": 16,
        "model_seed": 20261220,
        "torch_threads": 4,
    })


def checkpoint_chunk(model, start, stop, fingerprint, source_rows, prep_idx, width):
    path = CHECKPOINTS / f"{model}_new_{start:04d}_{stop:04d}.npz"
    if not path.exists():
        return None
    try:
        with np.load(path, allow_pickle=False) as stored:
            if str(stored["fingerprint"]) != fingerprint:
                return None
            emb = stored["embeddings"]
            if emb.shape != (stop - start, width) or not np.all(np.isfinite(emb)):
                return None
            if not np.array_equal(stored["source_rows"], source_rows):
                return None
            if not np.array_equal(stored["preprocessing_row_indices"], prep_idx):
                return None
            return emb.copy(), sha256(path)
    except Exception:
        return None


def save_chunk(model, start, stop, fingerprint, source_rows, prep_idx, emb):
    path = CHECKPOINTS / f"{model}_new_{start:04d}_{stop:04d}.npz"
    atomic_npz(path, embeddings=np.asarray(emb, dtype=np.float32),
               source_rows=np.asarray(source_rows, dtype=np.int64),
               preprocessing_row_indices=np.asarray(prep_idx, dtype=np.int64),
               fingerprint=np.array(fingerprint))
    return sha256(path)


def embed():
    manifest, data_manifest, counts, gene_names, gene_ids = load_cb018()
    retained_mask = manifest["retained_from_cb015"].astype(bool).values
    new_positions = np.where(~retained_mask)[0]
    fingerprint = embed_fingerprint(manifest, data_manifest)
    say(f"embed started new cells {len(new_positions)} fingerprint {fingerprint}")

    # Reuse verification against CB015 embeddings and identity.
    with np.load(CB015 / "embeddings.npz", allow_pickle=False) as stored:
        emb015_scgpt = stored["scgpt"].copy()
        emb015_gf = stored["geneformer"].copy()
        idx015 = stored["selected_row_index"].copy()
        fp015 = str(stored["fingerprint"])
    gate015 = json.loads((CB015 / "runtime_gate.json").read_text())
    if fp015 != gate015["fingerprint"]:
        raise ValueError("CB015 embedding fingerprint does not match runtime gate")
    if emb015_scgpt.shape != (2900, 512) or emb015_gf.shape != (2900, 256):
        raise ValueError("CB015 embedding shapes mismatch")
    if not np.array_equal(idx015, np.arange(2900)):
        raise ValueError("CB015 embedding row index mismatch")
    if not (np.all(np.isfinite(emb015_scgpt)) and np.all(np.isfinite(emb015_gf))):
        raise ValueError("CB015 embeddings non-finite")
    retained_cb015_idx = manifest.loc[retained_mask, "cb015_selected_row_index"].values.astype(int)
    retained_prep = manifest.loc[retained_mask, "preprocessing_row_index"].values.astype(int)
    if not np.array_equal(retained_cb015_idx, retained_prep):
        raise ValueError("retained preprocessing row index differs from CB015 index, reuse invalid")

    scgpt_emb = np.zeros((len(manifest), 512), dtype=np.float32)
    gf_emb = np.zeros((len(manifest), 256), dtype=np.float32)
    scgpt_emb[retained_mask] = emb015_scgpt[retained_cb015_idx]
    gf_emb[retained_mask] = emb015_gf[retained_cb015_idx]

    chunk_info = {"scgpt": [], "geneformer": []}
    CHECKPOINTS.mkdir(parents=True, exist_ok=True)
    new_source = manifest.loc[~retained_mask, "source_row"].values.astype(np.int64)
    new_prep = manifest.loc[~retained_mask, "preprocessing_row_index"].values.astype(np.int64)

    # scGPT fresh inference for new B cells, checkpointed chunks of 128.
    import torch
    torch.set_num_threads(4)
    model, vocab, config, model_info = load_scgpt(ROOT / "data/raw/cb010")
    collapsed, symbols, mapping_info = collapse_to_vocab(counts, gene_names, vocab)
    scgpt_detected_all = np.diff(collapsed.indptr).astype(np.int64)
    for start in range(0, len(new_positions), 128):
        stop = min(start + 128, len(new_positions))
        cached = checkpoint_chunk("scgpt", start, stop, fingerprint, new_source[start:stop], new_prep[start:stop], 512)
        if cached is not None:
            emb, digest = cached
            say(f"scGPT new checkpoint hit {start} {stop}")
            chunk_info["scgpt"].append({"start": start, "stop": stop, "artifacts": "hit", "sha256": digest})
        else:
            t0 = time.time()
            emb, info, detected, retained_genes = embed_collapsed_counts(
                collapsed[new_positions[start:stop]], symbols, model, vocab, config,
                batch_size=16, max_length=1200, seed=20261220,
                row_indices=new_prep[start:stop],
                log=lambda m: say(f"scGPT new {start} {m}"))
            digest = save_chunk("scgpt", start, stop, fingerprint, new_source[start:stop], new_prep[start:stop], emb)
            say(f"scGPT new checkpoint saved {start} {stop} {time.time()-t0:.1f}s rss {rss_gib():.3f} GiB")
            chunk_info["scgpt"].append({"start": start, "stop": stop, "artifacts": "miss", "sha256": digest,
                                        "seconds": time.time() - t0, "info": info})
        scgpt_emb[new_positions[start:stop]] = emb
    del model, collapsed
    gc.collect()

    # Geneformer fresh inference for new B cells, checkpointed chunks of 128.
    gf_model = load_geneformer()
    token_dict, median_dict, mapping_dict = load_dictionaries(ROOT / "data/raw/cb004")
    collapsed_gf, kept, collapse_stats = collapse_columns(counts, gene_ids, token_dict, mapping_dict)
    gf_detected_all = np.diff(collapsed_gf.indptr).astype(np.int64)
    totals = np.asarray(counts.sum(1)).ravel()
    for start in range(0, len(new_positions), 128):
        stop = min(start + 128, len(new_positions))
        cached = checkpoint_chunk("geneformer", start, stop, fingerprint, new_source[start:stop], new_prep[start:stop], 256)
        if cached is not None:
            emb, digest = cached
            say(f"Geneformer new checkpoint hit {start} {stop}")
            chunk_info["geneformer"].append({"start": start, "stop": stop, "artifacts": "hit", "sha256": digest})
        else:
            t0 = time.time()
            rows = new_positions[start:stop]
            seqs, tok_stats = tokenize_cells(collapsed_gf[rows], totals[rows], kept, token_dict, median_dict)
            if any(len(s) == 0 for s in seqs):
                raise ValueError("Geneformer empty token sequence in new B cells")
            emb, secs = embed_sequences(gf_model, seqs, batch_size=16,
                                        log=lambda m: say(f"Geneformer new {start} {m}"))
            digest = save_chunk("geneformer", start, stop, fingerprint, new_source[start:stop], new_prep[start:stop], emb)
            say(f"Geneformer new checkpoint saved {start} {stop} {time.time()-t0:.1f}s rss {rss_gib():.3f} GiB")
            chunk_info["geneformer"].append({"start": start, "stop": stop, "artifacts": "miss", "sha256": digest,
                                             "seconds": time.time() - t0, "tokenization": tok_stats})
        gf_emb[new_positions[start:stop]] = emb
    del gf_model, collapsed_gf
    gc.collect()

    if not (np.all(np.isfinite(scgpt_emb)) and np.all(np.isfinite(gf_emb))):
        raise ValueError("CB018 embeddings non-finite")
    norms = np.linalg.norm(scgpt_emb, axis=1)
    if not np.allclose(norms, 1, atol=1e-5):
        raise ValueError("scGPT embeddings not unit norm")
    atomic_npz(OUT / "embeddings.npz", scgpt=scgpt_emb, geneformer=gf_emb,
               selected_row_index=np.arange(len(manifest)),
               source_row=manifest["source_row"].values.astype(np.int64),
               preprocessing_row_index=manifest["preprocessing_row_index"].values.astype(np.int64),
               retained_from_cb015=retained_mask,
               fingerprint=np.array(fingerprint))
    model_manifest = {
        "status": "post hoc exploratory sensitivity, not confirmatory",
        "fingerprint": fingerprint,
        "cb015_embedding_fingerprint": fp015,
        "retained_cells_reused": int(retained_mask.sum()),
        "new_cells_fresh_inference": int(len(new_positions)),
        "reuse_rule": "identical source_row identity and identical preprocessing_row_index for scGPT seeded preprocessing; deterministic per-cell tokenization for Geneformer",
        "scgpt": {"repo": "perturblab/scgpt-blood", "revision": "f750d986",
                  "checkpoint_sha256": sha256(ROOT / "data/raw/cb010/best_model.pt"),
                  "vocab_sha256": sha256(ROOT / "data/raw/cb010/vocab.json"),
                  "mapping_info": mapping_info,
                  "detected_vocab_genes": {"min": int(scgpt_detected_all.min()),
                                           "median": float(np.median(scgpt_detected_all)),
                                           "max": int(scgpt_detected_all.max()),
                                           "truncated_cells": int(np.sum(scgpt_detected_all > 1199))}},
        "geneformer": {"repo": "ctheodoris/Geneformer",
                       "revision": "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5",
                       "weights_sha256": sha256(ROOT / "data/raw/cb004/Geneformer-V1-10M_model.safetensors"),
                       "dictionary_sha256": {name: sha256(ROOT / "data/raw/cb004" / name) for name in (
                           "geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl",
                           "geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl",
                           "geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl")},
                       "collapse_stats": collapse_stats,
                       "detected_vocab_genes": {"min": int(gf_detected_all.min()),
                                                "median": float(np.median(gf_detected_all)),
                                                "max": int(gf_detected_all.max()),
                                                "truncated_cells": int(np.sum(gf_detected_all > 2048))}},
        "checkpoint_chunks": chunk_info,
        "peak_rss_gib": rss_gib(),
    }
    write_json(OUT / "model_manifest.json", model_manifest)
    # Persist detected counts for predictions/audit without recomputing collapse.
    atomic_npz(OUT / "detected_genes.npz", scgpt_detected=scgpt_detected_all,
               geneformer_detected=gf_detected_all)
    say("embed complete")


def evaluate():
    manifest, data_manifest, counts, gene_names, gene_ids = load_cb018()
    classes = data_manifest["classes"]
    with np.load(OUT / "embeddings.npz", allow_pickle=False) as stored:
        scgpt_emb, gf_emb = stored["scgpt"].copy(), stored["geneformer"].copy()
        fingerprint = str(stored["fingerprint"])
        if not np.array_equal(stored["source_row"], manifest["source_row"].values):
            raise ValueError("embedding source_row mismatch")
    y_idx = np.array([classes.index(label) for label in manifest["broad_label"]])
    t0 = time.time()
    probabilities, folds = lodo_probabilities(
        {"scgpt": scgpt_emb, "geneformer": gf_emb}, counts, y_idx,
        manifest["donor_id"].values, len(classes))
    head_seconds = time.time() - t0
    metrics = metric_bundle(manifest, classes, probabilities)
    metrics["status"] = "post hoc exploratory sensitivity, not confirmatory"
    metrics["head_and_baseline_wall_seconds"] = head_seconds
    metrics["folds"] = folds
    metrics["selected_cells"] = int(len(manifest))
    metrics["donors"] = int(manifest["donor_id"].nunique())
    metrics["classes"] = classes
    # Per author-label recall within B cells, fixed in preregistration.
    b_mask = manifest["broad_label"].eq("B cells").values
    author_recall = {}
    for method, proba in probabilities.items():
        pred = proba.argmax(1)
        author_recall[method] = {}
        for author in sorted(manifest.loc[b_mask, "author_label"].unique()):
            mask = b_mask & manifest["author_label"].eq(author).values
            author_recall[method][author] = {
                "n": int(mask.sum()),
                "recall_as_b_cells": float((pred[mask] == y_idx[mask]).mean()),
            }
    metrics["b_author_label_recall"] = author_recall
    write_json(OUT / "metrics.json", metrics)
    atomic_npz(OUT / "probabilities_full.npz", **probabilities, y_idx=y_idx,
               classes=np.array(classes), selected_row_index=np.arange(len(manifest)),
               source_row=manifest["source_row"].values.astype(np.int64),
               fingerprint=np.array(fingerprint))
    with np.load(OUT / "detected_genes.npz", allow_pickle=False) as stored:
        scgpt_detected, gf_detected = stored["scgpt_detected"].copy(), stored["geneformer_detected"].copy()
    frame = manifest.copy()
    frame["scgpt_detected_vocab_genes"] = scgpt_detected
    frame["scgpt_retained_genes"] = np.minimum(scgpt_detected, 1199)
    frame["scgpt_truncated"] = scgpt_detected > 1199
    frame["geneformer_detected_vocab_genes"] = gf_detected
    frame["geneformer_token_length"] = np.minimum(gf_detected, 2048)
    frame["geneformer_truncated"] = gf_detected > 2048
    for method, proba in probabilities.items():
        frame[f"{method}_pred"] = [classes[i] for i in proba.argmax(1)]
        frame[f"{method}_conf"] = proba.max(1)
        frame[f"{method}_correct"] = frame[f"{method}_pred"] == frame["broad_label"]
        for idx, label in enumerate(classes):
            safe = label.lower().replace(" ", "_").replace("+", "plus")
            frame[f"{method}_prob_{safe}"] = proba[:, idx]
    frame.to_csv(OUT / "predictions_full_probabilities.csv.gz", index=False, compression="gzip")

    # CB015 headline read only now, after CB018 metrics are saved.
    metrics015 = json.loads((CB015 / "metrics.json").read_text())
    delta = {}
    for method in ("scgpt", "geneformer", "logistic"):
        delta[method] = {key: metrics["methods"][method][key] - metrics015["methods"][method][key]
                         for key in ("accuracy", "balanced_accuracy", "macro_f1")}
    write_json(OUT / "cb015_delta.json", {
        "status": "post hoc descriptive comparison only, not confirmatory",
        "cb018_minus_cb015": delta,
        "cb015_selected_cells": metrics015.get("selected_cells"),
        "cb018_selected_cells": int(len(manifest)),
    })

    def line(method):
        m = metrics["methods"][method]
        return (f"accuracy {m['accuracy']:.4f}, balanced accuracy {m['balanced_accuracy']:.4f}, "
                f"macro F1 {m['macro_f1']:.4f}, log loss {m['log_loss']:.4f}, Brier {m['brier']:.4f}, "
                f"ECE {m['ece']:.4f}, error AUROC {m['error_detection_auroc_confidence']:.4f}")
    paired = metrics["paired"]
    b_counts = data_manifest["b_selected_author_label_counts"]
    report = f"""# CB018 CB015 corrected B-map sensitivity

## Status
Post hoc exploratory sensitivity. Not confirmatory and not a replication.
Preregistered before CB018 selection or performance inspection at
docs/preregistrations/cb018_cb015_corrected_b_sensitivity.md, SHA256
{sha256(PREREG)}. CB015 artifacts were preserved read-only.

## Design
Same 20 CB015 donors, same 8 classes, same eligibility. Complete B map
adds memory_B_IGHMhi and memory_B_IGHMlo to B cells, the two author
labels CB015 omitted. Non-B cells are exactly the CB015 selected non-B
cells, holding them fixed to isolate the B-map correction. B cells are a
deterministic cap-20-per-donor draw from the complete B pool with the
unchanged sample_cells function, seed 20261221. Selected cells
{len(manifest)}, retained from CB015 {data_manifest['retained_from_cb015']},
new B cells {data_manifest['new_b_cells']}. B author-label counts in the
selected B stratum: {json.dumps(b_counts, sort_keys=True)}. Identical
cells and leave-one-donor-out folds for scGPT, Geneformer, and logistic.
Full probabilities saved. Retained embeddings were reused only where
cell identity and scGPT preprocessing row index are identical to CB015;
new B cells received fresh checkpointed CPU inference for both models.

## Results
scGPT {line('scgpt')}.

Geneformer {line('geneformer')}.

Logistic {line('logistic')}.

Paired scGPT minus logistic accuracy difference
{paired['scgpt_minus_logistic']['accuracy_diff_first_minus_second']:+.4f}
with donor bootstrap 95 percent interval
{paired['scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to
{paired['scgpt_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f}.
Decision {paired['scgpt_minus_logistic']['decision']}.

Paired Geneformer minus logistic accuracy difference
{paired['geneformer_minus_logistic']['accuracy_diff_first_minus_second']:+.4f}
with donor bootstrap 95 percent interval
{paired['geneformer_minus_logistic']['donor_bootstrap_95ci_diff'][0]:+.4f} to
{paired['geneformer_minus_logistic']['donor_bootstrap_95ci_diff'][1]:+.4f}.
Decision {paired['geneformer_minus_logistic']['decision']}.

Descriptive change versus CB015 headline, CB018 minus CB015: scGPT
accuracy {delta['scgpt']['accuracy']:+.4f}, balanced accuracy
{delta['scgpt']['balanced_accuracy']:+.4f}, macro F1
{delta['scgpt']['macro_f1']:+.4f}; Geneformer accuracy
{delta['geneformer']['accuracy']:+.4f}, balanced accuracy
{delta['geneformer']['balanced_accuracy']:+.4f}, macro F1
{delta['geneformer']['macro_f1']:+.4f}; logistic accuracy
{delta['logistic']['accuracy']:+.4f}, balanced accuracy
{delta['logistic']['balanced_accuracy']:+.4f}, macro F1
{delta['logistic']['macro_f1']:+.4f}. Per B author-label recall is in
metrics.json under b_author_label_recall.

## Interpretation and limitations
This sensitivity isolates the B-map correction only under a hold-fixed
non-B design with a fresh B draw, so B resampling noise remains and no
confirmatory or universal generalization claim follows. It is not a full
redraw replication of CB015, whose single-generator sampler would shift
every stratum when the B pool grows. Author annotations remain label
provenance, country and batch confounding remain, one checkpoint per
model with frozen embeddings and linear heads was tested, and official
preprocessing equivalence is not claimed. Full-cohort extraction remains
NO GO and claims remain bounded to this protocol.
"""
    atomic_write(OUT / "analysis_report.md", report.encode())
    atomic_write(OUT / "limitations.md", (
        "# CB018 limitations\n\nPost hoc exploratory sensitivity, not confirmatory. "
        "Non-B cells held fixed from CB015 and B cells freshly drawn at cap 20 per donor "
        "from the complete B pool, so this is not a full redraw replication and B "
        "resampling noise remains. Retained embeddings reused only under identical cell "
        "identity and preprocessing row index. Author label provenance, confounding, "
        "frozen embeddings, linear heads, and preprocessing non-equivalence limit claims.\n").encode())
    write_json(OUT / "experiment_metadata.json", {
        "experiment_id": "CB-018",
        "title": "CB015 corrected B-map post hoc sensitivity",
        "status": "post hoc exploratory sensitivity, not confirmatory",
        "preregistration_sha256": sha256(PREREG),
        "selected_cells": int(len(manifest)),
        "donors": 20,
        "classes": classes,
        "full_cohort_extraction": "NO_GO",
        "scope": "bounded pilot",
    })
    env = {"python": sys.version, "platform": platform.platform(), "cpu_count": os.cpu_count(),
           "peak_rss_gib": rss_gib()}
    try:
        env["pip_freeze"] = subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True).splitlines()
    except Exception as exc:
        env["pip_freeze_error"] = str(exc)
    write_json(OUT / "environment.json", env)
    atomic_write(OUT / "environment.txt", (json.dumps(env, indent=2) + "\n").encode())
    say("evaluate complete")
    print(json.dumps({m: {k: metrics["methods"][m][k] for k in
                           ("accuracy", "balanced_accuracy", "macro_f1", "log_loss")}
                      for m in metrics["methods"]}, indent=2))
    print(json.dumps({"cb018_minus_cb015": delta}, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=("prepare", "embed", "evaluate"), required=True)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "run.log").exists():
        LOG.extend((OUT / "run.log").read_text().splitlines())
    {"prepare": prepare, "embed": embed, "evaluate": evaluate}[args.stage]()


if __name__ == "__main__":
    main()
