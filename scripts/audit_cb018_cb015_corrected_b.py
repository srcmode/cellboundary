#!/usr/bin/env python3
"""Independent audit recompute for CB018 post hoc sensitivity.

Recomputes headline metrics from saved full probabilities with plain numpy,
re-derives the complete B pool and B selection from asset metadata, verifies
reuse identity, and re-embeds a deterministic retained sample for each model
to bound batch-composition differences against reused embeddings.
"""
from __future__ import annotations

import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from cellboundary.aida import sample_cells
from cellboundary.data import sha256
from cellboundary.embedding import embed_sequences, load_model as load_geneformer
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells
from cellboundary.scgpt import collapse_to_vocab, embed_collapsed_counts, load_scgpt
import prepare_cb015_aida as cb015_prepare
from run_cb018_cb015_corrected_b import (
    B_ADDITIONS, CB015, DATA015, OUT, PREREG, cb015_hashes, complete_config,
    load_cb018, write_json, atomic_write,
)


def recompute(y, proba, n_classes):
    pred = proba.argmax(1)
    accuracy = float((pred == y).mean())
    recalls = []
    f1s = []
    for c in range(n_classes):
        tp = int(np.sum((pred == c) & (y == c)))
        fn = int(np.sum((pred != c) & (y == c)))
        fp = int(np.sum((pred == c) & (y != c)))
        recalls.append(tp / (tp + fn) if tp + fn else 0.0)
        f1s.append(2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0)
    clipped = np.clip(proba, 1e-15, 1.0)
    log_loss = float(-np.log(clipped[np.arange(len(y)), y]).mean())
    onehot = np.zeros_like(proba)
    onehot[np.arange(len(y)), y] = 1.0
    brier = float(np.mean(np.sum((proba - onehot) ** 2, axis=1)))
    return {"accuracy": accuracy, "balanced_accuracy": float(np.mean(recalls)),
            "macro_f1": float(np.mean(f1s)), "log_loss": log_loss, "brier": brier,
            "per_class_recall": recalls}


def main():
    started = time.time()
    checks = {}
    manifest, data_manifest, counts, gene_names, gene_ids = load_cb018()
    classes = data_manifest["classes"]
    metrics = json.loads((OUT / "metrics.json").read_text())
    feasibility = json.loads((OUT / "feasibility.json").read_text())

    checks["preregistration_hash_matches"] = sha256(PREREG) == data_manifest["preregistration_sha256"]
    checks["cb015_hashes_unchanged"] = cb015_hashes() == feasibility["cb015_hashes_before"]
    checks["donor_count_20"] = manifest["donor_id"].nunique() == 20
    caps = manifest.groupby(["donor_id", "broad_label"]).size()
    checks["cap20_all_donor_labels"] = bool(int(caps.max()) <= 20)
    checks["b_cap20_every_donor"] = bool(
        (manifest[manifest["broad_label"].eq("B cells")].groupby("donor_id").size() == 20).all()
        and manifest[manifest["broad_label"].eq("B cells")]["donor_id"].nunique() == 20)
    checks["source_rows_unique"] = not manifest["source_row"].duplicated().any()
    checks["preprocessing_indices_unique"] = not manifest["preprocessing_row_index"].duplicated().any()
    retained = manifest["retained_from_cb015"].astype(bool).values
    checks["retained_preprocessing_index_equals_cb015_index"] = bool(np.array_equal(
        manifest.loc[retained, "preprocessing_row_index"].values,
        manifest.loc[retained, "cb015_selected_row_index"].values))
    checks["new_preprocessing_indices_above_cb015_range"] = bool(
        (manifest.loc[~retained, "preprocessing_row_index"] >= 2900).all())
    checks["new_cells_all_b"] = bool((manifest.loc[~retained, "broad_label"] == "B cells").all())
    checks["non_b_cells_all_retained"] = bool(retained[manifest["broad_label"].ne("B cells").values].all())
    label_map = json.loads((OUT / "label_map.json").read_text())["author_label_map"]
    checks["complete_b_map"] = all(label_map.get(k) == "B cells" for k in B_ADDITIONS) and all(
        label_map.get(k) == "B cells" for k in
        ("naive_B", "memory_B_unknown", "atypical_B", "B_unknown"))
    checks["manifest_labels_match_map"] = bool(all(
        label_map.get(a) == b for a, b in zip(manifest["author_label"], manifest["broad_label"])))

    # Re-derive complete B pool and selection from asset metadata.
    config = complete_config()
    meta, gene_ids2, gene_names2, acquisition, _ = cb015_prepare.load_metadata(config)
    eligible, proof = cb015_prepare.eligible_frames(meta, config, classes)
    donors = data_manifest["selected_donors"]
    b_pool = eligible[eligible["donor_id"].isin(donors) & eligible["broad_label"].eq("B cells")] \
        .sort_values("source_row", kind="stable")
    b_selected, _ = sample_cells(b_pool, cap=20, seed=20261221)
    manifest_b_sources = sorted(manifest.loc[manifest["broad_label"].eq("B cells"), "source_row"].astype(int))
    checks["b_selection_reproduced_from_asset_metadata"] = manifest_b_sources == sorted(
        b_selected["source_row"].astype(int).tolist())
    checks["b_pool_includes_ighm_labels"] = bool(
        {"memory_B_IGHMhi", "memory_B_IGHMlo"} <= set(b_pool["author_label"]))
    checks["asset_hash_verified"] = acquisition["local_sha256"] == data_manifest["asset_sha256"]

    # Retained identity and count rows against CB015.
    manifest015 = pd.read_csv(CB015 / "sampling_manifest.csv.gz")
    by_source = manifest015.set_index("source_row")
    identity_ok = True
    for _, row in manifest[retained].iterrows():
        ref = by_source.loc[row["source_row"]]
        if int(ref["selected_row_index"]) != int(row["cb015_selected_row_index"]):
            identity_ok = False
        for field in ("barcode", "donor_id", "author_label", "broad_label"):
            if str(row[field]) != str(ref[field]):
                identity_ok = False
    checks["retained_identity_matches_cb015"] = identity_ok
    counts015 = sparse.load_npz(DATA015 / "selected_counts.npz").tocsr()
    retained_positions = np.where(retained)[0]
    diff = counts[retained_positions] - counts015[
        manifest.loc[retained, "cb015_selected_row_index"].values.astype(int)]
    checks["retained_count_rows_identical"] = bool(diff.nnz == 0 or np.all(diff.data == 0))

    # Embeddings: retained rows exactly equal CB015 rows; norms and finiteness.
    with np.load(OUT / "embeddings.npz", allow_pickle=False) as stored:
        scgpt_emb, gf_emb = stored["scgpt"].copy(), stored["geneformer"].copy()
    with np.load(CB015 / "embeddings.npz", allow_pickle=False) as stored:
        scgpt015, gf015 = stored["scgpt"].copy(), stored["geneformer"].copy()
    ridx = manifest.loc[retained, "cb015_selected_row_index"].values.astype(int)
    checks["retained_scgpt_embeddings_exact_cb015_rows"] = bool(
        np.array_equal(scgpt_emb[retained], scgpt015[ridx]))
    checks["retained_geneformer_embeddings_exact_cb015_rows"] = bool(
        np.array_equal(gf_emb[retained], gf015[ridx]))
    checks["embeddings_finite"] = bool(np.all(np.isfinite(scgpt_emb)) and np.all(np.isfinite(gf_emb)))
    checks["scgpt_unit_norms"] = bool(np.allclose(np.linalg.norm(scgpt_emb, axis=1), 1, atol=1e-5))

    # Probabilities and independent metric recompute.
    with np.load(OUT / "probabilities_full.npz", allow_pickle=False) as stored:
        probabilities = {m: stored[m].copy() for m in ("scgpt", "geneformer", "logistic")}
        y_idx = stored["y_idx"].copy()
    y_expected = np.array([classes.index(label) for label in manifest["broad_label"]])
    checks["y_idx_matches_manifest"] = bool(np.array_equal(y_idx, y_expected))
    recomputed = {}
    max_metric_diff = 0.0
    for method, proba in probabilities.items():
        checks[f"{method}_probabilities_shape"] = proba.shape == (len(manifest), len(classes))
        checks[f"{method}_probability_rows_sum_1"] = bool(
            np.all(np.isfinite(proba)) and np.allclose(proba.sum(1), 1, atol=1e-6))
        rec = recompute(y_idx, proba, len(classes))
        recomputed[method] = rec
        for key in ("accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier"):
            max_metric_diff = max(max_metric_diff, abs(rec[key] - metrics["methods"][method][key]))
    checks["headline_metrics_recomputed_within_1e_9"] = bool(max_metric_diff <= 1e-9)

    # Fold donor disjointness from saved fold record.
    folds = metrics["folds"]
    checks["lodo_folds_donor_disjoint"] = bool(
        len(folds) == 20 and all(donor not in rec["train_donors"] for donor, rec in folds.items())
        and all(len(rec["train_donors"]) == 19 for rec in folds.values()))

    # Checkpoint hashes recorded in model manifest exist and match.
    model_manifest = json.loads((OUT / "model_manifest.json").read_text())
    chunk_ok = True
    for model, chunks in model_manifest["checkpoint_chunks"].items():
        for chunk in chunks:
            path = OUT / "checkpoints" / f"{model}_new_{chunk['start']:04d}_{chunk['stop']:04d}.npz"
            if not path.exists() or sha256(path) != chunk["sha256"]:
                chunk_ok = False
    checks["new_cell_checkpoint_hashes_match"] = chunk_ok

    # Batch-composition re-embed sample: every 79th retained cell, 32 cells.
    retained_positions_list = retained_positions.tolist()
    sample_positions = retained_positions_list[::79][:32]
    sample_prep = manifest.iloc[sample_positions]["preprocessing_row_index"].values.astype(np.int64)
    print(f"audit re-embed sample {len(sample_positions)} retained cells", flush=True)
    import torch
    torch.set_num_threads(4)
    model, vocab, config_scgpt, _ = load_scgpt(ROOT / "data/raw/cb010")
    collapsed, symbols, _ = collapse_to_vocab(counts, gene_names, vocab)
    embeddings_sample, _, _, _ = embed_collapsed_counts(
        collapsed[sample_positions], symbols, model, vocab, config_scgpt,
        batch_size=16, max_length=1200, seed=20261220, row_indices=sample_prep)
    scgpt_max_diff = float(np.max(np.abs(embeddings_sample - scgpt_emb[sample_positions])))
    del model, collapsed
    gf_model = load_geneformer()
    token_dict, median_dict, mapping_dict = load_dictionaries(ROOT / "data/raw/cb004")
    collapsed_gf, kept, _ = collapse_columns(counts, gene_ids, token_dict, mapping_dict)
    totals = np.asarray(counts.sum(1)).ravel()
    seqs, _ = tokenize_cells(collapsed_gf[sample_positions], totals[sample_positions],
                             kept, token_dict, median_dict)
    embeddings_gf_sample, _ = embed_sequences(gf_model, seqs, batch_size=16, log=lambda m: None)
    gf_max_diff = float(np.max(np.abs(embeddings_gf_sample - gf_emb[sample_positions])))
    checks["scgpt_reembed_sample_max_abs_diff_le_1e_4"] = bool(scgpt_max_diff <= 1e-4)
    checks["geneformer_reembed_sample_max_abs_diff_le_1e_4"] = bool(gf_max_diff <= 1e-4)

    passed = all(checks.values())
    audit = {
        "experiment_id": "CB-018",
        "status": "post hoc exploratory sensitivity, not confirmatory",
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "verdict": "PASS" if passed else "FAIL_NOT_CLEAN",
        "checks": checks,
        "recomputed_metrics": recomputed,
        "max_headline_metric_abs_diff": max_metric_diff,
        "reembed_sample_cells": len(sample_positions),
        "reembed_sample_manifest_positions": [int(p) for p in sample_positions],
        "scgpt_reembed_max_abs_diff": scgpt_max_diff,
        "geneformer_reembed_max_abs_diff": gf_max_diff,
        "selected_cells": int(len(manifest)),
        "retained_from_cb015": int(retained.sum()),
        "new_b_cells": int((~retained).sum()),
        "runtime_seconds": time.time() - started,
    }
    write_json(OUT / "audit.json", audit)
    lines = ["# CB018 audit", "",
             "Post hoc exploratory sensitivity, not confirmatory.", "",
             f"Verdict {audit['verdict']}. Selected cells {len(manifest)}, "
             f"retained {int(retained.sum())}, new B cells {int((~retained).sum())}.",
             f"Independent metric recompute max abs diff {max_metric_diff:.3e}.",
             f"Retained re-embed sample {len(sample_positions)} cells, scGPT max abs diff "
             f"{scgpt_max_diff:.3e}, Geneformer max abs diff {gf_max_diff:.3e}, tolerance 1e-4.", ""]
    for name, ok in checks.items():
        lines.append(f"- {'PASS' if ok else 'FAIL'} {name}")
    atomic_write(OUT / "audit.md", ("\n".join(lines) + "\n").encode())
    print(json.dumps(audit, indent=2))
    if not passed:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
