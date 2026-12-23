#!/usr/bin/env python3
"""CB019: corrected rerun of CB-007 marker deletion.

Preregistration: docs/preregistrations/cb019_cb007_corrected_marker_deletion.md
Historical CB-007 artifacts and historical embedding caches are read only.
Corrected token sequences are hashed; a historical cache is reused only on
exact cache key equality, otherwise fresh Geneformer inference is run and
checkpointed inside the CB019 experiment folder.
"""
import hashlib
import importlib.util
import json
import os
import platform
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
from cellboundary.embedding import (  # noqa: E402
    embed_sequences, embedding_cache_key, load_embeddingsedding_cache, load_model,
    save_embeddingsedding_cache)
from cellboundary.geneformer import collapse_columns, load_dictionaries, tokenize_cells  # noqa: E402
from cellboundary.metrics import classification_metrics  # noqa: E402
from cellboundary.pilot import load_pilot  # noqa: E402

OUT = ROOT / "experiments/CB-019-cb007-corrected-marker-deletion"
HIST = ROOT / "experiments/CB-007"
PREREG = ROOT / "docs/preregistrations/cb019_cb007_corrected_marker_deletion.md"
VARIANTS = ["delete_t_cell", "delete_b_cell", "delete_monocyte", "delete_nk",
            "delete_megakaryocyte", "delete_all_markers", "delete_random_matched"]


def _load_fixed():
    spec = importlib.util.spec_from_file_location(
        "run_cb007_fixed", ROOT / "scripts/run_cb007.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cb007 = _load_fixed()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str, allow_nan=False) + "\n")


def diff(corrected, historical):
    return {"corrected": float(corrected), "historical": float(historical),
            "difference_corrected_minus_historical": float(corrected - historical),
            "abs_difference": float(abs(corrected - historical))}


def environment_text():
    import sklearn
    lines = [f"python={sys.version.split()[0]}", f"platform={platform.platform()}",
             f"cpu_count={os.cpu_count()}", f"numpy={np.__version__}",
             f"pandas={pd.__version__}", f"scikit_learn={sklearn.__version__}"]
    try:
        import torch
        import transformers
        lines += [f"torch={torch.__version__}",
                  f"transformers={transformers.__version__}"]
    except Exception as exc:  # recorded, not hidden
        lines.append(f"torch_import_error={exc}")
    return "\n".join(lines) + "\n"


def write_sha256sums(out):
    lines = []
    for p in sorted(out.rglob("*")):
        if p.is_file() and p.name != "sha256sums.txt":
            lines.append(f"{sha256(p)}  {p.relative_to(out)}")
    (out / "sha256sums.txt").write_text("\n".join(lines) + "\n")
    return lines


def verify_sha256sums(out):
    bad = []
    for line in (out / "sha256sums.txt").read_text().splitlines():
        digest, rel = line.split("  ", 1)
        if sha256(out / rel) != digest:
            bad.append(rel)
    return bad


def historical_first_column_tokens(markers, gene_ids, gene_names, token, mapping):
    """Reconstruct the flawed historical token sets for disclosure only."""
    name_to_id = {}
    for gid, name in zip(gene_ids, gene_names):
        name_to_id.setdefault(name, gid)
    out = {}
    for group, symbols in markers.items():
        toks = set()
        for s in symbols:
            gid = name_to_id.get(s)
            mapped = mapping.get(gid, gid) if gid else None
            if mapped in token:
                toks.add(int(token[mapped]))
        out[group] = toks
    return out


def main():
    started = datetime.now(timezone.utc).isoformat()
    t0 = time.time()
    log = []

    def say(s):
        print(s, flush=True)
        log.append(str(s))

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "checkpoints").mkdir(exist_ok=True)
    say(f"CB019 started {started}")
    say(f"preregistration sha256 {sha256(PREREG)}")

    hist_metrics = json.loads((HIST / "metrics.json").read_text())
    hist_hashes_before = {name: sha256(HIST / name) for name in
                          ["metrics.json", "analysis_report.md",
                           "experiment_metadata.json", "dataset_manifest.json",
                           "model_manifest.json", "run.log"]}
    artifact_pathaths = {v: ROOT / f"data/raw/cb004/embeddings_cb007_{v}.npz" for v in VARIANTS}
    cache_hashes_before = {v: sha256(p) for v, p in artifact_pathaths.items()}

    d = load_pilot("kang")
    keep = []
    for donor in sorted(set(d["donors"])):
        for lab in sorted(set(d["y"])):
            idx = np.where((d["donors"] == donor) & (d["y"] == lab))[0][:20]
            keep.extend(idx.tolist())
    keep = np.sort(np.array(keep))
    X, y, donors, emb0 = d["X"][keep], d["y"][keep], d["donors"][keep], d["emb"][keep]
    say(f"subset n={len(keep)} from CB-004 Kang pilot n={len(d['y'])}")

    token, median, mapping = load_dictionaries(ROOT / "data/raw/cb004")
    marker_tokens, marker_found = cb007.marker_token_map(
        cb007.MARKERS, d["gene_ids"], d["gene_names"], token, mapping)
    hist_tokens = historical_first_column_tokens(
        cb007.MARKERS, d["gene_ids"], d["gene_names"], token, mapping)
    all_marker_tokens = set().union(*marker_tokens.values())
    hist_all = set().union(*hist_tokens.values())

    # Per symbol audit: every gene column carrying the symbol.
    marker_audit = {}
    for group, symbols in cb007.MARKERS.items():
        marker_audit[group] = {}
        for symbol in symbols:
            cols = []
            for gi, (gid, name) in enumerate(zip(d["gene_ids"], d["gene_names"])):
                if name == symbol:
                    mapped = mapping.get(gid, gid)
                    cols.append({"gene_index": int(gi), "gene_id": str(gid),
                                 "mapped_id": str(mapped),
                                 "token": int(token[mapped]) if mapped in token else None})
            toks = sorted({c["token"] for c in cols if c["token"] is not None})
            marker_audit[group][symbol] = {
                "gene_columns": cols, "n_gene_columns": len(cols),
                "tokens": toks, "n_tokens": len(toks),
                "found": symbol in marker_found[group]}
        omitted = sorted(marker_tokens[group] - hist_tokens[group])
        say(f"{group} markers found {marker_found[group]} corrected tokens "
            f"{len(marker_tokens[group])} historical tokens {len(hist_tokens[group])} "
            f"omitted tokens restored {omitted}")
    say(f"all marker tokens corrected {len(all_marker_tokens)} "
        f"historical {len(hist_all)} omitted restored "
        f"{sorted(all_marker_tokens - hist_all)}")

    classes = np.array(sorted(set(d["y"])))
    y_idx = np.searchsorted(classes, y)
    scaler = StandardScaler().fit(d["emb"])
    clf = LogisticRegression(C=1.0, max_iter=1000).fit(
        scaler.transform(d["emb"]), np.searchsorted(classes, d["y"]))

    def predict(emb):
        # Float64 with explicit renormalisation: float32 head probabilities
        # sum to 1 only to about 2e-7, which would fail the preregistered
        # 1e-9 audit row sum check on saved probabilities.
        p = np.zeros((len(emb), len(classes)), dtype=np.float64)
        p[:, clf.classes_] = clf.predict_proba(scaler.transform(emb))
        return p / p.sum(1, keepdims=True)

    Xc, kept_genes, collapse_stats = collapse_columns(X, d["gene_ids"], token, mapping)
    totals = np.asarray(X.sum(1)).ravel()
    seqs, tok_stats = tokenize_cells(Xc, totals, kept_genes, token, median)
    orig_lengths = np.array([len(s) for s in seqs])
    orig_marker_counts = np.array(
        [sum(1 for x in s if x in all_marker_tokens) for s in seqs])

    rng = np.random.default_rng(cb007.CFG["seed"])
    transforms = {}
    for group in cb007.MARKERS:
        toks = marker_tokens[group]
        transforms[f"delete_{group}"] = (lambda toks: lambda s: cb007.delete_tokens(s, toks))(toks)
    transforms["delete_all_markers"] = lambda s: cb007.delete_tokens(s, all_marker_tokens)
    transforms["delete_random_matched"] = lambda s: cb007.random_matched_delete(
        s, all_marker_tokens, rng)

    model = None
    embeddings = {"baseline": np.asarray(emb0, dtype=np.float32)}
    probabilities = {"baseline": predict(emb0)}
    variant_seqs, deletion_counts, variant_source = {}, {}, {}
    results = {"n_subset": int(len(keep)), "marker_found": marker_found,
               "marker_token_counts": {g: len(marker_tokens[g]) for g in cb007.MARKERS},
               "historical_marker_token_counts": {g: len(hist_tokens[g]) for g in cb007.MARKERS},
               "omitted_tokens_restored": {
                   g: sorted(int(t) for t in marker_tokens[g] - hist_tokens[g])
                   for g in cb007.MARKERS},
               "all_marker_token_count": len(all_marker_tokens),
               "historical_all_marker_token_count": len(hist_all),
               "baseline": classification_metrics(y_idx, probabilities["baseline"]),
               "variants": {}}
    centroids = {lab: d["emb"][d["y"] == lab].mean(0) for lab in classes}

    for name in VARIANTS:
        transformed = transforms[name](seqs)
        variant_seqs[name] = transformed
        lengths = np.array([len(s) for s in transformed])
        deleted = orig_lengths - lengths
        deletion_counts[name] = deleted
        if name == "delete_random_matched":
            retained = np.array([sum(1 for x in s if x in all_marker_tokens)
                                 for s in transformed])
            assert np.array_equal(retained, orig_marker_counts), \
                "random variant must retain every marker token"
            assert np.array_equal(deleted, orig_marker_counts), \
                "random deletion count must match all marker count per cell"
            marker_remaining = int(retained.sum())
        else:
            group = name.replace("delete_", "")
            toks = all_marker_tokens if name == "delete_all_markers" else marker_tokens[group]
            marker_remaining = int(sum(sum(1 for x in s if x in toks)
                                       for s in transformed))
            assert marker_remaining == 0, f"{name} leaves marker tokens behind"
        key = embedding_cache_key(transformed, kept_genes, X.shape, name)
        emb = load_embeddingsedding_cache(artifact_pathaths[name], key, len(keep))
        if emb is not None:
            source = "reused_historical_cache_exact_sequence_key_match"
            say(f"{name}: historical cache exact key match, embeddings reused read only")
        else:
            checkpoint = OUT / "checkpoints" / f"embeddings_{name}.npz"
            emb = load_embeddingsedding_cache(checkpoint, key, len(keep)) \
                if checkpoint.exists() else None
            if emb is not None:
                source = "reused_cb019_checkpoint_exact_sequence_key_match"
                say(f"{name}: CB019 checkpoint exact key match, embeddings reused")
            else:
                if model is None:
                    model = load_model()
                say(f"{name}: cache miss under corrected sequences, fresh Geneformer inference")
                emb, secs = embed_sequences(model, transformed, batch_size=16, log=say)
                save_embeddingsedding_cache(checkpoint, emb, key, len(keep))
                source = "fresh_geneformer_inference"
                say(f"{name}: fresh inference {secs:.1f}s checkpointed in CB019 folder")
        variant_source[name] = {
            "source": source, "cache_key": key,
            "historical_artifact_pathath": str(artifact_pathaths[name].relative_to(ROOT)),
            "historical_cache_sha256": cache_hashes_before[name],
            "marker_tokens_remaining_total": marker_remaining,
            "deletion_count_total": int(deleted.sum()),
            "deletion_count_mean_per_cell": float(deleted.mean()),
            "deletion_count_min": int(deleted.min()),
            "deletion_count_max": int(deleted.max())}
        embeddings[name] = np.asarray(emb, dtype=np.float32)
        proba = predict(emb)
        probabilities[name] = proba
        disp = np.linalg.norm(emb.astype(np.float64) - emb0.astype(np.float64), axis=1)
        row = {"metrics": classification_metrics(y_idx, proba),
               "mean_displacement": float(disp.mean()), "per_label": {}}
        for lab in classes:
            m = y == lab
            away = (np.linalg.norm(emb[m].astype(np.float64) - centroids[lab], axis=1) -
                    np.linalg.norm(emb0[m].astype(np.float64) - centroids[lab], axis=1))
            row["per_label"][lab] = {
                "n": int(m.sum()),
                "recall": float((classes[proba.argmax(1)][m] == lab).mean()),
                "baseline_recall": float(
                    (classes[probabilities["baseline"].argmax(1)][m] == lab).mean()),
                "mean_displacement": float(disp[m].mean()),
                "mean_moved_away_from_own_centroid": float(away.mean())}
        results["variants"][name] = row
        say(f"{name}: acc {row['metrics']['accuracy']:.4f} "
            f"(base {results['baseline']['accuracy']:.4f}, historical "
            f"{hist_metrics['variants'][name]['metrics']['accuracy']:.4f}) "
            f"disp {row['mean_displacement']:.3f} source {source}")

    contrasts = {}
    for group, targets in cb007.TARGET_LABELS.items():
        contrasts[group] = cb007.specificity_contrast(
            results["variants"][f"delete_{group}"]["per_label"], classes, targets)
    results["specificity_contrasts"] = contrasts
    results["variant_source"] = variant_source

    comparison = {
        "historical_experiment": "CB-007",
        "historical_metrics_sha256": hist_hashes_before["metrics.json"],
        "baseline_accuracy": diff(results["baseline"]["accuracy"],
                                  hist_metrics["baseline"]["accuracy"]),
        "marker_found_identical": marker_found == hist_metrics["marker_found"],
        "variants": {name: {
            "accuracy": diff(results["variants"][name]["metrics"]["accuracy"],
                             hist_metrics["variants"][name]["metrics"]["accuracy"]),
            "mean_displacement": diff(
                results["variants"][name]["mean_displacement"],
                hist_metrics["variants"][name]["mean_displacement"]),
            "embedding_source": variant_source[name]["source"]}
            for name in VARIANTS},
        "specificity_contrasts": {g: {
            k: diff(contrasts[g][k], hist_metrics["specificity_contrasts"][g][k])
            for k in contrasts[g]} for g in contrasts},
        "disclosed_changes": [
            "Marker token map now deletes the token of every gene column "
            "carrying a marker symbol; historical setdefault map kept only "
            "the first column per symbol and omitted duplicate symbol tokens.",
            "Random matched deletion now selects positions; historical code "
            "sampled token values and deleted by value, so the same seed "
            "selects different random positions even at equal counts. The "
            "corrected random count and non marker pool also follow the "
            "corrected all marker token set.",
            "Fixed code raises instead of silently returning an undeleted "
            "sequence when exact matched random deletion is impossible.",
            "Full probabilities, embeddings, cell manifest, marker audit, "
            "deletion counts, audit recomputation, and hashes are saved; "
            "historical CB-007 saved none of the probability matrices."]}

    # Core artifacts.
    write_json(OUT / "metrics.json", results)
    write_json(OUT / "historical_comparison.json", comparison)
    write_json(OUT / "marker_token_audit.json", {
        "marker_audit": marker_audit,
        "corrected_tokens_by_group": {g: sorted(int(t) for t in marker_tokens[g])
                                      for g in cb007.MARKERS},
        "historical_tokens_by_group": {g: sorted(int(t) for t in hist_tokens[g])
                                       for g in cb007.MARKERS},
        "omitted_tokens_restored_by_group": results["omitted_tokens_restored"]})
    cell_df = pd.DataFrame({"subset_row": np.arange(len(keep)),
                            "pilot_index": keep, "donor": donors, "label": y})
    cell_df.to_csv(OUT / "cell_manifest.csv.gz", index=False, compression="gzip")
    np.savez_compressed(
        OUT / "probabilities_full.npz",
        **{f"proba_{k}": v for k, v in probabilities.items()},
        **{f"deletion_counts_{k}": v for k, v in deletion_counts.items()},
        classes=np.array(classes, dtype=str), labels=np.array(y, dtype=str),
        donors=np.array(donors, dtype=str), pilot_indices=keep,
        sequence_lengths_original=orig_lengths,
        original_marker_token_counts=orig_marker_counts,
        variant_names=np.array(VARIANTS))
    np.savez_compressed(
        OUT / "embeddings.npz",
        **{f"embeddings_{k}": v for k, v in embeddings.items()},
        classes=np.array(classes, dtype=str), labels=np.array(y, dtype=str),
        donors=np.array(donors, dtype=str), pilot_indices=keep,
        variant_names=np.array(VARIANTS))
    pred_rows = []
    for name in ["baseline"] + VARIANTS:
        p = probabilities[name]
        frame = pd.DataFrame({
            "subset_row": np.arange(len(keep)), "pilot_index": keep,
            "donor": donors, "label": y, "variant": name,
            "predicted_label": classes[p.argmax(1)]})
        for ci, c in enumerate(classes):
            frame[f"prob_{c}"] = p[:, ci]
        pred_rows.append(frame)
    pd.concat(pred_rows, ignore_index=True).to_csv(
        OUT / "predictions_full_probabilities.csv.gz", index=False, compression="gzip")

    input_hashes = {
        "preregistration_sha256": sha256(PREREG),
        "script_sha256": sha256(Path(__file__)),
        "fixed_cb007_script_sha256": sha256(ROOT / "scripts/run_cb007.py"),
        "embeddings_pilot_sha256": sha256(ROOT / "experiments/CB-004/embeddings_pilot.npz"),
        "historical_hashes": hist_hashes_before,
        "historical_cache_hashes": cache_hashes_before}
    write_json(OUT / "dataset_manifest.json", {
        "cells": "Deterministic 20 per donor label subset of CB-004 Kang pilot "
                 "real cells, identical selection to historical CB-007",
        "n_subset": int(len(keep)), "n_pilot": int(len(d["y"])),
        "donors": sorted(set(donors.tolist())),
        "classes": classes.tolist(),
        "counts_by_donor_label": {
            f"{donor}|{lab}": int(((donors == donor) & (y == lab)).sum())
            for donor in sorted(set(donors.tolist())) for lab in classes},
        "intervention": "Corrected marker tokens removed from rank value "
                        "sequence; counts and labels untouched; random "
                        "matched count deletion control",
        "collapse_stats": collapse_stats, "tokenization_stats": tok_stats,
        "pilot_manifest": d["manifest"], **input_hashes})
    model_dir = ROOT / "data/raw/cb004"
    write_json(OUT / "model_manifest.json", {
        "model": "Geneformer V1-10M frozen CB-004 revision",
        "weights_sha256": sha256(model_dir / "Geneformer-V1-10M_model.safetensors"),
        "config_sha256": sha256(model_dir / "Geneformer-V1-10M_config.json"),
        "dictionary_sha256": {
            p.name: sha256(p) for p in sorted(model_dir.glob(
                "geneformer_gene_dictionaries_30m_*.pkl"))},
        "batch_size": 16, "pooling": "mean non pad",
        "head": "StandardScaler plus logistic regression C 1.0 max_iter 1000 "
                "trained on full CB-004 Kang pilot embeddings; subset "
                "baseline is in sample for the head",
        "variant_source": variant_source, **input_hashes})

    # Provisional sums so the audit can verify core artifact hashes; final
    # sums are regenerated after audit, report, and log are written.
    write_sha256sums(OUT)

    # Audit recomputation from saved artifacts reloaded from disk.
    checks = {}

    def check(name, ok, detail):
        checks[name] = {"pass": bool(ok), "detail": detail}
        say(f"audit {name}: {'PASS' if ok else 'FAIL'} {detail}")

    saved_metrics = json.loads((OUT / "metrics.json").read_text())
    with np.load(OUT / "probabilities_full.npz") as z:
        proba_saved = {k: z[f"proba_{k}"] for k in ["baseline"] + VARIANTS}
        labels_saved = z["labels"]
        deletion_saved = {k: z[f"deletion_counts_{k}"] for k in VARIANTS}
    with np.load(OUT / "embeddings.npz") as z:
        embeddings_saved = {k: z[f"embeddings_{k}"] for k in ["baseline"] + VARIANTS}
    cells_saved = pd.read_csv(OUT / "cell_manifest.csv.gz")
    check("cell_manifest", len(cells_saved) == len(keep)
          and (cells_saved["label"].astype(str).values == np.array(y, dtype=str)).all()
          and (cells_saved["donor"].astype(str).values == np.array(donors, dtype=str)).all()
          and (cells_saved["pilot_index"].values == keep).all(),
          f"rows {len(cells_saved)}")
    max_prob_err = 0.0
    for name, p in proba_saved.items():
        max_prob_err = max(max_prob_err, float(np.abs(p.sum(1) - 1).max()))
        assert p.shape == (len(keep), len(classes)) and np.isfinite(p).all()
    check("probability_rows", max_prob_err < 1e-9,
          f"max row sum error {max_prob_err:.3e}")
    max_acc_err = 0.0
    for name in ["baseline"] + VARIANTS:
        acc = float((proba_saved[name].argmax(1) == y_idx).mean())
        ref = saved_metrics["baseline"]["accuracy"] if name == "baseline" \
            else saved_metrics["variants"][name]["metrics"]["accuracy"]
        max_acc_err = max(max_acc_err, abs(acc - ref))
    check("accuracy_recompute", max_acc_err < 1e-9, f"max error {max_acc_err:.3e}")
    max_disp_err = 0.0
    for name in VARIANTS:
        disp = float(np.linalg.norm(
            embeddings_saved[name].astype(np.float64)
            - embeddings_saved["baseline"].astype(np.float64), axis=1).mean())
        max_disp_err = max(max_disp_err, abs(
            disp - saved_metrics["variants"][name]["mean_displacement"]))
    check("displacement_recompute", max_disp_err < 1e-9,
          f"max error {max_disp_err:.3e}")
    max_spec_err = 0.0
    for group, targets in cb007.TARGET_LABELS.items():
        per_label = {}
        for lab in classes:
            m = labels_saved == lab
            per_label[lab] = {
                "baseline_recall": float(
                    (classes[proba_saved["baseline"].argmax(1)][m] == lab).mean()),
                "recall": float(
                    (classes[proba_saved[f"delete_{group}"].argmax(1)][m] == lab).mean())}
        recomputed = cb007.specificity_contrast(per_label, classes, targets)
        for k in recomputed:
            max_spec_err = max(max_spec_err, abs(
                recomputed[k] - saved_metrics["specificity_contrasts"][group][k]))
    check("specificity_recompute", max_spec_err < 1e-9,
          f"max error {max_spec_err:.3e}")
    check("deletion_counts",
          all(np.array_equal(deletion_saved[v], deletion_counts[v]) for v in VARIANTS)
          and np.array_equal(deletion_saved["delete_random_matched"],
                             orig_marker_counts),
          "saved counts match execution; random count equals corrected "
          "all marker count per cell")
    check("marker_tokens_removed",
          all(variant_source[v]["marker_tokens_remaining_total"] == 0
              for v in VARIANTS if v != "delete_random_matched"),
          "zero corrected marker tokens remain in every marker variant")
    reused = [v for v in VARIANTS
              if variant_source[v]["source"].startswith("reused_historical")]
    check("reused_variants_reproduce_historical",
          all(comparison["variants"][v]["accuracy"]["abs_difference"] <= 1e-9
              and comparison["variants"][v]["mean_displacement"]["abs_difference"] <= 1e-9
              for v in reused),
          f"reused variants {reused}")
    spot = {"performed": False}
    if reused:
        name = reused[0]
        rows = np.arange(0, len(keep), 38)[:32]
        if model is None:
            model = load_model()
        embeddings_spot, _ = embed_sequences(
            model, [variant_seqs[name][i] for i in rows], batch_size=16, log=say)
        max_diff = float(np.abs(
            embeddings_spot.astype(np.float64)
            - embeddings_saved[name][rows].astype(np.float64)).max())
        spot = {"performed": True, "variant": name, "n_cells": int(len(rows)),
                "rows": rows.tolist(), "max_abs_difference": max_diff,
                "tolerance": 1e-4}
        check("reuse_spot_check", max_diff <= 1e-4,
              f"{name} 32 cells max abs diff {max_diff:.3e}")
    hist_hashes_after = {name: sha256(HIST / name) for name in hist_hashes_before}
    cache_hashes_after = {v: sha256(p) for v, p in artifact_pathaths.items()}
    check("historical_preserved",
          hist_hashes_after == hist_hashes_before
          and cache_hashes_after == cache_hashes_before,
          "CB-007 artifacts and historical caches byte identical")
    bad_sums = verify_sha256sums(OUT)
    check("sha256sums_provisional", not bad_sums, f"mismatches {bad_sums}")

    verdict = "PASS" if all(c["pass"] for c in checks.values()) else "FAIL"
    audit = {"experiment_id": "CB-019", "verdict": verdict, "checks": checks,
             "reuse_spot_check": spot,
             "note": "Final sha256sums.txt is regenerated after audit, report, "
                     "and execution log are written and verified by the "
                     "script after writing; result is printed to stdout."}
    write_json(OUT / "audit.json", audit)
    (OUT / "audit.md").write_text(
        "# CB019 audit\n\nVerdict: " + verdict + "\n\n"
        + "\n".join(f"- {k}: {'PASS' if v['pass'] else 'FAIL'} {v['detail']}"
                    for k, v in checks.items()) + "\n")

    lines = "\n".join(
        f"- {g}: corrected specificity {contrasts[g]['specificity']:+.4f} "
        f"(historical {hist_metrics['specificity_contrasts'][g]['specificity']:+.4f}, "
        f"difference {contrasts[g]['specificity'] - hist_metrics['specificity_contrasts'][g]['specificity']:+.4f}); "
        f"target recall drop {contrasts[g]['target_recall_drop']:+.4f}, "
        f"non target {contrasts[g]['nontarget_recall_drop']:+.4f}"
        for g in contrasts)
    variant_lines = "\n".join(
        f"- {v}: corrected acc {results['variants'][v]['metrics']['accuracy']:.4f} "
        f"(historical {hist_metrics['variants'][v]['metrics']['accuracy']:.4f}, "
        f"difference {comparison['variants'][v]['accuracy']['difference_corrected_minus_historical']:+.4f}), "
        f"mean displacement {results['variants'][v]['mean_displacement']:.4f} "
        f"(historical {hist_metrics['variants'][v]['mean_displacement']:.4f}), "
        f"source {variant_source[v]['source']}"
        for v in VARIANTS)
    report = f"""# CB019 analysis report: corrected CB007 marker deletion rerun

## Status
Corrected rerun under preregistration docs/preregistrations/cb019_cb007_corrected_marker_deletion.md (SHA256 {sha256(PREREG)}), registered before execution at commit 8d20cd1. Historical CB-007 artifacts are preserved unchanged with their flaw disclosed. Audit verdict {verdict}. No commit was made.

## Flaw and correction
Historical CB-007 kept only the first gene column per marker symbol, omitting duplicate symbol marker tokens. Corrected token counts by group are {results['marker_token_counts']} against historical {results['historical_marker_token_counts']}; omitted tokens restored by group are {results['omitted_tokens_restored']}; all marker tokens {len(all_marker_tokens)} corrected against {len(hist_all)} historical. Per symbol gene columns, Ensembl IDs, and tokens are in marker_token_audit.json. The random control also changes because its matched count and non marker pool follow the corrected all marker set, and because fixed code samples deletion positions where historical code sampled token values and deleted by value at the same seed. Both changes are disclosed in historical_comparison.json and confound any pure correction attribution for the random control.

## Method
Identical real Kang pilot subset (n={len(keep)}, 20 per donor label), identical markers, targets, seed, Geneformer weights, tokenization, batch size 16, and logistic head trained on the full CB-004 pilot. Baseline subset accuracy {results['baseline']['accuracy']:.4f} is in sample for the head, so only paired within cell deletion contrasts are interpreted. A historical embedding cache was reused read only where its cache key exactly matched the corrected token sequences, proving those sequences unchanged; every changed variant received fresh real Geneformer inference checkpointed in this folder. Variant sources are listed below and in model_manifest.json. A CB019 checkpoint source means fresh inference from the first execution attempt, which failed during audit reload on an object array serialization bug after all variant inference completed, and a second resumed attempt that failed audit precision checks at float32 row sum and displacement rounding; the final resumed run reused those checkpoints by exact cache key, renormalised head probabilities in float64, and computed displacement in float64 from the saved float32 embeddings. See first_run_failure.log.

## Results
{variant_lines}

Specificity contrasts (target minus non target recall drop):
{lines}

Full probabilities for baseline and every variant are in probabilities_full.npz and predictions_full_probabilities.csv.gz. Embeddings, deletion counts, cell manifest, manifests, audit recomputation, and hashes are in this folder.

## Interpretation
Read the corrected specificity signs and the all marker against random matched gap directly from the table above. Positive specificity means corrected marker deletion hurts the corresponding lineage more than other lineages. Displacement without recall drop means redundancy in the remaining transcriptome. Neither outcome is mechanism proof; deletion is an in silico intervention on a frozen model, not a wet lab perturbation, and the historical CB-007 numbers remain flawed evidence that this rerun supersedes only for the corrected design.

## Limitations
Head in sample baseline; one cohort; marker sets canonical but incomplete; rank re encoding after deletion shifts positions of remaining tokens, which is part of the model input semantics; random control matched on count, not rank position, and its seed stream mapping changed with the disclosed position sampling fix. Reused embeddings are proven sequence identical by cache key and spot checked in audit.json, but they are historical inference, not new inference, for unchanged variants.

## Next
Rank position matched random control and Wilk replication remain the justified follow ups. Any such run needs its own preregistration.
"""
    (OUT / "analysis_report.md").write_text(report)
    runtime = time.time() - t0
    write_json(OUT / "experiment_metadata.json", {
        "experiment_id": "CB-019",
        "title": "Corrected CB007 marker deletion rerun",
        "historical_experiment": "CB-007",
        "started_utc": started, "runtime_seconds": runtime,
        "config": {"seed": cb007.CFG["seed"],
                   "cap_per_donor_label_subset": 20,
                   "markers": cb007.MARKERS,
                   "target_labels": cb007.TARGET_LABELS},
        "hardware": "CPU only, no GPU", "audit_verdict": verdict,
        "commit": "8d20cd1368436da3915cf7cedf91270b4c0a47b9",
        "committed": False, **input_hashes})
    (OUT / "environment.txt").write_text(environment_text())
    say(f"Completed in {runtime:.1f}s audit {verdict}")
    (OUT / "run.log").write_text("\n".join(log) + "\n")
    write_sha256sums(OUT)
    bad = verify_sha256sums(OUT)
    print(f"sha256sums final verification mismatches: {bad}", flush=True)
    if bad or verdict != "PASS":
        raise SystemExit(f"CB019 finished with audit {verdict}, sums mismatches {bad}")


if __name__ == "__main__":
    main()
