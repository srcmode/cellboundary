#!/usr/bin/env python3
"""Independent CB015 audit from saved artifacts."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.data import sha256

OUT = ROOT / "experiments/CB-015-aida-unseen-pilot"


def close(a, b, tol=1e-12):
    return abs(float(a) - float(b)) <= tol


def main():
    manifest = pd.read_csv(OUT / "sampling_manifest.csv.gz")
    metrics = json.loads((OUT / "metrics.json").read_text())
    data_manifest = json.loads((OUT / "data_manifest.json").read_text())
    acquisition = json.loads((OUT / "acquisition_manifest.json").read_text())
    gate = json.loads((OUT / "runtime_gate.json").read_text())
    amendment = json.loads((OUT / "donor_label_amendment.json").read_text())
    with np.load(OUT / "probabilities_full.npz", allow_pickle=False) as stored:
        probabilities = {
            method: stored[method].copy()
            for method in ("scgpt", "geneformer", "logistic")
        }
        classes = [str(x) for x in stored["classes"]]
        y_idx = stored["y_idx"].copy()
    with np.load(OUT / "embeddings.npz", allow_pickle=False) as stored:
        embeddings = {
            method: stored[method].copy() for method in ("scgpt", "geneformer")
        }

    checks = {}
    checks["asset_size_match"] = acquisition["size_match"] is True
    checks["asset_etag_seen"] = acquisition["etag_in_download_headers"] is True
    checks["asset_sha256_recorded"] = len(acquisition["local_sha256"]) == 64
    checks["protocol_hash"] = sha256(
        ROOT / "docs/preregistrations/unseen_cohort_protocol.md"
    ) == "8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664"
    checks["amendment01_hash"] = sha256(
        ROOT / "docs/preregistrations/unseen_cohort_protocol_amendment_01.md"
    ) == "55b14538d4543d6ef660f46f6b4005c4cbfe6427ed2f643c80a54fc6c5614e83"
    checks["donor_label_amendment_hash"] = sha256(
        OUT / "donor_label_amendment.json"
    ) == data_manifest["donor_label_amendment_sha256"]
    checks["sampling_manifest_hash"] = sha256(
        OUT / "sampling_manifest.csv.gz"
    ) == data_manifest["sampling_manifest_sha256"]
    checks["selected_counts_hash"] = sha256(
        ROOT / data_manifest["selected_counts_path"]
    ) == data_manifest["selected_counts_sha256"]
    checks["twenty_donors"] = manifest["donor_id"].nunique() == 20
    checks["max_3200_cells"] = len(manifest) <= 3200
    checks["eight_classes"] = len(classes) == 8 and set(manifest["broad_label"]) == set(classes)
    checks["cap_20"] = bool(
        (manifest.groupby(["donor_id", "broad_label"]).size() <= 20).all()
    )
    checks["unique_source_rows"] = not manifest["source_row"].duplicated().any()
    checks["unique_barcode_sample_identity"] = not manifest.duplicated(["barcode", "sample_id"]).any()
    checks["selected_row_index_contiguous"] = bool(
        np.array_equal(
            manifest["selected_row_index"].values, np.arange(len(manifest))
        )
    )
    checks["source_row_extraction_order"] = bool(
        manifest["source_row"].is_monotonic_increasing
    )
    checks["amendment_before_sampling_flag"] = amendment[
        "before_sampling_or_performance"
    ] is True
    checks["selected_donors_match_amendment"] = set(manifest["donor_id"]) == set(
        amendment["donor_selection"]["selected_donor_ids"]
    )
    checks["label_map_match"] = all(
        amendment["config"]["author_label_map"].get(author) == broad
        for author, broad in zip(manifest["author_label"], manifest["broad_label"])
    )
    checks["y_idx_match"] = bool(
        np.array_equal(
            y_idx,
            np.array([classes.index(label) for label in manifest["broad_label"]]),
        )
    )
    checks["embedding_shapes"] = (
        embeddings["scgpt"].shape == (len(manifest), 512)
        and embeddings["geneformer"].shape == (len(manifest), 256)
    )
    checks["embeddings_finite"] = all(
        np.all(np.isfinite(value)) for value in embeddings.values()
    )
    checks["scgpt_unit_norm"] = bool(
        np.allclose(np.linalg.norm(embeddings["scgpt"], axis=1), 1, atol=1e-5)
    )
    checks["probabilities_valid"] = all(
        proba.shape == (len(manifest), len(classes))
        and np.all(np.isfinite(proba))
        and np.allclose(proba.sum(1), 1, atol=1e-6)
        for proba in probabilities.values()
    )
    donor_sets = {
        donor: set(manifest.loc[manifest["donor_id"] != donor, "donor_id"])
        for donor in manifest["donor_id"].unique()
    }
    checks["donor_separation"] = all(
        donor not in train_donors for donor, train_donors in donor_sets.items()
    )
    sample_crossing = False
    for donor in manifest["donor_id"].unique():
        test_samples = set(manifest.loc[manifest["donor_id"] == donor, "sample_id"])
        train_samples = set(manifest.loc[manifest["donor_id"] != donor, "sample_id"])
        sample_crossing = sample_crossing or bool(test_samples & train_samples)
    checks["sample_separation"] = not sample_crossing

    # Independent headline recomputation, not the runner metric bundle.
    from sklearn.metrics import accuracy_score, average_precision_score, balanced_accuracy_score, f1_score, log_loss, roc_auc_score
    recomputed = {"methods": {}, "paired": {}}
    donors_arr = manifest["donor_id"].astype(str).values
    for method, proba in probabilities.items():
        pred = proba.argmax(1)
        conf = proba.max(1)
        error = (pred != y_idx).astype(int)
        ece = 0.0
        for b in range(10):
            lo, hi = b / 10, (b + 1) / 10
            mask = (conf > lo) & (conf <= hi) if b else (conf >= lo) & (conf <= hi)
            if mask.sum():
                ece += mask.mean() * abs((pred[mask] == y_idx[mask]).mean() - conf[mask].mean())
        recomputed["methods"][method] = {
            "accuracy": float(accuracy_score(y_idx, pred)),
            "balanced_accuracy": float(balanced_accuracy_score(y_idx, pred)),
            "macro_f1": float(f1_score(y_idx, pred, average="macro", zero_division=0)),
            "log_loss": float(log_loss(y_idx, proba, labels=list(range(len(classes))))),
            "brier": float(np.mean(np.sum((proba - np.eye(len(classes))[y_idx]) ** 2, axis=1))),
            "ece": float(ece),
            "error_detection_auroc_confidence": float(roc_auc_score(error, -conf)),
            "error_detection_auprc_confidence": float(average_precision_score(error, -conf)),
        }
    for method in ("scgpt", "geneformer"):
        first_ok = probabilities[method].argmax(1) == y_idx
        second_ok = probabilities["logistic"].argmax(1) == y_idx
        donor_list = sorted(set(donors_arr))
        first_counts = np.array([first_ok[donors_arr == d].sum() for d in donor_list], dtype=float)
        second_counts = np.array([second_ok[donors_arr == d].sum() for d in donor_list], dtype=float)
        totals = np.array([(donors_arr == d).sum() for d in donor_list], dtype=float)
        rng = np.random.default_rng(20261221)
        draws = rng.integers(0, len(donor_list), size=(10000, len(donor_list)))
        diffs = (first_counts[draws].sum(1) - second_counts[draws].sum(1)) / totals[draws].sum(1)
        point = float(first_ok.mean() - second_ok.mean())
        ci = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
        decision = "material_advantage" if point >= 0.01 and ci[0] > 0 else "material_disadvantage" if point <= -0.01 and ci[1] < 0 else "inconclusive_or_not_material"
        recomputed["paired"][f"{method}_minus_logistic"] = {
            "accuracy_diff_first_minus_second": point,
            "donor_bootstrap_95ci_diff": ci,
            "decision": decision,
        }
    metric_diffs = {}
    for method in probabilities:
        for key in (
            "accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier", "ece",
            "error_detection_auroc_confidence", "error_detection_auprc_confidence",
        ):
            metric_diffs[f"{method}.{key}"] = abs(
                float(recomputed["methods"][method][key])
                - float(metrics["methods"][method][key])
            )
    for key in recomputed["paired"]:
        metric_diffs[f"{key}.diff"] = abs(
            recomputed["paired"][key]["accuracy_diff_first_minus_second"]
            - metrics["paired"][key]["accuracy_diff_first_minus_second"]
        )
        metric_diffs[f"{key}.ci_low"] = abs(
            recomputed["paired"][key]["donor_bootstrap_95ci_diff"][0]
            - metrics["paired"][key]["donor_bootstrap_95ci_diff"][0]
        )
        metric_diffs[f"{key}.ci_high"] = abs(
            recomputed["paired"][key]["donor_bootstrap_95ci_diff"][1]
            - metrics["paired"][key]["donor_bootstrap_95ci_diff"][1]
        )
    checks["metrics_recomputed_exact"] = max(metric_diffs.values()) <= 1e-12

    n = len(manifest)
    scgpt_hours = gate["scgpt_first_256_elapsed_seconds"] / 256 * n * 1.25 / 3600
    geneformer_hours = (
        gate["geneformer_first_256_elapsed_seconds"] / 256 * n * 1.25 / 3600
    )
    checks["gate_arithmetic"] = (
        close(scgpt_hours, gate["scgpt_projected_hours"])
        and close(geneformer_hours, gate["geneformer_projected_hours"])
        and gate["decision"] == "PASS"
        and all(gate["checks"].values())
    )
    report = (OUT / "analysis_report.md").read_text()
    checks["claim_boundary_wording"] = (
        "bounded transfer" in report
        and "does not prove universal unseen cohort generalization" in report
        and "Full cohort extraction remains NO GO" in report
    )
    pinned = json.loads((ROOT / "docs/preregistrations/unseen_cohort_pinned_asset.json").read_text())
    checks["acquisition_pinned_fields"] = (
        acquisition["local_bytes"] == pinned["asset_filesize_bytes"]
        and acquisition["pinned"]["dataset_id"] == pinned["dataset_id"]
        and acquisition["pinned"]["dataset_version_id"] == pinned["dataset_version_id"]
        and acquisition["pinned"]["asset_url"] == pinned["asset_url"]
        and acquisition["download_header_map"].get("etag") == pinned["head_etag"]
        and acquisition["download_header_map"].get("content-length") == str(pinned["asset_filesize_bytes"])
        and acquisition["download_header_map"].get("last-modified") == pinned["head_last_modified"]
    )
    checks["control_healthy_primary_exclusion"] = (
        not set(manifest["donor_id"]) & set(amendment["control_and_label_proof"]["control_donor_ids"])
        and set(manifest["disease"]) == {"normal"}
        and all(str(x).lower() == "true" for x in manifest["is_primary_data"])
    )
    model_manifest = json.loads((OUT / "model_manifest.json").read_text())
    checks["model_hashes"] = (
        model_manifest["scgpt"]["checkpoint_sha256"] == sha256(ROOT / "data/raw/cb010/best_model.pt")
        and model_manifest["geneformer"]["weights_sha256"] == sha256(ROOT / "data/raw/cb004/Geneformer-V1-10M_model.safetensors")
    )
    checkpoint_ok = True
    for model in ("scgpt", "geneformer"):
        for chunk in model_manifest["checkpoint_chunks"][model]:
            # Hash is verified against at least one checkpoint file in data dir.
            hashes = {
                sha256(path)
                for path in (ROOT / "data/raw/cb015/checkpoints").glob(f"{model}_*.npz")
            }
            checkpoint_ok = checkpoint_ok and chunk["checkpoint_sha256"] in hashes
    checks["checkpoint_hashes_present"] = checkpoint_ok
    with np.load(OUT / "embeddings.npz", allow_pickle=False) as stored:
        embeddings_fingerprint = str(stored["fingerprint"])
    with np.load(OUT / "probabilities_full.npz", allow_pickle=False) as stored:
        prob_fingerprint = str(stored["fingerprint"])
    checks["fingerprint_agreement"] = (
        embeddings_fingerprint == prob_fingerprint == model_manifest["fingerprint"] == gate["fingerprint"]
    )
    fold_ok = True
    for donor, fold in metrics["folds"].items():
        fold_ok = fold_ok and donor not in fold["train_donors"]
        fold_ok = fold_ok and fold["test_cells"] == int((manifest["donor_id"] == donor).sum())
        fold_ok = fold_ok and fold["baseline_selected_gene_count"] == 2000
        fold_ok = fold_ok and len(fold["baseline_selected_genes_sha256"]) == 64
    checks["fold_records"] = fold_ok and len(metrics["folds"]) == 20
    predictions = pd.read_csv(OUT / "predictions_full_probabilities.csv.gz")
    pred_ok = len(predictions) == len(manifest)
    for method, proba in probabilities.items():
        pred_ok = pred_ok and bool(
            (predictions[f"{method}_pred"].values == np.array([classes[i] for i in proba.argmax(1)])).all()
        )
        pred_ok = pred_ok and bool(
            np.allclose(predictions[f"{method}_conf"].values, proba.max(1), atol=1e-12)
        )
    checks["predictions_file_agreement"] = pred_ok
    secondary_keys = {
        "accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier", "ece",
        "error_detection_auroc_confidence", "error_detection_auprc_confidence",
        "selective_accuracy_at_0.80_coverage", "selective_accuracy_at_0.90_coverage",
        "confusion_matrix_rows_true_cols_pred", "per_donor", "per_country",
        "per_label", "confidence_saturation_exact_1",
    }
    checks["secondary_metrics_complete"] = all(
        secondary_keys <= set(metrics["methods"][method]) for method in probabilities
    )
    checks["materiality_decisions"] = all(
        recomputed["paired"][key]["decision"] == metrics["paired"][key]["decision"]
        for key in recomputed["paired"]
    )
    combined = (
        gate["scgpt_projected_hours"]
        + gate["geneformer_projected_hours"]
        + (gate["head_projection_seconds"] + gate["model_load_overhead_seconds"]) / 3600
    )
    checks["gate_combined_arithmetic"] = close(combined, gate["combined_projected_hours"])
    verdict = "PASS_WITH_LIMITATIONS" if all(checks.values()) else "FAIL"
    audit = {
        "experiment_id": "CB-015",
        "verdict": verdict,
        "checks": checks,
        "max_metric_recompute_abs_diff": max(metric_diffs.values()),
        "metric_diffs": metric_diffs,
        "selected_cells": int(len(manifest)),
        "donors": int(manifest["donor_id"].nunique()),
        "classes": classes,
        "paired": recomputed["paired"],
        "limitations": [
            "Private pre-release sharing cannot be excluded.",
            "Author annotation provenance and country batch confounding remain.",
            "Pilot cap changes class balance.",
            "Frozen embeddings and linear heads only.",
            "Official Tier 2 preprocessing equivalence is not claimed.",
            "Full cohort extraction remains NO GO.",
        ],
    }
    (OUT / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    lines = [
        "# CB015 independent audit",
        "",
        f"Verdict {verdict}.",
        "",
        f"Selected cells {len(manifest)}. Donors {manifest['donor_id'].nunique()}. Classes {len(classes)}.",
        f"Maximum metric recompute absolute difference {max(metric_diffs.values()):.3g}.",
        "",
        "Checks:",
    ]
    lines.extend(f"- {name}: {value}" for name, value in checks.items())
    lines.extend(
        [
            "",
            "Limitations:",
            "- Private pre-release sharing cannot be excluded.",
            "- Author annotation provenance and country batch confounding remain.",
            "- Pilot cap changes class balance.",
            "- Frozen embeddings and linear heads only.",
            "- Official Tier 2 preprocessing equivalence is not claimed.",
            "- Full cohort extraction remains NO GO.",
        ]
    )
    (OUT / "audit.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(audit, indent=2))
    if verdict == "FAIL":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
