#!/usr/bin/env python3
"""CB011 truncation sensitivity on real CB010 pilot cells.

New inference is restricted to 659 actually truncated cells. Historical
CB010 embeddings are reused for every non truncated cell and as reference.
"""

from __future__ import annotations

import hashlib
import json
import platform
import resource
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
import torch
from scipy.stats import binomtest
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from cellboundary.data import sha256
from cellboundary.kang import load_kang_control
from cellboundary.metrics import classification_metrics
from cellboundary.scgpt import collapse_to_vocab, load_scgpt
from cellboundary.truncation import embed_selected_cells
from cellboundary.wilk import load_wilk_healthy
from scripts.run_cb010 import pilot_indices

OUT = ROOT / "experiments/CB-011-truncation-sensitivity"
MODEL_DIR = ROOT / "data/raw/cb010"
CFG = json.loads((ROOT / "configs/cb011.json").read_text())
ARMS = CFG["arms"]


def jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def donor_bootstrap(y, arm_proba, ref_proba, donors, seed, mask=None):
    idx_all = np.arange(len(y)) if mask is None else np.where(mask)[0]
    arm_ok = arm_proba.argmax(1) == y
    ref_ok = ref_proba.argmax(1) == y
    donor_list = sorted(set(donors[idx_all]))
    rng = np.random.default_rng(seed)
    diffs = []
    for _ in range(CFG["bootstrap_replicates"]):
        chosen = rng.choice(donor_list, size=len(donor_list), replace=True)
        idx = np.concatenate(
            [idx_all[donors[idx_all] == donor] for donor in chosen]
        )
        diffs.append(arm_ok[idx].mean() - ref_ok[idx].mean())
    b = int((arm_ok[idx_all] & ~ref_ok[idx_all]).sum())
    c = int((ref_ok[idx_all] & ~arm_ok[idx_all]).sum())
    return {
        "accuracy_diff_arm_minus_reference": float(
            arm_ok[idx_all].mean() - ref_ok[idx_all].mean()
        ),
        "donor_bootstrap_95ci": [
            float(np.percentile(diffs, 2.5)),
            float(np.percentile(diffs, 97.5)),
        ],
        "arm_only_correct": b,
        "reference_only_correct": c,
        "mcnemar_binomial_p": float(binomtest(min(b, c), b + c, 0.5).pvalue)
        if b + c
        else 1.0,
        "donors_resampled": donor_list,
        "n": int(len(idx_all)),
    }


def lodo_probabilities(train_embeddings, test_embeddings, y, donors, classes):
    """Train one head per held out donor and predict test embeddings."""
    y_idx = np.searchsorted(classes, y)
    proba = np.zeros((len(y), len(classes)), dtype=float)
    for donor in sorted(set(donors)):
        test = np.where(donors == donor)[0]
        train = np.where(donors != donor)[0]
        if donor in set(donors[train]):
            raise ValueError("donor leakage")
        scaler = StandardScaler().fit(train_embeddings[train])
        clf = LogisticRegression(C=CFG["logistic_C"], max_iter=1000, solver="lbfgs")
        clf.fit(scaler.transform(train_embeddings[train]), y_idx[train])
        proba[np.ix_(test, clf.classes_)] = clf.predict_proba(
            scaler.transform(test_embeddings[test])
        )
    if not np.allclose(proba.sum(1), 1.0, atol=1e-6):
        raise ValueError("probability rows do not sum to one")
    return y_idx, proba


def subgroup_metrics(y_idx, proba, mask):
    if mask.sum() == 0:
        return None
    return classification_metrics(y_idx[mask], proba[mask])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    start = time.time()
    started = datetime.now(timezone.utc).isoformat()
    log_lines = []

    def say(message):
        line = f"{datetime.now(timezone.utc).isoformat()} {message}"
        print(line, flush=True)
        log_lines.append(line)
        (OUT / "run.log").write_text("\n".join(log_lines) + "\n")

    say(f"CB011 started {started}")
    historical_hashes_before = {
        p.name: sha256(p)
        for p in sorted((ROOT / "experiments/CB-010").iterdir())
        if p.is_file()
    }
    checkpoint_hashes = {
        name: sha256(MODEL_DIR / name)
        for name in ("args.json", "best_model.pt", "vocab.json", "README.md")
    }
    say(f"checkpoint hashes {checkpoint_hashes}")
    model, vocab, config, model_info = load_scgpt(MODEL_DIR)
    saved = np.load(ROOT / "experiments/CB-010/embeddings_pilot.npz")
    cb010_pred = pd.read_csv(ROOT / "experiments/CB-010/predictions_lodo.csv.gz")
    loaders = {
        "kang": (load_kang_control, ROOT / "data/raw/cb002", 1),
        "wilk": (load_wilk_healthy, ROOT / "data/raw/cb003", 2),
    }
    results = {}
    probability_store = {}
    embedding_store = {}
    diagnostic_frames = []
    prediction_frames = []

    for cohort, (loader, data_dir, cohort_code) in loaders.items():
        X, y, meta, gene_names, gene_ids, manifest = loader(data_dir)
        donors_all = meta["donor"].values.astype(str)
        pilot_idx = pilot_indices(y, donors_all, 50, CFG["seed"])
        pilot_meta = meta.iloc[pilot_idx].copy().reset_index(drop=True)
        barcodes = pilot_meta["barcode"].astype(str).tolist()
        ref_pred = cb010_pred[cb010_pred["cohort"] == cohort]
        if barcodes != ref_pred["barcode"].astype(str).tolist():
            raise ValueError(f"{cohort} barcodes do not match CB010")
        donors = pilot_meta["donor"].values.astype(str)
        labels = pilot_meta["label"].values.astype(str)
        classes = np.array(sorted(set(y)))
        reference_emb = saved[cohort].astype(np.float32)
        if reference_emb.shape != (len(pilot_idx), 512):
            raise ValueError("saved embedding shape mismatch")
        collapsed, symbols, mapping = collapse_to_vocab(X[pilot_idx], gene_names, vocab)
        detected = np.diff(collapsed.indptr)
        truncated = detected > 1199
        trunc_idx = np.where(truncated)[0]
        expected = CFG["truncated_cells"][cohort]
        if len(trunc_idx) != expected:
            raise ValueError(f"{cohort} truncated {len(trunc_idx)} expected {expected}")
        say(
            f"{cohort} pilot {len(pilot_idx)} truncated {len(trunc_idx)} "
            f"donors {sorted(set(donors))} classes {classes.tolist()}"
        )
        y_idx, reference_proba = lodo_probabilities(
            reference_emb, reference_emb, labels, donors, classes
        )
        reference_pred = classes[reference_proba.argmax(1)]
        saved_pred = ref_pred["scgpt_pred"].astype(str).values
        reference_agreement = float((reference_pred == saved_pred).mean())
        say(f"{cohort} reproduced reference prediction agreement {reference_agreement}")
        cohort_result = {
            "n_pilot": int(len(pilot_idx)),
            "n_truncated": int(len(trunc_idx)),
            "classes": classes.tolist(),
            "donors": sorted(set(donors)),
            "mapping": mapping,
            "reference_reproduced_prediction_agreement_with_saved": reference_agreement,
            "reference_metrics_all": classification_metrics(y_idx, reference_proba),
            "reference_metrics_truncated": subgroup_metrics(
                y_idx, reference_proba, truncated
            ),
            "reference_metrics_nontruncated": subgroup_metrics(
                y_idx, reference_proba, ~truncated
            ),
            "arms": {},
        }
        probability_store[f"{cohort}__reference__fixed_head"] = reference_proba
        probability_store[f"{cohort}__reference__retrained_head"] = reference_proba
        embedding_store[f"{cohort}__reference_truncated"] = reference_emb[trunc_idx]

        base_frame = pilot_meta[["barcode", "donor", "label"]].copy()
        base_frame.insert(0, "cohort", cohort)
        base_frame["pilot_index"] = np.arange(len(base_frame))
        base_frame["row_index_full"] = pilot_idx
        base_frame["detected_vocab_genes"] = detected
        base_frame["truncated"] = truncated
        base_frame["reference_pred"] = reference_pred
        base_frame["reference_conf"] = reference_proba.max(1)
        base_frame["saved_cb010_pred"] = saved_pred
        for j, cls in enumerate(classes):
            base_frame[f"reference_prob_{cls}"] = reference_proba[:, j]

        for arm in ARMS:
            cache = OUT / f"embeddings_{cohort}_{arm}.npz"
            arm_start = time.time()
            if cache.exists():
                stored = np.load(cache)
                arm_trunc_emb = stored["embeddings"]
                raw_norms = stored["raw_norms"]
                det = stored["detected"]
                retained = stored["retained"]
                retained_mass = stored["retained_mass"]
                info = json.loads(str(stored["info"]))
                say(f"{cohort} {arm} loaded checkpoint cache")
            else:
                batch_size = (
                    CFG["full_length_batch_size"]
                    if arm == "full_length_exploratory"
                    else CFG["batch_size"]
                )
                (
                    arm_trunc_emb,
                    raw_norms,
                    det,
                    retained,
                    retained_mass,
                    info,
                ) = embed_selected_cells(
                    X[pilot_idx][trunc_idx],
                    gene_names,
                    trunc_idx,
                    model,
                    vocab,
                    config,
                    arm,
                    cohort_code,
                    batch_size=batch_size,
                    seed=CFG["seed"],
                    replicate_seed=CFG["replicate_seed"],
                    log=lambda m: say(f"{cohort} {m}"),
                )
                np.savez_compressed(
                    cache,
                    embeddings=arm_trunc_emb,
                    raw_norms=raw_norms,
                    detected=det,
                    retained=retained,
                    retained_mass=retained_mass,
                    pilot_indices=trunc_idx,
                    info=np.array(json.dumps(info, sort_keys=True)),
                )
            if arm_trunc_emb.shape != (len(trunc_idx), 512):
                raise ValueError("arm embedding shape mismatch")
            if not np.all(np.isfinite(arm_trunc_emb)):
                raise ValueError("non finite arm embeddings")
            norms = np.linalg.norm(arm_trunc_emb, axis=1)
            if not np.allclose(norms, 1.0, atol=1e-5):
                raise ValueError("arm embeddings not unit norm")
            arm_emb = reference_emb.copy()
            arm_emb[trunc_idx] = arm_trunc_emb
            cosine = np.sum(
                reference_emb[trunc_idx].astype(float) * arm_trunc_emb.astype(float),
                axis=1,
            )
            embedding_store[f"{cohort}__{arm}_truncated"] = arm_trunc_emb
            diag = pd.DataFrame(
                {
                    "cohort": cohort,
                    "arm": arm,
                    "pilot_index": trunc_idx,
                    "barcode": [barcodes[i] for i in trunc_idx],
                    "donor": donors[trunc_idx],
                    "label": labels[trunc_idx],
                    "detected_vocab_genes": det,
                    "retained_genes": retained,
                    "retained_count_mass": retained_mass,
                    "cosine_to_saved_cb010": cosine,
                    "raw_cls_norm": raw_norms,
                    "normalized_norm": norms,
                }
            )
            diagnostic_frames.append(diag)
            arm_result = {
                "inference_info": info,
                "runtime_seconds_this_run": float(time.time() - arm_start),
                "embedding_cosine_to_reference_truncated": {
                    "median": float(np.median(cosine)),
                    "mean": float(np.mean(cosine)),
                    "min": float(np.min(cosine)),
                    "p05": float(np.percentile(cosine, 5)),
                    "p95": float(np.percentile(cosine, 95)),
                },
                "raw_cls_norm_truncated": {
                    "median": float(np.median(raw_norms)),
                    "min": float(np.min(raw_norms)),
                    "max": float(np.max(raw_norms)),
                    "reference_raw_norm_available": False,
                    "note": "CB010 saved normalized embeddings only, so raw magnitude change versus reference cannot be computed for all truncated cells. Raw norms are reported for new arms and normalized norms are one by construction.",
                },
                "heads": {},
            }
            for head_name, train_emb in (
                ("fixed_head", reference_emb),
                ("retrained_head", arm_emb),
            ):
                _, proba = lodo_probabilities(
                    train_emb, arm_emb, labels, donors, classes
                )
                probability_store[f"{cohort}__{arm}__{head_name}"] = proba
                pred = classes[proba.argmax(1)]
                flips = pred != reference_pred
                head_result = {
                    "metrics_all": classification_metrics(y_idx, proba),
                    "metrics_truncated": subgroup_metrics(y_idx, proba, truncated),
                    "metrics_nontruncated": subgroup_metrics(y_idx, proba, ~truncated),
                    "prediction_flip_rate_all": float(flips.mean()),
                    "prediction_flip_rate_truncated": float(flips[truncated].mean()),
                    "prediction_flips_truncated": int(flips[truncated].sum()),
                    "mean_confidence_change_truncated": float(
                        proba.max(1)[truncated].mean()
                        - reference_proba.max(1)[truncated].mean()
                    ),
                    "paired_all": donor_bootstrap(
                        y_idx,
                        proba,
                        reference_proba,
                        donors,
                        CFG["bootstrap_seed"],
                    ),
                    "paired_truncated": donor_bootstrap(
                        y_idx,
                        proba,
                        reference_proba,
                        donors,
                        CFG["bootstrap_seed"] + 1,
                        mask=truncated,
                    ),
                    "per_donor": {},
                    "per_label": {},
                }
                for donor in sorted(set(donors)):
                    mask = donors == donor
                    tmask = mask & truncated
                    head_result["per_donor"][donor] = {
                        "n": int(mask.sum()),
                        "n_truncated": int(tmask.sum()),
                        "accuracy": float((pred[mask] == labels[mask]).mean()),
                        "reference_accuracy": float(
                            (reference_pred[mask] == labels[mask]).mean()
                        ),
                        "accuracy_diff": float(
                            (pred[mask] == labels[mask]).mean()
                            - (reference_pred[mask] == labels[mask]).mean()
                        ),
                        "truncated_accuracy": float(
                            (pred[tmask] == labels[tmask]).mean()
                        )
                        if tmask.sum()
                        else None,
                        "truncated_reference_accuracy": float(
                            (reference_pred[tmask] == labels[tmask]).mean()
                        )
                        if tmask.sum()
                        else None,
                        "truncated_flip_rate": float(flips[tmask].mean())
                        if tmask.sum()
                        else None,
                    }
                for label in classes:
                    mask = labels == label
                    tmask = mask & truncated
                    head_result["per_label"][label] = {
                        "n": int(mask.sum()),
                        "n_truncated": int(tmask.sum()),
                        "accuracy": float((pred[mask] == labels[mask]).mean()),
                        "reference_accuracy": float(
                            (reference_pred[mask] == labels[mask]).mean()
                        ),
                        "accuracy_diff": float(
                            (pred[mask] == labels[mask]).mean()
                            - (reference_pred[mask] == labels[mask]).mean()
                        ),
                        "truncated_accuracy": float(
                            (pred[tmask] == labels[tmask]).mean()
                        )
                        if tmask.sum()
                        else None,
                        "truncated_reference_accuracy": float(
                            (reference_pred[tmask] == labels[tmask]).mean()
                        )
                        if tmask.sum()
                        else None,
                        "truncated_flip_rate": float(flips[tmask].mean())
                        if tmask.sum()
                        else None,
                    }
                material = (
                    abs(head_result["paired_all"]["accuracy_diff_arm_minus_reference"])
                    >= CFG["materiality"]["absolute_accuracy_change"]
                    or head_result["prediction_flip_rate_truncated"]
                    >= CFG["materiality"]["truncated_prediction_flip_rate"]
                    or (
                        head_result["paired_all"]["donor_bootstrap_95ci"][0] > 0
                        or head_result["paired_all"]["donor_bootstrap_95ci"][1] < 0
                    )
                )
                head_result["material_by_prespecified_rule"] = bool(material)
                arm_result["heads"][head_name] = head_result
                frame = base_frame.copy()
                frame["arm"] = arm
                frame["head"] = head_name
                frame["pred"] = pred
                frame["conf"] = proba.max(1)
                frame["correct"] = pred == labels
                frame["flip_vs_reference"] = flips
                for j, cls in enumerate(classes):
                    frame[f"prob_{cls}"] = proba[:, j]
                prediction_frames.append(frame)
                say(
                    f"{cohort} {arm} {head_name} acc "
                    f"{head_result['metrics_all']['accuracy']:.4f} "
                    f"trunc acc {head_result['metrics_truncated']['accuracy']:.4f} "
                    f"flips trunc {head_result['prediction_flips_truncated']} "
                    f"diff {head_result['paired_all']['accuracy_diff_arm_minus_reference']:.4f} "
                    f"material {material}"
                )
            cohort_result["arms"][arm] = arm_result
        results[cohort] = cohort_result

    historical_hashes_after = {
        p.name: sha256(p)
        for p in sorted((ROOT / "experiments/CB-010").iterdir())
        if p.is_file()
    }
    if historical_hashes_before != historical_hashes_after:
        raise ValueError("historical CB010 artifacts changed")
    runtime = time.time() - start
    metadata = {
        "experiment_id": "CB-011",
        "title": "CB010 truncation sensitivity",
        "started_utc": started,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "runtime_seconds": runtime,
        "research_question": "How much does gene selection under the 1199 gene cap change scGPT embeddings predictions calibration and donor held out accuracy for truncated CB010 pilot cells",
        "hypothesis": "Alternative gene selection may materially change truncated cell predictions or cohort accuracy under prespecified materiality rule",
        "design": CFG,
        "reference": "Saved CB010 embeddings from seeded random sampling. Non truncated embeddings reused unchanged in every arm.",
        "full_length_gate": "Exploratory full length arm executed because Tier 1 identical tensor parity passed with limitations, encoder has no positional encoding in inspected path, benchmark memory was about 1.17 GiB RSS for longest Wilk cells, and historical CB010 code path was not modified. Full length is not official checkpoint protocol and must not be interpreted as official inference.",
        "historical_cb010_hashes_unchanged": True,
        "historical_cb010_hashes": historical_hashes_after,
        "checkpoint_hashes": checkpoint_hashes,
        "limitations": [
            "Pilot cells only, not full cohorts.",
            "Wilk pretraining overlap remains probable and Kang exclusion probable, so sensitivity does not establish unseen cohort generalization.",
            "Tier 2 official preprocessing equivalence is not established. Arms test CB010 pipeline gene selection only.",
            "Full length arm exceeds checkpoint max sequence length and is exploratory.",
            "Reference raw CLS magnitude unavailable because CB010 saved normalized embeddings only.",
            "Reference full probabilities were recomputed from saved embeddings in current solver stack. Prediction agreement with saved CB010 is reported per cohort.",
            "Kang truncated subgroup has only 47 cells, so donor and label effects are imprecise.",
        ],
    }
    metrics = {"metadata": metadata, "cohorts": results}
    (OUT / "metrics.json").write_text(json.dumps(jsonable(metrics), indent=2))
    (OUT / "experiment_metadata.json").write_text(json.dumps(jsonable(metadata), indent=2))
    (OUT / "dataset_manifest.json").write_text(
        json.dumps(
            {
                "source_experiment": "CB-010",
                "pilot_cells": 4667,
                "truncated_cells": CFG["truncated_cells"],
                "cohorts": {
                    name: {
                        "n_pilot": results[name]["n_pilot"],
                        "n_truncated": results[name]["n_truncated"],
                        "donors": results[name]["donors"],
                        "classes": results[name]["classes"],
                        "mapping": results[name]["mapping"],
                    }
                    for name in results
                },
                "splits": "Identical Kang 8 donor and Wilk 6 donor leave one donor out folds",
                "historical_artifacts_overwritten": False,
            },
            indent=2,
        )
    )
    (OUT / "model_manifest.json").write_text(
        json.dumps(
            {
                "repo": "perturblab/scgpt-blood",
                "revision": "f750d986",
                "licence": "MIT",
                "checkpoint_hashes": checkpoint_hashes,
                "parameters_loaded": model_info["parameters_loaded"],
                "encoder_tensors_loaded": model_info["encoder_tensors_loaded"],
                "ignored_non_encoder_tensors": model_info["ignored_non_encoder_tensors"],
                "hardware": "CPU only",
                "batch_size": CFG["batch_size"],
                "full_length_batch_size": CFG["full_length_batch_size"],
            },
            indent=2,
        )
    )
    (OUT / "environment.txt").write_text(
        "\n".join(
            [
                f"python {platform.python_version()}",
                f"platform {platform.platform()}",
                f"torch {torch.__version__}",
                f"numpy {np.__version__}",
                f"scipy {scipy.__version__}",
                f"scikit-learn {sklearn.__version__}",
                f"pandas {pd.__version__}",
                f"torch_threads {torch.get_num_threads()}",
                f"max_rss_mb {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.1f}",
            ]
        )
        + "\n"
    )
    np.savez_compressed(OUT / "probabilities_full.npz", **probability_store)
    np.savez_compressed(OUT / "embeddings_truncated_arms.npz", **embedding_store)
    pd.concat(diagnostic_frames, ignore_index=True).to_csv(
        OUT / "embedding_diagnostics.csv.gz", index=False, compression="gzip"
    )
    pd.concat(prediction_frames, ignore_index=True).to_csv(
        OUT / "predictions_full_probabilities.csv.gz",
        index=False,
        compression="gzip",
    )

    lines = [
        "# CB011 truncation sensitivity",
        "",
        "Real CB010 pilot cells only. New inference only for 659 actually truncated cells, 612 Wilk and 47 Kang. Non truncated embeddings reused unchanged. Historical CB010 artifacts unchanged by SHA256.",
        "",
        f"Runtime seconds {runtime:.1f}. CPU only. Full probabilities saved.",
        "",
        "## Headline results",
        "",
    ]
    for cohort in ("kang", "wilk"):
        ref = results[cohort]["reference_metrics_all"]
        reft = results[cohort]["reference_metrics_truncated"]
        lines.append(
            f"{cohort} reference accuracy {ref['accuracy']:.4f}, truncated accuracy {reft['accuracy']:.4f}, reference reproduced prediction agreement {results[cohort]['reference_reproduced_prediction_agreement_with_saved']:.4f}."
        )
        lines.append("")
        lines.append(
            "| Arm | Head | Accuracy | Truncated accuracy | Accuracy diff | Donor bootstrap 95 CI | Truncated flips | Flip rate | ECE | Truncated ECE | Log loss | Brier | Error AUROC | Cosine median | Material |"
        )
        lines.append("|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for arm in ARMS:
            arm_res = results[cohort]["arms"][arm]
            for head in ("fixed_head", "retrained_head"):
                h = arm_res["heads"][head]
                m = h["metrics_all"]
                mt = h["metrics_truncated"]
                ci = h["paired_all"]["donor_bootstrap_95ci"]
                lines.append(
                    f"| {arm} | {head} | {m['accuracy']:.4f} | {mt['accuracy']:.4f} | "
                    f"{h['paired_all']['accuracy_diff_arm_minus_reference']:.4f} | "
                    f"[{ci[0]:.4f}, {ci[1]:.4f}] | {h['prediction_flips_truncated']} | "
                    f"{h['prediction_flip_rate_truncated']:.4f} | {m['ece']:.4f} | {mt['ece']:.4f} | "
                    f"{m['log_loss']:.4f} | {m['brier']:.4f} | "
                    f"{m.get('error_detection_auroc_confidence', float('nan')):.4f} | "
                    f"{arm_res['embedding_cosine_to_reference_truncated']['median']:.4f} | "
                    f"{h['material_by_prespecified_rule']} |"
                )
        lines.append("")
    lines.extend(
        [
            "## Interpretation boundary",
            "",
            "Materiality rule was prespecified as absolute cohort accuracy change at least 0.01, truncated prediction flips at least 2 percent, or donor bootstrap interval excluding zero.",
            "",
            "Full length arm is exploratory and exceeds checkpoint max sequence length. It is not official inference.",
            "",
            "Tier 2 official preprocessing equivalence remains not established. This experiment tests gene selection inside CB010 pipeline only.",
            "",
            "Wilk pretraining overlap remains probable and Kang exclusion probable. Sensitivity results do not establish unseen cohort generalization and do not authorize full cohort extraction.",
            "",
            "Reference raw CLS magnitude is unavailable because CB010 saved normalized embeddings only. New arm raw CLS norms are in metrics and diagnostics.",
            "",
            "Per donor and per label effects, balanced accuracy, macro F1, selective accuracy, entropy error detection, McNemar counts, and truncated subgroup intervals are in metrics.json. Full probabilities are in probabilities_full.npz and predictions_full_probabilities.csv.gz.",
        ]
    )
    (OUT / "analysis_report.md").write_text("\n".join(lines) + "\n")
    say(f"CB011 complete runtime {runtime:.1f} seconds")


if __name__ == "__main__":
    main()
