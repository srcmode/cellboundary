#!/usr/bin/env python3
"""Audit saved CellBoundary experiment artifacts without network access.

Scans experiment directories, verifies sha256 checksum files where present,
and recomputes simple classification metrics from saved prediction files
where the schema is clear. Anything that cannot be recomputed from the
saved artifacts is reported as UNVERIFIED rather than guessed.

Recomputed metrics are compared with the closest same-named value in the
experiment's metrics.json. A close match is evidence the reported number
traces to the saved predictions. No close match is reported as
MISMATCH_OR_UNMAPPED, not automatically as an error, because metrics.json
files contain many arms and this script does not know the intended mapping
for every arm. A human must map the arm before calling it a discrepancy.

Standard library only, except that labelled probability NPZ files are read
with numpy when it is available. No network calls are made.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

LABEL_COLUMNS = ("label", "broad_label", "true_label", "y_true")
DONOR_COLUMNS = ("donor_id", "donor")
GROUP_COLUMNS = (
    "cohort",
    "test_cohort",
    "train_cohorts",
    "model",
    "task",
    "arm",
    "head",
    "variant",
    "method",
)
# Reported metric leaf names in metrics.json, by recomputed metric name.
REPORTED_KEYS = {
    "accuracy": ("accuracy",),
    "balanced_accuracy": ("balanced_accuracy",),
    "macro_f1": ("macro_f1",),
    "log_loss": ("log_loss", "logloss"),
    "brier": ("brier",),
    "ece": ("ece",),
}
MANIFEST_NAMES = (
    "experiment_metadata.json",
    "dataset_manifest.json",
    "data_manifest.json",
    "model_manifest.json",
    "config.json",
    "acquisition_manifest.json",
    "input_manifest.json",
    "fold_manifest.json",
    "environment.json",
)


def slugify(label: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", label.lower()).strip("_")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:  # unreadable artifact is a finding, not a crash
        return None, f"{type(exc).__name__}: {exc}"


def walk_leaves(obj, path=""):
    """Yield (dotted_path, key, value) for scalar leaves of a JSON value."""
    if isinstance(obj, dict):
        for key, value in obj.items():
            child = f"{path}.{key}" if path else str(key)
            if isinstance(value, (dict, list)):
                yield from walk_leaves(value, child)
            else:
                yield child, str(key), value
    elif isinstance(obj, list):
        for index, value in enumerate(obj):
            child = f"{path}[{index}]"
            if isinstance(value, (dict, list)):
                yield from walk_leaves(value, child)
            else:
                yield child, "", value


def reported_metric_candidates(metrics) -> dict:
    """Collect reported values by metric name, excluding calibration bins."""
    candidates = {name: [] for name in REPORTED_KEYS}
    if metrics is None:
        return candidates
    for path, key, value in walk_leaves(metrics):
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            continue
        if "calibration_bins" in path:
            continue
        for name, keys in REPORTED_KEYS.items():
            if key in keys:
                candidates[name].append({"path": path, "value": float(value)})
    return candidates


def compare_to_reported(recomputed: dict, candidates: dict, tolerance: float) -> dict:
    comparison = {}
    for name, value in recomputed.items():
        if value is None or name not in candidates:
            continue
        options = candidates[name]
        if not options:
            comparison[name] = {"status": "UNVERIFIED_NO_REPORTED_VALUE"}
            continue
        closest = min(options, key=lambda item: abs(item["value"] - value))
        diff = abs(closest["value"] - value)
        comparison[name] = {
            "status": "REPRODUCED" if diff <= tolerance else "MISMATCH_OR_UNMAPPED",
            "reported_path": closest["path"],
            "reported_value": closest["value"],
            "abs_diff": diff,
        }
    return comparison


def verify_sha256_files(exp_dir: Path, root: Path) -> list:
    results = []
    checksum_files = sorted(
        p for p in exp_dir.rglob("*")
        if p.is_file() and (p.name == "sha256sums.txt" or p.suffix == ".sha256")
    )
    for checksum_file in checksum_files:
        for line_number, line in enumerate(
            checksum_file.read_text(encoding="utf-8", errors="replace").splitlines(), 1
        ):
            line = line.strip()
            if not line:
                continue
            match = re.match(r"^([0-9a-fA-F]{64})\s+\*?(.+)$", line)
            if not match:
                results.append({
                    "checksum_file": str(checksum_file.relative_to(exp_dir)),
                    "line": line_number,
                    "status": "UNPARSEABLE",
                    "entry": line[:200],
                })
                continue
            expected, entry = match.group(1).lower(), match.group(2).strip()
            candidates = [exp_dir / entry, checksum_file.parent / entry, root / entry]
            target = next((c for c in candidates if c.is_file()), None)
            record = {
                "checksum_file": str(checksum_file.relative_to(exp_dir)),
                "entry": entry,
                "expected_sha256": expected,
            }
            if target is None:
                record["status"] = "MISSING_FILE"
            else:
                actual = sha256_file(target)
                record["actual_sha256"] = actual
                record["status"] = "OK" if actual == expected else "MISMATCH"
            results.append(record)
    return results


def prediction_models(fieldnames) -> list:
    """Return [(model_name, pred_column)] for clear prediction columns."""
    models = []
    for column in fieldnames:
        if "match" in column:
            continue
        if column in ("predicted_label", "pred"):
            models.append(("primary", column))
        elif column in ("predicted_label_raw", "predicted_label_scaled"):
            models.append((column.removeprefix("predicted_label_"), column))
        elif column.endswith("_predicted_label"):
            models.append((column.removesuffix("_predicted_label"), column))
        elif column.endswith("_pred"):
            models.append((column.removesuffix("_pred"), column))
    return models


def probability_columns(fieldnames, model: str, labels) -> dict:
    """Map prob-set name to {label: column} where the mapping is unambiguous.

    Handles prob_<label>, prob_raw_<label>, <model>_prob_<slug> and
    <model>_prob_raw_<slug> / <model>_prob_scaled_<slug> spellings.
    A set is returned only if every observed label maps to exactly one
    column; partial mappings are not guessed.
    """
    prefixes = {}
    if model == "primary":
        prefixes["primary"] = "prob_"
        prefixes["raw"] = "prob_raw_"
        prefixes["scaled"] = "prob_scaled_"
    elif model in ("raw", "scaled"):
        prefixes[model] = f"prob_{model}_"
    else:
        prefixes[model] = f"{model}_prob_"
        prefixes[f"{model}_raw"] = f"{model}_prob_raw_"
        prefixes[f"{model}_scaled"] = f"{model}_prob_scaled_"
    slug_to_label = {}
    for label in labels:
        slug_to_label.setdefault(slugify(label), []).append(label)
    sets = {}
    for set_name, prefix in prefixes.items():
        mapping = {}
        for column in fieldnames:
            if not column.startswith(prefix):
                continue
            suffix = column[len(prefix):]
            if suffix in labels:
                mapping[suffix] = column
            elif suffix in slug_to_label and len(slug_to_label[suffix]) == 1:
                mapping[slug_to_label[suffix][0]] = column
        if labels and set(mapping) == set(labels):
            sets[set_name] = mapping
    # prob_raw_/prob_scaled_ also match the plain prob_ prefix scan above
    # only when labels literally start with raw_/scaled_, which they do not
    # in this repository; the exact-set check keeps this safe regardless.
    return sets


def annotate_brier_definition(comparison, prob_metrics, candidates, tolerance):
    """Flag when reported Brier matches average-over-classes, not the sum.

    The repository's multiclass_brier sums over classes. An experiment
    reporting the average instead is a definition inconsistency to surface,
    not a value to silently accept as reproduced.
    """
    brier = comparison.get("brier")
    average = prob_metrics.get("brier_mean_average_over_classes")
    if not brier or average is None or brier["status"] == "REPRODUCED":
        return
    options = candidates.get("brier", [])
    if not options:
        return
    closest = min(options, key=lambda item: abs(item["value"] - average))
    if abs(closest["value"] - average) <= tolerance:
        brier["alternative_definition_match"] = {
            "definition": "mean_average_over_classes",
            "reported_path": closest["path"],
            "reported_value": closest["value"],
            "abs_diff": abs(closest["value"] - average),
        }


def classification_metrics(pairs) -> dict:
    """Accuracy, balanced accuracy and macro F1 from (true, pred) pairs.

    Balanced accuracy is mean recall over classes present in the true
    labels. Macro F1 is over the union of true and predicted labels.
    """
    n = len(pairs)
    if n == 0:
        return {"n": 0}
    correct = sum(1 for true, pred in pairs if true == pred)
    true_counts = Counter(true for true, _ in pairs)
    pred_counts = Counter(pred for _, pred in pairs)
    tp = Counter(true for true, pred in pairs if true == pred)
    recalls = [tp[label] / true_counts[label] for label in true_counts]
    f1s = []
    for label in set(true_counts) | set(pred_counts):
        precision = tp[label] / pred_counts[label] if pred_counts[label] else 0.0
        recall = tp[label] / true_counts[label] if true_counts[label] else 0.0
        f1s.append(2 * precision * recall / (precision + recall) if precision + recall else 0.0)
    return {
        "n": n,
        "accuracy": correct / n,
        "balanced_accuracy": sum(recalls) / len(recalls),
        "macro_f1": sum(f1s) / len(f1s),
    }


def probability_metrics(rows) -> dict:
    """Log loss, multiclass Brier and 10-bin ECE.

    rows are (true_label, {label: probability}). ECE uses the repository
    convention of 10 equal-width confidence bins (0, 0.1], ..., (0.9, 1.0]
    with 0 in the first bin. Log loss clips the true-class probability at
    float64 epsilon, matching sklearn log_loss on float64 probabilities.
    Brier is the multiclass sum over classes, matching
    cellboundary.metrics.multiclass_brier; the average-over-classes value
    is also returned because at least one experiment reports that instead.
    """
    n = len(rows)
    if n == 0:
        return {}
    log_loss = 0.0
    brier = 0.0
    bins = [[0, 0, 0.0] for _ in range(10)]  # n, correct, confidence sum
    row_sum_error = 0.0
    argmax_matches_pred = 0
    for true, probs, pred in rows:
        row_sum_error = max(row_sum_error, abs(sum(probs.values()) - 1.0))
        p_true = min(max(probs.get(true, 0.0), 2.220446049250313e-16), 1.0)
        log_loss -= math.log(p_true)
        brier += sum((p - (1.0 if label == true else 0.0)) ** 2
                     for label, p in probs.items())
        argmax_label, confidence = max(probs.items(), key=lambda item: item[1])
        if pred is not None and argmax_label == pred:
            argmax_matches_pred += 1
        index = min(max(math.ceil(confidence * 10) - 1, 0), 9)
        bins[index][0] += 1
        bins[index][1] += 1 if argmax_label == true else 0
        bins[index][2] += confidence
    ece = sum(
        (count / n) * abs(correct / count - conf_sum / count)
        for count, correct, conf_sum in bins if count
    )
    result = {
        "log_loss": log_loss / n,
        "brier": brier / n,
        "brier_mean_average_over_classes": (
            brier / n / len(rows[0][1]) if rows[0][1] else None),
        "ece": ece,
        "max_probability_row_sum_error": row_sum_error,
    }
    if rows and rows[0][2] is not None:
        result["argmax_matches_saved_pred_rate"] = argmax_matches_pred / n
    return result


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="", encoding="utf-8")
    return path.open("rt", newline="", encoding="utf-8")


def audit_prediction_csv(path: Path, candidates: dict, tolerance: float) -> dict:
    record = {"file": path.name, "status": "UNVERIFIED"}
    try:
        with open_text(path) as handle:
            reader = csv.DictReader(handle)
            fieldnames = reader.fieldnames or []
            rows = list(reader)
    except Exception as exc:
        record["reason"] = f"unreadable: {type(exc).__name__}: {exc}"
        return record
    record["rows"] = len(rows)
    record["columns"] = fieldnames
    label_column = next((c for c in LABEL_COLUMNS if c in fieldnames), None)
    models = prediction_models(fieldnames)
    if label_column is None or not models or not rows:
        record["reason"] = (
            "schema unclear: "
            f"label_column={label_column}, prediction_columns={[c for _, c in models]}"
        )
        return record
    record["label_column"] = label_column
    donor_column = next((c for c in DONOR_COLUMNS if c in fieldnames), None)
    group_columns = [c for c in GROUP_COLUMNS if c in fieldnames]
    record["donor_column"] = donor_column
    record["group_columns"] = group_columns
    labels = sorted({row[label_column] for row in rows})
    record["labels"] = labels

    groups = defaultdict(list)
    for row in rows:
        key = tuple(row[c] for c in group_columns)
        groups[key].append(row)

    results = []
    for key in sorted(groups):
        group_rows = groups[key]
        group = dict(zip(group_columns, key))
        for model, pred_column in models:
            pairs = [(row[label_column], row[pred_column]) for row in group_rows]
            metrics = classification_metrics(pairs)
            entry = {
                "group": group,
                "model": model,
                "pred_column": pred_column,
                "metrics": metrics,
                "comparison": compare_to_reported(metrics, candidates, tolerance),
            }
            # Saved correct-flag consistency, where such a column exists.
            correct_column = (
                "correct" if model == "primary"
                else f"{model}_correct"
            )
            if correct_column in fieldnames:
                agree = sum(
                    1 for row in group_rows
                    if (row[correct_column].strip().lower() == "true")
                    == (row[label_column] == row[pred_column])
                )
                entry["saved_correct_flag_agreement_rate"] = agree / len(group_rows)
            if donor_column:
                per_donor = {}
                donor_pairs = defaultdict(list)
                for row in group_rows:
                    donor_pairs[row[donor_column]].append(
                        (row[label_column], row[pred_column]))
                for donor in sorted(donor_pairs):
                    donor_metrics = classification_metrics(donor_pairs[donor])
                    per_donor[donor] = {
                        "n": donor_metrics["n"],
                        "accuracy": donor_metrics["accuracy"],
                    }
                accuracies = [v["accuracy"] for v in per_donor.values()]
                entry["per_donor"] = per_donor
                entry["donor_summary"] = {
                    "donors": len(per_donor),
                    "donor_mean_accuracy": sum(accuracies) / len(accuracies),
                    "donor_min_accuracy": min(accuracies),
                    "donor_max_accuracy": max(accuracies),
                }
            group_labels = sorted({row[label_column] for row in group_rows})
            prob_sets = probability_columns(fieldnames, model, group_labels)
            if prob_sets:
                entry["probability_metrics"] = {}
                for set_name, mapping in sorted(prob_sets.items()):
                    prob_rows = []
                    parse_error = None
                    for row in group_rows:
                        try:
                            probs = {label: float(row[col])
                                     for label, col in mapping.items()}
                        except (TypeError, ValueError) as exc:
                            parse_error = str(exc)
                            break
                        prob_rows.append((row[label_column], probs, row[pred_column]))
                    if parse_error:
                        entry["probability_metrics"][set_name] = {
                            "status": "UNVERIFIED",
                            "reason": f"non-numeric probability: {parse_error}",
                        }
                        continue
                    prob_metrics = probability_metrics(prob_rows)
                    comparison = compare_to_reported(
                        prob_metrics, candidates, tolerance)
                    annotate_brier_definition(
                        comparison, prob_metrics, candidates, tolerance)
                    entry["probability_metrics"][set_name] = {
                        "metrics": prob_metrics,
                        "comparison": comparison,
                    }
            results.append(entry)
    record["status"] = "RECOMPUTED"
    record["results"] = results
    return record


def audit_probability_npz(path: Path, candidates: dict, tolerance: float) -> dict:
    record = {"file": path.name, "status": "UNVERIFIED"}
    try:
        import numpy as np
    except ImportError:
        record["reason"] = "numpy not available to read NPZ"
        return record
    try:
        with np.load(path, allow_pickle=False) as archive:
            names = list(archive.files)
            arrays = {}
            unreadable = []
            for name in names:
                try:
                    arrays[name] = archive[name]
                except Exception as exc:
                    unreadable.append(f"{name}: {type(exc).__name__}")
            record["arrays"] = {
                name: {"shape": list(array.shape), "dtype": str(array.dtype)}
                for name, array in arrays.items()
            }
            if unreadable:
                record["unreadable_arrays"] = unreadable
            classes = None
            y_idx = None
            if "classes" in arrays:
                classes = [str(c) for c in arrays["classes"]]
            if "y_idx" in arrays and classes:
                y_idx = [int(v) for v in arrays["y_idx"]]
            elif "labels" in arrays and classes:
                index = {label: i for i, label in enumerate(classes)}
                labels = [str(v) for v in arrays["labels"]]
                if all(label in index for label in labels):
                    y_idx = [index[label] for label in labels]
            if y_idx is None or not classes:
                record["reason"] = (
                    "no y_idx/classes or labels/classes arrays; "
                    "row identity UNVERIFIED by this script")
                return record
            results = []
            skipped = []
            for name in names:
                array = arrays.get(name)
                if array is None or array.ndim != 2 \
                        or array.shape[0] != len(y_idx) \
                        or array.shape[1] != len(classes):
                    continue
                if not np.all(np.isfinite(array)):
                    skipped.append(f"{name}: non-finite values (inner-fold NaN rows)")
                    continue
                pairs = []
                prob_rows = []
                for i in range(len(y_idx)):
                    probs = {classes[j]: float(array[i, j])
                             for j in range(len(classes))}
                    pred = max(probs, key=probs.get)
                    true = classes[y_idx[i]]
                    pairs.append((true, pred))
                    prob_rows.append((true, probs, pred))
                metrics = classification_metrics(pairs)
                prob_metrics = probability_metrics(prob_rows)
                prob_comparison = compare_to_reported(
                    prob_metrics, candidates, tolerance)
                annotate_brier_definition(
                    prob_comparison, prob_metrics, candidates, tolerance)
                results.append({
                    "group": {},
                    "model": name,
                    "metrics": metrics,
                    "comparison": compare_to_reported(metrics, candidates, tolerance),
                    "probability_metrics": {
                        name: {"metrics": prob_metrics,
                               "comparison": prob_comparison}
                    },
                })
            if skipped:
                record["skipped_arrays"] = skipped
    except Exception as exc:
        record["reason"] = f"unreadable: {type(exc).__name__}: {exc}"
        return record
    if not results:
        record["reason"] = "no finite probability matrix matching labels/classes"
        return record
    record["status"] = "RECOMPUTED"
    record["results"] = results
    return record

def inventory_experiment(exp_dir: Path) -> dict:
    files = sorted(
        str(p.relative_to(exp_dir)) for p in exp_dir.rglob("*") if p.is_file()
    )
    names = {Path(f).name for f in files}
    inventory = {
        "files": len(files),
        "has_metrics_json": "metrics.json" in names,
        "has_experiment_metadata": "experiment_metadata.json" in names,
        "has_dataset_manifest": bool(
            names & {"dataset_manifest.json", "data_manifest.json"}),
        "has_model_manifest": "model_manifest.json" in names,
        "has_environment_record": bool(names & {"environment.txt", "environment.json"}),
        "has_analysis_report": "analysis_report.md" in names,
        "has_limitations": "limitations.md" in names,
        "has_audit": bool(names & {"audit.json", "audit.md"}),
        "has_sha256sums": any(
            n == "sha256sums.txt" or n.endswith(".sha256") for n in names),
        "has_fold_or_sampling_manifest": any(
            "fold_manifest" in n or "sampling_manifest" in n for n in names),
        "has_per_donor_table": any(
            "per_donor" in n or "breakdown_by_donor" in n
            or "donor_summary" in n for n in names),
        "prediction_files": [f for f in files if "prediction" in Path(f).name],
        "probability_npz_files": [
            f for f in files if "probabilit" in Path(f).name and f.endswith(".npz")],
        "embedding_files": [f for f in files if "embedding" in Path(f).name],
    }
    absent = []
    for flag, label in (
        ("has_metrics_json", "metrics.json"),
        ("has_experiment_metadata", "experiment_metadata.json"),
        ("has_dataset_manifest", "dataset/data manifest"),
        ("has_model_manifest", "model_manifest.json"),
        ("has_environment_record", "environment record"),
        ("has_analysis_report", "analysis_report.md"),
        ("has_limitations", "limitations.md"),
        ("has_audit", "audit record"),
        ("has_sha256sums", "sha256 checksum file"),
        ("has_fold_or_sampling_manifest", "fold/sampling manifest"),
        ("has_per_donor_table", "per-donor table"),
    ):
        if not inventory[flag]:
            absent.append(label)
    if not inventory["prediction_files"] and not inventory["probability_npz_files"]:
        absent.append("saved predictions/probabilities")
    inventory["absent_evidence_may_be_not_applicable"] = absent
    return inventory


def manifest_facts(exp_dir: Path) -> dict:
    """Dataset identity, checkpoint and seed facts stated in manifests."""
    facts = {"dataset_identity": [], "checkpoint": [], "seeds": [], "errors": []}
    seen = {key: set() for key in facts}
    for name in MANIFEST_NAMES:
        path = exp_dir / name
        if not path.is_file():
            continue
        data, error = load_json(path)
        if error:
            facts["errors"].append(f"{name}: {error}")
            continue
        for dotted, key, value in walk_leaves(data):
            lowered = key.lower()
            if lowered in ("dataset_id", "cohort") and isinstance(value, str):
                item = f"{name}:{dotted}={value[:200]}"
                bucket = "dataset_identity"
            elif lowered in ("revision", "checkpoint_sha256") \
                    and isinstance(value, (str, int)):
                item = f"{name}:{dotted}={value}"
                bucket = "checkpoint"
            elif (lowered == "seed" or lowered.endswith("_seed")) \
                    and isinstance(value, (str, int)):
                item = f"{name}:{dotted}={value}"
                bucket = "seeds"
            else:
                continue
            if item not in seen[bucket] and len(facts[bucket]) < 12:
                seen[bucket].add(item)
                facts[bucket].append(item)
    return facts


def ci_evidence(metrics) -> list:
    """Paths in metrics.json that state a CI/bootstrap/interval quantity.

    Presence is inventoried only. This script does not recompute bootstrap
    intervals, because the resampling unit, method and seed differ by
    experiment; intervals are therefore UNVERIFIED by this script.
    """
    paths = []
    if metrics is None:
        return paths
    for path, key, _ in walk_leaves(metrics):
        lowered = path.lower()
        if any(token in lowered for token in ("95ci", "_ci", "bootstrap", "interval")):
            paths.append(path)
    # Collapse per-donor/per-replicate expansions to their parent paths.
    collapsed = []
    for path in paths:
        parent = re.sub(r"\[[0-9]+\].*$", "", path)
        if parent not in collapsed:
            collapsed.append(parent)
    return collapsed[:40]


def audit_experiment(exp_dir: Path, root: Path, tolerance: float) -> dict:
    record = {
        "experiment": exp_dir.name,
        "inventory": inventory_experiment(exp_dir),
        "manifest_facts": manifest_facts(exp_dir),
        "sha256_verification": verify_sha256_files(exp_dir, root),
    }
    metrics = None
    metrics_path = exp_dir / "metrics.json"
    if metrics_path.is_file():
        metrics, error = load_json(metrics_path)
        if error:
            record["metrics_json_error"] = error
    record["ci_or_bootstrap_paths_in_metrics"] = ci_evidence(metrics)
    candidates = reported_metric_candidates(metrics)

    predictions = []
    for path in sorted(exp_dir.rglob("*")):
        if not path.is_file():
            continue
        name = path.name.lower()
        if "prediction" in name and (name.endswith(".csv") or name.endswith(".csv.gz")):
            result = audit_prediction_csv(path, candidates, tolerance)
            result["file"] = str(path.relative_to(exp_dir))
            predictions.append(result)
        elif "probabilit" in name and name.endswith(".npz"):
            result = audit_probability_npz(path, candidates, tolerance)
            result["file"] = str(path.relative_to(exp_dir))
            predictions.append(result)
    record["prediction_recomputation"] = predictions
    if not predictions:
        record["prediction_status"] = "UNVERIFIED_NO_SAVED_PREDICTIONS"
    elif any(p["status"] == "RECOMPUTED" for p in predictions):
        record["prediction_status"] = "RECOMPUTED_FROM_SAVED_PREDICTIONS"
    else:
        record["prediction_status"] = "UNVERIFIED_SCHEMA_OR_LABELS_MISSING"
    return record


def audit(root: Path, experiments_dir: Path, tolerance: float = 5e-7) -> dict:
    experiments = [
        audit_experiment(exp_dir, root, tolerance)
        for exp_dir in sorted(p for p in experiments_dir.iterdir() if p.is_dir())
    ]
    sha_counts = Counter(
        entry["status"]
        for exp in experiments for entry in exp["sha256_verification"]
    )
    comparison_counts = Counter()
    for exp in experiments:
        for prediction in exp["prediction_recomputation"]:
            for result in prediction.get("results", []):
                for comparison in result.get("comparison", {}).values():
                    comparison_counts[comparison["status"]] += 1
                for prob in result.get("probability_metrics", {}).values():
                    for comparison in prob.get("comparison", {}).values():
                        comparison_counts[comparison["status"]] += 1
    return {
        "audit": "saved-artifact reproducibility audit (no network)",
        "experiments_dir": str(experiments_dir),
        "tolerance": tolerance,
        "summary": {
            "experiment_dirs": len(experiments),
            "empty_experiment_dirs": [
                exp["experiment"] for exp in experiments
                if exp["inventory"]["files"] == 0
            ],
            "recomputed_from_saved_predictions": [
                exp["experiment"] for exp in experiments
                if exp["prediction_status"] == "RECOMPUTED_FROM_SAVED_PREDICTIONS"
            ],
            "unverified_no_saved_predictions": [
                exp["experiment"] for exp in experiments
                if exp["prediction_status"] == "UNVERIFIED_NO_SAVED_PREDICTIONS"
            ],
            "unverified_schema_or_labels_missing": [
                exp["experiment"] for exp in experiments
                if exp["prediction_status"] == "UNVERIFIED_SCHEMA_OR_LABELS_MISSING"
            ],
            "sha256_status_counts": dict(sorted(sha_counts.items())),
            "reported_value_comparison_counts": dict(sorted(comparison_counts.items())),
        },
        "experiments": experiments,
    }


def render_markdown(report: dict) -> str:
    summary = report["summary"]
    lines = [
        "# Saved-artifact reproducibility audit (generated)",
        "",
        f"Experiments directory: `{report['experiments_dir']}`. "
        f"Tolerance: {report['tolerance']}. No network was used.",
        "",
        "REPRODUCED means a recomputed value matches the closest same-named "
        "value in metrics.json within tolerance. MISMATCH_OR_UNMAPPED means "
        "no reported value is that close; it needs arm mapping by a human "
        "before it can be called a discrepancy. UNVERIFIED means the saved "
        "artifacts do not allow recomputation. Bootstrap intervals are "
        "inventoried, not recomputed, so they are UNVERIFIED by this script.",
        "",
        f"- Experiment directories: {summary['experiment_dirs']}",
        f"- Empty directories: {summary['empty_experiment_dirs'] or 'none'}",
        f"- SHA-256 status counts: {summary['sha256_status_counts']}",
        f"- Reported-value comparison counts: "
        f"{summary['reported_value_comparison_counts']}",
        "",
        "| Experiment | Files | Predictions | SHA-256 entries | Absent evidence (may be N/A) |",
        "|---|---:|---|---:|---|",
    ]
    for exp in report["experiments"]:
        inventory = exp["inventory"]
        sha = Counter(e["status"] for e in exp["sha256_verification"])
        sha_text = ", ".join(f"{k} {v}" for k, v in sorted(sha.items())) or "none"
        lines.append(
            f"| {exp['experiment']} | {inventory['files']} | "
            f"{exp['prediction_status']} | {sha_text} | "
            f"{'; '.join(inventory['absent_evidence_may_be_not_applicable']) or 'none'} |"
        )
    lines += ["", "## Recomputed headline values", ""]
    for exp in report["experiments"]:
        lines.append(f"### {exp['experiment']}")
        lines.append("")
        facts = exp["manifest_facts"]
        for label, key in (("Dataset", "dataset_identity"),
                           ("Checkpoint", "checkpoint"), ("Seeds", "seeds")):
            if facts[key]:
                lines.append(f"- {label}: " + "; ".join(facts[key][:6]))
        if exp["ci_or_bootstrap_paths_in_metrics"]:
            lines.append(
                "- CI/bootstrap paths in metrics.json (UNVERIFIED by this "
                "script): " + ", ".join(exp["ci_or_bootstrap_paths_in_metrics"][:8]))
        sha_bad = [e for e in exp["sha256_verification"] if e["status"] != "OK"]
        for entry in sha_bad:
            lines.append(f"- SHA-256 {entry['status']}: {entry.get('entry', entry)}")
        if not exp["prediction_recomputation"]:
            lines.append("- Predictions: UNVERIFIED, none saved.")
        for prediction in exp["prediction_recomputation"]:
            if prediction["status"] != "RECOMPUTED":
                lines.append(
                    f"- {prediction['file']}: UNVERIFIED "
                    f"({prediction.get('reason', 'no reason recorded')})")
                continue
            lines.append(f"- {prediction['file']} ({prediction.get('rows', '?')} rows):")
            for result in prediction["results"]:
                group = ", ".join(f"{k}={v}" for k, v in result["group"].items())
                metrics = result["metrics"]
                accuracy_cmp = result["comparison"].get("accuracy", {})
                donor = result.get("donor_summary", {})
                donor_text = (
                    f", donors {donor['donors']}, donor-mean accuracy "
                    f"{donor['donor_mean_accuracy']:.4f}" if donor else "")
                lines.append(
                    f"  - {group + ' ' if group else ''}{result['model']}: "
                    f"n={metrics['n']}, accuracy {metrics['accuracy']:.4f} "
                    f"({accuracy_cmp.get('status', 'UNVERIFIED')}"
                    + (f", reported {accuracy_cmp['reported_path']}="
                       f"{accuracy_cmp['reported_value']:.4f}"
                       if "reported_value" in accuracy_cmp else "")
                    + f"), balanced {metrics['balanced_accuracy']:.4f}, "
                    f"macro F1 {metrics['macro_f1']:.4f}{donor_text}")
        lines.append("")
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="repository root (default: parent of scripts/)")
    parser.add_argument("--experiments-dir", type=Path, default=None,
                        help="directory of experiment dirs (default: <root>/experiments)")
    parser.add_argument("--out-json", type=Path, default=None,
                        help="write JSON report to this path")
    parser.add_argument("--out-md", type=Path, default=None,
                        help="write Markdown report to this path")
    parser.add_argument("--tolerance", type=float, default=5e-7,
                        help="absolute tolerance for REPRODUCED (default 5e-7)")
    args = parser.parse_args(argv)
    experiments_dir = args.experiments_dir or (args.root / "experiments")
    if not experiments_dir.is_dir():
        print(f"experiments directory not found: {experiments_dir}", file=sys.stderr)
        return 2
    report = audit(args.root, experiments_dir, args.tolerance)
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.out_md:
        args.out_md.parent.mkdir(parents=True, exist_ok=True)
        args.out_md.write_text(render_markdown(report), encoding="utf-8")
    if not args.out_json and not args.out_md:
        print(render_markdown(report))
    else:
        print(json.dumps(report["summary"], indent=2))
    sha_bad = any(
        entry["status"] in ("MISMATCH", "MISSING_FILE")
        for exp in report["experiments"] for entry in exp["sha256_verification"]
    )
    return 1 if sha_bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
