#!/usr/bin/env python3
"""CB022: corrected rerun of CB-009 calibration and conformal prediction.

Preregistration: docs/preregistrations/cb022_cb009_corrected_conformal_rerun.md
Historical CB-009 artifacts are read only. The only intended numeric change
is the fixed split conformal order statistic in scripts/run_cb009.py.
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.experiment import log_normalize  # noqa: E402
from cellboundary.metrics import classification_metrics  # noqa: E402
from cellboundary.pilot import load_pilot  # noqa: E402

OUT = ROOT / "experiments/CB-022-cb009-corrected-conformal-rerun"
HIST = ROOT / "experiments/CB-009"
PREREG = ROOT / "docs/preregistrations/cb022_cb009_corrected_conformal_rerun.md"
COHORTS = ["kang", "wilk"]
METHODS = ["geneformer", "logistic"]


def _load_fixed():
    spec = importlib.util.spec_from_file_location(
        "run_cb009_fixed", ROOT / "scripts/run_cb009.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cb009 = _load_fixed()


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


def json_number(x):
    return float(x) if np.isfinite(x) else "inf"


def environment_text():
    import scipy
    import sklearn
    return "\n".join([
        f"python={sys.version.split()[0]}", f"platform={platform.platform()}",
        f"cpu_count={os.cpu_count()}", f"numpy={np.__version__}",
        f"pandas={pd.__version__}", f"scipy={scipy.__version__}",
        f"scikit_learn={sklearn.__version__}"]) + "\n"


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


def audit_order_statistic(scores, alpha):
    """Independent conformal rank implementation for audit recomputation.

    Deliberately does not call the fixed conformal_quantile, so a defect in
    that function cannot validate itself.
    """
    scores = np.sort(np.asarray(scores, dtype=np.float64))
    n = len(scores)
    k = int(np.ceil((n + 1) * (1 - alpha) - 1e-12))
    if k > n:
        return float("inf")
    return float(scores[max(k, 1) - 1])


def main():
    started = datetime.now(timezone.utc).isoformat()
    t0 = time.time()
    log = []

    def say(s):
        print(s, flush=True)
        log.append(str(s))

    OUT.mkdir(parents=True, exist_ok=True)
    say(f"CB022 started {started}")
    say(f"preregistration sha256 {sha256(PREREG)}")

    hist_metrics = json.loads((HIST / "metrics.json").read_text())
    hist_hashes_before = {name: sha256(HIST / name) for name in
                          ["metrics.json", "analysis_report.md",
                           "experiment_metadata.json", "dataset_manifest.json",
                           "model_manifest.json", "run.log"]}

    results, fold_manifest, npz_arrays, pred_frames, cell_frames = {}, {}, {}, [], []
    cohort_info = {}
    for cohort in COHORTS:
        d = load_pilot(cohort)
        d["Xlog"] = log_normalize(d["X"])
        classes = np.array(sorted(set(d["y"])))
        y_idx = np.searchsorted(classes, d["y"])
        donors = d["donors"]
        cohort_info[cohort] = {"n": int(len(y_idx)), "classes": classes.tolist(),
                               "donors": sorted(set(donors.tolist())),
                               "pilot_manifest": d["manifest"]}
        cell_frames.append(pd.DataFrame({
            "cohort": cohort, "pilot_row": np.arange(len(y_idx)),
            "donor": donors, "label": d["y"]}))
        npz_arrays[f"{cohort}_classes"] = np.array(classes, dtype=str)
        npz_arrays[f"{cohort}_labels"] = np.array(d["y"], dtype=str)
        npz_arrays[f"{cohort}_label_indices"] = y_idx
        npz_arrays[f"{cohort}_donors"] = np.array(donors, dtype=str)
        results[cohort], fold_manifest[cohort] = {}, {}
        splits = cb009.nested_donor_splits(donors)
        for method in METHODS:
            raw = np.zeros((len(y_idx), len(classes)))
            scaled = np.zeros_like(raw)
            marginal_set = np.zeros_like(raw, dtype=bool)
            mondrian_set = np.zeros_like(raw, dtype=bool)
            temps, quantiles, mondrian_quantiles = {}, {}, {}
            fold_rows = []
            for outer, te, tr, inner_folds in splits:
                val_proba, val_y, val_donors = [], [], []
                inner_rows = []
                for inner, itr, ite in inner_folds:
                    val_proba.append(cb009.fit_predict(method, d, itr, ite, classes))
                    val_y.append(y_idx[ite])
                    val_donors.append(donors[ite])
                    inner_rows.append({
                        "inner_donor": str(inner),
                        "train_donors": sorted(set(donors[itr].tolist())),
                        "n_train": int(len(itr)), "n_validation": int(len(ite))})
                val_proba = np.vstack(val_proba)
                val_y = np.concatenate(val_y)
                val_donors = np.concatenate(val_donors)
                temperature = cb009.fit_temperature(val_proba, val_y)
                temps[outer] = temperature
                p = cb009.fit_predict(method, d, tr, te, classes)
                raw[te] = p
                scaled[te] = cb009.temperature_scale(p, temperature)
                val_scaled = cb009.temperature_scale(val_proba, temperature)
                scores = 1 - val_scaled[np.arange(len(val_y)), val_y]
                q = cb009.conformal_quantile(scores, cb009.CFG["alpha"])
                quantiles[outer] = q
                in_set = (1 - scaled[te]) <= q
                marginal_set[te] = in_set
                q_by_class = {}
                for ci, c in enumerate(classes):
                    s = scores[val_y == ci]
                    q_by_class[c] = cb009.conformal_quantile(
                        s, cb009.CFG["alpha"]) if len(s) >= 20 else q
                mondrian_quantiles[outer] = q_by_class
                m_set = np.column_stack([
                    (1 - scaled[te][:, ci]) <= q_by_class[c]
                    for ci, c in enumerate(classes)])
                mondrian_set[te] = m_set
                key = f"{cohort}_{method}_outer_{outer}"
                npz_arrays[f"{key}_val_proba_raw"] = val_proba
                npz_arrays[f"{key}_val_label_indices"] = val_y
                npz_arrays[f"{key}_val_donors"] = np.array(val_donors, dtype=str)
                fold_rows.append({
                    "outer_donor": str(outer),
                    "train_donors": sorted(set(donors[tr].tolist())),
                    "n_train": int(len(tr)), "n_test": int(len(te)),
                    "inner_folds": inner_rows,
                    "temperature": float(temperature),
                    "marginal_quantile": json_number(q),
                    "mondrian_quantiles": {c: json_number(v)
                                           for c, v in q_by_class.items()},
                    "mondrian_calibration_counts": {
                        c: int((val_y == ci).sum())
                        for ci, c in enumerate(classes)}})
                say(f"{cohort} {method} outer {outer} T={temperature:.3f} q={q:.6f}")
            covered = marginal_set[np.arange(len(y_idx)), y_idx]
            sizes = marginal_set.sum(1)
            m_covered = mondrian_set[np.arange(len(y_idx)), y_idx]
            m_sizes = mondrian_set.sum(1)
            per_class_cov = {}
            for ci, c in enumerate(classes):
                m = y_idx == ci
                per_class_cov[c] = float(m_covered[m].mean()) if m.sum() else None
            row = {"raw": classification_metrics(y_idx, raw),
                   "temperature_scaled": classification_metrics(y_idx, scaled),
                   "temperatures_by_outer_donor": temps,
                   "quantiles_by_outer_donor": {
                       o: json_number(q) for o, q in quantiles.items()},
                   "mondrian_quantiles_by_outer_donor": {
                       o: {c: json_number(v) for c, v in qs.items()}
                       for o, qs in mondrian_quantiles.items()},
                   "conformal_90": {
                       "empirical_coverage": float(covered.mean()),
                       "mean_set_size": float(sizes.mean()),
                       "singleton_rate": float((sizes == 1).mean()),
                       "empty_rate": float((sizes == 0).mean())},
                   "mondrian_conformal_90": {
                       "empirical_coverage": float(m_covered.mean()),
                       "mean_set_size": float(m_sizes.mean()),
                       "per_class_coverage": per_class_cov}}
            results[cohort][method] = row
            fold_manifest[cohort][method] = fold_rows
            prefix = f"{cohort}_{method}"
            npz_arrays[f"{prefix}_proba_raw"] = raw
            npz_arrays[f"{prefix}_proba_temperature_scaled"] = scaled
            npz_arrays[f"{prefix}_marginal_set"] = marginal_set
            npz_arrays[f"{prefix}_mondrian_set"] = mondrian_set
            npz_arrays[f"{prefix}_marginal_covered"] = covered
            npz_arrays[f"{prefix}_mondrian_covered"] = m_covered
            frame = pd.DataFrame({
                "cohort": cohort, "method": method,
                "pilot_row": np.arange(len(y_idx)), "donor": donors,
                "label": d["y"],
                "predicted_label_raw": classes[raw.argmax(1)],
                "predicted_label_scaled": classes[scaled.argmax(1)],
                "marginal_set_size": sizes, "marginal_covered": covered,
                "mondrian_set_size": m_sizes, "mondrian_covered": m_covered})
            for ci, c in enumerate(classes):
                frame[f"prob_raw_{c}"] = raw[:, ci]
                frame[f"prob_scaled_{c}"] = scaled[:, ci]
                frame[f"in_marginal_set_{c}"] = marginal_set[:, ci]
                frame[f"in_mondrian_set_{c}"] = mondrian_set[:, ci]
            pred_frames.append(frame)
            say(f"{cohort} {method}: raw ECE {row['raw']['ece']:.4f} scaled ECE "
                f"{row['temperature_scaled']['ece']:.4f} conformal cov "
                f"{row['conformal_90']['empirical_coverage']:.4f} size "
                f"{row['conformal_90']['mean_set_size']:.4f} mondrian cov "
                f"{row['mondrian_conformal_90']['empirical_coverage']:.4f} "
                f"size {row['mondrian_conformal_90']['mean_set_size']:.4f}")

    comparison = {"historical_experiment": "CB-009",
                  "historical_metrics_sha256": hist_hashes_before["metrics.json"],
                  "cohorts": {},
                  "disclosed_changes": [
                      "Conformal quantile now returns the kth smallest "
                      "calibration score with k = ceil((n + 1) * (1 - "
                      "alpha)); historical np.quantile at level k/n with "
                      "method higher returned the (k + 1)th smallest score, "
                      "one rank more conservative, for both marginal and "
                      "Mondrian quantiles.",
                      "Other fixed code changes are input validation and "
                      "explicit nested split construction. Geneformer "
                      "embedding head path uses float64 and can shift "
                      "Geneformer metrics and temperatures. This shift "
                      "was disclosed before CB022 execution.",
                      "Full raw and scaled probabilities, inner validation "
                      "probabilities, prediction sets, quantiles, fold "
                      "manifest, audit recomputation, and hashes are saved; "
                      "historical CB-009 saved no probability matrices."]}
    for cohort in COHORTS:
        comparison["cohorts"][cohort] = {}
        for method in METHODS:
            r, h = results[cohort][method], hist_metrics[cohort][method]
            comparison["cohorts"][cohort][method] = {
                "raw_accuracy": diff(r["raw"]["accuracy"], h["raw"]["accuracy"]),
                "raw_ece": diff(r["raw"]["ece"], h["raw"]["ece"]),
                "temperature_scaled_ece": diff(
                    r["temperature_scaled"]["ece"], h["temperature_scaled"]["ece"]),
                "temperatures_max_abs_difference": float(max(
                    abs(r["temperatures_by_outer_donor"][o]
                        - h["temperatures_by_outer_donor"][o])
                    for o in h["temperatures_by_outer_donor"])),
                "conformal_90": {k: diff(r["conformal_90"][k], h["conformal_90"][k])
                                 for k in h["conformal_90"]},
                "mondrian_conformal_90": {
                    "empirical_coverage": diff(
                        r["mondrian_conformal_90"]["empirical_coverage"],
                        h["mondrian_conformal_90"]["empirical_coverage"]),
                    "mean_set_size": diff(
                        r["mondrian_conformal_90"]["mean_set_size"],
                        h["mondrian_conformal_90"]["mean_set_size"]),
                    "per_class_coverage": {
                        c: diff(r["mondrian_conformal_90"]["per_class_coverage"][c],
                                h["mondrian_conformal_90"]["per_class_coverage"][c])
                        for c in h["mondrian_conformal_90"]["per_class_coverage"]}}}

    write_json(OUT / "metrics.json", results)
    write_json(OUT / "historical_comparison.json", comparison)
    write_json(OUT / "fold_manifest.json", fold_manifest)
    pd.concat(cell_frames, ignore_index=True).to_csv(
        OUT / "cell_manifest.csv.gz", index=False, compression="gzip")
    np.savez_compressed(OUT / "probabilities_full.npz", **npz_arrays)
    pd.concat(pred_frames, ignore_index=True).to_csv(
        OUT / "predictions_full_probabilities.csv.gz", index=False,
        compression="gzip")

    input_hashes = {
        "preregistration_sha256": sha256(PREREG),
        "script_sha256": sha256(Path(__file__)),
        "fixed_cb009_script_sha256": sha256(ROOT / "scripts/run_cb009.py"),
        "embeddings_pilot_sha256": sha256(
            ROOT / "experiments/CB-004/embeddings_pilot.npz"),
        "historical_hashes": hist_hashes_before}
    write_json(OUT / "dataset_manifest.json", {
        "cells": "CB-004 pilot cells both cohorts, existing real data and "
                 "embeddings, identical selection to historical CB-009",
        "cohorts": cohort_info,
        "calibration": "inner donor rotation only; outer donor untouched",
        **input_hashes})
    write_json(OUT / "model_manifest.json", {
        "models": "Geneformer frozen head and logistic counts, CB-004 protocol",
        "new_inference": False,
        "conformal": "alpha 0.10, score 1 minus true class probability after "
                     "temperature scaling, corrected kth order statistic "
                     "quantile, Mondrian fallback below 20 calibration scores",
        **input_hashes})

    write_sha256sums(OUT)

    # Audit recomputation from saved artifacts reloaded from disk.
    checks = {}

    def check(name, ok, detail):
        checks[name] = {"pass": bool(ok), "detail": detail}
        say(f"audit {name}: {'PASS' if ok else 'FAIL'} {detail}")

    saved = json.loads((OUT / "metrics.json").read_text())
    saved_folds = json.loads((OUT / "fold_manifest.json").read_text())
    max_prob_err = max_scaled_err = max_q_err = max_cov_err = 0.0
    donor_disjoint = True
    with np.load(OUT / "probabilities_full.npz") as z:
        for cohort in COHORTS:
            classes = z[f"{cohort}_classes"]
            y_idx = z[f"{cohort}_label_indices"]
            donors = z[f"{cohort}_donors"]
            for method in METHODS:
                raw = z[f"{cohort}_{method}_proba_raw"]
                scaled = z[f"{cohort}_{method}_proba_temperature_scaled"]
                max_prob_err = max(max_prob_err, float(np.abs(raw.sum(1) - 1).max()),
                                   float(np.abs(scaled.sum(1) - 1).max()))
                assert np.isfinite(raw).all() and np.isfinite(scaled).all()
                marginal_set = np.zeros_like(raw, dtype=bool)
                mondrian_set = np.zeros_like(raw, dtype=bool)
                for fold in saved_folds[cohort][method]:
                    outer = fold["outer_donor"]
                    if outer in fold["train_donors"]:
                        donor_disjoint = False
                    for inner in fold["inner_folds"]:
                        if outer in inner["train_donors"] or \
                                inner["inner_donor"] in inner["train_donors"]:
                            donor_disjoint = False
                    temperature = fold["temperature"]
                    te = np.where(donors == outer)[0]
                    recomputed_scaled = cb009.temperature_scale(raw[te], temperature)
                    max_scaled_err = max(max_scaled_err, float(
                        np.abs(recomputed_scaled - scaled[te]).max()))
                    key = f"{cohort}_{method}_outer_{outer}"
                    val_raw = z[f"{key}_val_proba_raw"]
                    val_y = z[f"{key}_val_label_indices"]
                    val_scaled = cb009.temperature_scale(val_raw, temperature)
                    scores = 1 - val_scaled[np.arange(len(val_y)), val_y]
                    q = audit_order_statistic(scores, cb009.CFG["alpha"])
                    max_q_err = max(max_q_err, abs(q - fold["marginal_quantile"]))
                    marginal_set[te] = (1 - scaled[te]) <= q
                    q_by_class = []
                    for ci, c in enumerate(classes):
                        s = scores[val_y == ci]
                        qc = audit_order_statistic(s, cb009.CFG["alpha"]) \
                            if len(s) >= 20 else q
                        max_q_err = max(max_q_err, abs(
                            qc - fold["mondrian_quantiles"][c]))
                        q_by_class.append(qc)
                    mondrian_set[te] = np.column_stack([
                        (1 - scaled[te][:, ci]) <= q_by_class[ci]
                        for ci in range(len(classes))])
                for name, pred_set, saved_key in [
                        ("conformal_90", marginal_set, "marginal"),
                        ("mondrian_conformal_90", mondrian_set, "mondrian")]:
                    saved_set = z[f"{cohort}_{method}_{saved_key}_set"]
                    assert np.array_equal(pred_set, saved_set), \
                        f"{cohort} {method} {saved_key} set mismatch"
                    covered = pred_set[np.arange(len(y_idx)), y_idx]
                    sizes = pred_set.sum(1)
                    ref = saved[cohort][method][name]
                    max_cov_err = max(
                        max_cov_err,
                        abs(float(covered.mean()) - ref["empirical_coverage"]),
                        abs(float(sizes.mean()) - ref["mean_set_size"]))
                    if name == "conformal_90":
                        max_cov_err = max(
                            max_cov_err,
                            abs(float((sizes == 1).mean()) - ref["singleton_rate"]),
                            abs(float((sizes == 0).mean()) - ref["empty_rate"]))
                    else:
                        for ci, c in enumerate(classes):
                            m = y_idx == ci
                            max_cov_err = max(max_cov_err, abs(
                                float(covered[m].mean())
                                - ref["per_class_coverage"][c]))
    check("probability_rows", max_prob_err < 1e-9,
          f"max row sum error {max_prob_err:.3e}")
    check("temperature_scaling_recompute", max_scaled_err < 1e-9,
          f"max error {max_scaled_err:.3e}")
    check("quantile_recompute_independent", max_q_err < 1e-12,
          f"max error {max_q_err:.3e}")
    check("coverage_recompute", max_cov_err < 1e-9, f"max error {max_cov_err:.3e}")
    check("donor_disjoint_folds", donor_disjoint,
          "outer donor absent from train and inner folds; inner donor "
          "absent from its own train fold")
    def unchanged_max(method):
        return max(
            max(comparison["cohorts"][c][method]["raw_accuracy"]["abs_difference"],
                comparison["cohorts"][c][method]["raw_ece"]["abs_difference"],
                comparison["cohorts"][c][method]["temperature_scaled_ece"]["abs_difference"],
                comparison["cohorts"][c][method]["temperatures_max_abs_difference"])
            for c in COHORTS)
    logistic_max = unchanged_max("logistic")
    geneformer_max = unchanged_max("geneformer")
    check("logistic_unchanged_parts_reproduce_historical", logistic_max <= 1e-6,
          f"max logistic raw ECE temperature difference {logistic_max:.3e}")
    check("geneformer_float64_shift_bounded_and_disclosed", geneformer_max <= 0.02,
          f"max Geneformer raw ECE temperature difference {geneformer_max:.3e}")
    monotone = all(
        comparison["cohorts"][c][m]["conformal_90"]["empirical_coverage"]
        ["difference_corrected_minus_historical"] <= 1e-12
        and comparison["cohorts"][c][m]["conformal_90"]["mean_set_size"]
        ["difference_corrected_minus_historical"] <= 1e-12
        and comparison["cohorts"][c][m]["mondrian_conformal_90"]
        ["empirical_coverage"]["difference_corrected_minus_historical"] <= 1e-12
        and comparison["cohorts"][c][m]["mondrian_conformal_90"]
        ["mean_set_size"]["difference_corrected_minus_historical"] <= 1e-12
        for c in COHORTS for m in METHODS)
    check("corrected_sets_not_larger_than_historical", monotone,
          "corrected coverage and mean set size no larger than historical "
          "in every cohort and method")
    hist_hashes_after = {name: sha256(HIST / name) for name in hist_hashes_before}
    check("historical_preserved", hist_hashes_after == hist_hashes_before,
          "CB-009 artifacts byte identical")
    bad_sums = verify_sha256sums(OUT)
    check("sha256sums_provisional", not bad_sums, f"mismatches {bad_sums}")

    verdict = "PASS" if all(c["pass"] for c in checks.values()) else "FAIL"
    audit = {"experiment_id": "CB-022", "verdict": verdict, "checks": checks,
             "note": "Final sha256sums.txt is regenerated after audit, report, "
                     "and execution log are written and verified by the "
                     "script after writing; result is printed to stdout."}
    write_json(OUT / "audit.json", audit)
    (OUT / "audit.md").write_text(
        "# CB022 audit\n\nVerdict: " + verdict + "\n\n"
        + "\n".join(f"- {k}: {'PASS' if v['pass'] else 'FAIL'} {v['detail']}"
                    for k, v in checks.items()) + "\n")

    def fmt(cohort, method):
        r = results[cohort][method]
        h = hist_metrics[cohort][method]
        return (f"ECE {r['raw']['ece']:.4f} to {r['temperature_scaled']['ece']:.4f} "
                f"after temperature, corrected conformal coverage "
                f"{r['conformal_90']['empirical_coverage']:.4f} mean set size "
                f"{r['conformal_90']['mean_set_size']:.4f} (historical "
                f"{h['conformal_90']['empirical_coverage']:.4f} and "
                f"{h['conformal_90']['mean_set_size']:.4f}), corrected Mondrian "
                f"coverage {r['mondrian_conformal_90']['empirical_coverage']:.4f} "
                f"size {r['mondrian_conformal_90']['mean_set_size']:.4f} "
                f"(historical {h['mondrian_conformal_90']['empirical_coverage']:.4f} "
                f"and {h['mondrian_conformal_90']['mean_set_size']:.4f})")

    report = f"""# CB022 analysis report: corrected CB009 conformal rerun

## Status
Corrected rerun under preregistration docs/preregistrations/cb022_cb009_corrected_conformal_rerun.md (SHA256 {sha256(PREREG)}), registered before execution. Historical CB-009 and CB020 artifacts are preserved unchanged with flaws and FAIL verdict disclosed. Audit verdict {verdict}.

## Flaw and correction
Historical CB-009 took np.quantile at level k/n with method higher, returning the (k + 1)th smallest calibration score, one rank more conservative than the finite sample correction k = ceil((n + 1) * (1 - alpha)). CB022 returns the kth smallest score directly for marginal and Mondrian quantiles. Geneformer head path float64 shift was disclosed before execution. Logistic unchanged parts serve as exact reproduction check. Geneformer shift is bounded by preregistered rule and reported in historical_comparison.json.

## Method
Nested leave one donor out on identical CB-004 pilot cells in both cohorts, existing Geneformer embeddings, inner donor rotation for temperature fitting and conformal calibration, outer donor untouched until evaluation. Score is 1 minus true class probability after temperature scaling, nominal 90 percent coverage, Mondrian class conditional quantiles with the historical fallback below 20 calibration scores. Both Geneformer head and logistic baseline.

## Results
Kang Geneformer: {fmt('kang', 'geneformer')}.
Kang logistic: {fmt('kang', 'logistic')}.
Wilk Geneformer: {fmt('wilk', 'geneformer')}.
Wilk logistic: {fmt('wilk', 'logistic')}.

Per class Mondrian coverage, temperatures, and quantiles by outer donor are in metrics.json and fold_manifest.json. Full raw and scaled probabilities, inner validation probabilities, and prediction sets are in probabilities_full.npz and predictions_full_probabilities.csv.gz.

## Interpretation
Corrected coverage against the 90 percent nominal level, read from the table above, is the valid statement for this design. Historical coverage was computed with systematically larger sets and must not be quoted for the stated design. Coverage near nominal on held out donors means donor exchangeability holds well enough here for marginal guarantees; systematic under coverage quantifies donor shift breaking exchangeability, and per class Mondrian gaps show which classes pay for it.

## Limitations
Pilot cap sampling changes class balance, so coverage is for the pilot distribution. Inner validation heads train on fewer donors than the outer head, making calibration scores slightly pessimistic. One alpha level. Empty prediction sets remain possible under this score and are reported in metrics.json.

## Next
Conformal under IFN beta perturbation and class conditional selective abstention using CB-008 geometry remain follow ups, each needing its own preregistration.
"""
    (OUT / "analysis_report.md").write_text(report)
    runtime = time.time() - t0
    write_json(OUT / "experiment_metadata.json", {
        "experiment_id": "CB-022",
        "title": "Corrected CB009 conformal rerun",
        "historical_experiment": "CB-009",
        "started_utc": started, "runtime_seconds": runtime,
        "config": cb009.CFG, "hardware": "CPU only, no GPU",
        "audit_verdict": verdict,
        "preregistered_before_execution": True, **input_hashes})
    (OUT / "environment.txt").write_text(environment_text())
    say(f"Completed in {runtime:.1f}s audit {verdict}")
    (OUT / "run.log").write_text("\n".join(log) + "\n")
    write_sha256sums(OUT)
    bad = verify_sha256sums(OUT)
    print(f"sha256sums final verification mismatches: {bad}", flush=True)
    if bad or verdict != "PASS":
        raise SystemExit(f"CB022 finished with audit {verdict}, sums mismatches {bad}")


if __name__ == "__main__":
    main()
