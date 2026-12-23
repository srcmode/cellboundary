#!/usr/bin/env python3
"""Independent stats review of CB024-R1 from saved probabilities only.

Plan frozen in experiments/CB-024-R1-aida-confirmatory/
reproducibility_review/stats_plan.md before this script was run.
No model extraction, no download, no spend, no push, no publication.
"""
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "CB-024-R1-aida-confirmatory"
OUT = EXP / "reproducibility_review"
METHODS = ("scgpt", "geneformer", "logistic")
PRIMARY = ("scgpt", "geneformer")
SEED = 20261222
TOL = 1e-12


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pct(x, q):
    return float(np.percentile(x, q, method="linear"))


def ece_from_bins(n, conf_sum, correct_sum):
    total = n.sum()
    mask = n > 0
    gaps = np.abs(correct_sum[mask] / n[mask] - conf_sum[mask] / n[mask])
    return float(np.sum((n[mask] / total) * gaps))


def bin_index(conf, nbins):
    idx = np.minimum((conf * nbins).astype(int), nbins - 1)
    return np.maximum(idx, 0)


def basic_metrics(y, proba):
    pred = proba.argmax(1)
    conf = proba.max(1)
    correct = pred == y
    recalls, f1s = [], []
    for c in range(8):
        tp = int(np.sum((y == c) & (pred == c)))
        fn = int(np.sum((y == c) & (pred != c)))
        fp = int(np.sum((y != c) & (pred == c)))
        recall = tp / (tp + fn) if tp + fn else 0.0
        precision = tp / (tp + fp) if tp + fp else 0.0
        recalls.append(recall)
        f1s.append(2 * precision * recall / (precision + recall)
                   if precision + recall else 0.0)
    one = np.eye(8)[y]
    bins = []
    bidx = bin_index(conf, 10)
    for b in range(10):
        m = bidx == b
        if m.sum():
            bins.append({"bin": b, "n": int(m.sum()),
                         "mean_confidence": float(conf[m].mean()),
                         "accuracy": float(correct[m].mean()),
                         "signed_gap_accuracy_minus_confidence":
                             float(correct[m].mean() - conf[m].mean())})
        else:
            bins.append({"bin": b, "n": 0, "mean_confidence": None,
                         "accuracy": None,
                         "signed_gap_accuracy_minus_confidence": None})
    n_b = np.array([b["n"] for b in bins], float)
    conf_b = np.array([0.0 if b["n"] == 0 else
                       b["mean_confidence"] * b["n"] for b in bins])
    corr_b = np.array([0.0 if b["n"] == 0 else
                       b["accuracy"] * b["n"] for b in bins])
    # Error detection AUROC with average ranks, AUPRC grouped thresholds.
    score = 1.0 - conf
    order = np.argsort(score, kind="stable")
    ranks = np.empty(len(score), float)
    ss = score[order]
    i = 0
    while i < len(score):
        j = i + 1
        while j < len(score) and ss[j] == ss[i]:
            j += 1
        ranks[order[i:j]] = (i + 1 + j) / 2
        i = j
    pos = ~correct
    auroc = float((ranks[pos].sum() - pos.sum() * (pos.sum() + 1) / 2)
                  / (pos.sum() * (~pos).sum()))
    thresholds = np.unique(score)[::-1]
    prev_recall, area = 0.0, 0.0
    for t in thresholds:
        pred_pos = score >= t
        tp = int(np.sum(pred_pos & pos))
        fp = int(np.sum(pred_pos & ~pos))
        recall = tp / pos.sum()
        precision = tp / (tp + fp) if tp + fp else 0.0
        area += (recall - prev_recall) * precision
        prev_recall = recall
    selective = {}
    for cov in (0.8, 0.9):
        k = int(np.ceil(cov * len(y)))
        idx = np.lexsort((np.arange(len(y)), -conf))[:k]
        selective[str(cov)] = float(correct[idx].mean())
    confusion = np.zeros((8, 8), int)
    for t_, g_ in zip(y, pred):
        confusion[t_, g_] += 1
    return {
        "accuracy": float(correct.mean()),
        "balanced_accuracy": float(np.mean(recalls)),
        "macro_f1": float(np.mean(f1s)),
        "log_loss": float(-np.mean(np.log(
            np.clip(proba[np.arange(len(y)), y], 1e-15, None)))),
        "brier": float(np.sum((proba - one) ** 2) / (len(y) * 8)),
        "ece": ece_from_bins(n_b, conf_b, corr_b),
        "calibration_bins": bins,
        "error_detection_auroc": auroc,
        "error_detection_auprc": float(area),
        "selective_accuracy": selective,
        "confidence_saturation_exact_1_share": float(np.mean(conf == 1.0)),
        "confidence_saturation_exact_1_n": int(np.sum(conf == 1.0)),
        "confidence_saturation_exact_1_errors":
            int(np.sum((conf == 1.0) & ~correct)),
        "confusion_matrix_rows_true_cols_pred": confusion.tolist(),
        "mean_confidence": float(conf.mean()),
        "mean_confidence_minus_accuracy":
            float(conf.mean() - correct.mean()),
        "errors": int(np.sum(~correct)),
    }


def calibration_variants(y, proba):
    pred = proba.argmax(1)
    conf = proba.max(1)
    correct = (pred == y).astype(float)
    out = {}
    for nb in (5, 10, 15, 20):
        bidx = bin_index(conf, nb)
        n = np.bincount(bidx, minlength=nb).astype(float)
        cs = np.bincount(bidx, weights=conf, minlength=nb)
        ks = np.bincount(bidx, weights=correct, minlength=nb)
        out[f"ece_equal_width_{nb}bins"] = ece_from_bins(n, cs, ks)
        mask = n > 0
        out[f"max_bin_gap_{nb}bins"] = float(np.max(
            np.abs(ks[mask] / n[mask] - cs[mask] / n[mask])))
    # Equal count deciles by confidence rank, stable order.
    order = np.argsort(conf, kind="stable")
    groups = np.array_split(order, 10)
    ece = 0.0
    for g in groups:
        ece += len(g) / len(y) * abs(correct[g].mean() - conf[g].mean())
    out["ece_equal_count_deciles"] = float(ece)
    # Classwise one versus rest ECE, 10 equal width bins, mean over classes.
    per_class = []
    for c in range(8):
        p = proba[:, c]
        truth = (y == c).astype(float)
        bidx = bin_index(p, 10)
        n = np.bincount(bidx, minlength=10).astype(float)
        ps = np.bincount(bidx, weights=p, minlength=10)
        ts = np.bincount(bidx, weights=truth, minlength=10)
        per_class.append(ece_from_bins(n, ps, ts))
    out["classwise_ece_mean"] = float(np.mean(per_class))
    out["classwise_ece_per_class"] = [float(v) for v in per_class]
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    prob_path = EXP / "probabilities_full.npz"
    man_path = EXP / "sampling_manifest.csv.gz"
    with np.load(prob_path, allow_pickle=False) as z:
        proba = {m: z[m].copy() for m in METHODS}
        y = z["y_idx"].copy()
        classes = [str(c) for c in z["classes"]]
        sel_idx = z["selected_row_index"].copy()
        src_row = z["source_row"].copy()
        fingerprint = str(z["fingerprint"])
    with gzip.open(man_path, "rt", newline="") as f:
        rows = list(csv.DictReader(f))
    reported = json.loads((EXP / "metrics.json").read_text())
    audit = json.loads((EXP / "audit.json").read_text())

    donor_arr = np.array([r["donor_id"] for r in rows])
    country_arr = np.array([r["country"] for r in rows])
    donors = sorted(set(donor_arr.tolist()))
    donor_country = {}
    for r in rows:
        donor_country.setdefault(r["donor_id"], set()).add(r["country"])
    allocation = Counter(next(iter(v)) for v in donor_country.values())
    cells_per_donor = Counter(donor_arr.tolist())
    donor_class_counts = Counter((r["donor_id"], r["broad_label"])
                                  for r in rows)
    class_to_idx = {c: i for i, c in enumerate(classes)}
    y_from_manifest = np.array([class_to_idx[r["broad_label"]] for r in rows])

    integrity = {
        "probability_rows": int(len(y)),
        "manifest_rows": int(len(rows)),
        "selected_row_index_matches_manifest": bool(np.array_equal(
            sel_idx, np.array([int(r["selected_row_index"]) for r in rows]))),
        "source_row_matches_manifest": bool(np.array_equal(
            src_row, np.array([int(r["source_row"]) for r in rows]))),
        "y_idx_matches_broad_label": bool(np.array_equal(y, y_from_manifest)),
        "classes": classes,
        "fingerprint": fingerprint,
        "duplicate_barcodes": int(len(rows) - len({r["barcode"]
                                                   for r in rows})),
        "donors": len(donors),
        "allocation": dict(sorted(allocation.items())),
        "singapore_donor_share": allocation["SG"] / len(donors),
        "cells_per_donor_min": min(cells_per_donor.values()),
        "cells_per_donor_max": max(cells_per_donor.values()),
        "max_cells_per_donor_class": max(donor_class_counts.values()),
        "donors_with_multiple_countries":
            int(sum(1 for v in donor_country.values() if len(v) > 1)),
        "probability_checks": {},
    }
    for m in METHODS:
        p = proba[m]
        integrity["probability_checks"][m] = {
            "shape": list(p.shape),
            "all_finite": bool(np.all(np.isfinite(p))),
            "min": float(p.min()),
            "max": float(p.max()),
            "row_sum_min": float(p.sum(1).min()),
            "row_sum_max": float(p.sum(1).max()),
            "max_abs_row_sum_minus_1": float(np.max(np.abs(p.sum(1) - 1))),
        }

    correct = {m: proba[m].argmax(1) == y for m in METHODS}
    donor_acc = {m: {d: float(correct[m][donor_arr == d].mean())
                     for d in donors} for m in METHODS}
    diffs = {m: np.array([donor_acc[m][d] - donor_acc["logistic"][d]
                          for d in donors]) for m in PRIMARY}
    donor_country_list = [next(iter(donor_country[d])) for d in donors]

    # Frozen RNG constructions, exactly as preregistered.
    rng = np.random.default_rng(SEED)
    indices = rng.integers(0, len(donors), size=(20000, len(donors)))
    sign_rng = np.random.default_rng(SEED)
    signs = sign_rng.choice(np.array([-1.0, 1.0]),
                            size=(100000, len(donors)))

    primary, raw_p = {}, {}
    for m in PRIMARY:
        d = diffs[m]
        point = float(d.mean())
        boot = d[indices].mean(1)
        ci = [pct(boot, 2.5), pct(boot, 97.5)]
        perm = np.abs(signs @ d / len(donors))
        p = float((1 + np.sum(perm >= abs(point))) / 100001)
        raw_p[m] = p
        country = {}
        for c in ("JP", "KR", "SG", "TH"):
            vals = [d[i] for i in range(len(donors))
                    if donor_country_list[i] == c]
            country[c] = {
                "donors": len(vals),
                "donor_mean_paired_difference_descriptive":
                    float(np.mean(vals)),
            }
        primary[m] = {
            "donor_differences": {donors[i]: float(d[i])
                                  for i in range(len(donors))},
            "point_estimate_unweighted_donor_mean": point,
            "donor_bootstrap_95ci": ci,
            "bootstrap_resamples": 20000,
            "bootstrap_seed": SEED,
            "bootstrap_se": float(boot.std(ddof=1)),
            "sign_flip_permutations": 100000,
            "sign_flip_seed": SEED,
            "sign_flip_exceedances": int(np.sum(perm >= abs(point))),
            "raw_p": p,
            "mcnemar_first_only_correct":
                int(np.sum(correct[m] & ~correct["logistic"])),
            "mcnemar_logistic_only_correct":
                int(np.sum(correct["logistic"] & ~correct[m])),
            "country_descriptive": country,
            "equal_country_weighted_difference_descriptive":
                float(np.mean([v["donor_mean_paired_difference_descriptive"]
                               for v in country.values()])),
            "secondary_donor_bootstrap_paired_difference_ci": ci,
        }
    ordered = sorted(raw_p, key=raw_p.get)
    holm, running = {}, 0.0
    for i, m in enumerate(ordered):
        running = max(running, min(1.0, (2 - i) * raw_p[m]))
        holm[m] = float(running)
    for m in PRIMARY:
        primary[m]["holm_adjusted_p"] = holm[m]
        point = primary[m]["point_estimate_unweighted_donor_mean"]
        ci = primary[m]["donor_bootstrap_95ci"]
        if point >= 0.01 and ci[0] > 0 and holm[m] < 0.05:
            decision = "material_advantage"
        elif point <= -0.01 and ci[1] < 0 and holm[m] < 0.05:
            decision = "material_disadvantage"
        else:
            decision = "inconclusive_or_not_material"
        primary[m]["decision"] = decision

    methods = {}
    for m in METHODS:
        mm = basic_metrics(y, proba[m])
        mm["per_donor_accuracy_descriptive"] = donor_acc[m]
        mm["per_country_accuracy_descriptive"] = {
            c: {"cells": int(np.sum(country_arr == c)),
                "accuracy": float(correct[m][country_arr == c].mean())}
            for c in ("JP", "KR", "SG", "TH")}
        mm["per_label_recall"] = {
            label: {"n": int(np.sum(y == i)),
                    "recall": float(correct[m][y == i].mean())}
            for i, label in enumerate(classes)}
        methods[m] = mm

    # Secondary donor bootstrap via donor block sufficient statistics.
    counts_mat = np.zeros((20000, len(donors)))
    for j in range(len(donors)):
        counts_mat[:, j] = np.sum(indices == j, axis=1)
    donor_blocks = [np.where(donor_arr == d)[0] for d in donors]
    secondary_ci = {}
    for m in METHODS:
        p = proba[m]
        pred = p.argmax(1)
        conf = p.max(1)
        corr = correct[m]
        conf_mat = np.zeros((len(donors), 64))
        logloss_sum = np.zeros(len(donors))
        brier_sum = np.zeros(len(donors))
        bin_n = np.zeros((len(donors), 10))
        bin_conf = np.zeros((len(donors), 10))
        bin_corr = np.zeros((len(donors), 10))
        one = np.eye(8)[y]
        cell_logloss = -np.log(np.clip(p[np.arange(len(y)), y], 1e-15, None))
        cell_brier = np.sum((p - one) ** 2, axis=1)
        bidx = bin_index(conf, 10)
        for j, block in enumerate(donor_blocks):
            cm = np.zeros((8, 8))
            for t_, g_ in zip(y[block], pred[block]):
                cm[t_, g_] += 1
            conf_mat[j] = cm.ravel()
            logloss_sum[j] = cell_logloss[block].sum()
            brier_sum[j] = cell_brier[block].sum()
            for b in range(10):
                sel = block[bidx[block] == b]
                bin_n[j, b] = len(sel)
                bin_conf[j, b] = conf[sel].sum()
                bin_corr[j, b] = corr[sel].sum()
        boot_cm = (counts_mat @ conf_mat).reshape(-1, 8, 8)
        boot_cells = boot_cm.sum(axis=(1, 2))
        tp = np.diagonal(boot_cm, axis1=1, axis2=2)
        row = boot_cm.sum(axis=2)
        col = boot_cm.sum(axis=1)
        recall = np.where(row > 0, tp / np.maximum(row, 1), 0.0)
        precision = np.where(col > 0, tp / np.maximum(col, 1), 0.0)
        f1 = np.where(precision + recall > 0,
                      2 * precision * recall /
                      np.maximum(precision + recall, 1e-300), 0.0)
        boot_bn = counts_mat @ bin_n
        boot_bc = counts_mat @ bin_conf
        boot_bk = counts_mat @ bin_corr
        with np.errstate(invalid="ignore", divide="ignore"):
            gaps = np.abs(np.where(boot_bn > 0,
                                   boot_bk / np.maximum(boot_bn, 1), 0)
                          - np.where(boot_bn > 0,
                                     boot_bc / np.maximum(boot_bn, 1), 0))
        boot_ece = np.sum((boot_bn / boot_cells[:, None]) * gaps, axis=1)
        vals = {
            "balanced_accuracy": recall.mean(axis=1),
            "macro_f1": f1.mean(axis=1),
            "log_loss": (counts_mat @ logloss_sum) / boot_cells,
            "brier": (counts_mat @ brier_sum) / (boot_cells * 8),
            "ece": boot_ece,
        }
        secondary_ci[m] = {k: [pct(v, 2.5), pct(v, 97.5)]
                           for k, v in vals.items()}

    agreement = {}
    for a, b in (("scgpt", "geneformer"), ("scgpt", "logistic"),
                 ("geneformer", "logistic")):
        agreement[f"{a}_vs_{b}"] = float(np.mean(
            proba[a].argmax(1) == proba[b].argmax(1)))

    # ---- Post hoc sensitivities, fixed in stats_plan.md ----
    sensitivity = {"label": "post hoc descriptive, cannot replace "
                            "the frozen primary decision"}
    # Donor influence and weighting.
    influence, weighting = {}, {}
    for m in PRIMARY:
        d = diffs[m]
        point = float(d.mean())
        loo = {donors[i]: float(np.delete(d, i).mean())
               for i in range(len(donors))}
        shifts = {k: v - point for k, v in loo.items()}
        most_pos = max(shifts, key=shifts.get)
        most_neg = min(shifts, key=shifts.get)
        jack_se = float(math.sqrt((len(d) - 1) / len(d)
                                  * np.sum((np.array(list(loo.values()))
                                            - np.mean(list(loo.values())))
                                           ** 2)))
        loco = {}
        for c in ("JP", "KR", "SG", "TH"):
            keep = [d[i] for i in range(len(donors))
                    if donor_country_list[i] != c]
            loco[c] = {"donors_remaining": len(keep),
                       "point_estimate": float(np.mean(keep))}
        influence[m] = {
            "leave_one_donor_out": loo,
            "leave_one_donor_out_min": float(min(loo.values())),
            "leave_one_donor_out_max": float(max(loo.values())),
            "most_influential_toward_zero":
                {"donor": most_pos, "loo_point": loo[most_pos],
                 "shift": shifts[most_pos],
                 "donor_difference": float(d[donors.index(most_pos)])},
            "most_influential_away_from_zero":
                {"donor": most_neg, "loo_point": loo[most_neg],
                 "shift": shifts[most_neg],
                 "donor_difference": float(d[donors.index(most_neg)])},
            "max_abs_shift": float(max(abs(v) for v in shifts.values())),
            "all_loo_points_at_or_below_minus_0.01":
                bool(all(v <= -0.01 for v in loo.values())),
            "jackknife_se": jack_se,
            "donor_difference_sd_ddof1": float(d.std(ddof=1)),
            "donor_difference_median": float(np.median(d)),
            "donor_difference_q1": pct(d, 25),
            "donor_difference_q3": pct(d, 75),
            "donor_difference_min": float(d.min()),
            "donor_difference_max": float(d.max()),
            "n_negative": int(np.sum(d < 0)),
            "n_zero": int(np.sum(d == 0)),
            "n_positive": int(np.sum(d > 0)),
            "leave_one_country_out": loco,
        }
        nonzero = d[d != 0]
        sign_test = stats.binomtest(int(np.sum(nonzero < 0)),
                                    len(nonzero), 0.5,
                                    alternative="two-sided")
        wilcoxon = stats.wilcoxon(d, alternative="two-sided")
        t_ci = stats.t.interval(0.95, len(d) - 1, loc=point,
                                scale=stats.sem(d))
        trimmed = stats.trim_mean(d, 0.1)
        weighting[m] = {
            "donor_equal_mean_primary": point,
            "pooled_cell_weighted_difference":
                float(correct[m].mean() - correct["logistic"].mean()),
            "donor_mean_accuracy_method":
                float(np.mean(list(donor_acc[m].values()))),
            "donor_mean_accuracy_logistic":
                float(np.mean(list(donor_acc["logistic"].values()))),
            "median_donor_difference": float(np.median(d)),
            "trimmed_mean_10pct_donor_difference": float(trimmed),
            "donor_t_95ci": [float(t_ci[0]), float(t_ci[1])],
            "exact_sign_test": {
                "negative": int(np.sum(nonzero < 0)),
                "nonzero": int(len(nonzero)),
                "two_sided_p": float(sign_test.pvalue)},
            "wilcoxon_signed_rank": {
                "statistic": float(wilcoxon.statistic),
                "two_sided_p": float(wilcoxon.pvalue)},
        }
    sensitivity["donor_influence"] = influence
    sensitivity["donor_weighting"] = weighting

    # Country descriptive plus equal country bootstrap interval.
    country_desc = {}
    for c in ("JP", "KR", "SG", "TH"):
        didx = [i for i in range(len(donors))
                if donor_country_list[i] == c]
        entry = {"donors": len(didx),
                 "cells": int(np.sum(country_arr == c)),
                 "pooled_accuracy": {
                     m: float(correct[m][country_arr == c].mean())
                     for m in METHODS}}
        for m in PRIMARY:
            vals = diffs[m][didx]
            entry[m] = {
                "donor_mean_difference": float(vals.mean()),
                "donor_sd_ddof1": float(vals.std(ddof=1)),
                "donor_median_difference": float(np.median(vals)),
                "donor_min_difference": float(vals.min()),
                "donor_max_difference": float(vals.max()),
                "n_negative": int(np.sum(vals < 0)),
                "n_zero": int(np.sum(vals == 0)),
                "n_positive": int(np.sum(vals > 0)),
                "pooled_cell_weighted_difference": float(
                    correct[m][country_arr == c].mean()
                    - correct["logistic"][country_arr == c].mean()),
            }
        country_desc[c] = entry
    sensitivity["country_descriptive"] = country_desc
    equal_country = {}
    # Stratified donor bootstrap per plan amendment. Same indices draws
    # can omit Thailand entirely, leaving the equal country mean
    # undefined, so resample inside each country at its donor count.
    strat_rng = np.random.default_rng(20261223)
    strat_indices = {}
    for c in ("JP", "KR", "SG", "TH"):
        didx = np.array([i for i in range(len(donors))
                         if donor_country_list[i] == c])
        strat_indices[c] = didx[strat_rng.integers(
            0, len(didx), size=(20000, len(didx)))]
    for m in PRIMARY:
        boot_vals = np.mean(
            [diffs[m][strat_indices[c]].mean(axis=1)
             for c in ("JP", "KR", "SG", "TH")], axis=0)
        equal_country[m] = {
            "point_estimate":
                primary[m]["equal_country_weighted_difference_descriptive"],
            "post_hoc_stratified_bootstrap_95ci":
                [pct(boot_vals, 2.5), pct(boot_vals, 97.5)],
            "post_hoc_stratified_bootstrap_se":
                float(boot_vals.std(ddof=1)),
            "post_hoc_stratified_bootstrap_seed": 20261223,
            "post_hoc_stratified_bootstrap_resamples": 20000,
        }
    # Effective donor count under equal country weights.
    w = np.array([0.25 / allocation[c] for c in donor_country_list])
    equal_country["effective_donor_count"] = float(1.0 / np.sum(w ** 2))
    sensitivity["equal_country"] = equal_country

    # Class specific.
    class_desc = {}
    for i, label in enumerate(classes):
        sel = y == i
        entry = {"cells": int(sel.sum()),
                 "recall": {m: float(correct[m][sel].mean())
                            for m in METHODS},
                 "errors": {m: int(np.sum(~correct[m][sel]))
                            for m in METHODS}}
        for m in PRIMARY:
            entry[m] = {
                "pooled_recall_difference":
                    float(correct[m][sel].mean()
                          - correct["logistic"][sel].mean())}
            donor_vals = []
            for dnr in donors:
                dsel = sel & (donor_arr == dnr)
                if dsel.sum():
                    donor_vals.append(correct[m][dsel].mean()
                                      - correct["logistic"][dsel].mean())
            entry[m]["donor_mean_recall_difference"] = \
                float(np.mean(donor_vals))
            entry[m]["donors_with_class_cells"] = len(donor_vals)
        top_conf = {}
        for m in METHODS:
            pred = proba[m].argmax(1)
            wrong = pred[sel & ~correct[m]]
            cnt = Counter(classes[j] for j in wrong.tolist())
            top_conf[m] = dict(cnt.most_common())
        entry["error_destinations"] = top_conf
        class_desc[label] = entry
    sensitivity["class_specific"] = class_desc

    # Calibration variants and donor equal weighted proper scores.
    calib = {}
    for m in METHODS:
        entry = calibration_variants(y, proba[m])
        entry["frozen_ece_10bins"] = methods[m]["ece"]
        entry["log_loss"] = methods[m]["log_loss"]
        entry["brier"] = methods[m]["brier"]
        entry["mean_confidence"] = methods[m]["mean_confidence"]
        entry["accuracy"] = methods[m]["accuracy"]
        entry["mean_confidence_minus_accuracy"] = \
            methods[m]["mean_confidence_minus_accuracy"]
        donor_ll, donor_br, donor_ece = [], [], []
        for block in donor_blocks:
            bm = basic_metrics(y[block], proba[m][block])
            donor_ll.append(bm["log_loss"])
            donor_br.append(bm["brier"])
            donor_ece.append(bm["ece"])
        entry["donor_equal_weighted_log_loss"] = float(np.mean(donor_ll))
        entry["donor_equal_weighted_brier"] = float(np.mean(donor_br))
        entry["donor_equal_weighted_within_donor_ece"] = \
            float(np.mean(donor_ece))
        calib[m] = entry
    sensitivity["calibration"] = calib

    # ---- Field by field comparison against reported metrics.json ----
    discrepancies = []
    compared = [0]

    def compare(path, recomputed, rep):
        if isinstance(rep, dict) and isinstance(recomputed, dict):
            for k in rep:
                if k in recomputed:
                    compare(f"{path}.{k}", recomputed[k], rep[k])
            return
        if isinstance(rep, list) and isinstance(recomputed, list):
            if len(rep) != len(recomputed):
                discrepancies.append({"field": path,
                                      "recomputed": recomputed,
                                      "reported": rep,
                                      "abs_difference": None})
                return
            for i, (a, b) in enumerate(zip(recomputed, rep)):
                compare(f"{path}[{i}]", a, b)
            return
        compared[0] += 1
        if isinstance(rep, bool) or isinstance(recomputed, bool):
            if recomputed != rep:
                discrepancies.append({"field": path,
                                      "recomputed": recomputed,
                                      "reported": rep,
                                      "abs_difference": None})
        elif isinstance(rep, (int, float)) and \
                isinstance(recomputed, (int, float)):
            if abs(float(recomputed) - float(rep)) > TOL:
                discrepancies.append({
                    "field": path, "recomputed": recomputed,
                    "reported": rep,
                    "abs_difference": abs(float(recomputed) - float(rep))})
        elif recomputed != rep:
            discrepancies.append({"field": path, "recomputed": recomputed,
                                  "reported": rep,
                                  "abs_difference": None})

    compare("cells", int(len(y)), reported["cells"])
    compare("donors", len(donors), reported["donors"])
    compare("allocation", dict(sorted(allocation.items())),
            reported["allocation"])
    compare("classes", classes, reported["classes"])
    compare("primary", primary, reported["primary"])
    compare("methods", methods, reported["methods"])
    compare("secondary_donor_bootstrap_95ci", secondary_ci,
            reported["secondary_donor_bootstrap_95ci"])
    compare("prediction_agreement", agreement,
            reported["prediction_agreement"])
    compare("fingerprint", fingerprint, reported.get("fingerprint"))

    not_recomputed = [
        "truncation rates need detected_genes.npz and are outside the "
        "probabilities plus manifest scope of this review",
        "fold training details and leakage controls cannot be checked "
        "from saved probabilities alone",
    ]

    result = {
        "review": "CB024-R1 independent statistics review",
        "plan": "stats_plan.md written before any new cut in this review; "
                "reviewer had read reported primary values first",
        "inputs": {
            "probabilities_full.npz_sha256": sha256(prob_path),
            "sampling_manifest.csv.gz_sha256": sha256(man_path),
            "metrics.json_sha256": sha256(EXP / "metrics.json"),
        },
        "integrity": integrity,
        "primary_recomputed": primary,
        "methods_recomputed": methods,
        "secondary_donor_bootstrap_95ci_recomputed": secondary_ci,
        "prediction_agreement_recomputed": agreement,
        "comparison": {
            "tolerance_abs": TOL,
            "fields_compared": compared[0],
            "discrepancies": discrepancies,
            "not_recomputed": not_recomputed,
            "audit_verdict_reported": audit.get("verdict"),
        },
        "sensitivity_post_hoc": sensitivity,
        "caps": "local statistics only, no model extraction, no spend, "
                "no push, no publication",
    }
    (OUT / "stats_review.json").write_text(
        json.dumps(result, indent=2) + "\n")

    # ---- Markdown report ----
    def f6(v):
        return f"{v:+.6f}"

    lines = []
    lines.append("# CB024-R1 independent statistics review")
    lines.append("")
    lines.append("Plan was frozen in stats_plan.md before any new cut in "
                 "this review. The reviewer had already read the reported "
                 "primary values. Sensitivity cuts are post hoc "
                 "descriptive and cannot replace the frozen decision. "
                 "No model extraction. No spend. No push. No publication.")
    lines.append("")
    lines.append("## Integrity")
    lines.append("")
    lines.append(f"Cells {len(y)}. Donors {len(donors)}. Allocation "
                 f"JP {allocation['JP']} KR {allocation['KR']} "
                 f"SG {allocation['SG']} TH {allocation['TH']}. Singapore "
                 f"is {allocation['SG'] / len(donors):.4f} of donors so "
                 "the pooled estimand is allocation specific. Row "
                 "alignment and label alignment and duplicate barcode "
                 f"checks are in stats_review.json. Duplicate barcodes "
                 f"{integrity['duplicate_barcodes']}. Max cells per donor "
                 f"class {integrity['max_cells_per_donor_class']}.")
    lines.append("")
    lines.append("## Frozen primary recomputation")
    lines.append("")
    for m in PRIMARY:
        pr = primary[m]
        lines.append(
            f"{m} minus logistic donor mean "
            f"{f6(pr['point_estimate_unweighted_donor_mean'])}. "
            f"Bootstrap 95 percent interval {f6(pr['donor_bootstrap_95ci'][0])} "
            f"to {f6(pr['donor_bootstrap_95ci'][1])}. Raw sign flip p "
            f"{pr['raw_p']:.6g} with {pr['sign_flip_exceedances']} "
            f"exceedances in 100000. Holm p {pr['holm_adjusted_p']:.6g}. "
            f"Decision {pr['decision']}. McNemar discordant "
            f"{pr['mcnemar_first_only_correct']} method only correct and "
            f"{pr['mcnemar_logistic_only_correct']} logistic only correct.")
        lines.append("")
    lines.append("Material wording follows the frozen rule only. It does "
                 "not prove the true effect exceeds 0.01.")
    lines.append("")
    lines.append("## Secondary pooled recomputation")
    lines.append("")
    for m in METHODS:
        mm = methods[m]
        lines.append(
            f"{m} accuracy {mm['accuracy']:.6f} balanced accuracy "
            f"{mm['balanced_accuracy']:.6f} macro F1 {mm['macro_f1']:.6f} "
            f"log loss {mm['log_loss']:.6f} Brier {mm['brier']:.6f} "
            f"ECE {mm['ece']:.6f} errors {mm['errors']}.")
        lines.append("")
    lines.append("## Comparison against reported metrics")
    lines.append("")
    lines.append(f"Fields compared {compared[0]} at absolute tolerance "
                 f"{TOL:g}. Discrepancies {len(discrepancies)}.")
    lines.append("")
    for d in discrepancies:
        lines.append(f"Discrepancy {d['field']} recomputed "
                     f"{d['recomputed']} reported {d['reported']} "
                     f"abs difference {d['abs_difference']}.")
        lines.append("")
    for note in not_recomputed:
        lines.append(f"Not recomputed. {note}.")
        lines.append("")
    lines.append("## Post hoc donor influence")
    lines.append("")
    for m in PRIMARY:
        inf = influence[m]
        lines.append(
            f"{m} donor differences negative {inf['n_negative']} zero "
            f"{inf['n_zero']} positive {inf['n_positive']} of 47. Median "
            f"{f6(inf['donor_difference_median'])} SD "
            f"{inf['donor_difference_sd_ddof1']:.6f}. Leave one donor out "
            f"range {f6(inf['leave_one_donor_out_min'])} to "
            f"{f6(inf['leave_one_donor_out_max'])}. Largest shift "
            f"{inf['max_abs_shift']:.6f}. Most influential toward zero "
            f"{inf['most_influential_toward_zero']['donor']} giving "
            f"{f6(inf['most_influential_toward_zero']['loo_point'])}. "
            f"All leave one out points at or below minus 0.01 is "
            f"{inf['all_loo_points_at_or_below_minus_0.01']}. Jackknife SE "
            f"{inf['jackknife_se']:.6f}. Leave one country out points "
            + " ".join(f"{c} {f6(v['point_estimate'])}"
                       for c, v in inf["leave_one_country_out"].items())
            + ".")
        lines.append("")
    lines.append("## Post hoc country descriptive and equal country")
    lines.append("")
    for c in ("JP", "KR", "SG", "TH"):
        e = country_desc[c]
        lines.append(
            f"{c} donors {e['donors']} cells {e['cells']}. scGPT donor "
            f"mean {f6(e['scgpt']['donor_mean_difference'])} SD "
            f"{e['scgpt']['donor_sd_ddof1']:.6f}. Geneformer donor mean "
            f"{f6(e['geneformer']['donor_mean_difference'])} SD "
            f"{e['geneformer']['donor_sd_ddof1']:.6f}. Pooled accuracy "
            f"scGPT {e['pooled_accuracy']['scgpt']:.6f} Geneformer "
            f"{e['pooled_accuracy']['geneformer']:.6f} logistic "
            f"{e['pooled_accuracy']['logistic']:.6f}. Descriptive only.")
        lines.append("")
    for m in PRIMARY:
        ec = equal_country[m]
        lines.append(
            f"{m} equal country weighted difference "
            f"{f6(ec['point_estimate'])} with post hoc stratified "
            f"bootstrap interval "
            f"{f6(ec['post_hoc_stratified_bootstrap_95ci'][0])} to "
            f"{f6(ec['post_hoc_stratified_bootstrap_95ci'][1])}.")
        lines.append("")
    lines.append(f"Effective donor count under equal country weighting "
                 f"{equal_country['effective_donor_count']:.4f}.")
    lines.append("")
    lines.append("## Post hoc class specific")
    lines.append("")
    for label, e in class_desc.items():
        lines.append(
            f"{label} cells {e['cells']}. Recall scGPT "
            f"{e['recall']['scgpt']:.6f} Geneformer "
            f"{e['recall']['geneformer']:.6f} logistic "
            f"{e['recall']['logistic']:.6f}. Pooled recall difference "
            f"scGPT {f6(e['scgpt']['pooled_recall_difference'])} "
            f"Geneformer {f6(e['geneformer']['pooled_recall_difference'])}. "
            f"Donor mean recall difference scGPT "
            f"{f6(e['scgpt']['donor_mean_recall_difference'])} Geneformer "
            f"{f6(e['geneformer']['donor_mean_recall_difference'])}.")
        lines.append("")
    lines.append("## Post hoc calibration")
    lines.append("")
    for m in METHODS:
        e = calib[m]
        lines.append(
            f"{m} frozen ECE {e['frozen_ece_10bins']:.6f}. Equal width "
            f"ECE 5 bins {e['ece_equal_width_5bins']:.6f} 15 bins "
            f"{e['ece_equal_width_15bins']:.6f} 20 bins "
            f"{e['ece_equal_width_20bins']:.6f}. Equal count decile ECE "
            f"{e['ece_equal_count_deciles']:.6f}. Classwise ECE mean "
            f"{e['classwise_ece_mean']:.6f}. Mean confidence "
            f"{e['mean_confidence']:.6f} minus accuracy "
            f"{f6(e['mean_confidence_minus_accuracy'])}. Donor equal "
            f"weighted log loss {e['donor_equal_weighted_log_loss']:.6f} "
            f"Brier {e['donor_equal_weighted_brier']:.6f} within donor "
            f"ECE {e['donor_equal_weighted_within_donor_ece']:.6f}.")
        lines.append("")
    lines.append("## Post hoc donor weighting")
    lines.append("")
    for m in PRIMARY:
        wgt = weighting[m]
        lines.append(
            f"{m} donor equal mean {f6(wgt['donor_equal_mean_primary'])}. "
            f"Pooled cell weighted difference "
            f"{f6(wgt['pooled_cell_weighted_difference'])}. Median donor "
            f"difference {f6(wgt['median_donor_difference'])}. Trimmed "
            f"mean {f6(wgt['trimmed_mean_10pct_donor_difference'])}. "
            f"Donor t interval {f6(wgt['donor_t_95ci'][0])} to "
            f"{f6(wgt['donor_t_95ci'][1])}. Exact sign test p "
            f"{wgt['exact_sign_test']['two_sided_p']:.6g}. Wilcoxon p "
            f"{wgt['wilcoxon_signed_rank']['two_sided_p']:.6g}.")
        lines.append("")
    lines.append("## Claim boundary")
    lines.append("")
    lines.append("Bounded to sampled new AIDA donors under this "
                 "allocation specific protocol. No balanced country claim. "
                 "No country confirmatory claim. No universal unseen "
                 "cohort claim. Private pretraining exposure cannot be "
                 "excluded. Full cohort extraction stays NO GO. "
                 "Publication and push stay blocked.")
    lines.append("")
    (OUT / "stats_review.md").write_text("\n".join(lines))
    print(json.dumps({
        "fields_compared": compared[0],
        "discrepancies": discrepancies,
        "primary": {m: {k: primary[m][k] for k in (
            "point_estimate_unweighted_donor_mean",
            "donor_bootstrap_95ci", "raw_p", "holm_adjusted_p",
            "decision")} for m in PRIMARY},
    }, indent=2))


if __name__ == "__main__":
    main()
