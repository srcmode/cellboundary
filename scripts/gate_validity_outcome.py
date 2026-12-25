#!/usr/bin/env python3
"""Measure one gate-validity outcome from cell-level input.

This is the frozen outcome script named in
docs/gate_validity_protocol.md. It is stdlib only and makes no
network call. The registry records the SHA-256 of this file, and the
validator refuses an outcome whose recorded script hash differs
from the file supplied at validation time. Changing any constant or
route below changes that hash and needs a protocol amendment before
further outcomes are measured.

Input is one CSV with one row per cell and these columns.

- donor_id and label for every cell.
- donor_clean, 1 when the donor is verified disjoint from every
  fit, pretraining and selection scope that could leak into the
  artifact, and 0 otherwise. Without this column the clean
  re-evaluation is unavailable and material optimism is null, never
  false. A missing clean contrast is missing evidence, not evidence
  of no optimism.
- Cohort features in columns starting with x_. The reference is
  multinomial logistic regression on exactly those columns, sorted
  by column name, standardised with training-donor mean and
  standard deviation, trained by full-batch gradient descent for
  300 steps at learning rate 0.5 with L2 coefficient 0.01 on the
  weights and no penalty on intercepts. No feature selection.
- Transfer predictions by operation. saved_probability_reuse and
  bounded_pipeline_comparison read transfer_pred, or probability
  columns named prob_ followed by the label, taking the largest
  probability with ties broken by sorted label. No fitting happens
  in this script for those routes. direct_embedding_comparison
  reads embedding columns starting with emb_, L2-normalises each
  cell, builds one centroid per label from training donors only,
  and predicts the label whose centroid has the largest cosine
  similarity, ties broken by sorted label. That probe route is part
  of the estimand and is stated here so two analysts cannot choose
  different routes for the same pair.

Donors with fewer than 50 cells are removed before any outcome is
computed. At least 20 eligible donors are required. Donors are
ordered by the SHA-256 of the fixed seed string and donor
identifier joined by a newline, then dealt round robin into five
folds. Each donor is held out in exactly one fold. Reference,
majority baseline and embedding centroids train on the other four
folds. Transfer and reference are scored on identical held-out
donors and identical cells.

The metric is donor-mean macro-F1 with the label set rule in the
protocol. For one donor the label set is the union of true labels
in that donor and labels predicted for that donor by either method
being compared. Per-donor macro-F1 is the unweighted mean of F1
over that set. The reported value is the unweighted mean over
donors. Donor-level values are emitted without donor identifiers so
the validator can recompute every mean and the bootstrap interval.

Material failure is degradation of at least 0.05, where degradation
is reference minus transfer. Material optimism uses the clean
contrast, not the reference contrast. The estimand is the
undiluted overlap-minus-clean difference in transfer performance.
Transfer on all donors minus transfer on clean donors equals the
overlap donor fraction times that difference, so the diluted gap
mostly measures how much overlap there was. The script records
both gaps and divides the diluted gap by the overlap fraction.
The undiluted gap is estimable only with at least 10 clean
donors, at least 5 overlapping donors and an overlap fraction of
at least 0.20. Below that, optimism_gap and material_optimism are
null, never false, and the contrast is inconclusive for that
pair. Material optimism is an undiluted gap of 0.05 or more.
Beating the logistic reference is recorded as transfer_advantage
and is descriptive only, because a strong artifact can beat a
reference with no leakage and a weak leaked artifact can trail it.

The analysis helpers in this file are the frozen primary
analysis. The two-sided Fisher exact test uses the
probability-ordering definition. The risk difference interval is
Newcombe method 10, the square-and-add combination of Wilson
score intervals with no continuity correction. No other Fisher
or Newcombe variant may be substituted after outcomes are seen.

The degradation interval is a donor bootstrap percentile interval
from 10000 resamples with seed 20261225, expanded to include the
point estimate. The validator recomputes it from the donor-level
values with the same algorithm.

Usage:
    gate_validity_outcome.py measure INPUT.csv \
        --operation direct_embedding_comparison \
        --measured-at 2027-01-01T00:00:00+00:00 \
        --verdict-freeze-hash sha256:... \
        --frozen-overall PASS \
        --rerun-overall PASS --rerun-gates-match true \
        --evidence-hash-match true \
        --rerun-report-hash sha256:... \
        --rerun-procedure-hash sha256:...
    gate_validity_outcome.py self-hash

Exit codes: 0 measured, 2 invalid input.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_VERSION = "gate_validity_outcome_v2"
MATERIALITY_THRESHOLD = 0.05
NEAR_CHANCE_MARGIN = 0.10
REFERENCE_CEILING = 0.95
MIN_DONORS = 20
MIN_CELLS_PER_DONOR = 50
MIN_CLEAN_DONORS = 10
MIN_OVERLAP_DONORS = 5
MIN_OVERLAP_FRACTION = 0.20
N_FOLDS = 5
BOOTSTRAP_RESAMPLES = 10000
BOOTSTRAP_SEED = 20261225
FOLD_SEED = "gate-validity-fold-v1"
LOGISTIC_STEPS = 300
LOGISTIC_LEARNING_RATE = 0.5
LOGISTIC_L2 = 0.01
OPERATIONS = (
    "direct_embedding_comparison",
    "saved_probability_reuse",
    "bounded_pipeline_comparison",
)


def script_hash() -> str:
    return "sha256:" + hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def donor_macro_f1(truth: list[str], predicted: list[str],
                   other_predicted: list[str]) -> float:
    """Macro-F1 for one donor under the union label set rule."""
    labels = sorted(set(truth) | set(predicted) | set(other_predicted))
    scores = []
    for label in labels:
        tp = sum(1 for t, p in zip(truth, predicted) if t == label and p == label)
        fp = sum(1 for t, p in zip(truth, predicted) if t != label and p == label)
        fn = sum(1 for t, p in zip(truth, predicted) if t == label and p != label)
        denominator = 2 * tp + fp + fn
        # A label predicted only by the other method has no true
        # or predicted cells for this method. Its F1 is 0, which
        # is what makes the shared label set penalise both methods
        # for a label either one invents.
        scores.append(2 * tp / denominator if denominator else 0.0)
    return sum(scores) / len(scores)


def bootstrap_ci(values: list[float]) -> tuple[float, float]:
    """Percentile donor bootstrap interval for the mean.

    The validator carries the same algorithm. Keep the two in step
    or every recorded interval will fail recomputation, which is
    the point of recording donor-level values.
    """
    rng = random.Random(BOOTSTRAP_SEED)
    n = len(values)
    means = []
    for _ in range(BOOTSTRAP_RESAMPLES):
        means.append(sum(values[rng.randrange(n)] for _ in range(n)) / n)
    means.sort()
    low = means[int(0.025 * BOOTSTRAP_RESAMPLES)]
    high = means[int(0.975 * BOOTSTRAP_RESAMPLES) - 1]
    point = sum(values) / n
    return min(low, point), max(high, point)


def fisher_exact_two_sided(pass_failures: int, pass_n: int,
                           fail_failures: int, fail_n: int) -> float:
    """Two-sided Fisher exact p value, probability ordering.

    Both margins are conditioned on. The p value is the sum of
    the hypergeometric probabilities of every table with those
    margins whose probability is at most the probability of the
    observed table. That is the probability-ordering definition.
    Doubling a one-sided p value is a different test and is not
    used here.
    """
    total_failures = pass_failures + fail_failures
    total = pass_n + fail_n

    def table_probability(pass_count: int) -> float:
        return (math.comb(pass_n, pass_count)
                * math.comb(fail_n, total_failures - pass_count)
                / math.comb(total, total_failures))

    observed = table_probability(pass_failures)
    low = max(0, total_failures - fail_n)
    high = min(pass_n, total_failures)
    return min(1.0, sum(
        table_probability(count)
        for count in range(low, high + 1)
        if table_probability(count) <= observed * (1.0 + 1e-12)))


def _wilson_interval(events: int, n: int) -> tuple[float, float]:
    # Wilson score interval, no continuity correction, at 95%.
    z = 1.959963984540054
    rate = events / n
    denominator = 1.0 + z * z / n
    centre = (rate + z * z / (2 * n)) / denominator
    half = z * math.sqrt(rate * (1.0 - rate) / n
                         + z * z / (4 * n * n)) / denominator
    return centre - half, centre + half


def newcombe_risk_difference_interval(
        pass_failures: int, pass_n: int,
        fail_failures: int, fail_n: int) -> tuple[float, float]:
    """Newcombe method 10 interval for FAIL rate minus PASS rate.

    Method 10 is the square-and-add combination of the two
    Wilson score intervals, with no continuity correction. It is
    the variant the protocol names. Other Newcombe methods give
    different bounds on the same table.
    """
    pass_rate = pass_failures / pass_n
    fail_rate = fail_failures / fail_n
    pass_low, pass_high = _wilson_interval(pass_failures, pass_n)
    fail_low, fail_high = _wilson_interval(fail_failures, fail_n)
    difference = fail_rate - pass_rate
    low = difference - math.sqrt((fail_rate - fail_low) ** 2
                                 + (pass_high - pass_rate) ** 2)
    high = difference + math.sqrt((fail_high - fail_rate) ** 2
                                  + (pass_rate - pass_low) ** 2)
    return low, high


def clopper_pearson_lower(events: int, n: int) -> float:
    """Lower bound of the two-sided 95% Clopper-Pearson interval."""
    if events == 0:
        return 0.0

    def tail_at_least(rate: float) -> float:
        return sum(math.comb(n, k) * rate ** k * (1.0 - rate) ** (n - k)
                   for k in range(events, n + 1))

    low, high = 0.0, events / n
    for _ in range(100):
        middle = (low + high) / 2
        if tail_at_least(middle) < 0.025:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def decision_region(pass_failures: int, pass_n: int,
                    fail_failures: int, fail_n: int) -> str:
    """Section 9 region for one contrast, from the frozen rules."""
    difference = fail_failures / fail_n - pass_failures / pass_n
    _low, high = newcombe_risk_difference_interval(
        pass_failures, pass_n, fail_failures, fail_n)
    pass_unsafe = clopper_pearson_lower(pass_failures, pass_n) > 0.10
    if high < 0.15 or (difference <= 0 and high < 0.30) \
            or difference <= -0.15 or pass_unsafe:
        return "not_supported"
    p_value = fisher_exact_two_sided(
        pass_failures, pass_n, fail_failures, fail_n)
    if difference >= 0.30 and p_value < 0.05:
        return "supported"
    return "inconclusive"


def decision_region_probabilities(pass_rate: float, fail_rate: float,
                                  n_per_group: int = 23) -> dict:
    """Exact region probabilities by enumeration over both groups."""
    totals = {"supported": 0.0, "not_supported": 0.0,
              "inconclusive": 0.0}
    for pass_failures in range(n_per_group + 1):
        pass_probability = (
            math.comb(n_per_group, pass_failures)
            * pass_rate ** pass_failures
            * (1.0 - pass_rate) ** (n_per_group - pass_failures))
        for fail_failures in range(n_per_group + 1):
            probability = pass_probability * (
                math.comb(n_per_group, fail_failures)
                * fail_rate ** fail_failures
                * (1.0 - fail_rate) ** (n_per_group - fail_failures))
            region = decision_region(pass_failures, n_per_group,
                                     fail_failures, n_per_group)
            totals[region] += probability
    return totals


def class_count_band(n_classes: int) -> str:
    """Descriptive class-count split reported beside the reference
    level split. Losing one label costs far more macro-F1 at two
    classes than at fifty, so the bands keep that visible."""
    if n_classes <= 4:
        return "2_to_4_classes"
    if n_classes <= 9:
        return "5_to_9_classes"
    if n_classes <= 19:
        return "10_to_19_classes"
    return "20_or_more_classes"


def reference_level_band(reference: float) -> str:
    return "reference_below_0_80" if reference < 0.80 \
        else "reference_at_least_0_80"


def fold_assignment(donor_ids: list[str]) -> dict[str, int]:
    ordered = sorted(
        donor_ids,
        key=lambda d: hashlib.sha256(
            f"{FOLD_SEED}\n{d}".encode("utf-8")).hexdigest(),
    )
    return {donor: index % N_FOLDS for index, donor in enumerate(ordered)}


def _softmax(scores: list[float]) -> list[float]:
    top = max(scores)
    exps = [math.exp(s - top) for s in scores]
    total = sum(exps)
    return [e / total for e in exps]


def train_logistic(features: list[list[float]], labels: list[str],
                   classes: list[str]) -> tuple[list[list[float]], list[float],
                                                  list[float], list[float]]:
    """Multinomial logistic regression, full-batch gradient descent."""
    n_features = len(features[0])
    means = [sum(row[j] for row in features) / len(features)
             for j in range(n_features)]
    sds = []
    for j in range(n_features):
        variance = sum((row[j] - means[j]) ** 2 for row in features) / len(features)
        sds.append(math.sqrt(variance) or 1.0)
    scaled = [[(row[j] - means[j]) / sds[j] for j in range(n_features)]
              for row in features]
    weights = [[0.0] * n_features for _ in classes]
    intercepts = [0.0] * len(classes)
    class_index = {label: i for i, label in enumerate(classes)}
    n = len(scaled)
    # Identical feature rows share one gradient computation,
    # weighted by their class counts. The fitted model is the
    # same as row by row training.
    grouped: dict[tuple, list[int]] = {}
    for row, label in zip(scaled, labels):
        counts = grouped.setdefault(tuple(row), [0] * len(classes))
        counts[class_index[label]] += 1
    grouped_rows = list(grouped.items())
    for _ in range(LOGISTIC_STEPS):
        grad_w = [[0.0] * n_features for _ in classes]
        grad_b = [0.0] * len(classes)
        for row, counts in grouped_rows:
            total = sum(counts)
            scores = [intercepts[c] + sum(weights[c][j] * row[j]
                                           for j in range(n_features))
                      for c in range(len(classes))]
            probs = _softmax(scores)
            for c in range(len(classes)):
                error = (probs[c] * total - counts[c]) / n
                grad_b[c] += error
                grad_row = grad_w[c]
                for j in range(n_features):
                    grad_row[j] += error * row[j]
        for c in range(len(classes)):
            intercepts[c] -= LOGISTIC_LEARNING_RATE * grad_b[c]
            for j in range(n_features):
                penalty = LOGISTIC_L2 * weights[c][j]
                weights[c][j] -= LOGISTIC_LEARNING_RATE * (grad_w[c][j] + penalty)
    return weights, intercepts, means, sds


def predict_logistic(model, features: list[list[float]],
                     classes: list[str]) -> list[str]:
    weights, intercepts, means, sds = model
    predictions = []
    for row in features:
        scaled = [(row[j] - means[j]) / sds[j] for j in range(len(row))]
        scores = [intercepts[c] + sum(weights[c][j] * scaled[j]
                                       for j in range(len(scaled)))
                  for c in range(len(classes))]
        best = max(range(len(classes)), key=lambda c: (scores[c], -c))
        predictions.append(classes[best])
    return predictions


def _normalise(vector: list[float]) -> list[float]:
    norm = math.sqrt(sum(v * v for v in vector))
    if norm == 0:
        return list(vector)
    return [v / norm for v in vector]


def predict_centroid(train_embeddings: list[list[float]],
                     train_labels: list[str],
                     test_embeddings: list[list[float]],
                     classes: list[str]) -> list[str]:
    centroids = {}
    for label in classes:
        rows = [_normalise(row) for row, y in zip(train_embeddings, train_labels)
                if y == label]
        if rows:
            mean = [sum(row[j] for row in rows) / len(rows)
                    for j in range(len(rows[0]))]
            centroids[label] = _normalise(mean)
    predictions = []
    for row in test_embeddings:
        unit = _normalise(row)
        best_label = None
        best_score = None
        for label in classes:
            if label not in centroids:
                continue
            score = sum(a * b for a, b in zip(unit, centroids[label]))
            if best_score is None or score > best_score:
                best_score = score
                best_label = label
        predictions.append(best_label)
    return predictions


def _parse_bool(value: str) -> bool:
    lowered = value.strip().lower()
    if lowered in ("1", "true", "yes"):
        return True
    if lowered in ("0", "false", "no"):
        return False
    raise ValueError(f"expected a boolean value, got {value!r}")


def measure(rows: list[dict], operation: str) -> dict:
    """Compute the outcome core from parsed CSV rows.

    Returns aggregate and donor-level values only. Donor identifiers
    and label strings never leave this function.
    """
    if operation not in OPERATIONS:
        raise ValueError(f"unknown operation {operation!r}")
    if not rows:
        raise ValueError("input has no rows")
    columns = rows[0].keys()
    feature_columns = sorted(c for c in columns if c.startswith("x_"))
    embedding_columns = sorted(c for c in columns if c.startswith("emb_"))
    probability_columns = sorted(c for c in columns if c.startswith("prob_"))
    if not feature_columns:
        raise ValueError("input needs cohort feature columns starting with x_")
    if operation == "direct_embedding_comparison" and not embedding_columns:
        raise ValueError("direct_embedding_comparison needs emb_ columns")
    if operation != "direct_embedding_comparison" and not (
            "transfer_pred" in columns or probability_columns):
        raise ValueError(
            f"{operation} needs transfer_pred or prob_ columns")

    by_donor: dict[str, list[dict]] = defaultdict(list)
    clean_by_donor: dict[str, bool] = {}
    for row in rows:
        donor = row["donor_id"]
        by_donor[donor].append(row)
        if "donor_clean" in columns and row["donor_clean"] != "":
            clean = _parse_bool(row["donor_clean"])
            if donor in clean_by_donor and clean_by_donor[donor] != clean:
                raise ValueError("donor_clean differs within one donor")
            clean_by_donor[donor] = clean

    eligible = {d: rs for d, rs in by_donor.items()
                if len(rs) >= MIN_CELLS_PER_DONOR}
    removed = len(by_donor) - len(eligible)
    if len(eligible) < MIN_DONORS:
        raise ValueError(
            f"only {len(eligible)} donors have at least "
            f"{MIN_CELLS_PER_DONOR} cells, need {MIN_DONORS}")
    classes = sorted({row["label"] for rs in eligible.values() for row in rs})
    if len(classes) < 2:
        raise ValueError("need at least two classes in the label vocabulary")
    folds = fold_assignment(sorted(eligible))
    donor_order = sorted(eligible, key=lambda d: (folds[d], d))

    def features_of(rs):
        return [[float(row[c]) for c in feature_columns] for row in rs]

    def embeddings_of(rs):
        return [[float(row[c]) for c in embedding_columns] for row in rs]

    def saved_predictions(rs):
        if "transfer_pred" in columns:
            return [row["transfer_pred"] for row in rs]
        predictions = []
        for row in rs:
            # Ties go to the sorted-first label.
            top = max(float(row[c]) for c in probability_columns)
            best = next(c for c in probability_columns
                        if float(row[c]) == top)
            predictions.append(best[len("prob_"):])
        return predictions

    reference_pred: dict[str, list[str]] = {}
    transfer_pred: dict[str, list[str]] = {}
    majority_pred: dict[str, list[str]] = {}
    for fold in range(N_FOLDS):
        train_donors = [d for d in eligible if folds[d] != fold]
        test_donors = [d for d in eligible if folds[d] == fold]
        train_rows = [row for d in train_donors for row in eligible[d]]
        model = train_logistic(features_of(train_rows),
                               [row["label"] for row in train_rows], classes)
        majority = sorted(Counter(row["label"] for row in train_rows).items(),
                          key=lambda item: (-item[1], item[0]))[0][0]
        for donor in test_donors:
            rs = eligible[donor]
            reference_pred[donor] = predict_logistic(
                model, features_of(rs), classes)
            majority_pred[donor] = [majority] * len(rs)
            if operation == "direct_embedding_comparison":
                transfer_pred[donor] = predict_centroid(
                    embeddings_of(train_rows),
                    [row["label"] for row in train_rows],
                    embeddings_of(rs), classes)
            else:
                transfer_pred[donor] = saved_predictions(rs)

    donor_reference = []
    donor_transfer = []
    donor_majority = []
    for donor in donor_order:
        truth = [row["label"] for row in eligible[donor]]
        donor_reference.append(donor_macro_f1(
            truth, reference_pred[donor], transfer_pred[donor]))
        donor_transfer.append(donor_macro_f1(
            truth, transfer_pred[donor], reference_pred[donor]))
        donor_majority.append(donor_macro_f1(
            truth, majority_pred[donor], reference_pred[donor]))

    def mean(values):
        return sum(values) / len(values)

    reference = mean(donor_reference)
    transfer = mean(donor_transfer)
    majority_baseline = mean(donor_majority)
    degradation = reference - transfer
    donor_degradation = [r - t for r, t in zip(donor_reference, donor_transfer)]
    ci_low, ci_high = bootstrap_ci(donor_degradation)

    clean_donors = [d for d in donor_order if clean_by_donor.get(d) is True]
    overlap_donors = [d for d in donor_order
                      if clean_by_donor.get(d) is False]
    overlap_fraction = None
    clean_transfer = None
    overlap_transfer = None
    diluted_gap = None
    optimism_gap = None
    material_optimism = None
    if clean_by_donor:
        overlap_fraction = len(overlap_donors) / len(donor_order)
    if len(clean_donors) >= MIN_CLEAN_DONORS:
        transfer_by_donor = dict(zip(donor_order, donor_transfer))
        clean_transfer = mean([transfer_by_donor[d] for d in clean_donors])
        if overlap_donors:
            overlap_transfer = mean(
                [transfer_by_donor[d] for d in overlap_donors])
        diluted_gap = transfer - clean_transfer
        # The diluted gap is the overlap fraction times the
        # overlap-minus-clean difference. Dividing it out gives
        # the undiluted estimand. With too little overlap the
        # division amplifies donor-difficulty noise past use, so
        # the contrast is null and inconclusive for this pair.
        if len(overlap_donors) >= MIN_OVERLAP_DONORS \
                and overlap_fraction >= MIN_OVERLAP_FRACTION:
            optimism_gap = diluted_gap / overlap_fraction
            material_optimism = optimism_gap >= MATERIALITY_THRESHOLD

    return {
        "metric": "donor_mean_macro_f1",
        "reference_method": "logistic_regression_cohort_features",
        "label_set_rule": "union_true_and_both_predictions_per_donor",
        "paired_heldout_donors": True,
        "n_folds": N_FOLDS,
        "n_donors": len(donor_order),
        "n_donors_removed_low_cells": removed,
        "min_cells_per_donor": min(len(eligible[d]) for d in donor_order),
        "n_cells_total": sum(len(eligible[d]) for d in donor_order),
        "n_classes": len(classes),
        "within_cohort_reference": reference,
        "transfer_performance": transfer,
        "degradation": degradation,
        "degradation_ci_low": ci_low,
        "degradation_ci_high": ci_high,
        "donor_reference_macro_f1": donor_reference,
        "donor_transfer_macro_f1": donor_transfer,
        "donor_majority_macro_f1": donor_majority,
        "material_failure": degradation >= MATERIALITY_THRESHOLD,
        "transfer_advantage": transfer - reference,
        "clean_transfer_performance": clean_transfer,
        "clean_n_donors": len(clean_donors) if clean_by_donor else None,
        "overlap_donor_fraction": overlap_fraction,
        "overlap_transfer_performance": overlap_transfer,
        "diluted_optimism_gap": diluted_gap,
        "optimism_gap": optimism_gap,
        "material_optimism": material_optimism,
        "majority_baseline_macro_f1": majority_baseline,
        "reference_near_chance": (
            reference <= majority_baseline + NEAR_CHANCE_MARGIN),
        "reference_too_high": reference > REFERENCE_CEILING,
    }


def outcome_hash(outcome: dict) -> str:
    """Hash every outcome field except the hash itself."""
    body = {k: v for k, v in outcome.items() if k != "outcome_hash"}
    canonical = json.dumps(body, sort_keys=True, separators=(",", ":"))
    return "sha256:" + hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("self-hash", help="print the SHA-256 of this file")
    measure_parser = sub.add_parser("measure", help="measure one outcome")
    measure_parser.add_argument("input_csv")
    measure_parser.add_argument("--operation", required=True,
                                choices=OPERATIONS)
    measure_parser.add_argument("--measured-at", required=True)
    measure_parser.add_argument("--verdict-freeze-hash", required=True)
    measure_parser.add_argument("--frozen-overall", required=True,
                                choices=("PASS", "FAIL", "UNKNOWN"))
    measure_parser.add_argument("--rerun-overall", required=True,
                                choices=("PASS", "FAIL", "UNKNOWN"))
    measure_parser.add_argument("--rerun-gates-match", required=True,
                                choices=("true", "false"))
    measure_parser.add_argument("--evidence-hash-match", required=True,
                                choices=("true", "false"))
    measure_parser.add_argument("--rerun-report-hash", required=True)
    measure_parser.add_argument("--rerun-procedure-hash", required=True)
    args = parser.parse_args(argv)

    if args.command == "self-hash":
        print(script_hash())
        return 0
    try:
        with open(args.input_csv, newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        core = measure(rows, args.operation)
    except (OSError, ValueError, KeyError) as exc:
        print(f"invalid input: {exc}", file=sys.stderr)
        return 2
    gates_match = args.rerun_gates_match == "true"
    evidence_match = args.evidence_hash_match == "true"
    outcome = {
        "measured_at": args.measured_at,
        **core,
        "reproducibility_failure": bool(
            args.rerun_overall != args.frozen_overall
            or not gates_match or not evidence_match),
        "rerun_overall": args.rerun_overall,
        "rerun_gates_match": gates_match,
        "rerun_evidence_hash_match": evidence_match,
        "rerun_report_hash": args.rerun_report_hash,
        "rerun_procedure_hash": args.rerun_procedure_hash,
        "outcome_script_hash": script_hash(),
        "outcome_script_version": SCRIPT_VERSION,
        "verdict_freeze_hash": args.verdict_freeze_hash,
        # Registry assembly fills these from the whole registry and
        # rehashes with the validator hash-outcome command. They are
        # present here so no field is invented later.
        "analysis_populations": {
            "degradation": False, "optimism": False, "documentation": False},
        "primary_analysis_set": False,
        "primary_overflow_reason": None,
    }
    outcome["outcome_hash"] = outcome_hash(outcome)
    print(json.dumps(outcome, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
