#!/usr/bin/env python3
"""Measure one gate-validity outcome from cell-level input.

This is the frozen outcome script named in
docs/gate_validity_protocol.md. It needs numpy and scipy for the vectorised
reference trainer and makes no network call. The registry records the SHA-256 of this file, and the
validator refuses an outcome whose recorded script hash differs
from the file supplied at validation time. Changing any constant or
route below changes that hash and needs a protocol amendment before
further outcomes are measured.

Input is one CSV with one row per cell and these columns.

- donor_id and label for every cell.
- donor_clean, 1 when the donor is verified disjoint from every
  fit, pretraining and selection scope that could leak into the
  artifact, and 0 otherwise. The column is either absent entirely,
  in which case the clean re-evaluation is unavailable and material
  optimism is null, never false, or present and complete for every
  row. A partial column is invalid input, because unknown donors
  would silently dilute the overlap fraction. A missing clean
  contrast is missing evidence, not evidence of no optimism.
- Cohort features in exactly the columns x_pc01 to x_pc50. Those
  columns are the first 50 principal components from the one
  feature route the protocol fixes in Section 6.2, log1p
  normalisation, the 2000 highest variance genes, centring and
  scaling, then singular value decomposition, fitted without labels
  on all eligible cells. Any other x_ column set is invalid input,
  so an analyst cannot choose a different feature set for a pair.
  The outcome records the feature route, the feature count, a hash
  of the feature column names, the embedding dimension and name
  hash where embeddings are used, and a hash of the exact input
  CSV bytes. The reference is multinomial logistic regression on
  those 50 columns in order, standardised with training-donor mean
  and standard deviation. The reference is the minimiser of mean
  cross entropy plus 0.005 times the squared weight norm, which is
  an L2 coefficient of 0.01 in the gradient, with no penalty on
  intercepts. It is fitted by L-BFGS-B from zero weights, at most
  200 iterations, function tolerance 1e-12 and projected gradient
  tolerance 1e-8, using numpy float64 matrix operations and the
  exact gradient. Defining the reference as the minimiser of a
  stated objective, rather than a fixed number of slow gradient
  steps, keeps the estimand fixed while finishing realistic
  cohort sizes. A pure Python trainer cannot finish them, so it
  is not the frozen route.
  Every numeric cell must be finite. NaN and infinity are invalid
  input in feature, embedding and probability columns alike.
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
protocol. For one donor the transfer and reference label set is
the union of true labels in that donor and labels predicted for
that donor by transfer or reference. The majority baseline uses
its own named pairing, the union of true labels and the majority
prediction only, so labels invented by transfer or reference do
not penalise the baseline and lower the near-chance floor.
Per-donor macro-F1 is the unweighted mean of F1 over that set.
The reported value is the unweighted mean over donors. Donor-level
values are emitted without donor identifiers so the validator can
recompute every mean and the bootstrap interval.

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
import io
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_VERSION = "gate_validity_outcome_v3"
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
LOGISTIC_L2 = 0.01
LOGISTIC_MAX_ITERATIONS = 200
LOGISTIC_FUNCTION_TOLERANCE = 1e-12
LOGISTIC_GRADIENT_TOLERANCE = 1e-8
OPERATIONS = (
    "direct_embedding_comparison",
    "saved_probability_reuse",
    "bounded_pipeline_comparison",
)
REFERENCE_FEATURE_ROUTE = "log1p_hvg2000_pca50_v1"
REFERENCE_FEATURE_COLUMNS = tuple(
    f"x_pc{index:02d}" for index in range(1, 51))
MAJORITY_LABEL_SET_RULE = "union_true_and_majority_prediction_per_donor"


def script_hash() -> str:
    return "sha256:" + hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def donor_macro_f1(truth: list[str], predicted: list[str],
                   other_predicted: list[str]) -> float:
    """Macro-F1 for one donor under the union label set rule.

    The label set is the union of true labels, this method's
    predictions and the other method's predictions. Passing an
    empty other list gives the majority baseline pairing, where
    only true labels and the majority prediction enter the set.
    """
    labels = set(truth) | set(predicted) | set(other_predicted)
    true_counts = Counter(truth)
    predicted_counts = Counter(predicted)
    true_positive = Counter(
        t for t, pred in zip(truth, predicted) if t == pred)
    scores = []
    for label in labels:
        tp = true_positive.get(label, 0)
        denominator = true_counts.get(label, 0) \
            + predicted_counts.get(label, 0)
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


def _numpy():
    try:
        import numpy
    except ImportError as exc:
        raise ValueError(
            "the frozen outcome script needs numpy and scipy for "
            "the vectorised reference trainer. Install the science "
            "extra, then rerun. There is no pure Python fallback "
            "route, because a fallback would be a second estimand "
            "and cannot finish realistic cohorts"
        ) from exc
    return numpy


def _scipy_minimize():
    try:
        from scipy.optimize import minimize
        import scipy
    except ImportError as exc:
        raise ValueError(
            "the frozen outcome script needs numpy and scipy for "
            "the vectorised reference trainer. Install the science "
            "extra, then rerun. There is no pure Python fallback "
            "route, because a fallback would be a second estimand "
            "and cannot finish realistic cohorts"
        ) from exc
    return minimize, scipy.__version__


def train_logistic(features, labels: list[str], classes: list[str]):
    """Multinomial logistic regression reference.

    The estimand is the minimiser of mean cross entropy plus
    0.005 times the squared weight norm, no intercept penalty, on
    features standardised with training rows only. The caller
    passes the training donors of one fold. L-BFGS-B from zero
    weights with the exact gradient and fixed tolerances fits it.
    """
    np = _numpy()
    minimize, _version = _scipy_minimize()
    matrix = np.asarray(features, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[0] != len(labels):
        raise ValueError("feature matrix and labels disagree")
    if not np.isfinite(matrix).all():
        raise ValueError("feature values must be finite")
    means = matrix.mean(axis=0)
    sds = matrix.std(axis=0)
    sds = np.where(sds == 0.0, 1.0, sds)
    scaled = (matrix - means) / sds
    class_index = {label: i for i, label in enumerate(classes)}
    label_index = np.array(
        [class_index[label] for label in labels], dtype=int)
    targets = np.zeros((len(labels), len(classes)), dtype=np.float64)
    targets[np.arange(len(labels)), label_index] = 1.0
    n_features = matrix.shape[1]
    n_classes = len(classes)
    n = len(labels)

    def objective(vector):
        weights = vector[:n_classes * n_features].reshape(
            n_classes, n_features)
        intercepts = vector[n_classes * n_features:]
        scores = scaled @ weights.T + intercepts
        scores -= scores.max(axis=1, keepdims=True)
        exps = np.exp(scores)
        probs = exps / exps.sum(axis=1, keepdims=True)
        loss = -np.log(
            np.maximum(probs[np.arange(n), label_index], 1e-300)
        ).mean() + 0.5 * LOGISTIC_L2 * float(np.sum(weights * weights))
        error = (probs - targets) / n
        gradient = np.concatenate([
            (error.T @ scaled + LOGISTIC_L2 * weights).ravel(),
            error.sum(axis=0),
        ])
        return loss, gradient

    result = minimize(
        objective, np.zeros(n_classes * n_features + n_classes),
        jac=True, method="L-BFGS-B",
        options={"maxiter": LOGISTIC_MAX_ITERATIONS,
                 "ftol": LOGISTIC_FUNCTION_TOLERANCE,
                 "gtol": LOGISTIC_GRADIENT_TOLERANCE})
    vector = result.x
    weights = vector[:n_classes * n_features].reshape(
        n_classes, n_features)
    intercepts = vector[n_classes * n_features:]
    return weights, intercepts, means, sds


def predict_logistic(model, features, classes: list[str]) -> list[str]:
    np = _numpy()
    weights, intercepts, means, sds = model
    matrix = np.asarray(features, dtype=np.float64)
    scaled = (matrix - means) / sds
    scores = scaled @ weights.T + intercepts
    # argmax returns the first maximum, and classes are in sorted
    # order, so ties go to the sorted-first label.
    return [classes[index] for index in scores.argmax(axis=1)]


def predict_centroid(train_embeddings, train_labels: list[str],
                     test_embeddings, classes: list[str]) -> list[str]:
    np = _numpy()
    train = np.asarray(train_embeddings, dtype=np.float64)
    test = np.asarray(test_embeddings, dtype=np.float64)
    if not np.isfinite(train).all() or not np.isfinite(test).all():
        raise ValueError("embedding values must be finite")

    def normalised(matrix):
        norms = np.linalg.norm(matrix, axis=1, keepdims=True)
        return np.divide(matrix, norms, out=np.zeros_like(matrix),
                         where=norms > 0)

    unit_train = normalised(train)
    centroids = np.zeros((len(classes), train.shape[1]),
                         dtype=np.float64)
    present = np.zeros(len(classes), dtype=bool)
    for index, label in enumerate(classes):
        rows = unit_train[[y == label for y in train_labels]]
        if len(rows):
            mean = rows.mean(axis=0)
            norm = np.linalg.norm(mean)
            centroids[index] = mean / norm if norm else mean
            present[index] = True
    scores = normalised(test) @ centroids.T
    scores[:, ~present] = -np.inf
    return [classes[index] for index in scores.argmax(axis=1)]


def _parse_bool(value: str) -> bool:
    lowered = value.strip().lower()
    if lowered in ("1", "true", "yes"):
        return True
    if lowered in ("0", "false", "no"):
        return False
    raise ValueError(f"expected a boolean value, got {value!r}")


def _finite_float(value, column: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"column {column} holds a non-numeric value {value!r}"
        ) from exc
    if not math.isfinite(number):
        raise ValueError(
            f"column {column} holds a non-finite value {value!r}. "
            "NaN and infinity are invalid input, not measurements")
    return number


def _names_hash(names) -> str:
    joined = "\n".join(names)
    return "sha256:" + hashlib.sha256(joined.encode("utf-8")).hexdigest()


def measure(rows: list[dict], operation: str,
            input_bytes: bytes | None = None) -> dict:
    """Compute the outcome core from parsed CSV rows.

    Returns aggregate and donor-level values only. Donor identifiers
    and label strings never leave this function. The input hash is
    the SHA-256 of the exact CSV bytes when the caller supplies
    them, which the command line always does.
    """
    if operation not in OPERATIONS:
        raise ValueError(f"unknown operation {operation!r}")
    if not rows:
        raise ValueError("input has no rows")
    columns = list(rows[0].keys())
    if "donor_id" not in columns or "label" not in columns:
        raise ValueError("input needs donor_id and label columns")
    feature_columns = sorted(c for c in columns if c.startswith("x_"))
    if feature_columns != sorted(REFERENCE_FEATURE_COLUMNS):
        raise ValueError(
            "reference features must be exactly x_pc01 to x_pc50 "
            "from the fixed log1p, 2000 highest variance genes, "
            "PCA 50 route in protocol Section 6.2. Any other x_ "
            "column set is a different estimand")
    feature_columns = list(REFERENCE_FEATURE_COLUMNS)
    embedding_columns = sorted(c for c in columns if c.startswith("emb_"))
    probability_columns = sorted(c for c in columns if c.startswith("prob_"))
    if operation == "direct_embedding_comparison" and not embedding_columns:
        raise ValueError("direct_embedding_comparison needs emb_ columns")
    if operation != "direct_embedding_comparison" and not (
            "transfer_pred" in columns or probability_columns):
        raise ValueError(
            f"{operation} needs transfer_pred or prob_ columns")
    clean_column_present = "donor_clean" in columns

    by_donor: dict[str, list[dict]] = defaultdict(list)
    clean_by_donor: dict[str, bool] = {}
    for row in rows:
        if set(row.keys()) != set(columns) or None in row.values():
            raise ValueError("every input row must hold every column")
        donor = row["donor_id"]
        if not isinstance(donor, str) or not donor.strip():
            raise ValueError("donor_id must be a non-empty value")
        if not isinstance(row["label"], str) or not row["label"].strip():
            raise ValueError("label must be a non-empty value")
        by_donor[donor].append(row)
        if clean_column_present:
            raw = row["donor_clean"]
            if raw is None or str(raw).strip() == "":
                raise ValueError(
                    "donor_clean is present but blank for some "
                    "rows. The column must be complete for every "
                    "row or absent entirely, because partial clean "
                    "flags dilute the overlap fraction with donors "
                    "whose clean status is unknown")
            clean = _parse_bool(str(raw))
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

    np = _numpy()
    # Parse every numeric column once, for eligible donors only,
    # rejecting non-finite values before any training happens.
    donor_rows = [eligible[donor] for donor in donor_order]
    features = np.array(
        [[_finite_float(row[c], c) for c in feature_columns]
         for rs in donor_rows for row in rs], dtype=np.float64)
    embeddings = None
    if operation == "direct_embedding_comparison":
        embeddings = np.array(
            [[_finite_float(row[c], c) for c in embedding_columns]
             for rs in donor_rows for row in rs], dtype=np.float64)
    probabilities = None
    if operation != "direct_embedding_comparison" \
            and "transfer_pred" not in columns:
        probabilities = np.array(
            [[_finite_float(row[c], c) for c in probability_columns]
             for rs in donor_rows for row in rs], dtype=np.float64)
        if ((probabilities < 0.0) | (probabilities > 1.0)).any():
            raise ValueError("probability values must lie in [0, 1]")
    donor_index = {}
    offset = 0
    for donor, rs in zip(donor_order, donor_rows):
        donor_index[donor] = (offset, offset + len(rs))
        offset += len(rs)

    def slice_rows(matrix, donors):
        parts = [matrix[donor_index[d][0]:donor_index[d][1]]
                 for d in donors]
        return np.vstack(parts) if parts else matrix[:0]

    def saved_predictions(donor):
        start, stop = donor_index[donor]
        if "transfer_pred" in columns:
            predictions = [row["transfer_pred"]
                           for row in eligible[donor]]
            if any(not isinstance(v, str) or not v.strip()
                   for v in predictions):
                raise ValueError(
                    "transfer_pred must be a non-empty value")
            return predictions
        # argmax returns the first maximum. Probability columns
        # are sorted by label, so ties go to the sorted-first label.
        best = probabilities[start:stop].argmax(axis=1)
        return [probability_columns[index][len("prob_"):]
                for index in best]

    reference_pred: dict[str, list[str]] = {}
    transfer_pred: dict[str, list[str]] = {}
    majority_pred: dict[str, list[str]] = {}
    for fold in range(N_FOLDS):
        train_donors = [d for d in donor_order if folds[d] != fold]
        test_donors = [d for d in donor_order if folds[d] == fold]
        train_labels = [row["label"] for d in train_donors
                        for row in eligible[d]]
        model = train_logistic(
            slice_rows(features, train_donors), train_labels, classes)
        majority = sorted(Counter(train_labels).items(),
                          key=lambda item: (-item[1], item[0]))[0][0]
        for donor in test_donors:
            start, stop = donor_index[donor]
            reference_pred[donor] = predict_logistic(
                model, features[start:stop], classes)
            majority_pred[donor] = [majority] * (stop - start)
            if operation == "direct_embedding_comparison":
                transfer_pred[donor] = predict_centroid(
                    slice_rows(embeddings, train_donors), train_labels,
                    embeddings[start:stop], classes)
            else:
                transfer_pred[donor] = saved_predictions(donor)

    donor_reference = []
    donor_transfer = []
    donor_majority = []
    for donor in donor_order:
        truth = [row["label"] for row in eligible[donor]]
        donor_reference.append(donor_macro_f1(
            truth, reference_pred[donor], transfer_pred[donor]))
        donor_transfer.append(donor_macro_f1(
            truth, transfer_pred[donor], reference_pred[donor]))
        # Majority pairing, stated in the protocol. Only true
        # labels and the majority prediction enter its label set.
        donor_majority.append(donor_macro_f1(
            truth, majority_pred[donor], []))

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
    if clean_column_present:
        # Complete flags were enforced above, so clean plus
        # overlapping donors are all eligible donors and the
        # fraction matches the validator identity exactly.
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

    if input_bytes is not None:
        input_hash = "sha256:" + hashlib.sha256(input_bytes).hexdigest()
    else:
        canonical = json.dumps(rows, sort_keys=True,
                               separators=(",", ":"), default=str)
        input_hash = ("sha256:"
                      + hashlib.sha256(canonical.encode("utf-8")).hexdigest())

    return {
        "metric": "donor_mean_macro_f1",
        "reference_method": "logistic_regression_cohort_features",
        "reference_feature_route": REFERENCE_FEATURE_ROUTE,
        "reference_feature_count": len(feature_columns),
        "reference_feature_names_hash": _names_hash(feature_columns),
        "embedding_dimension": (
            len(embedding_columns)
            if operation == "direct_embedding_comparison" else None),
        "embedding_names_hash": (
            _names_hash(embedding_columns)
            if operation == "direct_embedding_comparison" else None),
        "outcome_input_hash": input_hash,
        "numeric_library_version": (
            f"numpy-{np.__version__}+scipy-"
            f"{_scipy_minimize()[1]}"),
        "label_set_rule": "union_true_and_both_predictions_per_donor",
        "majority_label_set_rule": MAJORITY_LABEL_SET_RULE,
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
        "clean_n_donors": len(clean_donors) if clean_column_present else None,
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
        input_bytes = Path(args.input_csv).read_bytes()
        rows = list(csv.DictReader(
            io.StringIO(input_bytes.decode("utf-8"))))
        core = measure(rows, args.operation, input_bytes=input_bytes)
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
            "degradation": False, "optimism": False,
            "documentation": False, "external_stage2": False},
        "primary_analysis_set": False,
        "primary_overflow_reason": None,
    }
    outcome["outcome_hash"] = outcome_hash(outcome)
    print(json.dumps(outcome, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
