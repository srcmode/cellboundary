"""Calibration, loss and donor-level metric computation.

Split out of performance_evidence.py without behaviour change."""

from __future__ import annotations

import hashlib
import math
import random
from collections import defaultdict
from typing import Any, Mapping, Sequence
from cellboundary._performance_evidence_constants import (
    BOOTSTRAP_RESAMPLES,
    BOOTSTRAP_SEED,
    HIGH_CONFIDENCE_BANDS,
    ROW_SUM_TOLERANCE,
)


def _quantile(sorted_values: Sequence[float], probability: float) -> float:
    if not sorted_values:
        raise ValueError("quantile requires values")
    if len(sorted_values) == 1:
        return float(sorted_values[0])
    position = probability * (len(sorted_values) - 1)
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return float(sorted_values[lower])
    fraction = position - lower
    return float(
        sorted_values[lower] * (1.0 - fraction)
        + sorted_values[upper] * fraction
    )


def _distribution(values: Sequence[float]) -> dict[str, float | int]:
    ordered = sorted(float(value) for value in values)
    return {
        "n": len(ordered),
        "minimum": ordered[0],
        "q25": _quantile(ordered, 0.25),
        "median": _quantile(ordered, 0.5),
        "q75": _quantile(ordered, 0.75),
        "q90": _quantile(ordered, 0.9),
        "maximum": ordered[-1],
        "mean": sum(ordered) / len(ordered),
    }


def _subgroup_loss_bounds(
    subgroups: Sequence[tuple[float, float, float, float, float]],
    classes: int,
) -> tuple[float, float | None, float, float]:
    """Log loss and Brier bounds forced by confidence subgroups.

    Each subgroup is n, mean confidence, accuracy, confidence low and
    confidence high. Correct cells carry true probability equal to
    confidence. Error cells carry true probability at most the smaller
    of confidence and one minus confidence, because the predicted class
    is the maximum, and at least one minus (classes minus one) times
    confidence when that is positive. Jensen
    inside correct and error parts gives the floors. Bin edges give
    the ceilings. Log ceiling is None when an error subgroup can carry
    true probability approaching zero.
    """
    total = sum(item[0] for item in subgroups)
    if total <= 0 or classes < 2:
        return 0.0, None, 0.0, float("inf")
    log_floor = 0.0
    brier_floor = 0.0
    log_ceiling: float | None = 0.0
    brier_ceiling = 0.0
    for n, conf, acc, lo, hi in subgroups:
        if n <= 0:
            continue
        weight = n / total
        lo = max(0.0, min(1.0, lo))
        hi = max(lo, min(1.0, hi))
        conf = max(lo, min(hi, conf))
        acc = max(0.0, min(1.0, acc))
        if acc <= 0.0 or acc >= 1.0:
            error_true_max = min(conf, 1.0 - conf + ROW_SUM_TOLERANCE)
            log_floor += weight * (
                -math.log(max(conf, 1e-300)) if acc >= 1.0
                else -math.log(max(error_true_max, 1e-300))
            )
            brier_floor += weight * (
                classes / (classes - 1) * (1.0 - conf) ** 2
                if acc >= 1.0
                else max(2.0 * conf ** 2, conf ** 2 + (1.0 - error_true_max) ** 2)
            )
        else:
            x_low = max(lo, (conf - (1.0 - acc) * hi) / acc)
            x_high = min(hi, (conf - (1.0 - acc) * lo) / acc)
            if x_low > x_high:
                x_low = x_high = min(max(conf, lo), hi)

            def log_objective(x_value: float, acc: float = acc, conf: float = conf) -> float:
                y_value = (conf - acc * x_value) / (1.0 - acc)
                return (
                    acc * -math.log(max(x_value, 1e-300))
                    + (1.0 - acc)
                    * -math.log(max(min(y_value, 1.0 - y_value + ROW_SUM_TOLERANCE), 1e-300))
                )

            def brier_objective(x_value: float, acc: float = acc, conf: float = conf) -> float:
                y_value = (conf - acc * x_value) / (1.0 - acc)
                error_true_max = min(y_value, 1.0 - y_value + ROW_SUM_TOLERANCE)
                return (
                    acc * classes / (classes - 1) * (1.0 - x_value) ** 2
                    + (1.0 - acc)
                    * max(
                        2.0 * y_value ** 2,
                        y_value ** 2 + (1.0 - error_true_max) ** 2,
                    )
                )

            for objective, is_log in ((log_objective, True), (brier_objective, False)):
                left, right = x_low, x_high
                for _ in range(80):
                    third = (right - left) / 3.0
                    if objective(left + third) <= objective(right - third):
                        right -= third
                    else:
                        left += third
                bound = objective((left + right) / 2.0)
                if is_log:
                    log_floor += weight * bound
                else:
                    brier_floor += weight * bound
        # Ceilings respect the subgroup mean confidence. Each loss
        # term is convex in confidence, so with a fixed subgroup mean
        # inside lo to hi the mean loss is largest for the extreme
        # two point distribution on the edges. Correct and error
        # subgroup means also obey the overall mean, and the joint
        # objective is convex, so its maximum sits at a feasible
        # endpoint for the correct subgroup mean.
        def extreme(func, mean_value):
            if hi <= lo:
                return func(mean_value)
            return (
                (hi - mean_value) * func(lo)
                + (mean_value - lo) * func(hi)
            ) / (hi - lo)

        def capped_sumsq(amount, slots, cap):
            # Largest sum of squares for amount spread over slots
            # each at most cap, because no class probability can
            # exceed the predicted confidence. Infeasible amounts
            # keep the loose concentrated bound.
            if amount <= 0.0:
                return 0.0
            if cap <= 0.0 or slots <= 0 or amount > slots * cap + 1e-12:
                return amount ** 2
            full = min(slots, int(amount / cap))
            remainder = amount - full * cap
            if remainder > cap:
                full += 1
                remainder -= cap
            return full * cap ** 2 + remainder ** 2

        def correct_brier(t):
            return (1.0 - t) ** 2 + capped_sumsq(1.0 - t, classes - 1, t)

        def error_brier(t):
            true_min = max(0.0, 1.0 - (classes - 1) * t)
            rest = 1.0 - t - true_min
            return (
                t ** 2 + (1.0 - true_min) ** 2
                + capped_sumsq(rest, classes - 2, t)
            )

        def brier_envelope(func, mean_value):
            # Cap aware Brier is convex between breakpoints one
            # over m and kinked at them, so the largest mean loss
            # at a fixed subgroup mean confidence is the concave
            # envelope over lo to hi, attained at lo, hi or a
            # breakpoint pair. A plain lo hi chord understates it.
            points = {lo, hi, mean_value}
            for m in range(2, classes + 1):
                point = 1.0 / m
                if lo < point < hi:
                    points.add(point)
            ordered_points = sorted(points)
            best = func(mean_value)
            for left in ordered_points:
                if left > mean_value:
                    continue
                for right in ordered_points:
                    if right < mean_value or right <= left:
                        continue
                    value = (
                        (right - mean_value) * func(left)
                        + (mean_value - left) * func(right)
                    ) / (right - left)
                    best = max(best, value)
            return best

        if acc <= 0.0 or acc >= 1.0:
            brier_ceiling += weight * brier_envelope(
                correct_brier if acc >= 1.0 else error_brier, conf
            )
        else:
            x_low_c = max(lo, (conf - (1.0 - acc) * hi) / acc)
            x_high_c = min(hi, (conf - (1.0 - acc) * lo) / acc)
            if x_low_c > x_high_c:
                x_low_c = x_high_c = conf
            # Joint ceiling is concave piecewise linear in the
            # correct subgroup mean, so check endpoints and every
            # breakpoint crossing on either side.
            candidate_x = {x_low_c, x_high_c}
            for m in range(2, classes + 1):
                point = 1.0 / m
                if x_low_c < point < x_high_c:
                    candidate_x.add(point)
                crossed = (conf - (1.0 - acc) * point) / acc
                if x_low_c < crossed < x_high_c:
                    candidate_x.add(crossed)
            brier_ceiling += weight * max(
                acc * brier_envelope(correct_brier, x_value)
                + (1.0 - acc) * brier_envelope(
                    error_brier, (conf - acc * x_value) / (1.0 - acc)
                )
                for x_value in candidate_x
            )
        if log_ceiling is not None:
            if acc >= 1.0:
                log_ceiling += weight * extreme(
                    lambda t: -math.log(max(t, 1e-300)), conf
                )
            elif hi < 1.0 / (classes - 1):
                if acc <= 0.0:
                    log_ceiling += weight * extreme(
                        lambda t: -math.log(max(1.0 - (classes - 1) * t, 1e-300)), conf
                    )
                else:
                    x_low_c = max(lo, (conf - (1.0 - acc) * hi) / acc)
                    x_high_c = min(hi, (conf - (1.0 - acc) * lo) / acc)
                    if x_low_c > x_high_c:
                        x_low_c = x_high_c = conf
                    log_ceiling += weight * max(
                        acc * extreme(
                            lambda t: -math.log(max(t, 1e-300)), x_value
                        )
                        + (1.0 - acc) * extreme(
                            lambda t: -math.log(max(1.0 - (classes - 1) * t, 1e-300)),
                            (conf - acc * x_value) / (1.0 - acc),
                        )
                        for x_value in (x_low_c, x_high_c)
                    )
            else:
                log_ceiling = None
    return log_floor, log_ceiling, brier_floor, brier_ceiling


def _top_label_ece_equal_width(
    labels: Sequence[int], probabilities: Sequence[Sequence[float]], bins: int = 10
) -> tuple[float, list[dict[str, Any]]]:
    grouped: list[list[tuple[float, float]]] = [[] for _ in range(bins)]
    for label, row in zip(labels, probabilities):
        confidence = max(row)
        predicted = max(range(len(row)), key=row.__getitem__)
        index = min(int(confidence * bins), bins - 1)
        grouped[index].append((confidence, 1.0 if predicted == label else 0.0))
    total = len(labels)
    ece = 0.0
    details: list[dict[str, Any]] = []
    for index, values in enumerate(grouped):
        if not values:
            details.append(
                {
                    "bin": index,
                    "n": 0,
                    "mean_confidence": None,
                    "accuracy": None,
                    "absolute_gap": None,
                }
            )
            continue
        mean_confidence = sum(value[0] for value in values) / len(values)
        accuracy = sum(value[1] for value in values) / len(values)
        gap = abs(accuracy - mean_confidence)
        ece += len(values) / total * gap
        details.append(
            {
                "bin": index,
                "n": len(values),
                "mean_confidence": mean_confidence,
                "accuracy": accuracy,
                "absolute_gap": gap,
            }
        )
    return ece, details


def _top_label_ece_equal_count(
    labels: Sequence[int], probabilities: Sequence[Sequence[float]], bins: int = 10
) -> tuple[float, list[dict[str, Any]]]:
    grouped: dict[float, list[float]] = defaultdict(list)
    for label, row in zip(labels, probabilities):
        confidence = max(row)
        predicted = max(range(len(row)), key=row.__getitem__)
        grouped[confidence].append(1.0 if predicted == label else 0.0)
    total = len(labels)
    target = total / bins
    ece = 0.0
    # Tied confidence is never split, so row order cannot change the value.
    groups_with_counts: list[list[tuple[float, int, float]]] = []
    current_counts: list[tuple[float, int, float]] = []
    current_n = 0
    for confidence in sorted(grouped):
        values = grouped[confidence]
        current_counts.append((confidence, len(values), sum(values)))
        current_n += len(values)
        if current_n >= target and len(groups_with_counts) < bins - 1:
            groups_with_counts.append(current_counts)
            current_counts = []
            current_n = 0
    if current_counts:
        groups_with_counts.append(current_counts)
    details: list[dict[str, Any]] = []
    for group_index, group in enumerate(groups_with_counts):
        n = sum(item[1] for item in group)
        mean_confidence = sum(item[0] * item[1] for item in group) / n
        accuracy = sum(item[2] for item in group) / n
        gap = abs(accuracy - mean_confidence)
        ece += n / total * gap
        details.append({
            "group": group_index, "n": n,
            "mean_confidence": mean_confidence, "accuracy": accuracy,
            "absolute_gap": gap,
            "minimum_confidence": group[0][0],
            "maximum_confidence": group[-1][0],
        })
    return ece, details


def _classwise_ece_equal_width(
    labels: Sequence[int],
    probabilities: Sequence[Sequence[float]],
    classes: Sequence[str],
    bins: int = 10,
) -> tuple[float, dict[str, Any], dict[str, Any]]:
    per_class: dict[str, Any] = {}
    per_class_bins: dict[str, Any] = {}
    values: list[float] = []
    for class_index, class_name in enumerate(classes):
        grouped: list[list[tuple[float, float]]] = [[] for _ in range(bins)]
        for label, row in zip(labels, probabilities):
            probability = row[class_index]
            index = min(int(probability * bins), bins - 1)
            grouped[index].append(
                (probability, 1.0 if label == class_index else 0.0)
            )
        ece = 0.0
        bin_details: list[dict[str, Any]] = []
        for bin_index, group in enumerate(grouped):
            if not group:
                bin_details.append({
                    "bin": bin_index, "n": 0, "mean_probability": None,
                    "observed_frequency": None, "absolute_gap": None,
                })
                continue
            mean_probability = sum(value[0] for value in group) / len(group)
            observed = sum(value[1] for value in group) / len(group)
            gap = abs(observed - mean_probability)
            ece += len(group) / len(labels) * gap
            bin_details.append({
                "bin": bin_index, "n": len(group),
                "mean_probability": mean_probability,
                "observed_frequency": observed, "absolute_gap": gap,
            })
        support = sum(1 for label in labels if label == class_index)
        per_class[class_name] = {"support": support, "ece": ece}
        per_class_bins[class_name] = bin_details
        if support:
            values.append(ece)
    return (sum(values) / len(values) if values else 0.0), per_class, per_class_bins


def _method_metrics(
    labels: list[int],
    donor_ids: list[str],
    probabilities: list[list[float]],
    classes: list[str],
) -> dict[str, Any]:
    predictions = [
        max(range(len(row)), key=row.__getitem__) for row in probabilities
    ]
    correct = [prediction == label for prediction, label in zip(predictions, labels)]
    true_probabilities = [row[label] for row, label in zip(probabilities, labels)]
    zero_true = sum(1 for value in true_probabilities if value == 0.0)
    log_loss = None
    if zero_true == 0:
        log_loss = -sum(math.log(value) for value in true_probabilities) / len(labels)
    brier_sum = sum(
        sum(
            (probability - (1.0 if class_index == label else 0.0)) ** 2
            for class_index, probability in enumerate(row)
        )
        for label, row in zip(labels, probabilities)
    ) / len(labels)
    top_ece, bins = _top_label_ece_equal_width(labels, probabilities)
    classwise_ece, per_class, per_class_bins = _classwise_ece_equal_width(
        labels, probabilities, classes
    )
    equal_count_ece, equal_count_groups = _top_label_ece_equal_count(
        labels, probabilities
    )

    donor_rows: dict[str, list[int]] = defaultdict(list)
    for index, donor in enumerate(donor_ids):
        donor_rows[donor].append(index)
    donor_accuracy: dict[str, float] = {}
    donor_ece: dict[str, float] = {}
    donor_bins: dict[str, Any] = {}
    donor_log_loss: dict[str, float | None] = {}
    for donor in sorted(donor_rows):
        indexes = donor_rows[donor]
        donor_accuracy[donor] = sum(correct[index] for index in indexes) / len(indexes)
        donor_labels = [labels[index] for index in indexes]
        donor_probabilities = [probabilities[index] for index in indexes]
        donor_ece[donor], donor_bins[donor] = _top_label_ece_equal_width(
            donor_labels, donor_probabilities
        )
        donor_true = [true_probabilities[index] for index in indexes]
        donor_log_loss[donor] = (
            None
            if any(value == 0.0 for value in donor_true)
            else -sum(math.log(value) for value in donor_true) / len(donor_true)
        )

    band_metrics: dict[str, Any] = {}
    for threshold in (*HIGH_CONFIDENCE_BANDS, 0.999):
        label = ("0_999" if threshold == 0.999 else f"{threshold:.2f}".replace(".", "_"))
        indexes = [
            index for index, row in enumerate(probabilities)
            if max(row) >= threshold
        ]
        band_metrics[f"confidence_at_least_{label}_cells"] = len(indexes)
        band_metrics[f"confidence_at_least_{label}_errors"] = sum(
            1 for index in indexes if not correct[index]
        )
        band_metrics[f"confidence_at_least_{label}_mean_confidence"] = (
            sum(max(probabilities[index]) for index in indexes) / len(indexes)
            if indexes else None
        )
        band_metrics[f"confidence_at_least_{label}_error_rate"] = (
            band_metrics[f"confidence_at_least_{label}_errors"] / len(indexes)
            if indexes else None
        )
    saturated = [
        index for index, row in enumerate(probabilities) if max(row) == 1.0
    ]
    return {
        "cells": len(labels),
        "donors": len(donor_rows),
        "accuracy_pooled_cells": sum(correct) / len(correct),
        "accuracy_donor_mean": sum(donor_accuracy.values()) / len(donor_accuracy),
        "balanced_accuracy": sum(
            sum(1 for index, label in enumerate(labels) if label == class_index and correct[index])
            / max(1, sum(1 for label in labels if label == class_index))
            for class_index in range(len(classes))
            if any(label == class_index for label in labels)
        ) / max(1, sum(1 for class_index in range(len(classes)) if any(label == class_index for label in labels))),
        "per_class_recall": {
            classes[class_index]: (
                sum(1 for index, label in enumerate(labels) if label == class_index and correct[index])
                / sum(1 for label in labels if label == class_index)
                if any(label == class_index for label in labels)
                else None
            )
            for class_index in range(len(classes))
        },
        "minimum_class_support": min(
            sum(1 for label in labels if label == class_index)
            for class_index in range(len(classes))
        ),
        "log_loss_natural": log_loss,
        "zero_true_probability_cells": zero_true,
        "brier_mean_sum_over_classes": brier_sum,
        "brier_mean_average_over_classes": brier_sum / len(classes),
        "top_label_ece_equal_width_10": top_ece,
        "top_label_ece_equal_count_10": equal_count_ece,
        "calibration_groups_equal_count_10": equal_count_groups,
        "classwise_ece_equal_width_10_macro": classwise_ece,
        "calibration_bins_equal_width_10": bins,
        "classwise_calibration": per_class,
        "classwise_calibration_bins_equal_width_10": per_class_bins,
        "donor_accuracy_distribution": _distribution(list(donor_accuracy.values())),
        "donor_top_label_ece_equal_width_10_distribution": _distribution(
            list(donor_ece.values())
        ),
        "donor_log_loss_distribution": (
            _distribution(
                [value for value in donor_log_loss.values() if value is not None]
            )
            if all(value is not None for value in donor_log_loss.values())
            else None
        ),
        "confidence_exact_1_cells": len(saturated),
        "confidence_exact_1_errors": sum(
            1 for index in saturated if not correct[index]
        ),
        **band_metrics,
        "per_donor_accuracy": {
            hashlib.sha256(donor.encode()).hexdigest(): value
            for donor, value in donor_accuracy.items()
        },
        "per_donor_top_label_ece_equal_width_10": {
            hashlib.sha256(donor.encode()).hexdigest(): value
            for donor, value in donor_ece.items()
        },
        "per_donor_cells": {
            hashlib.sha256(donor.encode()).hexdigest(): len(donor_rows[donor])
            for donor in donor_rows
        },
        "per_donor_log_loss": {
            hashlib.sha256(donor.encode()).hexdigest(): value
            for donor, value in donor_log_loss.items()
        },
        "per_donor_calibration_bins_equal_width_10": {
            hashlib.sha256(donor.encode()).hexdigest(): value
            for donor, value in donor_bins.items()
        },
    }


def _paired_donor_difference(
    candidate: Mapping[str, Any], baseline: Mapping[str, Any]
) -> dict[str, Any]:
    candidate_accuracy = candidate["per_donor_accuracy"]
    baseline_accuracy = baseline["per_donor_accuracy"]
    donors = sorted(candidate_accuracy)
    differences = [
        candidate_accuracy[donor] - baseline_accuracy[donor] for donor in donors
    ]
    ordered = sorted(differences)
    rng = random.Random(BOOTSTRAP_SEED)
    means: list[float] = []
    count = len(ordered)
    for _ in range(BOOTSTRAP_RESAMPLES):
        means.append(
            sum(ordered[rng.randrange(count)] for _ in range(count)) / count
        )
    batch_size = len(means) // 20
    batch_lowers = [
        _quantile(sorted(means[i * batch_size:(i + 1) * batch_size]), 0.025)
        for i in range(20)
    ]
    batch_mean = sum(batch_lowers) / len(batch_lowers)
    mc_se = math.sqrt(
        sum((value - batch_mean) ** 2 for value in batch_lowers)
        / (len(batch_lowers) - 1)
    ) / math.sqrt(len(batch_lowers))
    means.sort()
    return {
        "donors": count,
        "donor_mean_difference": sum(differences) / count,
        "pooled_cell_accuracy_difference": (
            candidate["accuracy_pooled_cells"] - baseline["accuracy_pooled_cells"]
        ),
        "donor_bootstrap_95ci": [
            _quantile(means, 0.025),
            _quantile(means, 0.975),
        ],
        "bootstrap_resamples": BOOTSTRAP_RESAMPLES,
        "bootstrap_seed": BOOTSTRAP_SEED,
        "bootstrap_lower_bound_mc_se_batch_estimate": mc_se,
        "candidate_better_donors": sum(1 for value in differences if value > 0),
        "candidate_worse_donors": sum(1 for value in differences if value < 0),
        "tied_donors": sum(1 for value in differences if value == 0),
        "per_donor_difference": dict(zip(donors, differences)),
        "worst_donor_difference": min(differences),
        "candidate_worse_donor_share": sum(1 for v in differences if v < 0) / count,
        "donor_difference_q10": _quantile(ordered, 0.1),
    }
