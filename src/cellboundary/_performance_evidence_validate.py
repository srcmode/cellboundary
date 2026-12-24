"""The validate_report entry point: strict report revalidation.

Split out of performance_evidence.py without behaviour change. This
remains the largest piece because validate_report is one function
with shared local state; decomposing it by report section is a
separate, separately reviewed change."""

from __future__ import annotations

import hashlib
import json
import math
import random
from typing import Any, Mapping, Sequence
from cellboundary._performance_evidence_constants import (
    BOOTSTRAP_RESAMPLES,
    BOOTSTRAP_SEED,
    COMPARISON_EPSILON,
    DEFINITIONS,
    DISTINCTNESS_FLOOR,
    ENGINE_VERSION,
    HIGH_CONFIDENCE_BANDS,
    INPUT_IDENTITY_FIELDS,
    MAXIMUM_CLASSES,
    MAXIMUM_DONORS,
    MAXIMUM_IDENTIFIER_LENGTH,
    MAXIMUM_PROBABILITY_ENTRIES,
    MAXIMUM_ROWS,
    MINIMUM_CELLS_PER_DONOR_FOR_PASS,
    MINIMUM_DONORS_FOR_PASS,
    RATIO_ABSOLUTE_FLOOR,
    REQUIRED_RULE_FIELDS,
    RESULTS,
    ROW_SUM_TOLERANCE,
    SCHEMA_VERSION,
    UNAUTHENTICATED_FIELDS,
    WARNINGS,
)
from cellboundary._performance_evidence_gates import (
    _expected_gates,
    _gate,
    _validate_rule_contents,
)
from cellboundary._performance_evidence_identifiers import (
    _clean_identifier,
    _folded_unique,
    _is_number,
)
from cellboundary._performance_evidence_metrics import (
    _distribution,
    _quantile,
    _subgroup_loss_bounds,
)


def validate_report(report: Any) -> list[str]:
    """Validation stricter than performance_evidence_report_v1 schema.

    The schema is a structural subset. This validator is authoritative
    where they differ, including exact integer types and PASS gate
    recomputation from metrics and the recorded rule. This does not
    prove authenticity. A fabricated internally consistent report can
    still validate, exactly as with Transfer Preflight reports.
    The warnings and reproducibility fields are labelled unauthenticated
    in every report and are not covered by run_id, although their shape
    and recorded bootstrap constants are checked here.
    """
    if not isinstance(report, Mapping):
        return ["report must be an object"]
    # Iterative size and depth guard before any recursive walk, so a
    # deeply nested or oversized fabricated report returns errors
    # instead of exhausting the stack.
    stack = [(report, 0)]
    nodes = 0
    while stack:
        value, depth = stack.pop()
        nodes += 1
        if depth > 64 or nodes > 2000000:
            return ["report exceeds the recorded size or depth cap"]
        if isinstance(value, Mapping):
            stack.extend((item, depth + 1) for item in value.values())
        elif isinstance(value, list):
            stack.extend((item, depth + 1) for item in value)
    # Non Python JSON writers emit integral floats as integers.
    # Normalize those back to floats outside known integer fields so
    # a genuine report survives that round trip. Counts, indexes,
    # supports and seeds stay exact integers.
    integer_keys = {
        "cells", "donors", "n", "bin", "group", "support",
        "minimum_class_support", "zero_true_probability_cells",
        "confidence_exact_1_cells", "confidence_exact_1_errors",
        "bootstrap_resamples", "bootstrap_seed",
        "candidate_better_donors", "candidate_worse_donors",
        "tied_donors", "comparison_family_size", "minimum_class_support",
        "per_donor_cells",
    }

    float_map_keys = {
        "per_class_recall", "per_donor_accuracy",
        "per_donor_top_label_ece_equal_width_10", "per_donor_log_loss",
        "per_donor_difference",
        "per_donor_mean_absolute_probability_difference",
    }

    def normalize(value: Any, key: str = "", parent: str = "", path: tuple = ()) -> Any:
        # Path aware. Class and donor names are data, never
        # structural keys, so a class named per_class_recall or
        # per_donor_cells cannot select normalization behaviour.
        if isinstance(value, Mapping):
            if path in (
                ("metrics", "candidate", "per_donor_cells"),
                ("metrics", "baseline", "per_donor_cells"),
            ):
                return dict(value)
            return {
                k: normalize(v, k, key, path + (k,))
                for k, v in value.items()
            }
        if isinstance(value, list):
            return [normalize(item, key, parent, path) for item in value]
        in_float_map = len(path) == 4 and path[2] in float_map_keys and (
            (
                path[0] == "metrics"
                and path[1] in ("candidate", "baseline", "paired_baseline_comparison")
            )
            or path[:2] == ("gates", "details")
        )
        if (
            isinstance(value, int) and not isinstance(value, bool)
            and abs(value) <= 10 ** 15
            and (
                in_float_map
                or (
                    key not in integer_keys
                    and not (key.endswith("_cells") and "confidence" in key)
                    and key not in {"candidate_cells", "baseline_cells"}
                    and not key.endswith("_errors")
                    and not key.endswith("_support")
                    and not key.endswith("_donors")
                )
            )
        ):
            return float(value)
        return value

    report = normalize(report)
    errors: list[str] = []
    bootstrap_cache: dict[tuple, tuple[list[float], float]] = {}

    def bootstrap_recompute(diff_values: Sequence[float]) -> tuple[list[float], float]:
        key = tuple(sorted(float(v) for v in diff_values))
        if key not in bootstrap_cache:
            rng = random.Random(BOOTSTRAP_SEED)
            count = len(key)
            means = [
                sum(key[rng.randrange(count)] for _ in range(count)) / count
                for _ in range(BOOTSTRAP_RESAMPLES)
            ]
            batch = len(means) // 20
            batch_lowers = [
                _quantile(sorted(means[i * batch:(i + 1) * batch]), 0.025)
                for i in range(20)
            ]
            batch_mean = sum(batch_lowers) / len(batch_lowers)
            mc_se = math.sqrt(
                sum((v - batch_mean) ** 2 for v in batch_lowers)
                / (len(batch_lowers) - 1)
            ) / math.sqrt(len(batch_lowers))
            means.sort()
            bootstrap_cache[key] = (
                [_quantile(means, 0.025), _quantile(means, 0.975)],
                mc_se,
            )
        return bootstrap_cache[key]
    required = {
        "schema_version", "engine_version", "run_id", "overall_disposition",
        "gates", "metrics", "decision_rule", "input_identity",
        "evidence_refs", "missing_information", "unauthenticated_fields",
        "warnings", "reproducibility",
    }
    if set(report) != required:
        errors.append(f"report keys must be exactly {sorted(required)}")
    if report.get("schema_version") != SCHEMA_VERSION:
        errors.append("schema_version mismatch")
    if report.get("engine_version") != ENGINE_VERSION:
        errors.append("engine_version mismatch")
    if report.get("overall_disposition") not in RESULTS:
        errors.append("overall_disposition invalid")
    if report.get("unauthenticated_fields") != UNAUTHENTICATED_FIELDS:
        errors.append(
            "unauthenticated_fields must be exactly "
            f"{UNAUTHENTICATED_FIELDS}"
        )
    run_id = report.get("run_id")
    if not isinstance(run_id, str) or len(run_id) != 64 or any(c not in "0123456789abcdef" for c in run_id):
        errors.append("run_id must be lowercase sha256")

    def clean_list(value: Any, allow_single_spaces: bool, max_length: int = MAXIMUM_IDENTIFIER_LENGTH) -> bool:
        return (
            isinstance(value, list)
            and all(isinstance(item, str) for item in value)
            and all(
                _clean_identifier(item, allow_single_spaces=allow_single_spaces, max_length=max_length)
                for item in value
            )
            and len(set(value)) == len(value)
        )

    gates = report.get("gates")
    if not isinstance(gates, list) or [g.get("gate") if isinstance(g, Mapping) else None for g in gates] != ["baseline_comparison", "calibration_evidence"]:
        errors.append("gates must be baseline_comparison then calibration_evidence")
        gates = gates if isinstance(gates, list) else []
    results = []
    for gate in gates:
        if not isinstance(gate, Mapping) or not {"gate", "result", "findings", "missing_information"} <= set(gate) <= {"gate", "result", "findings", "missing_information", "details"}:
            errors.append("gate keys invalid")
            continue
        if gate.get("result") not in RESULTS:
            errors.append("gate result invalid")
        else:
            results.append(gate["result"])
        if not clean_list(gate.get("findings"), True, 10000) or not gate["findings"]:
            errors.append("gate findings invalid")
        if not clean_list(gate.get("missing_information"), False) or gate["missing_information"] != sorted(gate["missing_information"]):
            errors.append("gate missing_information invalid")
        if "details" in gate and (
            not isinstance(gate["details"], Mapping) or not gate["details"]
        ):
            errors.append("gate details must be a non empty object")
    expected = "FAIL" if "FAIL" in results else "UNKNOWN" if "UNKNOWN" in results else "PASS" if len(results) == 2 else None
    if expected is not None and report.get("overall_disposition") != expected:
        errors.append("overall_disposition does not match gates")
    for field in ("metrics", "decision_rule", "input_identity", "reproducibility"):
        if not isinstance(report.get(field), Mapping):
            errors.append(f"{field} must be an object")
    if isinstance(report.get("evidence_refs"), list) and len(report["evidence_refs"]) > 10000:
        errors.append("evidence_refs exceeds the recorded size cap")
    elif not clean_list(report.get("evidence_refs"), True):
        errors.append("evidence_refs must be unique clean non empty strings")
    elif not _folded_unique(report["evidence_refs"]):
        errors.append("evidence_refs collide after folding")
    elif report["evidence_refs"] != sorted(report["evidence_refs"]):
        errors.append("evidence_refs must be sorted")
    if not clean_list(report.get("missing_information"), False) or report["missing_information"] != sorted(report["missing_information"]):
        errors.append("missing_information must be sorted unique clean non empty strings")
    if report.get("warnings") != WARNINGS:
        errors.append("warnings must equal the engine warning text exactly")

    repro = report.get("reproducibility")
    if isinstance(repro, Mapping):
        expected_repro = {
            "engine": "cellboundary.performance_evidence",
            "foundation_inference_run": False,
            "network_used": False,
            "bootstrap_resamples": BOOTSTRAP_RESAMPLES,
            "bootstrap_seed": BOOTSTRAP_SEED,
        }
        if dict(repro) != expected_repro:
            errors.append(
                "reproducibility must record the engine and false "
                "foundation and network flags and the bootstrap seed and "
                "resample constants"
            )

    def is_int(value: Any) -> bool:
        return isinstance(value, int) and not isinstance(value, bool)

    def number_between(value: Any, low: float, high: float) -> bool:
        return _is_number(value) and low <= float(value) <= high

    metrics = report.get("metrics")
    if isinstance(metrics, Mapping) and metrics:
        if set(metrics) != {
            "candidate", "baseline", "paired_baseline_comparison",
            "definitions",
        }:
            errors.append("metrics fields invalid")
        for side in ("candidate", "baseline"):
            method = metrics.get(side)
            if not isinstance(method, Mapping) or not method:
                errors.append(f"metrics {side} must be a non empty object")
                continue
            for field in ("cells", "donors"):
                if not is_int(method.get(field)) or method[field] < 1:
                    errors.append(f"metrics {side} {field} invalid")
            for field in (
                "accuracy_pooled_cells", "accuracy_donor_mean",
                "balanced_accuracy", "top_label_ece_equal_width_10",
                "top_label_ece_equal_count_10",
                "classwise_ece_equal_width_10_macro",
            ):
                if not number_between(method.get(field), 0.0, 1.0):
                    errors.append(f"metrics {side} {field} invalid")
            for field in (
                "brier_mean_sum_over_classes",
                "brier_mean_average_over_classes",
            ):
                if not _is_number(method.get(field)) or method[field] < 0:
                    errors.append(f"metrics {side} {field} invalid")
            if method.get("log_loss_natural") is not None and (
                not _is_number(method["log_loss_natural"])
                or method["log_loss_natural"] < 0
            ):
                errors.append(f"metrics {side} log_loss_natural invalid")
            recalls = method.get("per_class_recall")
            if not isinstance(recalls, Mapping) or not recalls or not all(
                _clean_identifier(name, allow_single_spaces=True)
                and (value is None or number_between(value, 0.0, 1.0))
                for name, value in recalls.items()
            ):
                errors.append(f"metrics {side} per_class_recall invalid")
            for field in (
                "minimum_class_support", "zero_true_probability_cells",
                "confidence_exact_1_cells", "confidence_exact_1_errors",
            ):
                if not is_int(method.get(field)) or method[field] < 0:
                    errors.append(f"metrics {side} {field} invalid")
            for field in (
                "calibration_bins_equal_width_10",
            ):
                if not isinstance(method.get(field), list) or not method[field]:
                    errors.append(f"metrics {side} {field} invalid")
            for field in (
                "classwise_calibration",
                "donor_accuracy_distribution",
                "donor_top_label_ece_equal_width_10_distribution",
                "per_donor_accuracy",
                "per_donor_top_label_ece_equal_width_10",
            ):
                if not isinstance(method.get(field), Mapping) or not method[field]:
                    errors.append(f"metrics {side} {field} invalid")
            for threshold in (*HIGH_CONFIDENCE_BANDS, 0.999):
                band_label = (
                    "0_999" if threshold == 0.999
                    else f"{threshold:.2f}".replace(".", "_")
                )
                for suffix in ("cells", "errors"):
                    field = f"confidence_at_least_{band_label}_{suffix}"
                    if not is_int(method.get(field)) or method[field] < 0:
                        errors.append(f"metrics {side} {field} invalid")
                for suffix in ("mean_confidence", "error_rate"):
                    field = f"confidence_at_least_{band_label}_{suffix}"
                    if method.get(field) is not None and not number_between(
                        method[field], 0.0, 1.0
                    ):
                        errors.append(f"metrics {side} {field} invalid")
        paired = metrics.get("paired_baseline_comparison")
        if not isinstance(paired, Mapping) or not paired:
            errors.append("metrics paired_baseline_comparison must be a non empty object")
        else:
            if not is_int(paired.get("donors")) or paired["donors"] < 1:
                errors.append("paired donors invalid")
            for field in (
                "donor_mean_difference",
                "pooled_cell_accuracy_difference",
                "worst_donor_difference",
            ):
                if not number_between(paired.get(field), -1.0, 1.0):
                    errors.append(f"paired {field} invalid")
            interval = paired.get("donor_bootstrap_95ci")
            if (
                not isinstance(interval, list) or len(interval) != 2
                or not all(number_between(v, -1.0, 1.0) for v in interval)
                or interval[0] > interval[1]
            ):
                errors.append("paired donor_bootstrap_95ci invalid")
            if paired.get("bootstrap_resamples") != BOOTSTRAP_RESAMPLES:
                errors.append("paired bootstrap_resamples invalid")
            if paired.get("bootstrap_seed") != BOOTSTRAP_SEED:
                errors.append("paired bootstrap_seed invalid")
            mc_se = paired.get("bootstrap_lower_bound_mc_se_batch_estimate")
            if not _is_number(mc_se) or mc_se < 0:
                errors.append("paired bootstrap Monte Carlo standard error invalid")
            for field in (
                "candidate_better_donors", "candidate_worse_donors",
                "tied_donors",
            ):
                if not is_int(paired.get(field)) or paired[field] < 0:
                    errors.append(f"paired {field} invalid")
            if not number_between(
                paired.get("candidate_worse_donor_share"), 0.0, 1.0
            ):
                errors.append("paired candidate_worse_donor_share invalid")
            if not number_between(paired.get("donor_difference_q10"), -1.0, 1.0):
                errors.append("paired donor_difference_q10 invalid")
            share_margin = paired.get("candidate_worse_than_margin_donor_share")
            if share_margin is not None and not number_between(share_margin, 0.0, 1.0):
                errors.append("paired candidate_worse_than_margin_donor_share invalid")
            if not number_between(
                paired.get(
                    "candidate_baseline_mean_absolute_probability_difference"
                ), 0.0, 1.0
            ):
                errors.append("paired distinctness difference invalid")
            per_donor = paired.get("per_donor_difference")
            if not isinstance(per_donor, Mapping) or not per_donor or not all(
                number_between(value, -1.0, 1.0)
                for value in per_donor.values()
            ):
                errors.append("paired per_donor_difference invalid")
        definitions = metrics.get("definitions")
        if not isinstance(definitions, Mapping) or not definitions or not all(
            _clean_identifier(name) and _clean_identifier(
                value, allow_single_spaces=True
            )
            for name, value in definitions.items()
        ):
            errors.append("metrics definitions must be clean named definitions")
        elif not {
            "log_loss_natural", "brier_mean_sum_over_classes",
            "top_label_ece_equal_width_10", "balanced_accuracy",
            "graded_high_confidence_bands", "ratio_absolute_floor",
        } <= set(definitions):
            errors.append("metrics definitions incomplete")

        # Exact metric key sets. Extra invented metric fields must not
        # ride inside a validated report.
        method_keys = {
            "cells", "donors", "accuracy_pooled_cells",
            "accuracy_donor_mean", "balanced_accuracy",
            "per_class_recall", "minimum_class_support",
            "log_loss_natural", "zero_true_probability_cells",
            "brier_mean_sum_over_classes",
            "brier_mean_average_over_classes",
            "top_label_ece_equal_width_10",
            "top_label_ece_equal_count_10",
            "classwise_ece_equal_width_10_macro",
            "classwise_calibration",
            "calibration_bins_equal_width_10",
            "donor_accuracy_distribution",
            "donor_top_label_ece_equal_width_10_distribution",
            "donor_log_loss_distribution", "per_donor_accuracy",
            "per_donor_top_label_ece_equal_width_10",
            "confidence_exact_1_cells", "confidence_exact_1_errors",
            "calibration_groups_equal_count_10",
            "classwise_calibration_bins_equal_width_10",
            "per_donor_cells",
            "per_donor_calibration_bins_equal_width_10",
            "per_donor_log_loss",
        }
        for threshold in (*HIGH_CONFIDENCE_BANDS, 0.999):
            band_label = (
                "0_999" if threshold == 0.999
                else f"{threshold:.2f}".replace(".", "_")
            )
            for suffix in ("cells", "errors", "mean_confidence", "error_rate"):
                method_keys.add(f"confidence_at_least_{band_label}_{suffix}")
        for side in ("candidate", "baseline"):
            method = metrics.get(side)
            if isinstance(method, Mapping) and set(method) != method_keys:
                errors.append(f"metrics {side} keys must be exactly the engine metric fields")
        paired_keys = {
            "donors", "donor_mean_difference", "donor_bootstrap_95ci",
            "bootstrap_resamples", "bootstrap_seed",
            "bootstrap_lower_bound_mc_se_batch_estimate",
            "pooled_cell_accuracy_difference", "worst_donor_difference",
            "donor_difference_q10", "candidate_better_donors",
            "candidate_worse_donors", "tied_donors",
            "candidate_worse_donor_share",
            "candidate_worse_than_margin_donor_share",
            "candidate_baseline_mean_absolute_probability_difference",
            "candidate_baseline_mean_squared_probability_difference",
            "per_donor_mean_absolute_probability_difference",
            "per_donor_difference",
        }
        if isinstance(paired, Mapping) and set(paired) != paired_keys:
            errors.append("paired keys must be exactly the engine paired fields")
        identity_v = report.get("input_identity")
        if isinstance(identity_v, Mapping) and isinstance(
            identity_v.get("classes"), list
        ) and all(isinstance(name, str) for name in identity_v["classes"]):
            for side in ("candidate", "baseline"):
                method = metrics.get(side)
                if isinstance(method, Mapping):
                    # JSON object key order is not semantic and the
                    # writers sort keys, so compare class sets. A
                    # serialized genuine report must validate.
                    recalls_v = method.get("per_class_recall")
                    if not isinstance(recalls_v, Mapping) or set(recalls_v) != set(identity_v["classes"]):
                        errors.append(f"metrics {side} per class recall classes must match input identity classes")
                    classwise_v = method.get("classwise_calibration")
                    if not isinstance(classwise_v, Mapping) or set(classwise_v) != set(identity_v["classes"]):
                        errors.append(f"metrics {side} classwise calibration classes must match input identity classes")
                    if method.get("cells") != identity_v.get("cells") or method.get("donors") != identity_v.get("donors"):
                        errors.append(f"metrics {side} cells and donors must match input identity")

        # Internal metric consistency for every report carrying metrics.
        # A fabricated report that contradicts its own metrics must not
        # validate, whatever its disposition. Internally consistent
        # fabrication remains possible and is not authenticity.
        try:
            def _close(a, b):
                return _is_number(a) and _is_number(b) and abs(float(a) - float(b)) <= 1e-9
            cand_m = metrics["candidate"]; base_m = metrics["baseline"]
            paired_m = metrics["paired_baseline_comparison"]
            for side_m in (cand_m, base_m):
                classes_n = len(side_m["per_class_recall"])
                if not (0.0 <= side_m["brier_mean_sum_over_classes"] <= 2.0 + 1e-9):
                    errors.append("brier sum outside zero to two")
                if not _close(side_m["brier_mean_average_over_classes"] * classes_n, side_m["brier_mean_sum_over_classes"]):
                    errors.append("brier average does not recompute from brier sum")
                if (side_m["log_loss_natural"] is None) != (side_m["zero_true_probability_cells"] > 0):
                    errors.append("log loss presence contradicts zero true probability cells")
                per_donor_acc = side_m["per_donor_accuracy"]
                if len(per_donor_acc) != side_m["donors"]:
                    errors.append("per donor accuracy count contradicts donors")
                if not _close(side_m["accuracy_donor_mean"], sum(per_donor_acc.values()) / len(per_donor_acc)):
                    errors.append("donor mean accuracy does not recompute")
                recalls_m = [v for v in side_m["per_class_recall"].values() if v is not None]
                if not recalls_m or not _close(side_m["balanced_accuracy"], sum(recalls_m) / len(recalls_m)):
                    errors.append("balanced accuracy does not recompute from recalls")
                classwise = side_m["classwise_calibration"]
                if set(classwise) != set(side_m["per_class_recall"]):
                    errors.append("classwise calibration classes contradict recalls")
                for class_value in classwise.values():
                    if not isinstance(class_value, Mapping) or set(class_value) != {"support", "ece"}:
                        errors.append("classwise calibration values must carry exactly support and ece")
                    elif not is_int(class_value["support"]) or class_value["support"] < 0 or not number_between(class_value["ece"], 0.0, 1.0):
                        errors.append("classwise calibration support or ece invalid")
                    elif not class_value["support"] and class_value["ece"] < 0.0:
                        errors.append("zero support class ece invalid")
                supports = [v["support"] for v in classwise.values()]
                if sum(supports) != side_m["cells"]:
                    errors.append("class support does not sum to cells")
                if side_m["minimum_class_support"] != min(supports):
                    errors.append("minimum class support does not recompute")
                supported_ece = [v["ece"] for v in classwise.values() if v["support"]]
                if supported_ece and not _close(side_m["classwise_ece_equal_width_10_macro"], sum(supported_ece) / len(supported_ece)):
                    errors.append("classwise ECE macro does not recompute")
                for name, values in (
                    ("donor_accuracy_distribution", per_donor_acc),
                    ("donor_top_label_ece_equal_width_10_distribution", side_m["per_donor_top_label_ece_equal_width_10"]),
                ):
                    expected_dist = _distribution(list(values.values()))
                    actual_dist = side_m[name]
                    if set(actual_dist) != set(expected_dist) or any(
                        not _close(actual_dist[k], expected_dist[k]) for k in expected_dist
                    ):
                        errors.append(f"{name} does not recompute")
                # Pooled accuracy recomputes from recall times support.
                pooled_recomputed = sum(
                    (side_m["per_class_recall"][name] or 0.0) * classwise[name]["support"]
                    for name in classwise
                ) / side_m["cells"]
                if not _close(side_m["accuracy_pooled_cells"], pooled_recomputed):
                    errors.append("pooled accuracy does not recompute from recall and support")
                for donor_map_name, donor_map in (
                    ("per_donor_accuracy", per_donor_acc),
                    ("per_donor_top_label_ece_equal_width_10", side_m["per_donor_top_label_ece_equal_width_10"]),
                ):
                    if set(donor_map) != set(per_donor_acc):
                        errors.append(f"{donor_map_name} donors contradict per donor accuracy")
                    for donor_key, donor_value in donor_map.items():
                        if not isinstance(donor_key, str) or len(donor_key) != 64 or any(c not in "0123456789abcdef" for c in donor_key):
                            errors.append(f"{donor_map_name} keys must be donor sha256 hashes")
                            break
                        if not number_between(donor_value, 0.0, 1.0):
                            errors.append(f"{donor_map_name} values must lie in zero to one")
                            break
                donor_log_dist = side_m["donor_log_loss_distribution"]
                if side_m["log_loss_natural"] is None:
                    if donor_log_dist is not None:
                        errors.append("donor log loss distribution must be null when log loss is undefined")
                elif not isinstance(donor_log_dist, Mapping) or set(donor_log_dist) != {"n", "minimum", "q25", "median", "q75", "q90", "maximum", "mean"}:
                    errors.append("donor log loss distribution must carry exactly the distribution fields")
                else:
                    ordered_dist = [donor_log_dist[k] for k in ("minimum", "q25", "median", "q75", "q90", "maximum")]
                    if donor_log_dist["n"] != side_m["donors"] or not all(_is_number(v) and v >= 0 for v in ordered_dist + [donor_log_dist["mean"]]) or any(ordered_dist[i + 1] < ordered_dist[i] - 1e-12 for i in range(len(ordered_dist) - 1)) or not (ordered_dist[0] - 1e-9 <= donor_log_dist["mean"] <= ordered_dist[-1] + 1e-9):
                        errors.append("donor log loss distribution invalid")
                    elif donor_log_dist["n"]:
                        # Nonnegative donor values force mean bounds
                        # from the maximum and the upper quantiles.
                        mean_floor = max(
                            ordered_dist[-1] / donor_log_dist["n"],
                            ordered_dist[2] / 2.0,
                            ordered_dist[3] / 4.0,
                            ordered_dist[4] / 10.0,
                            (ordered_dist[-1] + (donor_log_dist["n"] - 1) * ordered_dist[0]) / donor_log_dist["n"],
                        )
                        mean_ceiling = (
                            ordered_dist[0]
                            + (donor_log_dist["n"] - 1) * ordered_dist[-1]
                        ) / donor_log_dist["n"]
                        if donor_log_dist["mean"] + 1e-9 < mean_floor or donor_log_dist["mean"] > mean_ceiling + 1e-9:
                            errors.append("donor log loss distribution mean impossible")
                # Zero loss implications. Perfect confident prediction is
                # the only route to zero log loss or zero Brier.
                if side_m["log_loss_natural"] == 0.0 and not (
                    _close(side_m["accuracy_pooled_cells"], 1.0)
                    and _close(side_m["brier_mean_sum_over_classes"], 0.0)
                    and _close(side_m["top_label_ece_equal_width_10"], 0.0)
                ):
                    errors.append("zero log loss contradicts accuracy brier or ece")
                if side_m["brier_mean_sum_over_classes"] == 0.0 and not (
                    _close(side_m["accuracy_pooled_cells"], 1.0)
                    and side_m["log_loss_natural"] == 0.0
                    and _close(side_m["top_label_ece_equal_width_10"], 0.0)
                ):
                    errors.append("zero brier contradicts accuracy log loss or ece")
                if side_m["accuracy_pooled_cells"] < 1.0 - 1e-9 and side_m["log_loss_natural"] == 0.0:
                    errors.append("imperfect accuracy cannot carry zero log loss")
                # Supported recall, integer correct cells, pooled
                # range and loss lower bounds are report internal.
                for class_name, class_value in classwise.items():
                    recall_m = side_m["per_class_recall"][class_name]
                    if class_value["support"]:
                        if recall_m is None:
                            errors.append("supported class recall must not be null")
                        elif abs(recall_m * class_value["support"] - round(recall_m * class_value["support"])) > 1e-6:
                            errors.append("per class recall implies fractional correct cells")
                    elif recall_m is not None:
                        errors.append("zero support class recall must be null")
                donor_acc_values = list(per_donor_acc.values())
                if donor_acc_values and not (
                    min(donor_acc_values) - 1e-9
                    <= side_m["accuracy_pooled_cells"]
                    <= max(donor_acc_values) + 1e-9
                ):
                    errors.append("pooled accuracy outside donor accuracy range")
                error_rate_m = 1.0 - side_m["accuracy_pooled_cells"]
                if side_m["zero_true_probability_cells"] > error_rate_m * side_m["cells"] + 1e-6:
                    errors.append("zero true probability cells exceed errors")
                if side_m["log_loss_natural"] is not None and side_m["log_loss_natural"] + 1e-9 < error_rate_m * math.log(2.0):
                    errors.append("log loss below error rate lower bound")
                if side_m["brier_mean_sum_over_classes"] + 1e-9 < 0.5 * error_rate_m:
                    errors.append("brier below error rate lower bound")
                if isinstance(donor_log_dist, Mapping) and side_m["log_loss_natural"] is not None:
                    if not (donor_log_dist["minimum"] - 1e-9 <= side_m["log_loss_natural"] <= donor_log_dist["maximum"] + 1e-9):
                        errors.append("pooled log loss outside donor log loss range")
                donor_ece_max = side_m["donor_top_label_ece_equal_width_10_distribution"].get("maximum")
                if _is_number(donor_ece_max) and side_m["top_label_ece_equal_width_10"] > float(donor_ece_max) + 1e-9:
                    # Pooled ECE is at most the cell weighted donor
                    # ECE mean, which is at most the donor maximum.
                    errors.append("pooled ECE exceeds donor ECE maximum")
                bins_m = side_m["calibration_bins_equal_width_10"]
                for bin_index, bin_value in enumerate(bins_m if isinstance(bins_m, list) else []):
                    if not isinstance(bin_value, Mapping) or set(bin_value) != {"bin", "n", "mean_confidence", "accuracy", "absolute_gap"}:
                        errors.append("calibration bins must carry exactly bin n mean_confidence accuracy absolute_gap")
                        break
                    if bin_value["bin"] != bin_index or not is_int(bin_value["n"]) or bin_value["n"] < 0:
                        errors.append("calibration bin index or n invalid")
                        break
                    if bin_value["n"] and not (
                        number_between(bin_value["mean_confidence"], bin_index / 10.0, min(1.0, (bin_index + 1) / 10.0))
                        and number_between(bin_value["accuracy"], 0.0, 1.0)
                        and number_between(bin_value["absolute_gap"], 0.0, 1.0)
                    ):
                        errors.append("calibration bin values outside bin range")
                        break
                if len(bins_m) != 10 or sum(b["n"] for b in bins_m) != side_m["cells"]:
                    errors.append("calibration bins do not sum to cells")
                else:
                    ece_m = 0.0
                    for b in bins_m:
                        if b["n"]:
                            if not _close(b["absolute_gap"], abs(b["accuracy"] - b["mean_confidence"])):
                                errors.append("calibration bin gap does not recompute")
                            ece_m += b["n"] / side_m["cells"] * b["absolute_gap"]
                        elif b["mean_confidence"] is not None or b["accuracy"] is not None or b["absolute_gap"] is not None:
                            errors.append("empty calibration bin must carry null values")
                    if not _close(side_m["top_label_ece_equal_width_10"], ece_m):
                        errors.append("top label ECE does not recompute from bins")
                    # Bin forced bounds. Mean confidence and accuracy
                    # in each bin force lower bounds on log loss and
                    # Brier, on equal count ECE through the overall
                    # gap, and on classwise ECE through high bins
                    # where probability above one half identifies the
                    # predicted class. Maximum probability also
                    # cannot fall below one over the class count.
                    classes_m = max(1, len(side_m["per_class_recall"]))
                    overall_mean_conf = sum(
                        b["n"] * b["mean_confidence"] for b in bins_m if b["n"]
                    ) / side_m["cells"]
                    if side_m["top_label_ece_equal_count_10"] + 1e-9 < abs(
                        side_m["accuracy_pooled_cells"] - overall_mean_conf
                    ):
                        errors.append("equal count ECE below overall confidence gap")
                    high_bin_ece = sum(
                        b["n"] / side_m["cells"] * b["absolute_gap"]
                        for b in bins_m[5:] if b["n"]
                    )
                    supported_m = max(1, sum(1 for v in classwise.values() if v["support"]))
                    if side_m["classwise_ece_equal_width_10_macro"] + 1e-9 < high_bin_ece / supported_m:
                        errors.append("classwise ECE below high bin forced bound")
                    log_floor = 0.0
                    brier_floor = 0.0
                    for bin_index, b in enumerate(bins_m):
                        if not b["n"]:
                            continue
                        if b["mean_confidence"] + 1e-9 < 1.0 / classes_m:
                            errors.append("calibration bin mean confidence below chance maximum")
                        lo_m = max(bin_index / 10.0, 1.0 / classes_m)
                        hi_m = min(1.0, (bin_index + 1) / 10.0)
                        acc_m = float(b["accuracy"])
                        conf_m = float(b["mean_confidence"])
                        weight_m = b["n"] / side_m["cells"]
                        if acc_m <= 0.0 or acc_m >= 1.0:
                            x_m = conf_m
                            y_m = conf_m
                            log_bin = (
                                -math.log(max(conf_m, 1e-300)) if acc_m >= 1.0
                                else -math.log(max(min(conf_m, 1.0 - conf_m + ROW_SUM_TOLERANCE), 1e-300))
                            )
                            brier_bin = (
                                classes_m / max(1, classes_m - 1) * (1.0 - conf_m) ** 2
                                if acc_m >= 1.0 and classes_m > 1
                                else 2.0 * conf_m ** 2
                            )
                            log_floor += weight_m * log_bin
                            brier_floor += weight_m * brier_bin
                            continue
                        # Correct subgroup mean confidence x and
                        # incorrect subgroup mean y obey
                        # acc*x+(1-acc)*y=conf with x and y in the
                        # bin. Jensen inside each subgroup gives
                        # convex lower bounds. Ternary search over
                        # the feasible x interval minimises them.
                        x_low = max(lo_m, (conf_m - (1.0 - acc_m) * hi_m) / acc_m)
                        x_high = min(hi_m, (conf_m - (1.0 - acc_m) * lo_m) / acc_m)
                        if x_low > x_high + 1e-9:
                            errors.append("calibration bin accuracy and mean confidence infeasible")
                            continue
                        x_low = min(x_low, x_high)
                        x_high = max(x_low, x_high)
                        def _log_objective(x_value, acc_m=acc_m, conf_m=conf_m):
                            y_value = (conf_m - acc_m * x_value) / (1.0 - acc_m)
                            return (
                                acc_m * -math.log(max(x_value, 1e-300))
                                + (1.0 - acc_m) * -math.log(max(min(y_value, 1.0 - y_value + ROW_SUM_TOLERANCE), 1e-300))
                            )
                        def _brier_objective(x_value, acc_m=acc_m, conf_m=conf_m, classes_m=classes_m):
                            y_value = (conf_m - acc_m * x_value) / (1.0 - acc_m)
                            correct_term = (
                                classes_m / max(1, classes_m - 1) * (1.0 - x_value) ** 2
                                if classes_m > 1 else 0.0
                            )
                            return acc_m * correct_term + (1.0 - acc_m) * 2.0 * y_value ** 2
                        for objective, is_log in ((_log_objective, True), (_brier_objective, False)):
                            left_m, right_m = x_low, x_high
                            for _ in range(80):
                                third_m = (right_m - left_m) / 3.0
                                if objective(left_m + third_m) <= objective(right_m - third_m):
                                    right_m -= third_m
                                else:
                                    left_m += third_m
                            bound_m = objective((left_m + right_m) / 2.0)
                            if is_log:
                                log_floor += weight_m * bound_m
                            else:
                                brier_floor += weight_m * bound_m
                    # Bound slack covers the recorded row sum
                    # tolerance. Genuine rows summing to one within
                    # 1e-6 move log loss and Brier by about 1e-5.
                    if side_m["log_loss_natural"] is not None and side_m["log_loss_natural"] + 2e-5 < log_floor:
                        errors.append("log loss below calibration bin forced bound")
                    if side_m["brier_mean_sum_over_classes"] + 2e-5 < brier_floor:
                        errors.append("brier below calibration bin forced bound")
                    # Bin forced upper bounds, including the exact
                    # two class error term. See _subgroup_loss_bounds.
                    _, log_ceiling, _, brier_ceiling = _subgroup_loss_bounds(
                        [
                            (
                                b["n"], float(b["mean_confidence"]),
                                float(b["accuracy"]),
                                max(bin_index / 10.0, 1.0 / classes_m),
                                min(1.0, (bin_index + 1) / 10.0),
                            )
                            for bin_index, b in enumerate(bins_m) if b["n"]
                        ],
                        classes_m,
                    )
                    if side_m["brier_mean_sum_over_classes"] > brier_ceiling + 2e-5:
                        errors.append("brier above calibration bin forced bound")
                    if (
                        log_ceiling is not None
                        and side_m["log_loss_natural"] is not None
                        and side_m["log_loss_natural"] > log_ceiling + 2e-5
                    ):
                        errors.append("log loss above calibration bin forced bound")
                for threshold_m in (*HIGH_CONFIDENCE_BANDS, 0.999):
                    label_m = "0_999" if threshold_m == 0.999 else f"{threshold_m:.2f}".replace(".", "_")
                    band_cells = side_m[f"confidence_at_least_{label_m}_cells"]
                    band_errors = side_m[f"confidence_at_least_{label_m}_errors"]
                    band_rate = side_m[f"confidence_at_least_{label_m}_error_rate"]
                    band_mean = side_m[f"confidence_at_least_{label_m}_mean_confidence"]
                    if band_errors > band_cells or band_cells > side_m["cells"]:
                        errors.append("confidence band counts impossible")
                    if band_cells:
                        if not _close(band_rate, band_errors / band_cells):
                            errors.append("confidence band error rate does not recompute")
                        if not _is_number(band_mean) or not (threshold_m - 1e-9 <= float(band_mean) <= 1.0):
                            errors.append("confidence band mean confidence impossible")
                    elif band_rate is not None or band_mean is not None:
                        errors.append("empty confidence band must carry null rate and mean")
                band_counts = [
                    side_m[f"confidence_at_least_{label}_cells"]
                    for label in ("0_80", "0_90", "0_95", "0_99", "0_999")
                ]
                band_error_counts = [
                    side_m[f"confidence_at_least_{label}_errors"]
                    for label in ("0_80", "0_90", "0_95", "0_99", "0_999")
                ]
                if band_counts != sorted(band_counts, reverse=True) or band_error_counts != sorted(band_error_counts, reverse=True):
                    errors.append("confidence band counts must not increase with threshold")
                # Nested band segments must carry a feasible mean
                # confidence between the two thresholds.
                band_labels_m = ("0_80", "0_90", "0_95", "0_99", "0_999")
                band_thresholds_m = (0.80, 0.90, 0.95, 0.99, 0.999)
                for segment_index in range(len(band_labels_m) - 1):
                    low_label = band_labels_m[segment_index]
                    high_label = band_labels_m[segment_index + 1]
                    low_cells = side_m[f"confidence_at_least_{low_label}_cells"]
                    high_cells = side_m[f"confidence_at_least_{high_label}_cells"]
                    low_mean = side_m[f"confidence_at_least_{low_label}_mean_confidence"]
                    high_mean = side_m[f"confidence_at_least_{high_label}_mean_confidence"]
                    if low_cells == high_cells:
                        if low_cells and not _close(low_mean, high_mean):
                            errors.append("equal nested confidence bands must share mean confidence")
                    elif low_cells > high_cells and _is_number(low_mean) and (
                        not high_cells or _is_number(high_mean)
                    ):
                        segment_mean = (
                            low_cells * float(low_mean)
                            - high_cells * float(high_mean or 0.0)
                        ) / (low_cells - high_cells)
                        if not (
                            band_thresholds_m[segment_index] - 1e-9
                            <= segment_mean
                            <= band_thresholds_m[segment_index + 1] + 1e-9
                        ):
                            errors.append("nested confidence band segment mean impossible")
                total_errors_m = round(error_rate_m * side_m["cells"])
                total_correct_m = side_m["cells"] - total_errors_m
                if side_m["confidence_exact_1_errors"] > side_m["confidence_exact_1_cells"]:
                    errors.append("exact saturation errors exceed cells")
                if side_m["confidence_exact_1_cells"] > side_m["confidence_at_least_0_999_cells"]:
                    errors.append("exact saturation cells exceed near saturation cells")
                if side_m["confidence_exact_1_errors"] > side_m["confidence_at_least_0_999_errors"]:
                    errors.append("exact saturation errors exceed near saturation errors")
                if side_m["confidence_exact_1_errors"] > total_errors_m:
                    errors.append("exact saturation errors exceed total errors")
                if side_m["confidence_exact_1_cells"] - side_m["confidence_exact_1_errors"] > total_correct_m:
                    errors.append("exact saturation correct cells exceed total correct cells")
                if len(bins_m) == 10 and all(isinstance(b, Mapping) and is_int(b.get("n")) for b in bins_m):
                    for b in bins_m:
                        if b["n"] and _is_number(b.get("accuracy")) and abs(b["accuracy"] * b["n"] - round(b["accuracy"] * b["n"])) > 1e-6:
                            errors.append("calibration bin accuracy implies fractional correct cells")
                    for threshold_m, bin_start in ((0.80, 8), (0.90, 9)):
                        label_m = f"{threshold_m:.2f}".replace(".", "_")
                        band_bin_cells = sum(b["n"] for b in bins_m[bin_start:])
                        band_bin_errors = sum(
                            b["n"] - round(b["accuracy"] * b["n"])
                            for b in bins_m[bin_start:] if b["n"]
                        )
                        if side_m[f"confidence_at_least_{label_m}_cells"] != band_bin_cells:
                            errors.append("confidence band cells contradict calibration bins")
                        if side_m[f"confidence_at_least_{label_m}_errors"] != band_bin_errors:
                            errors.append("confidence band errors contradict calibration bins")
                        if band_bin_cells:
                            band_bin_mean = sum(
                                b["n"] * b["mean_confidence"]
                                for b in bins_m[bin_start:] if b["n"]
                            ) / band_bin_cells
                            if not _close(side_m[f"confidence_at_least_{label_m}_mean_confidence"], band_bin_mean):
                                errors.append("confidence band mean contradicts calibration bins")
                    if side_m["confidence_exact_1_cells"] > bins_m[9]["n"]:
                        errors.append("exact saturation cells exceed top calibration bin")
                    top_bin = bins_m[9]
                    if top_bin["n"] and _is_number(top_bin.get("mean_confidence")):
                        top_mean = float(top_bin["mean_confidence"])
                        exact_m = side_m["confidence_exact_1_cells"]
                        # Non exact top bin confidence lies in
                        # 0.9 to below 1. The bin mean bounds how
                        # many exact cells can exist.
                        if exact_m + 0.9 * (top_bin["n"] - exact_m) > top_bin["n"] * top_mean + 1e-6:
                            errors.append("exact saturation cells contradict top bin mean confidence")
                        if top_mean >= 1.0 - 1e-12 and exact_m != top_bin["n"]:
                            errors.append("top bin mean confidence one forces all exact saturation")
                        near_m = side_m["confidence_at_least_0_999_cells"]
                        if near_m > top_bin["n"]:
                            errors.append("near saturation cells exceed top calibration bin")
                        if 0.999 * near_m + 0.9 * (top_bin["n"] - near_m) > top_bin["n"] * top_mean + 1e-6:
                            errors.append("near saturation cells contradict top bin mean confidence")
                        if top_bin["n"] * top_mean > near_m + 0.999 * (top_bin["n"] - near_m) + 1e-6:
                            errors.append("top bin mean confidence contradicts near saturation cells")
                    if side_m["confidence_exact_1_cells"] == side_m["cells"] and not _close(
                        side_m["accuracy_pooled_cells"],
                        1.0 - side_m["confidence_exact_1_errors"] / side_m["cells"],
                    ):
                        errors.append("all exact saturation contradicts pooled accuracy")
            # Detailed bins recompute donor, equal count and
            # classwise ECE from the report itself. Changing only
            # an ECE value, its distribution or its gate details
            # must not validate.
            for side_m in (cand_m, base_m):
                donor_cells_m = side_m["per_donor_cells"]
                if set(donor_cells_m) != set(side_m["per_donor_accuracy"]) or not all(
                    is_int(v) and v >= 1 for v in donor_cells_m.values()
                ) or sum(donor_cells_m.values()) != side_m["cells"]:
                    errors.append("per donor cells contradict cells or donors")
                else:
                    for donor_key, donor_n in donor_cells_m.items():
                        acc_d = side_m["per_donor_accuracy"][donor_key]
                        if abs(acc_d * donor_n - round(acc_d * donor_n)) > 1e-6:
                            errors.append("per donor accuracy implies fractional correct cells")
                            break
                donor_log_m = side_m["per_donor_log_loss"]
                if not isinstance(donor_log_m, Mapping) or set(donor_log_m) != set(side_m["per_donor_accuracy"]) or not all(
                    value is None or (_is_number(value) and value >= 0)
                    for value in donor_log_m.values()
                ):
                    errors.append("per donor log loss donors or values invalid")
                elif any(value is None for value in donor_log_m.values()):
                    if side_m["log_loss_natural"] is not None or side_m["donor_log_loss_distribution"] is not None:
                        errors.append("per donor log loss null contradicts pooled log loss")
                else:
                    expected_log_dist = _distribution(list(donor_log_m.values()))
                    actual_log_dist = side_m["donor_log_loss_distribution"]
                    if not isinstance(actual_log_dist, Mapping) or set(actual_log_dist) != set(expected_log_dist) or any(
                        not _close(actual_log_dist[k], expected_log_dist[k])
                        for k in expected_log_dist
                    ):
                        errors.append("donor log loss distribution does not recompute from per donor log loss")
                    pooled_log = sum(
                        donor_log_m[key] * side_m["per_donor_cells"][key]
                        for key in donor_log_m
                    ) / side_m["cells"]
                    if not _close(side_m["log_loss_natural"], pooled_log):
                        errors.append("pooled log loss does not recompute from per donor log loss")
                    for donor_key, donor_value in donor_log_m.items():
                        donor_bins_ll = side_m["per_donor_calibration_bins_equal_width_10"].get(donor_key) or []
                        donor_n_ll = side_m["per_donor_cells"].get(donor_key) or 0
                        if donor_n_ll and len(donor_bins_ll) == 10 and all(
                            isinstance(b, Mapping) and is_int(b.get("n"))
                            and (not b["n"] or (
                                _is_number(b.get("mean_confidence"))
                                and _is_number(b.get("accuracy"))
                            ))
                            for b in donor_bins_ll
                        ):
                            classes_ll = len(side_m["per_class_recall"])
                            floor_ll, ceiling_ll, _, _ = _subgroup_loss_bounds(
                                [
                                    (
                                        b["n"], float(b["mean_confidence"]),
                                        float(b["accuracy"]),
                                        max(b["bin"] / 10.0, 1.0 / max(1, classes_ll)),
                                        min(1.0, (b["bin"] + 1) / 10.0),
                                    )
                                    for b in donor_bins_ll if b["n"]
                                ],
                                classes_ll,
                            )
                            if donor_value + 2e-5 < floor_ll:
                                errors.append("per donor log loss below donor bin forced bound")
                                break
                            if ceiling_ll is not None and donor_value > ceiling_ll + 2e-5:
                                errors.append("per donor log loss above donor bin forced bound")
                                break
                donor_bins_m = side_m["per_donor_calibration_bins_equal_width_10"]
                if set(donor_bins_m) != set(side_m["per_donor_accuracy"]):
                    errors.append("per donor calibration bins donors contradict")
                else:
                    pooled_bin_n = [0] * 10
                    pooled_bin_conf = [0.0] * 10
                    pooled_bin_correct = [0.0] * 10
                    for donor_key, bins_d in donor_bins_m.items():
                        if not isinstance(bins_d, list) or len(bins_d) != 10:
                            errors.append("per donor calibration bins must carry ten bins")
                            break
                        donor_ece_recomputed = 0.0
                        donor_correct = 0.0
                        donor_n_total = 0
                        valid_bins = True
                        for bin_index, bin_value in enumerate(bins_d):
                            if not isinstance(bin_value, Mapping) or set(bin_value) != {"bin", "n", "mean_confidence", "accuracy", "absolute_gap"} or bin_value["bin"] != bin_index or not is_int(bin_value["n"]) or bin_value["n"] < 0:
                                errors.append("per donor calibration bin structure invalid")
                                valid_bins = False
                                break
                            if bin_value["n"]:
                                if not number_between(bin_value["mean_confidence"], bin_index / 10.0, min(1.0, (bin_index + 1) / 10.0)) or not number_between(bin_value["accuracy"], 0.0, 1.0) or not _close(bin_value["absolute_gap"], abs(bin_value["accuracy"] - bin_value["mean_confidence"])):
                                    errors.append("per donor calibration bin values invalid")
                                    valid_bins = False
                                    break
                                if abs(bin_value["accuracy"] * bin_value["n"] - round(bin_value["accuracy"] * bin_value["n"])) > 1e-6:
                                    errors.append("per donor bin accuracy implies fractional correct cells")
                                    valid_bins = False
                                    break
                                donor_ece_recomputed += bin_value["n"] * bin_value["absolute_gap"]
                                donor_correct += bin_value["accuracy"] * bin_value["n"]
                                pooled_bin_conf[bin_index] += bin_value["n"] * bin_value["mean_confidence"]
                                pooled_bin_correct[bin_index] += bin_value["accuracy"] * bin_value["n"]
                            elif bin_value["mean_confidence"] is not None or bin_value["accuracy"] is not None or bin_value["absolute_gap"] is not None:
                                errors.append("empty per donor calibration bin must carry null values")
                                valid_bins = False
                                break
                            pooled_bin_n[bin_index] += bin_value["n"]
                            donor_n_total += bin_value["n"]
                        if not valid_bins:
                            break
                        if donor_n_total != donor_cells_m.get(donor_key):
                            errors.append("per donor bins do not sum to per donor cells")
                        elif not _close(side_m["per_donor_top_label_ece_equal_width_10"][donor_key], donor_ece_recomputed / donor_n_total):
                            errors.append("per donor ECE does not recompute from per donor bins")
                        elif not _close(side_m["per_donor_accuracy"][donor_key], donor_correct / donor_n_total):
                            errors.append("per donor accuracy does not recompute from per donor bins")
                    else:
                        pooled_bins_m = side_m["calibration_bins_equal_width_10"]
                        for bin_index, bin_value in enumerate(pooled_bins_m):
                            if bin_value["n"] != pooled_bin_n[bin_index]:
                                errors.append("pooled calibration bins contradict per donor bins")
                                break
                            if bin_value["n"] and (
                                not _close(bin_value["mean_confidence"], pooled_bin_conf[bin_index] / bin_value["n"])
                                or not _close(bin_value["accuracy"], pooled_bin_correct[bin_index] / bin_value["n"])
                            ):
                                errors.append("pooled calibration bin values contradict per donor bins")
                                break
                groups_m = side_m["calibration_groups_equal_count_10"]
                if not isinstance(groups_m, list) or not 1 <= len(groups_m) <= 10:
                    errors.append("equal count groups must carry one to ten groups")
                else:
                    group_n_total = 0
                    group_ece_recomputed = 0.0
                    group_correct = 0.0
                    group_conf = 0.0
                    previous_max = None
                    for group_index, group_value in enumerate(groups_m):
                        if not isinstance(group_value, Mapping) or set(group_value) != {"group", "n", "mean_confidence", "accuracy", "absolute_gap", "minimum_confidence", "maximum_confidence"} or group_value["group"] != group_index or not is_int(group_value["n"]) or group_value["n"] < 1:
                            errors.append("equal count group structure invalid")
                            break
                        if not number_between(group_value["minimum_confidence"], 0.0, 1.0) or not number_between(group_value["maximum_confidence"], 0.0, 1.0) or group_value["minimum_confidence"] > group_value["maximum_confidence"] + 1e-12 or not (group_value["minimum_confidence"] - 1e-9 <= group_value["mean_confidence"] <= group_value["maximum_confidence"] + 1e-9) or not number_between(group_value["accuracy"], 0.0, 1.0) or not _close(group_value["absolute_gap"], abs(group_value["accuracy"] - group_value["mean_confidence"])):
                            errors.append("equal count group values invalid")
                            break
                        if abs(group_value["accuracy"] * group_value["n"] - round(group_value["accuracy"] * group_value["n"])) > 1e-6:
                            errors.append("equal count group accuracy implies fractional correct cells")
                            break
                        if previous_max is not None and group_value["minimum_confidence"] <= previous_max:
                            # Tied confidence is never split, so the
                            # next group minimum is a distinct larger
                            # confidence value.
                            errors.append("equal count groups overlap in confidence")
                            break
                        if group_index < len(groups_m) - 1 and group_value["n"] + 1e-9 < side_m["cells"] / 10.0:
                            errors.append("equal count non final group below target size")
                            break
                        if group_index < 9:
                            # Before the tenth group the engine closes
                            # a group once target size is reached, so
                            # cells below the group maximum number
                            # less than target. That forces the mean
                            # confidence floor below. A merged group
                            # spanning two confidence levels cannot
                            # hide a high equal count ECE.
                            target_m = side_m["cells"] / 10.0
                            below_max_cap = min(
                                group_value["n"] - 1,
                                math.ceil(target_m) - 1,
                            )
                            mean_floor = (
                                (group_value["n"] - below_max_cap)
                                * group_value["maximum_confidence"]
                                + below_max_cap
                                * group_value["minimum_confidence"]
                            ) / group_value["n"]
                            if group_value["mean_confidence"] < mean_floor - 1e-9:
                                errors.append("equal count group mean confidence impossible under grouping rule")
                                break
                        previous_max = group_value["maximum_confidence"]
                        group_n_total += group_value["n"]
                        group_ece_recomputed += group_value["n"] * group_value["absolute_gap"]
                        group_correct += group_value["accuracy"] * group_value["n"]
                        group_conf += group_value["n"] * group_value["mean_confidence"]
                    else:
                        overall_conf_m = sum(b["n"] * b["mean_confidence"] for b in side_m["calibration_bins_equal_width_10"] if b["n"]) / side_m["cells"]
                        if group_n_total != side_m["cells"]:
                            errors.append("equal count groups do not sum to cells")
                        elif not _close(side_m["top_label_ece_equal_count_10"], group_ece_recomputed / side_m["cells"]):
                            errors.append("equal count ECE does not recompute from groups")
                        elif not _close(side_m["accuracy_pooled_cells"], group_correct / side_m["cells"]):
                            errors.append("equal count groups contradict pooled accuracy")
                        elif not _close(overall_conf_m, group_conf / side_m["cells"]):
                            errors.append("equal count groups contradict pooled mean confidence")
                class_bins_m = side_m["classwise_calibration_bins_equal_width_10"]
                if not isinstance(class_bins_m, Mapping) or set(class_bins_m) != set(side_m["classwise_calibration"]):
                    errors.append("classwise calibration bins classes contradict")
                else:
                    total_mean_probability = 0.0
                    for class_name, bins_c in class_bins_m.items():
                        if not isinstance(bins_c, list) or len(bins_c) != 10:
                            errors.append("classwise calibration bins must carry ten bins")
                            break
                        class_ece_recomputed = 0.0
                        observed_total = 0.0
                        bin_n_total = 0
                        valid_class_bins = True
                        for bin_index, bin_value in enumerate(bins_c):
                            if not isinstance(bin_value, Mapping) or set(bin_value) != {"bin", "n", "mean_probability", "observed_frequency", "absolute_gap"} or bin_value["bin"] != bin_index or not is_int(bin_value["n"]) or bin_value["n"] < 0:
                                errors.append("classwise calibration bin structure invalid")
                                valid_class_bins = False
                                break
                            if bin_value["n"]:
                                if not number_between(bin_value["mean_probability"], bin_index / 10.0, min(1.0, (bin_index + 1) / 10.0)) or not number_between(bin_value["observed_frequency"], 0.0, 1.0) or not _close(bin_value["absolute_gap"], abs(bin_value["observed_frequency"] - bin_value["mean_probability"])):
                                    errors.append("classwise calibration bin values invalid")
                                    valid_class_bins = False
                                    break
                                if abs(bin_value["observed_frequency"] * bin_value["n"] - round(bin_value["observed_frequency"] * bin_value["n"])) > 1e-6:
                                    errors.append("classwise bin observed frequency implies fractional cells")
                                    valid_class_bins = False
                                    break
                                class_ece_recomputed += bin_value["n"] * bin_value["absolute_gap"]
                                observed_total += bin_value["observed_frequency"] * bin_value["n"]
                                total_mean_probability += bin_value["n"] * bin_value["mean_probability"]
                            elif bin_value["mean_probability"] is not None or bin_value["observed_frequency"] is not None or bin_value["absolute_gap"] is not None:
                                errors.append("empty classwise calibration bin must carry null values")
                                valid_class_bins = False
                                break
                            bin_n_total += bin_value["n"]
                        if not valid_class_bins:
                            break
                        if bin_n_total != side_m["cells"]:
                            errors.append("classwise bins do not sum to cells")
                        elif abs(observed_total - side_m["classwise_calibration"][class_name]["support"]) > 1e-6:
                            errors.append("classwise bins contradict class support")
                        elif not _close(side_m["classwise_calibration"][class_name]["ece"], class_ece_recomputed / side_m["cells"]):
                            errors.append("classwise ECE does not recompute from classwise bins")
                    else:
                        if abs(total_mean_probability - side_m["cells"]) > side_m["cells"] * 2e-6:
                            errors.append("classwise bin mean probabilities do not sum to cells")
            # Cross layer subgroup bounds. Equal count groups and
            # nested band segments pin confidence subgroups more
            # tightly than equal width bins. Log loss and Brier must
            # sit inside every partition bound. Classwise entries at
            # probability at least 0.6 are exactly the predicted
            # entries of cells with confidence at least 0.6, so their
            # count and mean must match the top label bins. Exact
            # confidence errors force zero true probability cells.
            for side_m in (cand_m, base_m):
                classes_x = len(side_m["per_class_recall"])
                if classes_x < 2:
                    errors.append("single class report outside companion scope")
                    continue
                # Exact saturation errors do not force zero true
                # probability. Row sum tolerance allows true
                # probability up to ROW_SUM_TOLERANCE at confidence
                # one, and the subgroup log loss floor enforces
                # that cap.
                partitions: list[tuple[str, list[tuple[float, float, float, float, float]]]] = []
                groups_x = side_m["calibration_groups_equal_count_10"]
                if isinstance(groups_x, list) and groups_x and all(
                    isinstance(g, Mapping)
                    and is_int(g.get("n")) and g["n"] >= 1
                    and _is_number(g.get("mean_confidence"))
                    and _is_number(g.get("accuracy"))
                    and _is_number(g.get("minimum_confidence"))
                    and _is_number(g.get("maximum_confidence"))
                    for g in groups_x
                ) and sum(g["n"] for g in groups_x) == side_m["cells"]:
                    partitions.append((
                        "equal count group",
                        [
                            (
                                g["n"], float(g["mean_confidence"]),
                                float(g["accuracy"]),
                                float(g["minimum_confidence"]),
                                float(g["maximum_confidence"]),
                            )
                            for g in groups_x
                        ],
                    ))
                band_edges = (0.0, 0.80, 0.90, 0.95, 0.99, 0.999, 1.0)
                band_labels_x = ("0_80", "0_90", "0_95", "0_99", "0_999")
                band_rows = []
                for label_x in band_labels_x:
                    band_rows.append((
                        side_m[f"confidence_at_least_{label_x}_cells"],
                        side_m[f"confidence_at_least_{label_x}_errors"],
                        side_m[f"confidence_at_least_{label_x}_mean_confidence"],
                    ))
                if all(
                    is_int(cells_b) and is_int(errors_b)
                    and (cells_b == 0 or _is_number(mean_b))
                    for cells_b, errors_b, mean_b in band_rows
                ):
                    overall_conf_x = sum(
                        b["n"] * b["mean_confidence"]
                        for b in side_m["calibration_bins_equal_width_10"] if b["n"]
                    ) / side_m["cells"]
                    total_errors_x = round(
                        (1.0 - side_m["accuracy_pooled_cells"]) * side_m["cells"]
                    )
                    cumulative = [
                        (side_m["cells"], total_errors_x, overall_conf_x),
                        *band_rows,
                        (0, 0, None),
                    ]
                    segments = []
                    valid_segments = True
                    for index_x in range(len(band_edges) - 1):
                        cells_lo, errors_lo, mean_lo = cumulative[index_x]
                        cells_hi, errors_hi, mean_hi = cumulative[index_x + 1]
                        seg_n = cells_lo - cells_hi
                        seg_errors = errors_lo - errors_hi
                        if seg_n < 0 or seg_errors < 0 or seg_errors > seg_n:
                            valid_segments = False
                            break
                        if seg_n:
                            seg_mean = (
                                cells_lo * float(mean_lo or 0.0)
                                - cells_hi * float(mean_hi or 0.0)
                            ) / seg_n
                            segments.append((
                                seg_n, seg_mean,
                                1.0 - seg_errors / seg_n,
                                band_edges[index_x], band_edges[index_x + 1],
                            ))
                    if valid_segments and segments:
                        partitions.append(("confidence band segment", segments))
                for partition_name, subgroups in partitions:
                    log_floor_x, log_ceiling_x, brier_floor_x, brier_ceiling_x = (
                        _subgroup_loss_bounds(subgroups, classes_x)
                    )
                    if side_m["log_loss_natural"] is not None and side_m["log_loss_natural"] + 2e-5 < log_floor_x:
                        errors.append(f"log loss below {partition_name} forced bound")
                    if (
                        log_ceiling_x is not None
                        and side_m["log_loss_natural"] is not None
                        and side_m["log_loss_natural"] > log_ceiling_x + 2e-5
                    ):
                        errors.append(f"log loss above {partition_name} forced bound")
                    if side_m["brier_mean_sum_over_classes"] + 2e-5 < brier_floor_x:
                        errors.append(f"brier below {partition_name} forced bound")
                    if side_m["brier_mean_sum_over_classes"] > brier_ceiling_x + 2e-5:
                        errors.append(f"brier above {partition_name} forced bound")
                # Band by equal count intersection. A straddle group
                # split by a band threshold must still force log loss
                # and Brier bounds under the split allocation most
                # favourable to the recorded values.
                if isinstance(groups_x, list) and groups_x and all(
                    isinstance(g, Mapping) and is_int(g.get("n"))
                    and _is_number(g.get("mean_confidence"))
                    and _is_number(g.get("accuracy"))
                    and _is_number(g.get("minimum_confidence"))
                    and _is_number(g.get("maximum_confidence"))
                    for g in groups_x
                ):
                    for threshold_x, label_x in zip(
                        (0.80, 0.90, 0.95, 0.99, 0.999), band_labels_x
                    ):
                        above = [g for g in groups_x if g["minimum_confidence"] >= threshold_x - 1e-12]
                        below = [g for g in groups_x if g["maximum_confidence"] < threshold_x - 1e-12]
                        straddle = [
                            g for g in groups_x
                            if g not in above and g not in below
                        ]
                        if len(straddle) != 1:
                            continue
                        group_s = straddle[0]
                        band_cells_x = side_m[f"confidence_at_least_{label_x}_cells"]
                        band_errors_x = side_m[f"confidence_at_least_{label_x}_errors"]
                        if not is_int(band_cells_x) or not is_int(band_errors_x):
                            continue
                        above_n = sum(g["n"] for g in above)
                        above_errors = sum(
                            g["n"] - round(g["accuracy"] * g["n"]) for g in above
                        )
                        split_above_n = band_cells_x - above_n
                        split_below_n = group_s["n"] - split_above_n
                        split_above_errors = band_errors_x - above_errors
                        group_errors = group_s["n"] - round(
                            group_s["accuracy"] * group_s["n"]
                        )
                        split_below_errors = group_errors - split_above_errors
                        if (
                            split_above_n <= 0 or split_below_n <= 0
                            or not 0 <= split_above_errors <= split_above_n
                            or not 0 <= split_below_errors <= split_below_n
                        ):
                            continue
                        group_total_conf = group_s["n"] * float(group_s["mean_confidence"])
                        mean_above_low = max(
                            threshold_x,
                            (group_total_conf - split_below_n * threshold_x) / split_above_n,
                        )
                        mean_above_high = min(
                            float(group_s["maximum_confidence"]),
                            (group_total_conf - split_below_n * float(group_s["minimum_confidence"])) / split_above_n,
                        )
                        if mean_above_low > mean_above_high + 1e-12:
                            continue
                        base_subgroups = [
                            (
                                g["n"], float(g["mean_confidence"]),
                                float(g["accuracy"]),
                                float(g["minimum_confidence"]),
                                float(g["maximum_confidence"]),
                            )
                            for g in (*below, *above)
                        ]
                        candidate_bounds = []
                        for mean_above in {
                            mean_above_low, mean_above_high,
                            (mean_above_low + mean_above_high) / 2.0,
                        }:
                            mean_below = (
                                group_total_conf - split_above_n * mean_above
                            ) / split_below_n
                            subgroups_x = [
                                *base_subgroups,
                                (
                                    split_below_n, mean_below,
                                    1.0 - split_below_errors / split_below_n,
                                    float(group_s["minimum_confidence"]),
                                    threshold_x,
                                ),
                                (
                                    split_above_n, mean_above,
                                    1.0 - split_above_errors / split_above_n,
                                    threshold_x,
                                    float(group_s["maximum_confidence"]),
                                ),
                            ]
                            candidate_bounds.append(
                                _subgroup_loss_bounds(subgroups_x, classes_x)
                            )
                        log_floor_i = min(b[0] for b in candidate_bounds)
                        log_ceilings_i = [b[1] for b in candidate_bounds if b[1] is not None]
                        log_ceiling_i = max(log_ceilings_i) if len(log_ceilings_i) == len(candidate_bounds) else None
                        brier_floor_i = min(b[2] for b in candidate_bounds)
                        brier_ceiling_i = max(b[3] for b in candidate_bounds)
                        if side_m["log_loss_natural"] is not None and side_m["log_loss_natural"] + 2e-5 < log_floor_i:
                            errors.append("log loss below band equal count intersection forced bound")
                        if (
                            log_ceiling_i is not None
                            and side_m["log_loss_natural"] is not None
                            and side_m["log_loss_natural"] > log_ceiling_i + 2e-5
                        ):
                            errors.append("log loss above band equal count intersection forced bound")
                        if side_m["brier_mean_sum_over_classes"] + 2e-5 < brier_floor_i:
                            errors.append("brier below band equal count intersection forced bound")
                        if side_m["brier_mean_sum_over_classes"] > brier_ceiling_i + 2e-5:
                            errors.append("brier above band equal count intersection forced bound")
                class_bins_x = side_m["classwise_calibration_bins_equal_width_10"]
                top_bins_x = side_m["calibration_bins_equal_width_10"]
                if isinstance(class_bins_x, Mapping) and isinstance(top_bins_x, list) and len(top_bins_x) == 10:
                    high_entries = 0
                    high_probability = 0.0
                    high_valid = True
                    for bins_c in class_bins_x.values():
                        if not isinstance(bins_c, list) or len(bins_c) != 10:
                            high_valid = False
                            break
                        for bin_value in bins_c[6:]:
                            if not isinstance(bin_value, Mapping) or not is_int(bin_value.get("n")):
                                high_valid = False
                                break
                            if bin_value["n"]:
                                if not _is_number(bin_value.get("mean_probability")):
                                    high_valid = False
                                    break
                                high_entries += bin_value["n"]
                                high_probability += (
                                    bin_value["n"] * float(bin_value["mean_probability"])
                                )
                    top_high_cells = sum(b["n"] for b in top_bins_x[6:] if isinstance(b, Mapping) and is_int(b.get("n")))
                    top_high_probability = sum(
                        b["n"] * float(b["mean_confidence"])
                        for b in top_bins_x[6:]
                        if isinstance(b, Mapping) and b.get("n") and _is_number(b.get("mean_confidence"))
                    )
                    if high_valid and (
                        high_entries != top_high_cells
                        or abs(high_probability - top_high_probability) > side_m["cells"] * 2e-6
                    ):
                        errors.append("classwise high bins contradict top label bins")
            for side_m in (cand_m, base_m):
                class_count_m = len(side_m["per_class_recall"])
                impossible_threshold = (
                    0.5 if class_count_m == 2 else 1.0 / class_count_m
                )
                for class_name, bins_c in side_m[
                    "classwise_calibration_bins_equal_width_10"
                ].items():
                    support_m = side_m["classwise_calibration"][class_name]["support"]
                    recall_m = side_m["per_class_recall"][class_name]
                    if not support_m or recall_m is None:
                        continue
                    impossible_correct = sum(
                        round(bin_value["observed_frequency"] * bin_value["n"])
                        for bin_value in bins_c
                        if bin_value["n"]
                        and (bin_value["bin"] + 1) / 10.0
                        <= impossible_threshold + 1e-12
                    )
                    definite_correct = sum(
                        round(bin_value["observed_frequency"] * bin_value["n"])
                        for bin_value in bins_c
                        if bin_value["n"] and bin_value["bin"] >= 6
                    )
                    if recall_m > 1.0 - impossible_correct / support_m + 1e-9:
                        errors.append("per class recall contradicts classwise bins")
                    if recall_m < definite_correct / support_m - 1e-9:
                        errors.append("per class recall below classwise bin forced bound")
                groups_m = side_m["calibration_groups_equal_count_10"]
                for threshold_m in (*HIGH_CONFIDENCE_BANDS, 0.999):
                    label_m = (
                        "0_999" if threshold_m == 0.999
                        else f"{threshold_m:.2f}".replace(".", "_")
                    )
                    definite = [
                        group for group in groups_m
                        if group["minimum_confidence"] >= threshold_m - 1e-12
                    ]
                    straddle = [
                        group for group in groups_m
                        if group["minimum_confidence"] < threshold_m - 1e-12
                        and group["maximum_confidence"] >= threshold_m - 1e-12
                    ]
                    definite_n = sum(group["n"] for group in definite)
                    definite_errors = sum(
                        group["n"] - round(group["accuracy"] * group["n"])
                        for group in definite
                    )
                    definite_conf = sum(
                        group["n"] * group["mean_confidence"] for group in definite
                    )
                    straddle_n = sum(group["n"] for group in straddle)
                    straddle_errors = sum(
                        group["n"] - round(group["accuracy"] * group["n"])
                        for group in straddle
                    )
                    straddle_conf = sum(
                        group["n"] * group["mean_confidence"] for group in straddle
                    )
                    band_cells_m = side_m[f"confidence_at_least_{label_m}_cells"]
                    band_errors_m = side_m[f"confidence_at_least_{label_m}_errors"]
                    band_mean_m = side_m[f"confidence_at_least_{label_m}_mean_confidence"]
                    if not definite_n <= band_cells_m <= definite_n + straddle_n:
                        errors.append("confidence band cells contradict equal count groups")
                        continue
                    extra_m = band_cells_m - definite_n
                    error_low = definite_errors + max(
                        0, straddle_errors - (straddle_n - extra_m)
                    )
                    error_high = definite_errors + min(straddle_errors, extra_m)
                    if not error_low <= band_errors_m <= error_high:
                        errors.append("confidence band errors contradict equal count groups")
                    if band_cells_m:
                        if straddle:
                            subset_conf_low = max(
                                extra_m * threshold_m,
                                straddle_conf - (straddle_n - extra_m) * threshold_m,
                            )
                            subset_conf_high = min(
                                extra_m * max(
                                    group["maximum_confidence"] for group in straddle
                                ),
                                straddle_conf
                                - (straddle_n - extra_m)
                                * min(
                                    group["minimum_confidence"] for group in straddle
                                ),
                            )
                        else:
                            subset_conf_low = subset_conf_high = 0.0
                        mean_low = (definite_conf + subset_conf_low) / band_cells_m
                        mean_high = (definite_conf + subset_conf_high) / band_cells_m
                        if not _is_number(band_mean_m) or not (
                            mean_low - 1e-9 <= float(band_mean_m) <= mean_high + 1e-9
                        ):
                            errors.append("confidence band mean contradicts equal count groups")
            if cand_m["per_donor_cells"] != base_m["per_donor_cells"]:
                errors.append("candidate and baseline per donor cells contradict")
            if {
                name: value["support"]
                for name, value in cand_m["classwise_calibration"].items()
            } != {
                name: value["support"]
                for name, value in base_m["classwise_calibration"].items()
            }:
                errors.append("candidate and baseline class supports contradict")
            if cand_m["cells"] != base_m["cells"] or cand_m["donors"] != base_m["donors"]:
                errors.append("candidate and baseline cells or donors contradict")
            distinctness_m = paired_m["candidate_baseline_mean_absolute_probability_difference"]
            if _is_number(distinctness_m) and abs(
                cand_m["brier_mean_sum_over_classes"]
                - base_m["brier_mean_sum_over_classes"]
            ) > 2.0 * len(cand_m["per_class_recall"]) * distinctness_m + 1e-9:
                errors.append("distinctness contradicts brier difference")
            if _is_number(distinctness_m):
                def _overall_mean_confidence(method_m):
                    return sum(
                        b["n"] * b["mean_confidence"]
                        for b in method_m["calibration_bins_equal_width_10"] if b["n"]
                    ) / method_m["cells"]
                if abs(
                    _overall_mean_confidence(cand_m)
                    - _overall_mean_confidence(base_m)
                ) > len(cand_m["per_class_recall"]) * distinctness_m + 1e-9:
                    errors.append("distinctness contradicts mean confidence difference")
            # Distinctness layers. Per donor values recompute the
            # pooled value, mean squared bounds mean absolute by
            # Jensen and by the Brier triangle inequality.
            per_donor_dist = paired_m["per_donor_mean_absolute_probability_difference"]
            mean_sq_dist = paired_m["candidate_baseline_mean_squared_probability_difference"]
            if not isinstance(per_donor_dist, Mapping) or set(per_donor_dist) != set(cand_m["per_donor_accuracy"]) or not all(
                _is_number(v) and 0.0 <= float(v) <= 1.0 for v in per_donor_dist.values()
            ):
                errors.append("per donor distinctness donors or values invalid")
            elif _is_number(distinctness_m):
                pooled_dist = sum(
                    per_donor_dist[key] * cand_m["per_donor_cells"][key]
                    for key in per_donor_dist
                ) / cand_m["cells"]
                if not _close(distinctness_m, pooled_dist):
                    errors.append("distinctness does not recompute from per donor distinctness")
                # Per donor distinctness must cover the per donor
                # mean confidence difference over the class count.
                def _donor_mean_confidence(method_m, donor_key):
                    bins_d = method_m["per_donor_calibration_bins_equal_width_10"].get(donor_key) or []
                    cells_d = method_m["per_donor_cells"].get(donor_key) or 0
                    if not cells_d or len(bins_d) != 10:
                        return None
                    return sum(
                        b["n"] * float(b["mean_confidence"])
                        for b in bins_d if b["n"]
                    ) / cells_d
                classes_pd = max(1, len(cand_m["per_class_recall"]))
                for donor_key, donor_dist in per_donor_dist.items():
                    cand_conf = _donor_mean_confidence(cand_m, donor_key)
                    base_conf = _donor_mean_confidence(base_m, donor_key)
                    if cand_conf is not None and base_conf is not None and (
                        abs(cand_conf - base_conf)
                        > classes_pd * float(donor_dist) + 1e-9
                    ):
                        errors.append("per donor distinctness contradicts donor mean confidence difference")
                        break
            if not _is_number(mean_sq_dist) or not (0.0 <= float(mean_sq_dist) <= 1.0):
                errors.append("mean squared distinctness invalid")
            elif _is_number(distinctness_m):
                if float(distinctness_m) ** 2 > float(mean_sq_dist) + 1e-12:
                    errors.append("distinctness exceeds mean squared distinctness bound")
                if float(mean_sq_dist) > float(distinctness_m) + 1e-12:
                    errors.append("mean squared distinctness exceeds distinctness bound")
                classes_dist = max(1, len(cand_m["per_class_recall"]))
                brier_triangle = (
                    math.sqrt(max(0.0, cand_m["brier_mean_sum_over_classes"]))
                    + math.sqrt(max(0.0, base_m["brier_mean_sum_over_classes"]))
                ) ** 2 / classes_dist
                if float(mean_sq_dist) > brier_triangle + 1e-9:
                    errors.append("mean squared distinctness exceeds brier triangle bound")
                if float(distinctness_m) > 2.0 / classes_dist + 1e-9:
                    errors.append("distinctness exceeds class count bound")
            diffs_m = paired_m["per_donor_difference"]
            if set(diffs_m) != set(cand_m["per_donor_accuracy"]) or set(diffs_m) != set(base_m["per_donor_accuracy"]):
                errors.append("per donor difference donors contradict method donors")
            elif any(not _close(diffs_m[d], cand_m["per_donor_accuracy"][d] - base_m["per_donor_accuracy"][d]) for d in diffs_m):
                errors.append("per donor differences do not recompute from per donor accuracy")
            if paired_m["donors"] != len(diffs_m):
                errors.append("paired donors contradict per donor differences")
            # Paired summary recomputes for every disposition, not
            # only beside a baseline PASS. A calibration PASS must
            # not ride beside fabricated paired material.
            diff_values = list(diffs_m.values())
            if diff_values and all(_is_number(v) for v in diff_values):
                if not _close(paired_m["donor_mean_difference"], sum(diff_values) / len(diff_values)):
                    errors.append("paired donor mean difference does not recompute")
                if not _close(paired_m["worst_donor_difference"], min(diff_values)):
                    errors.append("paired worst donor difference does not recompute")
                if not _close(paired_m["donor_difference_q10"], _quantile(sorted(diff_values), 0.1)):
                    errors.append("paired donor difference q10 does not recompute")
                if not _close(
                    paired_m["pooled_cell_accuracy_difference"],
                    cand_m["accuracy_pooled_cells"] - base_m["accuracy_pooled_cells"],
                ):
                    errors.append("paired pooled difference does not recompute")
                outcome_counts = (
                    sum(1 for v in diff_values if v > 0),
                    sum(1 for v in diff_values if v < 0),
                    sum(1 for v in diff_values if v == 0),
                )
                if outcome_counts != (
                    paired_m["candidate_better_donors"],
                    paired_m["candidate_worse_donors"],
                    paired_m["tied_donors"],
                ):
                    errors.append("paired donor outcome counts do not recompute")
                if not _close(paired_m["candidate_worse_donor_share"], outcome_counts[1] / len(diff_values)):
                    errors.append("paired worse donor share does not recompute")
                rule_for_margin = report.get("decision_rule")
                margin_for_share = (
                    rule_for_margin.get("material_accuracy_margin")
                    if isinstance(rule_for_margin, Mapping) else None
                )
                if _is_number(margin_for_share):
                    expected_share = sum(
                        1 for v in diff_values if v <= -float(margin_for_share)
                    ) / len(diff_values)
                    if not _close(paired_m["candidate_worse_than_margin_donor_share"], expected_share):
                        errors.append("paired worse than margin share does not recompute")
                elif paired_m["candidate_worse_than_margin_donor_share"] is not None:
                    errors.append("paired worse than margin share must be null without a recorded margin")
                interval_m = paired_m["donor_bootstrap_95ci"]
                if isinstance(interval_m, list) and len(interval_m) == 2 and all(_is_number(v) for v in interval_m):
                    if interval_m[0] < min(diff_values) - 1e-9 or interval_m[1] > max(diff_values) + 1e-9:
                        errors.append("paired bootstrap interval outside donor difference range")
                mc_se_m = paired_m["bootstrap_lower_bound_mc_se_batch_estimate"]
                if _is_number(mc_se_m) and float(mc_se_m) > max(diff_values) - min(diff_values) + 1e-9:
                    errors.append("paired bootstrap Monte Carlo standard error impossible")
                # Seeded bootstrap recomputes for every
                # disposition, so a fabricated interval cannot
                # relabel PASS to UNKNOWN or UNKNOWN to FAIL.
                if len(diff_values) > MAXIMUM_DONORS:
                    errors.append("paired donor count exceeds the recorded size cap")
                else:
                    interval_boot, mc_se_boot = bootstrap_recompute(diff_values)
                    if not (
                        isinstance(interval_m, list) and len(interval_m) == 2
                        and _close(interval_m[0], interval_boot[0])
                        and _close(interval_m[1], interval_boot[1])
                    ):
                        errors.append("paired bootstrap interval does not recompute from per donor differences")
                    if not _close(mc_se_m, mc_se_boot):
                        errors.append("paired bootstrap Monte Carlo standard error does not recompute")
            if definitions != DEFINITIONS:
                errors.append("metrics definitions must equal the engine definitions exactly")
            # Gate details must equal the metrics they summarise.
            # Metrics present means both gates carry details, so a
            # single PASS cannot ride beside a detail free gate.
            if gates and isinstance(gates[0], Mapping):
                if gates[0].get("details") != paired_m:
                    errors.append("baseline gate details must equal paired metrics")
            if len(gates) > 1 and isinstance(gates[1], Mapping):
                if "details" not in gates[1]:
                    errors.append("calibration gate details must recompute from metrics")
                details_m = gates[1].get("details")
                expected_details = {
                    "candidate_top_label_ece_equal_width_10": cand_m["top_label_ece_equal_width_10"],
                    "candidate_top_label_ece_equal_count_10": cand_m["top_label_ece_equal_count_10"],
                    "candidate_classwise_ece_equal_width_10_macro": cand_m["classwise_ece_equal_width_10_macro"],
                    "candidate_log_loss_natural": cand_m["log_loss_natural"],
                    "baseline_log_loss_natural": base_m["log_loss_natural"],
                    "candidate_brier_mean_sum_over_classes": cand_m["brier_mean_sum_over_classes"],
                    "baseline_brier_mean_sum_over_classes": base_m["brier_mean_sum_over_classes"],
                    "candidate_confidence_exact_1_cells": cand_m["confidence_exact_1_cells"],
                    "candidate_confidence_exact_1_errors": cand_m["confidence_exact_1_errors"],
                    "candidate_donor_ece_distribution": cand_m["donor_top_label_ece_equal_width_10_distribution"],
                    "candidate_classwise_ece_per_class_maximum": max(v["ece"] for v in cand_m["classwise_calibration"].values() if v["support"]),
                    "candidate_zero_support_classes": sorted(n for n, v in cand_m["classwise_calibration"].items() if not v["support"]),
                    "candidate_confidence_exact_1_error_rate": (cand_m["confidence_exact_1_errors"] / cand_m["confidence_exact_1_cells"] if cand_m["confidence_exact_1_cells"] else 0.0),
                    "candidate_confidence_at_least_0_999_error_rate": (cand_m["confidence_at_least_0_999_errors"] / cand_m["confidence_at_least_0_999_cells"] if cand_m["confidence_at_least_0_999_cells"] else 0.0),
                    "chance_balanced_accuracy": 1.0 / len(cand_m["per_class_recall"]),
                    "usefulness_floor_balanced_accuracy": (1.0 / len(cand_m["per_class_recall"])) + 0.25 * (1.0 - 1.0 / len(cand_m["per_class_recall"])),
                }
                for threshold_m in HIGH_CONFIDENCE_BANDS:
                    label_m = f"{threshold_m:.2f}".replace(".", "_")
                    expected_details[f"candidate_confidence_at_least_{label_m}_cells"] = cand_m[f"confidence_at_least_{label_m}_cells"]
                    expected_details[f"candidate_confidence_at_least_{label_m}_mean_confidence"] = cand_m[f"confidence_at_least_{label_m}_mean_confidence"]
                    rate_m = cand_m[f"confidence_at_least_{label_m}_error_rate"]
                    expected_details[f"candidate_confidence_at_least_{label_m}_error_rate"] = rate_m if rate_m is not None else 0.0
                    mean_m = cand_m[f"confidence_at_least_{label_m}_mean_confidence"]
                    rule_m = report.get("decision_rule") or {}
                    tol_m = rule_m.get("maximum_confidence_at_least_0_999_error_rate") if isinstance(rule_m, Mapping) else None
                    expected_details[f"candidate_confidence_at_least_{label_m}_allowed_error_rate"] = (
                        (1.0 - mean_m) + float(tol_m)
                        if cand_m[f"confidence_at_least_{label_m}_cells"] and _is_number(tol_m)
                        else None
                    )
                if details_m != expected_details:
                    errors.append("calibration gate details do not recompute from metrics")
        except (AttributeError, IndexError, KeyError, OverflowError, TypeError, ValueError, ZeroDivisionError):
            errors.append("metrics internal consistency cannot recompute")

    rule = report.get("decision_rule")
    if isinstance(rule, Mapping) and rule:
        try:
            _validate_rule_contents(rule)
        except (TypeError, ValueError) as error:
            errors.append(f"decision_rule invalid {error}")
    identity = report.get("input_identity")
    if isinstance(identity, Mapping) and identity:
        if set(identity) != set(INPUT_IDENTITY_FIELDS):
            errors.append("input_identity fields invalid")
        else:
            for field in INPUT_IDENTITY_FIELDS[:5]:
                value = identity[field]
                if not isinstance(value, str) or len(value) != 64 or any(
                    c not in "0123456789abcdef" for c in value
                ):
                    errors.append(f"input_identity {field} invalid")
            if not clean_list(identity["classes"], True) or not identity["classes"]:
                errors.append("input_identity classes invalid")
            for field in ("cells", "donors"):
                if not is_int(identity[field]) or identity[field] < 1:
                    errors.append(f"input_identity {field} invalid")

    # Missing information and evidence references recompute from
    # the recorded rule for every disposition. A single PASS must
    # not hide the other gate missing fields, and rule evidence
    # references must appear at top level beside either PASS.
    if isinstance(rule, Mapping):
        rule_refs_all = rule.get("evidence_refs") or []
        if isinstance(rule_refs_all, list) and isinstance(report.get("evidence_refs"), list) and all(
            isinstance(item, str) for item in rule_refs_all + report["evidence_refs"]
        ):
            if not set(rule_refs_all) <= set(report["evidence_refs"]):
                errors.append("evidence_refs must include rule evidence refs")
        if isinstance(metrics, Mapping) and metrics:
            absent_rule_fields = [
                field for field in REQUIRED_RULE_FIELDS if field not in rule
            ]
            expected_top_missing = sorted(
                f"decision_rule.{field}" for field in absent_rule_fields
            )
            if not report.get("evidence_refs"):
                expected_top_missing = sorted(expected_top_missing + ["decision_rule.evidence_refs"])
            if report.get("missing_information") != expected_top_missing:
                errors.append("missing_information does not recompute from decision rule")
            calibration_tolerance_fields_v = {
                "maximum_top_label_ece_equal_width_10",
                "maximum_classwise_ece_equal_width_10_macro",
                "maximum_log_loss_ratio_vs_baseline",
                "maximum_brier_ratio_vs_baseline",
                "maximum_confidence_exact_1_error_rate",
                "maximum_top_label_ece_equal_count_10",
                "maximum_classwise_ece_per_class",
                "maximum_donor_top_label_ece_q90",
                "maximum_donor_top_label_ece",
                "maximum_confidence_at_least_0_999_error_rate",
                "minimum_balanced_accuracy",
                "minimum_per_class_recall",
                "minimum_class_support",
            }
            baseline_base_missing = {
                f"decision_rule.{field}"
                for field in absent_rule_fields
                if field not in calibration_tolerance_fields_v
                and field != "calibration_fit_excludes_evaluation_donor"
            }
            if not report.get("evidence_refs"):
                baseline_base_missing.add("decision_rule.evidence_refs")
            calibration_base_missing = {
                f"decision_rule.{field}"
                for field in absent_rule_fields
                if field not in {
                    "material_accuracy_margin", "baseline_id",
                    "baseline_kind", "baseline_fairness_basis",
                }
            }
            if not report.get("evidence_refs"):
                calibration_base_missing.add("decision_rule.evidence_refs")
            allowed_special_missing = {
                "distinct_baseline_probabilities",
                "non_overlapping_margin_boundary",
                "decision_rule_recorded_before_results_false",
                "minimum_donor_evidence_floor",
                "bootstrap_mc_margin_clearance",
                "pooled_and_donor_harm_within_bounds",
                "multiplicity_adjusted_interval",
                "sufficient_donor_evidence_for_non_inferiority",
                "defined_calibration_evidence",
            }
            for gate_index, base_missing in enumerate(
                (baseline_base_missing, calibration_base_missing)
            ):
                if gate_index < len(gates) and isinstance(gates[gate_index], Mapping):
                    gate_missing = gates[gate_index].get("missing_information")
                    if isinstance(gate_missing, list) and all(
                        isinstance(item, str) for item in gate_missing
                    ):
                        if not base_missing <= set(gate_missing):
                            errors.append("gate missing_information hides decision rule fields")
                        if not set(gate_missing) <= base_missing | allowed_special_missing:
                            errors.append("gate missing_information carries unknown tokens")

    # Exact gate recomputation for every disposition. FAIL and
    # UNKNOWN findings and missing tokens must equal engine text
    # recomputed from metrics and rule, exactly like PASS.
    if isinstance(metrics, Mapping) and metrics:
        try:
            absent_fields = [
                field for field in REQUIRED_RULE_FIELDS
                if not isinstance(rule, Mapping) or field not in rule
            ]
            gate_rule_missing = list(absent_fields)
            if not report.get("evidence_refs"):
                gate_rule_missing.append("evidence_refs")
            candidate_cells = metrics["candidate"]["per_donor_cells"]
            evidence_floor = (
                metrics["candidate"]["donors"] >= MINIMUM_DONORS_FOR_PASS
                and min(candidate_cells.values())
                >= MINIMUM_CELLS_PER_DONOR_FOR_PASS
            )
            class_count_gate = len(
                identity["classes"]
                if isinstance(identity, Mapping)
                and isinstance(identity.get("classes"), list)
                else metrics["candidate"]["per_class_recall"]
            )
            expected_gates = _expected_gates(
                metrics["candidate"], metrics["baseline"],
                metrics["paired_baseline_comparison"],
                rule if isinstance(rule, Mapping) else {},
                gate_rule_missing, evidence_floor, class_count_gate,
            )
            if gates != expected_gates:
                errors.append("gates do not recompute from metrics and decision rule")
        except (AttributeError, IndexError, KeyError, OverflowError, TypeError, ValueError, ZeroDivisionError):
            errors.append("gates cannot recompute from metrics and decision rule")
    elif isinstance(metrics, Mapping) and not metrics:
        top_missing = report.get("missing_information")
        expected_empty_gates = [
            _gate(
                "baseline_comparison", "UNKNOWN",
                ["Baseline comparison cannot be established from missing evidence."],
                top_missing if isinstance(top_missing, list) else [],
            ),
            _gate(
                "calibration_evidence", "UNKNOWN",
                ["Calibration cannot be established from missing evidence."],
                top_missing if isinstance(top_missing, list) else [],
            ),
        ]
        if gates != expected_empty_gates:
            errors.append("missing evidence gates must equal engine UNKNOWN gates")
        if identity != {}:
            errors.append("missing evidence input identity must be empty")
        allowed_missing = {
            "candidate_probabilities", "baseline_probabilities", "labels",
            "donor_ids", "classes", "decision_rule", "cell_ids",
            "evidence_refs",
        } | {
            f"decision_rule.{field}"
            for field in (*REQUIRED_RULE_FIELDS, "evidence_refs")
        }
        if isinstance(top_missing, list) and not set(top_missing) <= allowed_missing:
            errors.append("missing evidence tokens invalid")
        if isinstance(top_missing, list) and not (
            set(top_missing) & {
                "candidate_probabilities", "baseline_probabilities", "labels",
                "donor_ids", "classes", "decision_rule", "cell_ids",
            }
        ):
            errors.append("missing evidence report must name missing primary evidence")
        if isinstance(rule, Mapping) and rule and isinstance(top_missing, list):
            absent = [
                f"decision_rule.{field}"
                for field in REQUIRED_RULE_FIELDS if field not in rule
            ]
            if not set(absent) <= set(top_missing):
                errors.append("missing evidence report hides decision rule fields")
        if not report.get("evidence_refs") and isinstance(top_missing, list) and not (
            {"evidence_refs", "decision_rule.evidence_refs"} & set(top_missing)
        ):
            errors.append("missing evidence report hides missing evidence refs")

    pass_gates = [isinstance(g, Mapping) and g.get("result") == "PASS" for g in gates] + [False, False]
    if any(pass_gates[:2]):
        if report.get("overall_disposition") == "PASS" and report.get("missing_information"):
            errors.append("PASS report missing_information must be empty")
        if not report.get("evidence_refs"):
            errors.append("PASS report evidence_refs must not be empty")
        for gate, gate_pass in zip(gates, pass_gates):
            if gate_pass and isinstance(gate, Mapping):
                if gate.get("missing_information"):
                    errors.append("PASS gate missing_information must be empty")
                if not isinstance(gate.get("details"), Mapping) or not gate["details"]:
                    errors.append("PASS gate details must be a non empty object")
        if not metrics or not rule or not identity:
            errors.append("PASS report evidence objects must not be empty")
        # PASS findings must equal the engine text recomputed from
        # metrics and rule exactly. Appended claims and false numbers
        # inside a finding must not validate.
        try:
            paired_f = metrics["paired_baseline_comparison"]
            cand_f = metrics["candidate"]; base_f = metrics["baseline"]
            details_f = gates[1].get("details") or {}
            margin_f = float(rule.get("material_accuracy_margin") or 0.0)
            interval_f = paired_f["donor_bootstrap_95ci"]
            expected_baseline = (
                "Donor mean difference "
                f"{paired_f['donor_mean_difference']} with bootstrap interval {interval_f} supports "
                "non inferiority within recorded material margin "
                f"{margin_f} on asserted identical cell identifiers. "
                "Bootstrap lower bound Monte Carlo standard error batch "
                "estimate is "
                f"{paired_f['bootstrap_lower_bound_mc_se_batch_estimate']} "
                "and margin clearance "
                f"{interval_f[0] + margin_f} exceeds twice that value. "
                "Harm guard actuals are pooled cell accuracy difference "
                f"{paired_f['pooled_cell_accuracy_difference']} against bound "
                f"{-margin_f} and worst donor difference "
                f"{paired_f['worst_donor_difference']} against bound "
                f"{-min(0.1, max(0.05, 5.0 * margin_f))} "
                "exclusive and candidate worse donor share "
                f"{paired_f['candidate_worse_donor_share']} against bound "
                "0.9 exclusive with candidate better donors "
                f"{paired_f['candidate_better_donors']} and candidate worse "
                f"donors {paired_f['candidate_worse_donors']} and share worse "
                f"than the margin {paired_f['candidate_worse_than_margin_donor_share']} "
                f"against bound 0.05 exclusive and donor difference q10 "
                f"{paired_f['donor_difference_q10']} against bound "
                f"{-margin_f} exclusive and tied donors "
                f"{paired_f['tied_donors']} of {paired_f['donors']} donors. "
                "Candidate baseline mean absolute probability difference "
                f"{paired_f['candidate_baseline_mean_absolute_probability_difference']} "
                f"against distinctness floor {DISTINCTNESS_FLOOR} exclusive. "
                "PASS scope is donor mean plus pooled and worst donor harm "
                "guards. Identity and donor grouping and rule timing and "
                "split roles are asserted and not proved by this gate."
            )
            if pass_gates[0] and gates[0]["findings"] != [expected_baseline]:
                errors.append("PASS baseline finding must equal engine text recomputed from metrics and rule")
            if pass_gates[1]:
                chance_f = 1.0 / len(cand_f["per_class_recall"])
                usefulness_f = chance_f + 0.25 * (1.0 - chance_f)
                recalls_f = [v for v in cand_f["per_class_recall"].values() if v is not None]
                def allowed_text(label):
                    value = details_f[f"candidate_confidence_at_least_{label}_allowed_error_rate"]
                    return value if value is not None else "not applicable no cells"
                expected_calibration = [
                    "Calibration metrics meet recorded tolerances with actual "
                    "values top label equal width ECE "
                    f"{cand_f['top_label_ece_equal_width_10']} "
                    "against tolerance "
                    f"{rule['maximum_top_label_ece_equal_width_10']} and top "
                    "label equal count ECE "
                    f"{cand_f['top_label_ece_equal_count_10']} "
                    "against tolerance "
                    f"{rule['maximum_top_label_ece_equal_count_10']} and "
                    "classwise ECE macro "
                    f"{cand_f['classwise_ece_equal_width_10_macro']} "
                    "against tolerance "
                    f"{rule['maximum_classwise_ece_equal_width_10_macro']} and "
                    "per class ECE maximum "
                    f"{details_f['candidate_classwise_ece_per_class_maximum']} "
                    "against tolerance "
                    f"{rule['maximum_classwise_ece_per_class']} and donor ECE "
                    "q90 "
                    f"{cand_f['donor_top_label_ece_equal_width_10_distribution']['q90']} "
                    "against tolerance "
                    f"{rule['maximum_donor_top_label_ece_q90']} and worst donor "
                    "ECE "
                    f"{cand_f['donor_top_label_ece_equal_width_10_distribution']['maximum']} "
                    "against tolerance "
                    f"{rule['maximum_donor_top_label_ece']}.",
                    "Log loss candidate "
                    f"{cand_f['log_loss_natural']} and baseline "
                    f"{base_f['log_loss_natural']} against recorded "
                    "ratio tolerance "
                    f"{rule['maximum_log_loss_ratio_vs_baseline']} and Brier "
                    "candidate "
                    f"{cand_f['brier_mean_sum_over_classes']} and "
                    "baseline "
                    f"{base_f['brier_mean_sum_over_classes']} against "
                    "recorded ratio tolerance "
                    f"{rule['maximum_brier_ratio_vs_baseline']} with ratio "
                    f"absolute floor {RATIO_ABSOLUTE_FLOOR}. Exact confidence "
                    "one error rate "
                    f"{details_f['candidate_confidence_exact_1_error_rate']} "
                    "against tolerance "
                    f"{rule['maximum_confidence_exact_1_error_rate']} and "
                    "confidence at least 0.999 error rate "
                    f"{details_f['candidate_confidence_at_least_0_999_error_rate']} "
                    "against tolerance "
                    f"{rule['maximum_confidence_at_least_0_999_error_rate']} and "
                    "graded band error rates at least 0.8 "
                    f"{details_f['candidate_confidence_at_least_0_80_error_rate']} "
                    f"allowed {allowed_text('0_80')} "
                    "and at least 0.9 "
                    f"{details_f['candidate_confidence_at_least_0_90_error_rate']} "
                    f"allowed {allowed_text('0_90')} "
                    "and at least 0.95 "
                    f"{details_f['candidate_confidence_at_least_0_95_error_rate']} "
                    f"allowed {allowed_text('0_95')} "
                    "and at least 0.99 "
                    f"{details_f['candidate_confidence_at_least_0_99_error_rate']} "
                    f"allowed {allowed_text('0_99')}.",
                    "Balanced accuracy actual "
                    f"{cand_f['balanced_accuracy']} against chance "
                    f"{chance_f} and usefulness floor "
                    f"{usefulness_f} and pooled accuracy actual "
                    f"{cand_f['accuracy_pooled_cells']} and recorded minimum "
                    f"{rule['minimum_balanced_accuracy']} and minimum per class "
                    f"recall actual {min(recalls_f) if recalls_f else None} against "
                    f"recorded minimum {rule['minimum_per_class_recall']} and "
                    "minimum class support actual "
                    f"{cand_f['minimum_class_support']} against "
                    f"recorded floor {rule['minimum_class_support']} under "
                    "named definitions.",
                    "Calibration disposition is a point estimate disposition with no donor clustered interval.",
                    "Subgroup calibration by country batch library or other structure was not assessed and bin cancellation can hide subgroup miscalibration.",
                ]
                if pass_gates[1] and gates[1]["findings"] != expected_calibration:
                    errors.append("PASS calibration findings must equal engine text recomputed from metrics and rule")
        except (AttributeError, IndexError, KeyError, OverflowError, TypeError, ValueError, ZeroDivisionError):
            errors.append("PASS findings cannot be checked")
        if isinstance(rule, Mapping):
            calibration_fields = {"maximum_top_label_ece_equal_width_10", "maximum_classwise_ece_equal_width_10_macro", "maximum_log_loss_ratio_vs_baseline", "maximum_brier_ratio_vs_baseline", "maximum_confidence_exact_1_error_rate", "maximum_top_label_ece_equal_count_10", "maximum_classwise_ece_per_class", "maximum_donor_top_label_ece_q90", "maximum_donor_top_label_ece", "maximum_confidence_at_least_0_999_error_rate", "minimum_balanced_accuracy", "minimum_per_class_recall", "minimum_class_support", "calibration_fit_excludes_evaluation_donor"}
            baseline_fields = set(REQUIRED_RULE_FIELDS) - calibration_fields
            needed_fields = (baseline_fields if pass_gates[0] else set()) | ((set(REQUIRED_RULE_FIELDS) - {"material_accuracy_margin", "baseline_id", "baseline_kind", "baseline_fairness_basis"}) if pass_gates[1] else set())
            absent = [f for f in sorted(needed_fields) if f not in rule]
            if absent:
                errors.append(f"PASS decision_rule missing fields {absent}")
            if rule.get("rule_recorded_before_results") is not True:
                errors.append("PASS decision_rule must be recorded before results")
            fit_fields = (["candidate_fit_excludes_evaluation_donor", "baseline_fit_excludes_evaluation_donor"] if pass_gates[0] else []) + (["candidate_fit_excludes_evaluation_donor", "calibration_fit_excludes_evaluation_donor"] if pass_gates[1] else [])
            for field in sorted(set(fit_fields)):
                if rule.get(field) is not True:
                    errors.append(f"PASS decision_rule {field} must be true")
            if pass_gates[0] and rule.get("comparison_family_size") != 1:
                errors.append("PASS decision_rule comparison_family_size must be one")
        # Recompute PASS gate conditions from metrics and rule so an
        # internally inconsistent fabricated PASS cannot validate.
        try:
            cand = metrics["candidate"]; base = metrics["baseline"]
            paired_v = metrics["paired_baseline_comparison"]
            margin_v = float(rule.get("material_accuracy_margin") or 0.0)
            def close(a, b):
                return _is_number(a) and _is_number(b) and abs(float(a)-float(b)) <= 1e-9
            if pass_gates[0] and identity["candidate_probabilities_sha256"] == identity["baseline_probabilities_sha256"]:
                errors.append("PASS candidate and baseline probability hashes must differ")
            for side_v in (cand, base):
                if side_v["cells"] != identity["cells"] or side_v["donors"] != identity["donors"]:
                    errors.append("PASS metrics cells and donors must match input identity")
                if set(side_v["per_class_recall"]) != set(identity["classes"]):
                    errors.append("PASS per class recall classes must match input identity")
                if len(side_v["per_donor_accuracy"]) != identity["donors"]:
                    errors.append("PASS per donor accuracy count must match donors")
            if identity["donors"] < MINIMUM_DONORS_FOR_PASS:
                errors.append("PASS donor floor not met")
            if identity["cells"] < MINIMUM_DONORS_FOR_PASS * MINIMUM_CELLS_PER_DONOR_FOR_PASS:
                errors.append("PASS cell floor not met")
            if identity["cells"] < MINIMUM_CELLS_PER_DONOR_FOR_PASS * identity["donors"]:
                errors.append("PASS cells per donor floor not met")
            if identity["donors"] > MAXIMUM_DONORS or identity["cells"] > MAXIMUM_ROWS or len(identity["classes"]) > MAXIMUM_CLASSES:
                errors.append("PASS size caps exceeded")
            if identity["cells"] * len(identity["classes"]) > MAXIMUM_PROBABILITY_ENTRIES:
                errors.append("PASS probability entry cap exceeded")
            if not _folded_unique(identity["classes"]):
                errors.append("PASS classes collide after folding")
            if pass_gates[0]:
                if not _is_number(paired_v["candidate_baseline_mean_absolute_probability_difference"]) or paired_v["candidate_baseline_mean_absolute_probability_difference"] <= DISTINCTNESS_FLOOR:
                    errors.append("PASS distinctness floor not met")
                rule_refs_v = rule.get("evidence_refs") or []
                if not set(rule_refs_v) <= set(report.get("evidence_refs") or []):
                    errors.append("PASS evidence refs must include rule evidence refs")
                if paired_v["donors"] != identity["donors"]:
                    errors.append("PASS paired donors must match input identity")
                diffs = list(paired_v["per_donor_difference"].values())
                if len(diffs) != identity["donors"]:
                    errors.append("PASS per donor difference count must match donors")
                if not close(paired_v["donor_mean_difference"], sum(diffs)/len(diffs)):
                    errors.append("PASS donor mean difference does not recompute")
                if not close(paired_v["worst_donor_difference"], min(diffs)):
                    errors.append("PASS worst donor difference does not recompute")
                if not close(paired_v["donor_difference_q10"], _quantile(sorted(diffs), 0.1)):
                    errors.append("PASS donor difference q10 does not recompute")
                if not close(paired_v["pooled_cell_accuracy_difference"], cand["accuracy_pooled_cells"]-base["accuracy_pooled_cells"]):
                    errors.append("PASS pooled difference does not recompute")
                counts_v = (paired_v["candidate_better_donors"], paired_v["candidate_worse_donors"], paired_v["tied_donors"])
                if sum(counts_v) != identity["donors"]:
                    errors.append("PASS donor outcome counts must sum to donors")
                if counts_v[0] != sum(1 for v in diffs if v > 0) or counts_v[1] != sum(1 for v in diffs if v < 0) or counts_v[2] != sum(1 for v in diffs if v == 0):
                    errors.append("PASS donor outcome counts do not recompute")
                if not close(paired_v["candidate_worse_donor_share"], counts_v[1]/identity["donors"]):
                    errors.append("PASS worse donor share does not recompute")
                share_margin_v = sum(1 for v in diffs if v <= -margin_v)/identity["donors"]
                if not close(paired_v["candidate_worse_than_margin_donor_share"], share_margin_v):
                    errors.append("PASS worse than margin share does not recompute")
                interval_v = paired_v["donor_bootstrap_95ci"]
                # Recompute the seeded bootstrap from per donor
                # differences, reusing the paired section result
                # for the same differences and skipping over cap.
                if len(diffs) > MAXIMUM_DONORS:
                    errors.append("PASS donor count exceeds the recorded size cap")
                else:
                    interval_boot_v, mc_se_v = bootstrap_recompute(diffs)
                    if not close(interval_v[0], interval_boot_v[0]) or not close(interval_v[1], interval_boot_v[1]):
                        errors.append("PASS bootstrap interval does not recompute from per donor differences")
                    if not close(paired_v["bootstrap_lower_bound_mc_se_batch_estimate"], mc_se_v):
                        errors.append("PASS bootstrap Monte Carlo standard error does not recompute")
                if not interval_v[0] > -margin_v:
                    errors.append("PASS interval lower bound must clear negative margin")
                if interval_v[0] + margin_v <= 2.0 * paired_v["bootstrap_lower_bound_mc_se_batch_estimate"]:
                    errors.append("PASS bootstrap Monte Carlo clearance not met")
                if paired_v["pooled_cell_accuracy_difference"] < -margin_v:
                    errors.append("PASS pooled harm guard not met")
                if paired_v["worst_donor_difference"] <= -min(0.1, max(0.05, 5.0 * margin_v)) + COMPARISON_EPSILON:
                    errors.append("PASS worst donor harm guard not met")
                if paired_v["candidate_worse_donor_share"] >= 0.9 - COMPARISON_EPSILON:
                    errors.append("PASS worse donor share guard not met")
                if share_margin_v >= 0.05 - COMPARISON_EPSILON:
                    errors.append("PASS worse than margin share guard not met")
                if paired_v["donor_difference_q10"] <= -margin_v + COMPARISON_EPSILON:
                    errors.append("PASS donor difference q10 guard not met")
            if pass_gates[1]:
                tol_checks = [
                    (cand["top_label_ece_equal_width_10"], rule["maximum_top_label_ece_equal_width_10"]),
                    (cand["top_label_ece_equal_count_10"], rule["maximum_top_label_ece_equal_count_10"]),
                    (cand["classwise_ece_equal_width_10_macro"], rule["maximum_classwise_ece_equal_width_10_macro"]),
                    (cand["donor_top_label_ece_equal_width_10_distribution"]["q90"], rule["maximum_donor_top_label_ece_q90"]),
                    (cand["donor_top_label_ece_equal_width_10_distribution"]["maximum"], rule["maximum_donor_top_label_ece"]),
                ]
                if any(float(v) > float(t) + COMPARISON_EPSILON for v, t in tol_checks):
                    errors.append("PASS calibration tolerance exceeded")
                per_class_max = max(v["ece"] for v in cand["classwise_calibration"].values() if v["support"])
                if per_class_max > float(rule["maximum_classwise_ece_per_class"]) + COMPARISON_EPSILON:
                    errors.append("PASS per class ECE tolerance exceeded")
                if any(not v["support"] for v in cand["classwise_calibration"].values()):
                    errors.append("PASS zero support class present")
                for cand_v, base_v, tol_v in [
                    (cand["log_loss_natural"], base["log_loss_natural"], rule["maximum_log_loss_ratio_vs_baseline"]),
                    (cand["brier_mean_sum_over_classes"], base["brier_mean_sum_over_classes"], rule["maximum_brier_ratio_vs_baseline"]),
                ]:
                    if cand_v is None or base_v is None:
                        if not (cand_v is not None and base_v is None):
                            errors.append("PASS ratio evidence undefined")
                    elif base_v == 0:
                        if cand_v > RATIO_ABSOLUTE_FLOOR:
                            errors.append("PASS ratio infinite against zero baseline")
                    elif cand_v > RATIO_ABSOLUTE_FLOOR and (cand_v - base_v > RATIO_ABSOLUTE_FLOOR or float(tol_v) < 1.0) and cand_v/base_v > float(tol_v) + COMPARISON_EPSILON:
                        errors.append("PASS ratio tolerance exceeded")
                sat_cells = cand["confidence_exact_1_cells"]
                sat_rate = cand["confidence_exact_1_errors"]/sat_cells if sat_cells else 0.0
                if sat_rate > float(rule["maximum_confidence_exact_1_error_rate"]) + COMPARISON_EPSILON:
                    errors.append("PASS exact saturation tolerance exceeded")
                near_cells = cand["confidence_at_least_0_999_cells"]
                near_rate = cand["confidence_at_least_0_999_errors"]/near_cells if near_cells else 0.0
                if near_rate > float(rule["maximum_confidence_at_least_0_999_error_rate"]) + COMPARISON_EPSILON:
                    errors.append("PASS near saturation tolerance exceeded")
                for threshold_v in HIGH_CONFIDENCE_BANDS:
                    label_v = f"{threshold_v:.2f}".replace(".", "_")
                    cells_v = cand[f"confidence_at_least_{label_v}_cells"]
                    if cells_v:
                        allowed_v = (1.0 - cand[f"confidence_at_least_{label_v}_mean_confidence"]) + float(rule["maximum_confidence_at_least_0_999_error_rate"])
                        if cand[f"confidence_at_least_{label_v}_error_rate"] > allowed_v + COMPARISON_EPSILON:
                            errors.append("PASS graded band tolerance exceeded")
                chance_v = 1.0/len(identity["classes"])
                if cand["balanced_accuracy"] < chance_v + 0.25 * (1.0 - chance_v) - COMPARISON_EPSILON:
                    errors.append("PASS balanced accuracy usefulness floor not met")
                if cand["balanced_accuracy"] < float(rule["minimum_balanced_accuracy"]) - COMPARISON_EPSILON:
                    errors.append("PASS balanced accuracy minimum not met")
                recalls_v = [v for v in cand["per_class_recall"].values() if v is not None]
                if not recalls_v or min(recalls_v) < float(rule["minimum_per_class_recall"]) - COMPARISON_EPSILON:
                    errors.append("PASS per class recall minimum not met")
                if cand["minimum_class_support"] < int(rule["minimum_class_support"]):
                    errors.append("PASS class support floor not met")
        except (AttributeError, IndexError, KeyError, OverflowError, TypeError, ValueError, ZeroDivisionError):
            errors.append("PASS gate conditions cannot recompute from metrics and rule")
    try:
        missing_value = report.get("missing_information")
        canonical = json.dumps(
            {
                "gates": report.get("gates"),
                "evidence_refs": report.get("evidence_refs"),
                "metrics": report.get("metrics"),
                "decision_rule": report.get("decision_rule"),
                "input_identity": report.get("input_identity"),
                "missing": sorted(set(missing_value)) if isinstance(missing_value, list) else missing_value,
                "unauthenticated_fields": report.get("unauthenticated_fields"),
                "schema_version": SCHEMA_VERSION,
                "engine_version": ENGINE_VERSION,
            },
            sort_keys=True, separators=(",", ":"), allow_nan=False,
        ).encode()
        if hashlib.sha256(canonical).hexdigest() != run_id:
            errors.append("run_id does not recompute from report contents")
    except (OverflowError, RecursionError, TypeError, ValueError):
        errors.append("run_id cannot recompute")
    try:
        json.dumps(report, sort_keys=True, allow_nan=False)
    except (OverflowError, RecursionError, TypeError, ValueError):
        errors.append("report is not finite JSON")
    return errors
