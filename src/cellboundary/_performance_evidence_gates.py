"""Decision-rule validation and expected gate recomputation.

Split out of performance_evidence.py without behaviour change."""

from __future__ import annotations

from typing import Any, Mapping, Sequence
from cellboundary._performance_evidence_constants import (
    COMPARISON_EPSILON,
    DISTINCTNESS_FLOOR,
    HIGH_CONFIDENCE_BANDS,
    MAXIMUM_MARGIN_OR_ECE_TOLERANCE,
    MAXIMUM_RATIO_TOLERANCE,
    RATIO_ABSOLUTE_FLOOR,
    REQUIRED_RULE_FIELDS,
    RESULTS,
    RULE_CONTEXT_FIELDS,
)
from cellboundary._performance_evidence_identifiers import (
    _clean_identifier,
    _fold_identifier,
    _folded_unique,
    _is_number,
)


def _gate(
    name: str,
    result: str,
    findings: Sequence[str],
    missing: Sequence[str] = (),
    details: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    if result not in RESULTS:
        raise ValueError(f"invalid result {result}")
    gate: dict[str, Any] = {
        "gate": name,
        "result": result,
        "findings": list(findings),
        "missing_information": sorted(set(missing)),
    }
    if details is not None:
        gate["details"] = dict(details)
    return gate


def _validate_rule_contents(rule: Mapping[str, Any]) -> None:
    """Validate every present decision rule field. Missing fields are
    reported by the caller, never treated as malformed here."""
    if not all(isinstance(key, str) for key in rule):
        raise ValueError("decision_rule keys must be strings")
    unknown = sorted(set(rule) - set(REQUIRED_RULE_FIELDS) - {"evidence_refs"})
    if unknown:
        raise ValueError(f"decision_rule has unknown fields {unknown}")
    for field in REQUIRED_RULE_FIELDS[:14]:
        if field in rule and (not _is_number(rule[field]) or float(rule[field]) < 0):
            raise ValueError(
                f"decision_rule {field} must be a finite non negative number"
            )
    for field in (
        "material_accuracy_margin",
        "maximum_top_label_ece_equal_width_10",
        "maximum_classwise_ece_equal_width_10_macro",
        "maximum_confidence_exact_1_error_rate",
        "maximum_top_label_ece_equal_count_10",
        "maximum_classwise_ece_per_class",
        "maximum_donor_top_label_ece_q90",
        "maximum_donor_top_label_ece",
        "maximum_confidence_at_least_0_999_error_rate",
        "minimum_balanced_accuracy",
        "minimum_per_class_recall",
    ):
        if field in rule and float(rule[field]) > 1.0:
            raise ValueError(f"decision_rule {field} must not exceed one")
        if (
            field in rule
            and field.startswith("maximum_")
            and float(rule[field]) > MAXIMUM_MARGIN_OR_ECE_TOLERANCE
        ):
            raise ValueError(f"decision_rule {field} exceeds the vacuity bound")
    if (
        "material_accuracy_margin" in rule
        and float(rule["material_accuracy_margin"])
        > MAXIMUM_MARGIN_OR_ECE_TOLERANCE
    ):
        raise ValueError(
            "decision_rule material_accuracy_margin exceeds the vacuity bound"
        )
    for field in (
        "maximum_log_loss_ratio_vs_baseline",
        "maximum_brier_ratio_vs_baseline",
    ):
        if field in rule and float(rule[field]) > MAXIMUM_RATIO_TOLERANCE:
            raise ValueError(f"decision_rule {field} exceeds the vacuity bound")
    for field in (
        "rule_recorded_before_results",
        "candidate_fit_excludes_evaluation_donor",
        "baseline_fit_excludes_evaluation_donor",
        "calibration_fit_excludes_evaluation_donor",
    ):
        if field in rule and not isinstance(rule[field], bool):
            raise ValueError(f"decision_rule {field} must be boolean")
    rule_refs = rule.get("evidence_refs", [])
    if isinstance(rule_refs, tuple):
        rule_refs = list(rule_refs)
    if isinstance(rule_refs, list) and len(rule_refs) > 10000:
        raise ValueError("decision_rule evidence_refs exceeds the recorded size cap")
    if (
        not isinstance(rule_refs, list)
        or not all(
            _clean_identifier(value, allow_single_spaces=True)
            for value in rule_refs
        )
        or len(set(rule_refs)) != len(rule_refs)
        or not _folded_unique(rule_refs)
    ):
        raise ValueError(
            "decision_rule evidence_refs must be unique clean non empty strings"
        )
    for field in RULE_CONTEXT_FIELDS:
        if field in rule and not _clean_identifier(
            rule[field], allow_single_spaces=True
        ):
            raise ValueError(f"decision_rule {field} must be a clean string")
    if (
        "candidate_id" in rule
        and "baseline_id" in rule
        and _fold_identifier(rule["candidate_id"])
        == _fold_identifier(rule["baseline_id"])
    ):
        raise ValueError("decision_rule candidate_id must differ from baseline_id")
    if "comparison_family_size" in rule and (
        not isinstance(rule["comparison_family_size"], int)
        or isinstance(rule["comparison_family_size"], bool)
        or rule["comparison_family_size"] < 1
    ):
        raise ValueError(
            "decision_rule comparison_family_size must be a positive integer"
        )
    if "minimum_class_support" in rule and (
        not isinstance(rule["minimum_class_support"], int)
        or isinstance(rule["minimum_class_support"], bool)
        or rule["minimum_class_support"] < 5
    ):
        raise ValueError(
            "decision_rule minimum_class_support must be an integer at least 5"
        )
    for field in ("minimum_balanced_accuracy", "minimum_per_class_recall"):
        if field in rule and float(rule[field]) < 0.1:
            raise ValueError(f"decision_rule {field} must be at least 0.1")
    if "candidate_checkpoint_sha256" in rule and (
        not isinstance(rule["candidate_checkpoint_sha256"], str)
        or len(rule["candidate_checkpoint_sha256"]) != 64
        or any(
            char not in "0123456789abcdef"
            for char in rule["candidate_checkpoint_sha256"]
        )
    ):
        raise ValueError(
            "decision_rule candidate_checkpoint_sha256 must be lowercase sha256"
        )

def _expected_gates(
    candidate_metrics: Mapping[str, Any],
    baseline_metrics: Mapping[str, Any],
    paired: Mapping[str, Any],
    rule: Mapping[str, Any],
    rule_missing: Sequence[str],
    evidence_floor_met: bool,
    class_count: int,
) -> list[dict[str, Any]]:
    """Recompute both gates from metrics and the recorded rule.

    Engine and validator share this function, so FAIL and UNKNOWN
    dispositions and findings recompute exactly like PASS.
    """
    calibration_tolerance_fields = {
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
    baseline_missing = [
        f"decision_rule.{field}"
        for field in rule_missing
        if field not in calibration_tolerance_fields
        and field != "calibration_fit_excludes_evaluation_donor"
    ]
    family_size = rule.get("comparison_family_size", 1)
    multiplicity_blocks_pass = isinstance(family_size, int) and family_size > 1
    margin = rule.get("material_accuracy_margin")
    difference = paired["donor_mean_difference"]
    interval = paired["donor_bootstrap_95ci"]
    material_fail = (
        _is_number(margin)
        and difference <= -float(margin)
        and interval[1] < 0
    )
    split_fail = (
        rule.get("candidate_fit_excludes_evaluation_donor") is False
        or rule.get("baseline_fit_excludes_evaluation_donor") is False
    )
    if (
        paired["candidate_baseline_mean_absolute_probability_difference"] <= DISTINCTNESS_FLOOR
        and not split_fail
        and not material_fail
    ):
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            [f"Candidate and baseline mean absolute probability difference {paired["candidate_baseline_mean_absolute_probability_difference"]} is at or below the distinctness floor {DISTINCTNESS_FLOOR} so this is a self comparison and no baseline evidence is established."],
            ["distinct_baseline_probabilities"],
            paired,
        )
    elif split_fail:
        baseline_gate = _gate(
            "baseline_comparison",
            "FAIL",
            ["Recorded split roles allow evaluation donor exposure during candidate or baseline fitting."]
            + (["Rule provenance is incomplete or post hoc so this FAIL is descriptive and non confirmatory."] if baseline_missing or rule.get("rule_recorded_before_results") is not True else []),
            baseline_missing,
            paired,
        )
    elif _is_number(margin) and difference <= -float(margin) and interval[0] >= -float(margin):
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["Point estimate and interval boundary overlap the recorded margin so neither PASS nor FAIL is established."],
            ["non_overlapping_margin_boundary"],
            paired,
        )
    elif material_fail:
        findings = [
            "Recorded material disadvantage rule is met against the baseline on asserted identical cell identifiers. This does not prove the true difference exceeds the margin."
        ]
        if baseline_missing or rule.get("rule_recorded_before_results") is not True:
            findings.append("Rule provenance is incomplete or post hoc so this FAIL is descriptive and non confirmatory.")
        if multiplicity_blocks_pass:
            findings.append("Family size above one means this FAIL is marginal and needs the recorded multiplicity rule before familywise quoting.")
        if not evidence_floor_met:
            findings.append("Donor evidence is below the PASS floor so this FAIL is descriptive only.")
        baseline_gate = _gate(
            "baseline_comparison", "FAIL", findings, baseline_missing, paired
        )
    elif baseline_missing:
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["Metrics are computed but the recorded decision rule is incomplete."],
            baseline_missing,
            paired,
        )
    elif rule["rule_recorded_before_results"] is not True:
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["The decision rule was not recorded before results so PASS is blocked."],
            ["decision_rule_recorded_before_results_false"],
            paired,
        )
    elif not evidence_floor_met:
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["Donor evidence is below the minimum floor for a PASS or FAIL disposition."],
            ["minimum_donor_evidence_floor"],
            paired,
        )
    elif interval[0] >= -float(margin) and (
        interval[0] + float(margin)
        <= 2.0 * paired["bootstrap_lower_bound_mc_se_batch_estimate"]
    ):
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            [
                "Bootstrap lower bound "
                f"{interval[0]} clears the recorded material margin bound "
                f"{-float(margin)} by {interval[0] + float(margin)} which "
                "does not exceed twice the bootstrap lower bound Monte "
                "Carlo standard error batch estimate "
                f"{paired['bootstrap_lower_bound_mc_se_batch_estimate']} "
                "so Monte Carlo error could move the bound across the "
                "margin and PASS is not established."
            ],
            ["bootstrap_mc_margin_clearance"],
            paired,
        )
    elif paired["pooled_cell_accuracy_difference"] < -float(margin) or paired["worst_donor_difference"] <= -min(0.1, max(0.05, 5.0 * float(margin))) + COMPARISON_EPSILON or paired["candidate_worse_donor_share"] >= 0.9 - COMPARISON_EPSILON or (paired["candidate_worse_than_margin_donor_share"] or 0) >= 0.05 - COMPARISON_EPSILON or paired["donor_difference_q10"] <= -float(margin) + COMPARISON_EPSILON:
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["Pooled cell harm or worst donor harm or candidate worse donor share or share worse than the margin or donor difference q10 blocks a donor mean PASS quote."],
            ["pooled_and_donor_harm_within_bounds"],
            paired,
        )
    elif multiplicity_blocks_pass and interval[0] >= -float(margin):
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["Multiple candidate family size blocks an unadjusted PASS quote."],
            ["multiplicity_adjusted_interval"],
            paired,
        )
    elif interval[0] > -float(margin):
        baseline_gate = _gate(
            "baseline_comparison",
            "PASS",
            [
                "Donor mean difference "
                f"{difference} with bootstrap interval {interval} supports "
                "non inferiority within recorded material margin "
                f"{float(margin)} on asserted identical cell identifiers. "
                "Bootstrap lower bound Monte Carlo standard error batch "
                "estimate is "
                f"{paired['bootstrap_lower_bound_mc_se_batch_estimate']} "
                "and margin clearance "
                f"{interval[0] + float(margin)} exceeds twice that value. "
                "Harm guard actuals are pooled cell accuracy difference "
                f"{paired['pooled_cell_accuracy_difference']} against bound "
                f"{-float(margin)} and worst donor difference "
                f"{paired['worst_donor_difference']} against bound "
                f"{-min(0.1, max(0.05, 5.0 * float(margin)))} "
                "exclusive and candidate worse donor share "
                f"{paired['candidate_worse_donor_share']} against bound "
                "0.9 exclusive with candidate better donors "
                f"{paired['candidate_better_donors']} and candidate worse "
                f"donors {paired['candidate_worse_donors']} and share worse "
                f"than the margin {paired['candidate_worse_than_margin_donor_share']} "
                f"against bound 0.05 exclusive and donor difference q10 "
                f"{paired['donor_difference_q10']} against bound "
                f"{-float(margin)} exclusive and tied donors "
                f"{paired['tied_donors']} of {paired['donors']} donors. "
                "Candidate baseline mean absolute probability difference "
                f"{paired['candidate_baseline_mean_absolute_probability_difference']} "
                f"against distinctness floor {DISTINCTNESS_FLOOR} exclusive. "
                "PASS scope is donor mean plus pooled and worst donor harm "
                "guards. Identity and donor grouping and rule timing and "
                "split roles are asserted and not proved by this gate."
            ],
            details=paired,
        )
    else:
        baseline_gate = _gate(
            "baseline_comparison",
            "UNKNOWN",
            ["Donor interval does not establish non inferiority within the recorded material margin."],
            ["sufficient_donor_evidence_for_non_inferiority"],
            paired,
        )

    calibration_missing = [
        f"decision_rule.{field}"
        for field in rule_missing
        if field not in {"material_accuracy_margin", "baseline_id", "baseline_kind", "baseline_fairness_basis"}
    ]
    calibration_details = {
        "candidate_top_label_ece_equal_width_10": candidate_metrics[
            "top_label_ece_equal_width_10"
        ],
        "candidate_top_label_ece_equal_count_10": candidate_metrics[
            "top_label_ece_equal_count_10"
        ],
        "candidate_classwise_ece_equal_width_10_macro": candidate_metrics[
            "classwise_ece_equal_width_10_macro"
        ],
        "candidate_log_loss_natural": candidate_metrics["log_loss_natural"],
        "baseline_log_loss_natural": baseline_metrics["log_loss_natural"],
        "candidate_brier_mean_sum_over_classes": candidate_metrics[
            "brier_mean_sum_over_classes"
        ],
        "baseline_brier_mean_sum_over_classes": baseline_metrics[
            "brier_mean_sum_over_classes"
        ],
        "candidate_confidence_exact_1_cells": candidate_metrics[
            "confidence_exact_1_cells"
        ],
        "candidate_confidence_exact_1_errors": candidate_metrics[
            "confidence_exact_1_errors"
        ],
        "candidate_donor_ece_distribution": candidate_metrics[
            "donor_top_label_ece_equal_width_10_distribution"
        ],
        "candidate_classwise_ece_per_class_maximum": max(
            value["ece"]
            for value in candidate_metrics["classwise_calibration"].values()
            if value["support"]
        ),
        "candidate_zero_support_classes": sorted(
            name
            for name, value in candidate_metrics["classwise_calibration"].items()
            if not value["support"]
        ),
    }
    failures: list[str] = []
    unknowns: list[str] = []
    tolerance_missing = [
        field for field in calibration_tolerance_fields if field not in rule
    ]
    if True:
        checks = (
            ("top_label_ece_equal_width_10", "maximum_top_label_ece_equal_width_10", "Top label equal width ECE exceeds the recorded tolerance."),
            ("top_label_ece_equal_count_10", "maximum_top_label_ece_equal_count_10", "Top label equal count ECE exceeds the recorded tolerance."),
            ("classwise_ece_equal_width_10_macro", "maximum_classwise_ece_equal_width_10_macro", "Classwise ECE macro exceeds the recorded tolerance."),
        )
        for metric_field, rule_field, finding in checks:
            if rule_field in rule and candidate_metrics[metric_field] > float(rule[rule_field]) + COMPARISON_EPSILON:
                failures.append(finding)
        if "maximum_classwise_ece_per_class" in rule and calibration_details["candidate_classwise_ece_per_class_maximum"] > float(
            rule["maximum_classwise_ece_per_class"]
        ) + COMPARISON_EPSILON:
            failures.append("Per class ECE maximum exceeds the recorded tolerance.")
        if "maximum_donor_top_label_ece_q90" in rule and candidate_metrics["donor_top_label_ece_equal_width_10_distribution"]["q90"] > float(
            rule["maximum_donor_top_label_ece_q90"]
        ) + COMPARISON_EPSILON:
            failures.append("Donor ECE q90 exceeds the recorded tolerance.")
        candidate_log = candidate_metrics["log_loss_natural"]
        baseline_log = baseline_metrics["log_loss_natural"]
        log_tolerance = float(rule["maximum_log_loss_ratio_vs_baseline"]) if "maximum_log_loss_ratio_vs_baseline" in rule else None
        if candidate_log is None:
            if baseline_log is not None:
                failures.append("Candidate log loss is infinite while baseline log loss is finite.")
            else:
                unknowns.append("Log loss ratio is undefined because both log losses are infinite.")
        elif baseline_log is None:
            pass
        elif baseline_log == 0:
            if candidate_log > RATIO_ABSOLUTE_FLOOR and log_tolerance is not None:
                failures.append("Log loss ratio is infinite because baseline log loss is zero and candidate log loss exceeds the absolute floor.")
        elif log_tolerance is not None and candidate_log > RATIO_ABSOLUTE_FLOOR and (candidate_log - baseline_log > RATIO_ABSOLUTE_FLOOR or log_tolerance < 1.0) and candidate_log / baseline_log > log_tolerance + COMPARISON_EPSILON:
            # Absolute floor excuses tiny worsening under a
            # tolerance at or above one. It never excuses missing
            # a recorded improvement ratio below one.
            failures.append("Log loss ratio against baseline exceeds the recorded tolerance.")
        candidate_brier = candidate_metrics["brier_mean_sum_over_classes"]
        baseline_brier = baseline_metrics["brier_mean_sum_over_classes"]
        if baseline_brier == 0:
            if candidate_brier > RATIO_ABSOLUTE_FLOOR and "maximum_brier_ratio_vs_baseline" in rule:
                failures.append("Brier ratio is infinite because baseline Brier is zero and candidate Brier exceeds the absolute floor.")
        elif "maximum_brier_ratio_vs_baseline" in rule and candidate_brier > RATIO_ABSOLUTE_FLOOR and (candidate_brier - baseline_brier > RATIO_ABSOLUTE_FLOOR or float(rule["maximum_brier_ratio_vs_baseline"]) < 1.0) and candidate_brier / baseline_brier > float(
            rule["maximum_brier_ratio_vs_baseline"]
        ) + COMPARISON_EPSILON:
            failures.append("Brier ratio against baseline exceeds the recorded tolerance.")
        saturated = candidate_metrics["confidence_exact_1_cells"]
        saturated_error_rate = (
            candidate_metrics["confidence_exact_1_errors"] / saturated
            if saturated
            else 0.0
        )
        calibration_details["candidate_confidence_exact_1_error_rate"] = saturated_error_rate
        if "maximum_confidence_exact_1_error_rate" in rule and saturated_error_rate > float(rule["maximum_confidence_exact_1_error_rate"]) + COMPARISON_EPSILON:
            failures.append("Exact confidence saturation error rate exceeds the recorded tolerance.")
    if "maximum_donor_top_label_ece" in rule and candidate_metrics["donor_top_label_ece_equal_width_10_distribution"]["maximum"] > float(rule["maximum_donor_top_label_ece"]) + COMPARISON_EPSILON:
        failures.append("Worst donor ECE exceeds the recorded tolerance.")
    near = candidate_metrics["confidence_at_least_0_999_cells"]
    near_rate = candidate_metrics["confidence_at_least_0_999_errors"] / near if near else 0.0
    calibration_details["candidate_confidence_at_least_0_999_error_rate"] = near_rate
    if "maximum_confidence_at_least_0_999_error_rate" in rule and near_rate > float(rule["maximum_confidence_at_least_0_999_error_rate"]) + COMPARISON_EPSILON:
        failures.append("Near saturation error rate exceeds the recorded tolerance.")
    band_tolerance = rule.get("maximum_confidence_at_least_0_999_error_rate")
    for threshold in HIGH_CONFIDENCE_BANDS:
        band_label = f"{threshold:.2f}".replace(".", "_")
        band_cells = candidate_metrics[
            f"confidence_at_least_{band_label}_cells"
        ]
        band_mean = candidate_metrics[
            f"confidence_at_least_{band_label}_mean_confidence"
        ]
        band_rate = candidate_metrics[
            f"confidence_at_least_{band_label}_error_rate"
        ]
        calibration_details[
            f"candidate_confidence_at_least_{band_label}_cells"
        ] = band_cells
        calibration_details[
            f"candidate_confidence_at_least_{band_label}_mean_confidence"
        ] = band_mean
        calibration_details[
            f"candidate_confidence_at_least_{band_label}_error_rate"
        ] = band_rate if band_rate is not None else 0.0
        allowed = (
            (1.0 - band_mean) + float(band_tolerance)
            if band_cells and band_tolerance is not None
            else None
        )
        calibration_details[
            f"candidate_confidence_at_least_{band_label}_allowed_error_rate"
        ] = allowed
        if (
            allowed is not None
            and band_rate is not None
            and band_rate > allowed + COMPARISON_EPSILON
        ):
            failures.append(
                f"Graded high confidence band at least {threshold} error "
                f"rate {band_rate} exceeds allowed {allowed} from mean "
                f"confidence {band_mean} plus recorded near saturation "
                f"tolerance {float(band_tolerance)}."
            )
    chance_balanced = 1.0 / class_count
    usefulness_floor = chance_balanced + 0.25 * (1.0 - chance_balanced)
    calibration_details["chance_balanced_accuracy"] = chance_balanced
    calibration_details["usefulness_floor_balanced_accuracy"] = usefulness_floor
    if candidate_metrics["balanced_accuracy"] < usefulness_floor - COMPARISON_EPSILON:
        failures.append(f"Balanced accuracy does not reach the usefulness floor {usefulness_floor} of chance plus one quarter of one minus chance.")
    if "minimum_balanced_accuracy" in rule and candidate_metrics["balanced_accuracy"] < float(rule["minimum_balanced_accuracy"]) - COMPARISON_EPSILON:
        failures.append("Balanced accuracy is below the recorded minimum.")
    recalls = [value for value in candidate_metrics["per_class_recall"].values() if value is not None]
    if "minimum_per_class_recall" in rule and recalls and min(recalls) < float(rule["minimum_per_class_recall"]) - COMPARISON_EPSILON:
        failures.append("Per class recall minimum is below the recorded minimum.")
    if "minimum_class_support" in rule and candidate_metrics["minimum_class_support"] < int(rule["minimum_class_support"]):
        failures.append("Minimum class support is below the recorded floor.")
    if calibration_details["candidate_zero_support_classes"]:
        unknowns.append("Zero support classes cannot be assessed for calibration.")
    if rule.get("calibration_fit_excludes_evaluation_donor") is False:
        failures.append("Recorded split roles allow evaluation donor exposure during calibration fitting.")
    if rule.get("candidate_fit_excludes_evaluation_donor") is False or rule.get("baseline_fit_excludes_evaluation_donor") is False:
        failures.append("Recorded split roles invalidate comparison evidence for calibration ratios.")
    if failures:
        findings = failures + unknowns
        if calibration_missing or rule.get("rule_recorded_before_results") is not True:
            findings.append("Rule provenance is incomplete or post hoc so this FAIL is descriptive and non confirmatory.")
        if multiplicity_blocks_pass:
            findings.append("Family size above one means this FAIL is marginal and needs the recorded multiplicity rule before familywise quoting.")
        if not evidence_floor_met:
            findings.append("Donor evidence is below the PASS floor so this FAIL is descriptive only.")
        findings.append("Calibration disposition is a point estimate disposition with no donor clustered interval.")
        calibration_gate = _gate(
            "calibration_evidence", "FAIL", findings, calibration_missing, calibration_details
        )
    elif calibration_missing:
        calibration_gate = _gate(
            "calibration_evidence",
            "UNKNOWN",
            ["Calibration metrics are computed but recorded tolerances or rule provenance are incomplete."],
            calibration_missing,
            calibration_details,
        )
    elif rule["rule_recorded_before_results"] is not True:
        calibration_gate = _gate(
            "calibration_evidence",
            "UNKNOWN",
            ["The calibration rule was not recorded before results so PASS is blocked."],
            ["decision_rule_recorded_before_results_false"],
            calibration_details,
        )
    elif not evidence_floor_met:
        calibration_gate = _gate(
            "calibration_evidence",
            "UNKNOWN",
            ["Donor evidence is below the minimum floor for a PASS or FAIL disposition."],
            ["minimum_donor_evidence_floor"],
            calibration_details,
        )
    elif unknowns:
        calibration_gate = _gate(
            "calibration_evidence",
            "UNKNOWN",
            unknowns,
            ["defined_calibration_evidence"],
            calibration_details,
        )
    elif multiplicity_blocks_pass:
        calibration_gate = _gate(
            "calibration_evidence",
            "UNKNOWN",
            ["Multiple candidate family size blocks an unadjusted PASS quote."],
            ["multiplicity_adjusted_interval"],
            calibration_details,
        )
    else:
        calibration_gate = _gate(
            "calibration_evidence",
            "PASS",
            [
                "Calibration metrics meet recorded tolerances with actual "
                "values top label equal width ECE "
                f"{candidate_metrics['top_label_ece_equal_width_10']} "
                "against tolerance "
                f"{rule['maximum_top_label_ece_equal_width_10']} and top "
                "label equal count ECE "
                f"{candidate_metrics['top_label_ece_equal_count_10']} "
                "against tolerance "
                f"{rule['maximum_top_label_ece_equal_count_10']} and "
                "classwise ECE macro "
                f"{candidate_metrics['classwise_ece_equal_width_10_macro']} "
                "against tolerance "
                f"{rule['maximum_classwise_ece_equal_width_10_macro']} and "
                "per class ECE maximum "
                f"{calibration_details['candidate_classwise_ece_per_class_maximum']} "
                "against tolerance "
                f"{rule['maximum_classwise_ece_per_class']} and donor ECE "
                "q90 "
                f"{candidate_metrics['donor_top_label_ece_equal_width_10_distribution']['q90']} "
                "against tolerance "
                f"{rule['maximum_donor_top_label_ece_q90']} and worst donor "
                "ECE "
                f"{candidate_metrics['donor_top_label_ece_equal_width_10_distribution']['maximum']} "
                "against tolerance "
                f"{rule['maximum_donor_top_label_ece']}.",
                "Log loss candidate "
                f"{candidate_metrics['log_loss_natural']} and baseline "
                f"{baseline_metrics['log_loss_natural']} against recorded "
                "ratio tolerance "
                f"{rule['maximum_log_loss_ratio_vs_baseline']} and Brier "
                "candidate "
                f"{candidate_metrics['brier_mean_sum_over_classes']} and "
                "baseline "
                f"{baseline_metrics['brier_mean_sum_over_classes']} against "
                "recorded ratio tolerance "
                f"{rule['maximum_brier_ratio_vs_baseline']} with ratio "
                f"absolute floor {RATIO_ABSOLUTE_FLOOR}. Exact confidence "
                "one error rate "
                f"{calibration_details['candidate_confidence_exact_1_error_rate']} "
                "against tolerance "
                f"{rule['maximum_confidence_exact_1_error_rate']} and "
                "confidence at least 0.999 error rate "
                f"{calibration_details['candidate_confidence_at_least_0_999_error_rate']} "
                "against tolerance "
                f"{rule['maximum_confidence_at_least_0_999_error_rate']} and "
                "graded band error rates at least 0.8 "
                f"{calibration_details['candidate_confidence_at_least_0_80_error_rate']} "
                "allowed "
                f"{calibration_details['candidate_confidence_at_least_0_80_allowed_error_rate'] if calibration_details['candidate_confidence_at_least_0_80_allowed_error_rate'] is not None else 'not applicable no cells'} "
                "and at least 0.9 "
                f"{calibration_details['candidate_confidence_at_least_0_90_error_rate']} "
                "allowed "
                f"{calibration_details['candidate_confidence_at_least_0_90_allowed_error_rate'] if calibration_details['candidate_confidence_at_least_0_90_allowed_error_rate'] is not None else 'not applicable no cells'} "
                "and at least 0.95 "
                f"{calibration_details['candidate_confidence_at_least_0_95_error_rate']} "
                "allowed "
                f"{calibration_details['candidate_confidence_at_least_0_95_allowed_error_rate'] if calibration_details['candidate_confidence_at_least_0_95_allowed_error_rate'] is not None else 'not applicable no cells'} "
                "and at least 0.99 "
                f"{calibration_details['candidate_confidence_at_least_0_99_error_rate']} "
                "allowed "
                f"{calibration_details['candidate_confidence_at_least_0_99_allowed_error_rate'] if calibration_details['candidate_confidence_at_least_0_99_allowed_error_rate'] is not None else 'not applicable no cells'}.",
                "Balanced accuracy actual "
                f"{candidate_metrics['balanced_accuracy']} against chance "
                f"{chance_balanced} and usefulness floor "
                f"{usefulness_floor} and pooled accuracy actual "
                f"{candidate_metrics['accuracy_pooled_cells']} and recorded minimum "
                f"{rule['minimum_balanced_accuracy']} and minimum per class "
                f"recall actual {min(recalls) if recalls else None} against "
                f"recorded minimum {rule['minimum_per_class_recall']} and "
                "minimum class support actual "
                f"{candidate_metrics['minimum_class_support']} against "
                f"recorded floor {rule['minimum_class_support']} under "
                "named definitions.",
                "Calibration disposition is a point estimate disposition with no donor clustered interval.",
                "Subgroup calibration by country batch library or other structure was not assessed and bin cancellation can hide subgroup miscalibration.",
            ],
            details=calibration_details,
        )

    return [baseline_gate, calibration_gate]
