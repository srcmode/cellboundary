"""The evaluate_performance_evidence entry point and report assembly.

Split out of performance_evidence.py without behaviour change."""

from __future__ import annotations

import copy
import hashlib
import json
from collections import Counter, defaultdict
from typing import Any, Mapping, Sequence
from cellboundary._performance_evidence_constants import (
    BOOTSTRAP_RESAMPLES,
    BOOTSTRAP_SEED,
    DEFINITIONS,
    DISTINCTNESS_FLOOR,
    ENGINE_VERSION,
    MAXIMUM_CLASSES,
    MAXIMUM_DONORS,
    MAXIMUM_PROBABILITY_ENTRIES,
    MAXIMUM_ROWS,
    MINIMUM_CELLS_PER_DONOR_FOR_PASS,
    MINIMUM_DONORS_FOR_PASS,
    REQUIRED_RULE_FIELDS,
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
    _materialize,
    _validate_probabilities,
)
from cellboundary._performance_evidence_metrics import (
    _method_metrics,
    _paired_donor_difference,
)


def evaluate_performance_evidence(
    candidate_probabilities: Sequence[Sequence[float]] | None,
    baseline_probabilities: Sequence[Sequence[float]] | None,
    labels: Sequence[int] | None,
    donor_ids: Sequence[str] | None,
    classes: Sequence[str] | None,
    decision_rule: Mapping[str, Any] | None,
    evidence_refs: Sequence[str] = (),
    cell_ids: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Evaluate baseline and calibration evidence without inventing a rule.

    Required decision rule fields are REQUIRED_RULE_FIELDS plus
    evidence_refs, unless top level evidence_refs are supplied. Every
    present input is materialized once and validated, including rule
    contents and cross field shape among present inputs, before missing
    evidence produces UNKNOWN. Malformed present evidence raises.
    Equality at a tolerance passes within COMPARISON_EPSILON. Harm
    guards are inclusive. Graded high confidence bands at least 0.8,
    0.9, 0.95 and 0.99 fail when the band error rate exceeds one minus
    mean band confidence plus the recorded near saturation tolerance.
    The exact 0.999 band keeps its recorded tolerance directly. Ratio
    checks ignore an absolute worsening of at most
    RATIO_ABSOLUTE_FLOOR. A baseline PASS also requires the bootstrap
    lower bound to clear the recorded margin by more than twice its
    Monte Carlo standard error batch estimate.
    """

    missing: list[str] = []
    if candidate_probabilities is None:
        missing.append("candidate_probabilities")
    if baseline_probabilities is None:
        missing.append("baseline_probabilities")
    if labels is None:
        missing.append("labels")
    if donor_ids is None:
        missing.append("donor_ids")
    if classes is None:
        missing.append("classes")
    if decision_rule is None:
        missing.append("decision_rule")
    if cell_ids is None:
        missing.append("cell_ids")

    refs_list = _materialize(evidence_refs, "evidence_refs", 10000)
    if not all(
        _clean_identifier(ref, allow_single_spaces=True) for ref in refs_list
    ):
        raise ValueError("evidence_refs must be clean non empty strings")
    if len(set(refs_list)) != len(refs_list) or not _folded_unique(refs_list):
        raise ValueError("evidence_refs must not contain duplicates")
    refs = sorted(refs_list)

    candidate = _validate_probabilities(
        "candidate_probabilities", candidate_probabilities
    )
    baseline = _validate_probabilities(
        "baseline_probabilities", baseline_probabilities
    )

    label_list: list[int] | None = None
    if labels is not None:
        label_list = []
        for value in _materialize(labels, "labels", MAXIMUM_ROWS):
            if not isinstance(value, int) or isinstance(value, bool):
                raise ValueError("labels must be integer class indices")
            if value < 0:
                raise ValueError(
                    "labels contain a class index outside probability width"
                )
            label_list.append(value)
        if not label_list:
            raise ValueError("labels must not be empty")

    donor_list: list[str] | None = None
    if donor_ids is not None:
        donor_list = _materialize(donor_ids, "donor_ids", MAXIMUM_ROWS)
        if not donor_list or not all(
            _clean_identifier(value) for value in donor_list
        ):
            raise ValueError("donor identifiers must be clean non empty strings")
        if not _folded_unique(sorted(set(donor_list)), confusable=True):
            raise ValueError("donor identifiers collide after folding")
        if len(set(donor_list)) > MAXIMUM_DONORS:
            raise ValueError("donor count exceeds the recorded size cap")

    class_list: list[str] | None = None
    if classes is not None:
        class_list = _materialize(classes, "classes", MAXIMUM_CLASSES)
        if not class_list or not all(
            _clean_identifier(value, allow_single_spaces=True)
            for value in class_list
        ):
            raise ValueError("classes must be clean non empty strings")
        if len(set(class_list)) != len(class_list) or not _folded_unique(class_list):
            raise ValueError("classes must be unique")
        if len(class_list) < 2:
            raise ValueError("at least two classes are required")
        if len(class_list) > MAXIMUM_CLASSES:
            raise ValueError("class count exceeds the recorded size cap")

    cell_id_list: list[str] | None = None
    if cell_ids is not None:
        cell_id_list = _materialize(cell_ids, "cell_ids", MAXIMUM_ROWS)
        if not cell_id_list or not all(
            _clean_identifier(value) for value in cell_id_list
        ):
            raise ValueError("cell identifiers must be clean non empty strings")
        if len(set(cell_id_list)) != len(cell_id_list) or not _folded_unique(cell_id_list, confusable="cell"):
            raise ValueError("cell identifiers must be unique")

    rule: dict[str, Any] = {}
    rule_refs: list[str] = []
    if decision_rule is not None:
        if not isinstance(decision_rule, Mapping):
            raise ValueError("decision_rule must be an object")
        rule = copy.deepcopy(dict(decision_rule))
        _validate_rule_contents(rule)
        rule_refs = list(rule.get("evidence_refs", []))
        if len(set(refs) | set(rule_refs)) > 10000:
            raise ValueError("evidence_refs exceeds the recorded size cap")

    # Cross field checks among present inputs run before UNKNOWN so
    # missing evidence never masks malformed present evidence.
    row_lengths = {
        name: len(values)
        for name, values in (
            ("candidate_probabilities", candidate),
            ("baseline_probabilities", baseline),
            ("labels", label_list),
            ("donor_ids", donor_list),
            ("cell_ids", cell_id_list),
        )
        if values is not None
    }
    if len(set(row_lengths.values())) > 1:
        raise ValueError(
            f"row aligned input lengths must match {row_lengths}"
        )
    widths = {
        name: width
        for name, width in (
            (
                "candidate_probabilities",
                len(candidate[0]) if candidate else None,
            ),
            (
                "baseline_probabilities",
                len(baseline[0]) if baseline else None,
            ),
            ("classes", len(class_list) if class_list else None),
        )
        if width is not None
    }
    if len(set(widths.values())) > 1:
        raise ValueError(
            "candidate and baseline probability shapes and classes width "
            f"must match {widths}"
        )
    if row_lengths and max(row_lengths.values()) > MAXIMUM_ROWS:
        raise ValueError("row count exceeds the recorded size cap")
    if row_lengths and widths:
        entries = max(row_lengths.values()) * next(iter(widths.values()))
        if entries > MAXIMUM_PROBABILITY_ENTRIES:
            raise ValueError("probability entry count exceeds the recorded size cap")
    if label_list is not None and widths:
        width = next(iter(widths.values()))
        if any(value >= width for value in label_list):
            raise ValueError(
                "labels contain a class index outside probability width"
            )

    if donor_list is not None and len(set(donor_list)) < 2:
        raise ValueError("at least two donors are required for donor level evidence")
    if missing:
        expanded = list(missing)
        if decision_rule is not None:
            expanded.extend(
                f"decision_rule.{field}"
                for field in REQUIRED_RULE_FIELDS
                if field not in rule
            )
        if not rule_refs and not refs:
            expanded.append("evidence_refs")
        missing = sorted(set(expanded))
        gates = [
            _gate(
                "baseline_comparison",
                "UNKNOWN",
                ["Baseline comparison cannot be established from missing evidence."],
                missing,
            ),
            _gate(
                "calibration_evidence",
                "UNKNOWN",
                ["Calibration cannot be established from missing evidence."],
                missing,
            ),
        ]
        return _report(
            gates, sorted(set(refs) | set(rule_refs)), {}, missing, {}, {}
        )

    assert candidate is not None and baseline is not None
    assert label_list is not None and donor_list is not None
    assert class_list is not None and cell_id_list is not None
    if len(set(donor_list)) < 2:
        raise ValueError("at least two donors are required for donor level evidence")
    rule_missing = [field for field in REQUIRED_RULE_FIELDS if field not in rule]
    if not rule_refs and not refs:
        rule_missing.append("evidence_refs")

    candidate_metrics = _method_metrics(
        label_list, donor_list, candidate, class_list
    )
    baseline_metrics = _method_metrics(
        label_list, donor_list, baseline, class_list
    )
    paired = _paired_donor_difference(candidate_metrics, baseline_metrics)
    mean_absolute_difference = sum(
        abs(c - b)
        for crow, brow in zip(candidate, baseline)
        for c, b in zip(crow, brow)
    ) / (len(candidate) * len(candidate[0]))
    paired["candidate_baseline_mean_absolute_probability_difference"] = (
        mean_absolute_difference
    )
    paired["candidate_baseline_mean_squared_probability_difference"] = sum(
        (c - b) ** 2
        for crow, brow in zip(candidate, baseline)
        for c, b in zip(crow, brow)
    ) / (len(candidate) * len(candidate[0]))
    donor_abs: dict[str, list[float]] = defaultdict(list)
    for donor_name, crow, brow in zip(donor_list, candidate, baseline):
        donor_abs[donor_name].append(
            sum(abs(c - b) for c, b in zip(crow, brow)) / len(crow)
        )
    paired["per_donor_mean_absolute_probability_difference"] = {
        hashlib.sha256(donor_name.encode()).hexdigest(): (
            sum(values) / len(values)
        )
        for donor_name, values in donor_abs.items()
    }
    identical_probabilities = mean_absolute_difference <= DISTINCTNESS_FLOOR
    margin_value = rule.get("material_accuracy_margin")
    paired["candidate_worse_than_margin_donor_share"] = (
        sum(
            1
            for value in paired["per_donor_difference"].values()
            if value <= -float(margin_value)
        )
        / paired["donors"]
        if _is_number(margin_value)
        else None
    )
    metrics = {
        "candidate": candidate_metrics,
        "baseline": baseline_metrics,
        "paired_baseline_comparison": paired,
        "definitions": dict(DEFINITIONS),
    }

    donor_counts = Counter(donor_list)
    evidence_floor_met = (
        len(donor_counts) >= MINIMUM_DONORS_FOR_PASS
        and min(donor_counts.values()) >= MINIMUM_CELLS_PER_DONOR_FOR_PASS
    )
    baseline_gate, calibration_gate = _expected_gates(
        candidate_metrics, baseline_metrics, paired, rule,
        rule_missing, evidence_floor_met, len(class_list),
    )

    all_refs = sorted(set(refs) | set(rule_refs))
    input_identity = {
        "candidate_probabilities_sha256": hashlib.sha256(json.dumps(candidate, separators=(",", ":")).encode()).hexdigest(),
        "baseline_probabilities_sha256": hashlib.sha256(json.dumps(baseline, separators=(",", ":")).encode()).hexdigest(),
        "labels_sha256": hashlib.sha256(json.dumps(label_list, separators=(",", ":")).encode()).hexdigest(),
        "donor_ids_sha256": hashlib.sha256(json.dumps(donor_list, separators=(",", ":")).encode()).hexdigest(),
        "cell_ids_sha256": hashlib.sha256(json.dumps(cell_id_list, separators=(",", ":")).encode()).hexdigest(),
        "classes": class_list,
        "cells": len(label_list),
        "donors": len(set(donor_list)),
    }
    return _report(
        [baseline_gate, calibration_gate], all_refs, metrics, [f"decision_rule.{field}" for field in rule_missing], rule, input_identity
    )


def _report(
    gates: list[dict[str, Any]],
    evidence_refs: list[str],
    metrics: Mapping[str, Any],
    missing: Sequence[str],
    decision_rule: Mapping[str, Any],
    input_identity: Mapping[str, Any],
) -> dict[str, Any]:
    results = Counter(gate["result"] for gate in gates)
    overall = "FAIL" if results["FAIL"] else "UNKNOWN" if results["UNKNOWN"] else "PASS"
    canonical = json.dumps(
        {
            "gates": gates,
            "evidence_refs": evidence_refs,
            "metrics": metrics,
            "decision_rule": decision_rule,
            "input_identity": input_identity,
            "missing": sorted(set(missing)),
            "unauthenticated_fields": UNAUTHENTICATED_FIELDS,
            "schema_version": SCHEMA_VERSION,
            "engine_version": ENGINE_VERSION,
        },
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode()
    return {
        "schema_version": SCHEMA_VERSION,
        "engine_version": ENGINE_VERSION,
        "run_id": hashlib.sha256(canonical).hexdigest(),
        "overall_disposition": overall,
        "gates": gates,
        "metrics": copy.deepcopy(dict(metrics)),
        "decision_rule": copy.deepcopy(dict(decision_rule)),
        "input_identity": copy.deepcopy(dict(input_identity)),
        "evidence_refs": evidence_refs,
        "missing_information": sorted(set(missing)),
        "unauthenticated_fields": list(UNAUTHENTICATED_FIELDS),
        "warnings": list(WARNINGS),
        "reproducibility": {
            "engine": "cellboundary.performance_evidence",
            "foundation_inference_run": False,
            "network_used": False,
            "bootstrap_resamples": BOOTSTRAP_RESAMPLES,
            "bootstrap_seed": BOOTSTRAP_SEED,
        },
    }
