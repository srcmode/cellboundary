#!/usr/bin/env python3
"""Validate a prospective gate-validity registry file.

Stdlib only, no network. Implements the registry rules in
docs/gate_validity_protocol.md: required fields, verdict recorded
and frozen before outcome measurement, overall/gate consistency,
and hash-only identifiers (no donor, gene, label, filename or path
strings anywhere in the registry).

Usage:
    gate_validity_registry.py validate REGISTRY.json
    gate_validity_registry.py hash-verdict REGISTRY.json PAIR_ID

Exit codes: 0 valid / hash printed, 10 validation errors,
2 invalid input (unreadable, malformed JSON, bad usage).
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from datetime import datetime
from pathlib import Path

GATE_NAMES = (
    "manifest_completeness",
    "cell_identity",
    "gene_vocabulary",
    "input_scale",
    "checkpoint",
    "truncation",
    "label_compatibility",
    "label_rejection",
    "donor_leakage",
    "pretraining_overlap",
    "batch_confounders",
    "stability",
    "artifact_compatibility",
)
RESULTS = {"PASS", "FAIL", "UNKNOWN"}
STRATA = {"public", "external", "synthetic"}
OPERATIONS = {
    "direct_embedding_comparison",
    "saved_probability_reuse",
    "bounded_pipeline_comparison",
}
EVIDENCE_INTEGRITY = {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"}
HASH_RE = re.compile(r"^sha256:[0-9a-f]{64}$")
PAIR_ID_RE = re.compile(r"^GV-\d{4,}$")
# Keys that would carry identity-bearing content into the registry.
FORBIDDEN_KEY_PARTS = (
    "donor",
    "patient",
    "cell_id",
    "gene",
    "label",
    "filename",
    "file_name",
    "path",
    "email",
    "name",
    "barcode",
)
# String values that look like paths, emails or free-text identity.
IDENTITY_VALUE_RE = re.compile(r"[/\\@]|\s")


def _is_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _parse_timestamp(value: object) -> datetime | None:
    if not isinstance(value, str):
        return None
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None
    if parsed.tzinfo is None:
        return None
    return parsed


def verdict_freeze_hash(pair: dict) -> str:
    """Canonical hash of everything frozen at verdict time."""
    verdict = pair.get("verdict", {})
    frozen = {
        "pair_id": pair.get("pair_id"),
        "stratum": pair.get("stratum"),
        "operation": pair.get("operation"),
        "task": pair.get("task"),
        "checkpoint_contract_id": pair.get("checkpoint_contract_id"),
        "artifact_hash": pair.get("artifact_hash"),
        "cohort_hash": pair.get("cohort_hash"),
        "evidence_completion": pair.get("evidence_completion"),
        "same_analyst": pair.get("same_analyst"),
        "recorded_at": verdict.get("recorded_at"),
        "overall": verdict.get("overall"),
        "evidence_integrity": verdict.get("evidence_integrity"),
        "gates": verdict.get("gates"),
        "report_hash": verdict.get("report_hash"),
    }
    canonical = json.dumps(frozen, sort_keys=True, separators=(",", ":"))
    return "sha256:" + hashlib.sha256(canonical.encode("utf-8")).hexdigest()


ALLOWED_KEYS = set(GATE_NAMES) | {"n_donors"}


def _scan_identity(node: object, where: str, errors: list[str]) -> None:
    if isinstance(node, dict):
        for key, value in node.items():
            lowered = str(key).lower()
            if lowered not in ALLOWED_KEYS and any(
                part in lowered for part in FORBIDDEN_KEY_PARTS
            ):
                errors.append(f"{where}: forbidden identity-bearing key {key!r}")
            _scan_identity(value, f"{where}.{key}", errors)
    elif isinstance(node, list):
        for index, value in enumerate(node):
            _scan_identity(value, f"{where}[{index}]", errors)
    elif isinstance(node, str):
        if IDENTITY_VALUE_RE.search(node):
            errors.append(
                f"{where}: string {node!r} looks like a path, email or "
                "free-text identity; registry holds hashes and enums only"
            )


def _check_hash(value: object, where: str, errors: list[str]) -> None:
    if not isinstance(value, str) or not HASH_RE.match(value):
        errors.append(f"{where}: must be 'sha256:' plus 64 lowercase hex chars")


def validate_registry(data: object) -> list[str]:
    errors: list[str] = []
    if not isinstance(data, dict):
        return ["registry root must be a JSON object"]
    if "_template_notice" in data:
        errors.append(
            "_template_notice present. This is the synthetic template. "
            "Do not submit it. Remove the notice only after every "
            "invented hash and date is replaced with a real frozen pair.")
    _scan_identity(
        {k: v for k, v in data.items() if k != "_template_notice"},
        "registry", errors)

    if data.get("schema_version") != "gate_validity_registry_v1":
        errors.append("schema_version must be 'gate_validity_registry_v1'")
    if not isinstance(data.get("protocol_id"), str) or not data["protocol_id"]:
        errors.append("protocol_id is required")
    _check_hash(data.get("protocol_hash"), "protocol_hash", errors)
    threshold = data.get("materiality_threshold")
    if not _is_number(threshold) or not 0 < float(threshold) < 1:
        errors.append("materiality_threshold must be a number in (0, 1)")
        threshold = None

    pairs = data.get("pairs")
    if not isinstance(pairs, list):
        errors.append("pairs must be a list")
        return errors

    seen_ids: set[str] = set()
    for index, pair in enumerate(pairs):
        where = f"pairs[{index}]"
        if not isinstance(pair, dict):
            errors.append(f"{where}: must be an object")
            continue
        pair_id = pair.get("pair_id")
        if not isinstance(pair_id, str) or not PAIR_ID_RE.match(pair_id):
            errors.append(f"{where}: pair_id must look like 'GV-0001'")
        elif pair_id in seen_ids:
            errors.append(f"{where}: duplicate pair_id {pair_id}")
        else:
            seen_ids.add(pair_id)
            where = f"pair {pair_id}"
        if pair.get("stratum") not in STRATA:
            errors.append(f"{where}: stratum must be one of {sorted(STRATA)}")
        if pair.get("operation") not in OPERATIONS:
            errors.append(f"{where}: unknown operation {pair.get('operation')!r}")
        if not isinstance(pair.get("task"), str) or not pair["task"]:
            errors.append(f"{where}: task is required")
        if not isinstance(pair.get("checkpoint_contract_id"), str) or not pair[
            "checkpoint_contract_id"
        ]:
            errors.append(f"{where}: checkpoint_contract_id is required")
        _check_hash(pair.get("artifact_hash"), f"{where}.artifact_hash", errors)
        _check_hash(pair.get("cohort_hash"), f"{where}.cohort_hash", errors)
        for flag in ("evidence_completion", "same_analyst"):
            if not isinstance(pair.get(flag), bool):
                errors.append(f"{where}: {flag} must be true or false")

        verdict = pair.get("verdict")
        recorded_at = None
        if not isinstance(verdict, dict):
            errors.append(f"{where}: verdict object is required")
            verdict = {}
        else:
            recorded_at = _parse_timestamp(verdict.get("recorded_at"))
            if recorded_at is None:
                errors.append(
                    f"{where}: verdict.recorded_at must be ISO 8601 with timezone"
                )
            overall = verdict.get("overall")
            if overall not in RESULTS:
                errors.append(f"{where}: verdict.overall must be PASS, FAIL or UNKNOWN")
            integrity = verdict.get("evidence_integrity")
            if integrity not in EVIDENCE_INTEGRITY:
                errors.append(f"{where}: unknown evidence_integrity {integrity!r}")
            gates = verdict.get("gates")
            if not isinstance(gates, dict):
                errors.append(f"{where}: verdict.gates object is required")
                gates = {}
            if set(gates) != set(GATE_NAMES):
                missing = sorted(set(GATE_NAMES) - set(gates))
                extra = sorted(set(gates) - set(GATE_NAMES))
                errors.append(
                    f"{where}: gates must be exactly the 13 named gates "
                    f"(missing={missing}, extra={extra})"
                )
            bad = {g: r for g, r in gates.items() if r not in RESULTS}
            if bad:
                errors.append(f"{where}: gate results must be PASS/FAIL/UNKNOWN: {bad}")
            elif overall in RESULTS and set(gates) == set(GATE_NAMES):
                results = set(gates.values())
                expected = (
                    "FAIL"
                    if "FAIL" in results
                    else "UNKNOWN"
                    if "UNKNOWN" in results
                    else "PASS"
                )
                if overall != expected:
                    errors.append(
                        f"{where}: overall {overall} inconsistent with gates "
                        f"(expected {expected}); PASS cannot conceal a "
                        "non-PASS gate"
                    )
                if overall == "PASS" and integrity != "VERIFIED":
                    errors.append(
                        f"{where}: overall PASS requires evidence_integrity VERIFIED"
                    )
            _check_hash(verdict.get("report_hash"), f"{where}.verdict.report_hash", errors)
            freeze = verdict.get("freeze_hash")
            _check_hash(freeze, f"{where}.verdict.freeze_hash", errors)
            if isinstance(freeze, str) and HASH_RE.match(freeze):
                if freeze != verdict_freeze_hash(pair):
                    errors.append(
                        f"{where}: freeze_hash does not match the frozen verdict "
                        "contents; the verdict was edited after freezing or "
                        "never frozen (recompute with hash-verdict before "
                        "outcome measurement)"
                    )

        outcome = pair.get("outcome")
        if outcome is None:
            continue
        if not isinstance(outcome, dict):
            errors.append(f"{where}: outcome must be an object or null")
            continue
        measured_at = _parse_timestamp(outcome.get("measured_at"))
        if measured_at is None:
            errors.append(f"{where}: outcome.measured_at must be ISO 8601 with timezone")
        elif recorded_at is not None and measured_at <= recorded_at:
            errors.append(
                f"{where}: outcome measured_at must be strictly after verdict "
                "recorded_at; prospective means verdict first"
            )
        if not isinstance(outcome.get("metric"), str) or not outcome["metric"]:
            errors.append(f"{where}: outcome.metric is required")
        n_donors = outcome.get("n_donors")
        if not isinstance(n_donors, int) or isinstance(n_donors, bool) or n_donors < 1:
            errors.append(f"{where}: outcome.n_donors must be a positive integer")
        numbers = {}
        for field in ("within_cohort_reference", "transfer_performance", "degradation"):
            value = outcome.get(field)
            if not _is_number(value):
                errors.append(f"{where}: outcome.{field} must be a number")
            else:
                numbers[field] = float(value)
        if len(numbers) == 3:
            expected_degradation = (
                numbers["within_cohort_reference"] - numbers["transfer_performance"]
            )
            if abs(numbers["degradation"] - expected_degradation) > 1e-9:
                errors.append(
                    f"{where}: degradation must equal within_cohort_reference "
                    "minus transfer_performance"
                )
            material = outcome.get("material_failure")
            if not isinstance(material, bool):
                errors.append(f"{where}: outcome.material_failure must be true or false")
            elif threshold is not None and material != (
                numbers["degradation"] >= float(threshold)
            ):
                errors.append(
                    f"{where}: material_failure inconsistent with degradation "
                    f"and materiality_threshold {threshold}"
                )
        if not isinstance(outcome.get("reference_near_chance"), bool):
            errors.append(f"{where}: outcome.reference_near_chance must be true or false")
        _check_hash(
            outcome.get("outcome_script_hash"),
            f"{where}.outcome.outcome_script_hash",
            errors,
        )
    return errors


def _load(path: str) -> object:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def main(argv: list[str]) -> int:
    if len(argv) == 3 and argv[1] == "validate":
        try:
            data = _load(argv[2])
        except (OSError, json.JSONDecodeError) as exc:
            print(f"invalid input: {exc}", file=sys.stderr)
            return 2
        errors = validate_registry(data)
        if errors:
            for error in errors:
                print(f"ERROR: {error}")
            print(f"{len(errors)} validation error(s)")
            return 10
        pairs = data.get("pairs", []) if isinstance(data, dict) else []
        measured = sum(1 for p in pairs if isinstance(p, dict) and p.get("outcome"))
        print(
            f"valid registry: {len(pairs)} pair(s), {measured} with outcome, "
            f"{len(pairs) - measured} awaiting outcome"
        )
        return 0
    if len(argv) == 4 and argv[1] == "hash-verdict":
        try:
            data = _load(argv[2])
        except (OSError, json.JSONDecodeError) as exc:
            print(f"invalid input: {exc}", file=sys.stderr)
            return 2
        pairs = data.get("pairs", []) if isinstance(data, dict) else []
        for pair in pairs:
            if isinstance(pair, dict) and pair.get("pair_id") == argv[3]:
                print(verdict_freeze_hash(pair))
                return 0
        print(f"invalid input: no pair with id {argv[3]}", file=sys.stderr)
        return 2
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
