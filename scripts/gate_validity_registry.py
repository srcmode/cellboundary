#!/usr/bin/env python3
"""Validate a prospective gate-validity registry file.

Stdlib only, no network. Implements the registry rules in
docs/gate_validity_protocol.md. The materiality threshold, outcome
metric, reference method, label set rule, fold count, and evidence
policy are fixed by the protocol and fixed here, so a registry
cannot move them after outcomes are seen. Unknown fields are
rejected at every level. Every pair needs external freeze proof
recorded before its outcome. A registry whose protocol is only
prepared, not registered, may not contain measured outcomes.

Usage:
    gate_validity_registry.py validate REGISTRY.json
    gate_validity_registry.py validate REGISTRY.json --protocol PROTOCOL.md
    gate_validity_registry.py hash-verdict REGISTRY.json PAIR_ID

Exit codes: 0 valid / hash printed, 10 validation errors,
2 invalid input (unreadable, malformed JSON, bad usage).
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from datetime import datetime, timedelta, timezone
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
# Families split by predicted harm. Opposite-signed families are
# never pooled in one contrast. See protocol Section 1.
GATE_FAMILIES = {
    "degradation": (
        "gene_vocabulary",
        "input_scale",
        "truncation",
        "batch_confounders",
        "stability",
        "artifact_compatibility",
        "label_rejection",
    ),
    "optimism": (
        "donor_leakage",
        "pretraining_overlap",
    ),
    "documentation": (
        "manifest_completeness",
        "cell_identity",
        "checkpoint",
        "label_compatibility",
    ),
}
RESULTS = {"PASS", "FAIL", "UNKNOWN"}
STRATA = {"public", "external", "synthetic"}
OPERATIONS = {
    "same_cells",
    "checkpoint_to_cohort",
    "cohort_to_cohort",
    "direct_embedding_comparison",
    "saved_probability_reuse",
    "bounded_pipeline_comparison",
}
EVIDENCE_INTEGRITY = {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"}
CHECKPOINT_COMPATIBILITY = {"COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"}
CHECKPOINT_FAMILIES = {"scgpt", "geneformer", "other_frozen_artifact"}
TISSUES = {"pbmc", "non_pbmc", "mixed_or_other"}
REGISTRATION_TYPES = {
    "osf",
    "github",
    "institutional_repository",
    "other_timestamped_store",
}
PROOF_TYPES = {"git_commit", "timestamped_store"}
EXCLUSION_REASONS = {
    "licence_withdrawn",
    "donor_identifiers_absent",
    "outcome_not_measurable",
    "privacy_problem",
    "other_prespecified",
}
EXCLUSION_STAGES = {"before_verdict", "after_verdict_before_outcome"}

SCHEMA_VERSION = "gate_validity_registry_v2"
PROTOCOL_ID = "gate-validity-prospective-v2"
MATERIALITY_THRESHOLD = 0.05
EVIDENCE_POLICY = "complete_all_pairs"
TASK = "cell_type_annotation"
METRIC = "donor_mean_macro_f1"
REFERENCE_METHOD = "logistic_regression_cohort_features"
LABEL_SET_RULE = "union_true_and_both_predictions_per_donor"
N_FOLDS = 5
MIN_DONORS = 10
MIN_CELLS_PER_DONOR = 50
MIN_CLASSES = 2
MAX_PAIRS_PER_HASH = 3

HASH_RE = re.compile(r"^sha256:[0-9a-f]{64}$")
GIT_HASH_RE = re.compile(r"^([0-9a-f]{40}|[0-9a-f]{64})$")
PAIR_ID_RE = re.compile(r"^GV-\d{4,}$")
AMENDMENT_ID_RE = re.compile(r"^AMD-\d{4,}$")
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
IDENTITY_VALUE_RE = re.compile(r"[/\\@]|\s")

ROOT_FIELDS = {
    "_template_notice",
    "schema_version",
    "protocol_id",
    "protocol_hash",
    "materiality_threshold",
    "evidence_policy",
    "registration",
    "frame",
    "amendments",
    "pairs",
}
REGISTRATION_FIELDS = {
    "status",
    "registration_type",
    "registered_at",
    "registration_proof_hash",
}
FRAME_FIELDS = {"frame_hash", "frame_size", "frozen_at"}
AMENDMENT_FIELDS = {
    "amendment_id",
    "recorded_at",
    "summary_hash",
    "outcomes_seen_before",
}
PAIR_FIELDS = {
    "pair_id",
    "stratum",
    "operation",
    "task",
    "checkpoint_contract_id",
    "checkpoint_family",
    "tissue",
    "artifact_hash",
    "cohort_hash",
    "hash_order_rank",
    "evidence_completion",
    "as_found_overall",
    "same_analyst",
    "exclusion",
    "verdict",
    "outcome",
}
EXCLUSION_FIELDS = {"reason", "excluded_at", "stage"}
VERDICT_FIELDS = {
    "recorded_at",
    "overall",
    "evidence_integrity",
    "checkpoint_compatibility",
    "gates",
    "family_verdicts",
    "report_hash",
    "freeze_hash",
    "freeze_proof",
}
FREEZE_PROOF_FIELDS = {"proof_type", "proof_hash", "proof_at"}
OUTCOME_FIELDS = {
    "measured_at",
    "metric",
    "reference_method",
    "label_set_rule",
    "paired_heldout_donors",
    "n_folds",
    "n_donors",
    "min_cells_per_donor",
    "n_classes",
    "within_cohort_reference",
    "transfer_performance",
    "degradation",
    "degradation_ci_low",
    "degradation_ci_high",
    "material_failure",
    "material_optimism",
    "majority_baseline_macro_f1",
    "reference_near_chance",
    "reproducibility_failure",
    "outcome_script_hash",
    "analysis_populations",
}
POPULATION_FIELDS = {"degradation", "optimism", "documentation"}
ALL_FIELDS = (
    ROOT_FIELDS
    | REGISTRATION_FIELDS
    | FRAME_FIELDS
    | AMENDMENT_FIELDS
    | PAIR_FIELDS
    | EXCLUSION_FIELDS
    | VERDICT_FIELDS
    | FREEZE_PROOF_FIELDS
    | OUTCOME_FIELDS
    | POPULATION_FIELDS
    | set(GATE_NAMES)
)


def _is_number(value: object) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _is_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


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


def family_verdicts(gates: dict) -> dict:
    """Derive the three family verdicts from the 13 gate results."""
    derived = {}
    for family, members in GATE_FAMILIES.items():
        results = {gates.get(member) for member in members}
        if "FAIL" in results:
            derived[family] = "FAIL"
        elif "UNKNOWN" in results or None in results:
            derived[family] = "UNKNOWN"
        else:
            derived[family] = "PASS"
    return derived


def expected_overall(gates: dict, checkpoint_compatibility: object,
                     evidence_integrity: object) -> str:
    results = set(gates.values())
    if "FAIL" in results or checkpoint_compatibility == "INCOMPATIBLE":
        return "FAIL"
    if (
        "UNKNOWN" in results
        or checkpoint_compatibility != "COMPATIBLE"
        or evidence_integrity != "VERIFIED"
    ):
        return "UNKNOWN"
    return "PASS"


def expected_populations(pair: dict, outcome: dict) -> dict:
    """Recompute analysis population membership from frozen fields."""
    verdict = pair.get("verdict") or {}
    gates = verdict.get("gates") or {}
    families = family_verdicts(gates)
    base = (
        pair.get("stratum") != "synthetic"
        and pair.get("exclusion") is None
        and outcome.get("reference_near_chance") is False
        and gates.get("label_compatibility") != "FAIL"
        and gates.get("cell_identity") != "FAIL"
    )
    return {
        "degradation": bool(
            base
            and families["degradation"] in ("PASS", "FAIL")
            and families["optimism"] != "FAIL"
        ),
        "optimism": bool(
            base
            and families["optimism"] in ("PASS", "FAIL")
            and families["degradation"] != "FAIL"
        ),
        "documentation": bool(
            pair.get("stratum") != "synthetic"
            and pair.get("exclusion") is None
            and families["documentation"] in ("PASS", "FAIL")
        ),
    }


def verdict_freeze_hash(pair: dict, protocol_hash: object = None,
                        frame_hash: object = None) -> str:
    """Canonical hash of everything frozen at verdict time."""
    verdict = pair.get("verdict", {})
    frozen = {
        "protocol_hash": protocol_hash,
        "frame_hash": frame_hash,
        "pair_id": pair.get("pair_id"),
        "stratum": pair.get("stratum"),
        "operation": pair.get("operation"),
        "task": pair.get("task"),
        "checkpoint_contract_id": pair.get("checkpoint_contract_id"),
        "checkpoint_family": pair.get("checkpoint_family"),
        "tissue": pair.get("tissue"),
        "artifact_hash": pair.get("artifact_hash"),
        "cohort_hash": pair.get("cohort_hash"),
        "hash_order_rank": pair.get("hash_order_rank"),
        "evidence_completion": pair.get("evidence_completion"),
        "as_found_overall": pair.get("as_found_overall"),
        "same_analyst": pair.get("same_analyst"),
        "recorded_at": verdict.get("recorded_at"),
        "overall": verdict.get("overall"),
        "evidence_integrity": verdict.get("evidence_integrity"),
        "checkpoint_compatibility": verdict.get("checkpoint_compatibility"),
        "gates": verdict.get("gates"),
        "family_verdicts": verdict.get("family_verdicts"),
        "report_hash": verdict.get("report_hash"),
    }
    canonical = json.dumps(frozen, sort_keys=True, separators=(",", ":"))
    return "sha256:" + hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def _scan_identity(node: object, where: str, errors: list[str]) -> None:
    if isinstance(node, dict):
        for key, value in node.items():
            lowered = str(key).lower()
            if lowered not in ALL_FIELDS and any(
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


def _check_unknown(obj: dict, allowed: set, where: str,
                   errors: list[str]) -> None:
    for key in sorted(set(obj) - allowed):
        errors.append(
            f"{where}: unknown field {key!r}; the registry schema is "
            "exact and invented fields are rejected"
        )
    for key in sorted(allowed - set(obj)):
        if key == "_template_notice":
            continue
        errors.append(f"{where}: missing required field {key!r}")


def _check_hash(value: object, where: str, errors: list[str]) -> None:
    if not isinstance(value, str) or not HASH_RE.match(value):
        errors.append(f"{where}: must be 'sha256:' plus 64 lowercase hex chars")
        return
    digest = value.split(":", 1)[1]
    if len(set(digest)) == 1:
        errors.append(
            f"{where}: hash is a repeated-character placeholder, not a "
            "real hash of frozen content"
        )


def _check_timestamp(value: object, where: str,
                     errors: list[str]) -> datetime | None:
    parsed = _parse_timestamp(value)
    if parsed is None:
        errors.append(f"{where}: must be ISO 8601 with timezone")
        return None
    if parsed > datetime.now(timezone.utc) + timedelta(days=1):
        errors.append(
            f"{where}: timestamp is in the future; prospective records "
            "cannot be dated ahead of the present"
        )
    return parsed


def validate_registry(data: object,
                      protocol_bytes: bytes | None = None) -> list[str]:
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
    _check_unknown(data, ROOT_FIELDS, "registry", errors)

    if data.get("schema_version") != SCHEMA_VERSION:
        errors.append(f"schema_version must be {SCHEMA_VERSION!r}")
    if data.get("protocol_id") != PROTOCOL_ID:
        errors.append(f"protocol_id must be {PROTOCOL_ID!r}")
    _check_hash(data.get("protocol_hash"), "protocol_hash", errors)
    if protocol_bytes is not None:
        actual = "sha256:" + hashlib.sha256(protocol_bytes).hexdigest()
        if data.get("protocol_hash") != actual:
            errors.append(
                "protocol_hash does not match the protocol document; "
                "the registry is not tied to the registered protocol"
            )
    threshold = data.get("materiality_threshold")
    if not _is_number(threshold) or float(threshold) != MATERIALITY_THRESHOLD:
        errors.append(
            f"materiality_threshold is fixed at {MATERIALITY_THRESHOLD} "
            "by the protocol and cannot be changed in registry data"
        )
    if data.get("evidence_policy") != EVIDENCE_POLICY:
        errors.append(
            f"evidence_policy must be {EVIDENCE_POLICY!r}; evidence is "
            "completed for all pairs or the design is not this protocol"
        )

    registration = data.get("registration")
    registered_at = None
    registration_status = None
    if not isinstance(registration, dict):
        errors.append("registration object is required")
        registration = {}
    else:
        _check_unknown(registration, REGISTRATION_FIELDS, "registration", errors)
        registration_status = registration.get("status")
        if registration_status == "prepared_not_registered":
            for field in ("registration_type", "registered_at",
                          "registration_proof_hash"):
                if registration.get(field) is not None:
                    errors.append(
                        f"registration.{field} must be null while the "
                        "protocol is prepared_not_registered"
                    )
        elif registration_status == "registered":
            if registration.get("registration_type") not in REGISTRATION_TYPES:
                errors.append(
                    "registration.registration_type must be one of "
                    f"{sorted(REGISTRATION_TYPES)}"
                )
            registered_at = _check_timestamp(
                registration.get("registered_at"),
                "registration.registered_at", errors)
            _check_hash(registration.get("registration_proof_hash"),
                        "registration.registration_proof_hash", errors)
        else:
            errors.append(
                "registration.status must be 'prepared_not_registered' "
                "or 'registered'"
            )

    frame = data.get("frame")
    frame_hash = None
    frame_size = None
    frame_frozen_at = None
    if not isinstance(frame, dict):
        errors.append("frame object is required")
        frame = {}
    else:
        _check_unknown(frame, FRAME_FIELDS, "frame", errors)
        frame_hash = frame.get("frame_hash")
        _check_hash(frame_hash, "frame.frame_hash", errors)
        frame_size = frame.get("frame_size")
        if not _is_int(frame_size) or frame_size < 1:
            errors.append("frame.frame_size must be a positive integer")
            frame_size = None
        frame_frozen_at = _check_timestamp(
            frame.get("frozen_at"), "frame.frozen_at", errors)

    amendments = data.get("amendments")
    if not isinstance(amendments, list):
        errors.append("amendments must be a list")
        amendments = []
    seen_amendments: set[str] = set()
    for index, amendment in enumerate(amendments):
        where = f"amendments[{index}]"
        if not isinstance(amendment, dict):
            errors.append(f"{where}: must be an object")
            continue
        _check_unknown(amendment, AMENDMENT_FIELDS, where, errors)
        amendment_id = amendment.get("amendment_id")
        if not isinstance(amendment_id, str) or not AMENDMENT_ID_RE.match(
            amendment_id
        ):
            errors.append(f"{where}: amendment_id must look like 'AMD-0001'")
        elif amendment_id in seen_amendments:
            errors.append(f"{where}: duplicate amendment_id {amendment_id}")
        else:
            seen_amendments.add(amendment_id)
        _check_timestamp(amendment.get("recorded_at"),
                         f"{where}.recorded_at", errors)
        _check_hash(amendment.get("summary_hash"),
                    f"{where}.summary_hash", errors)
        if not isinstance(amendment.get("outcomes_seen_before"), bool):
            errors.append(f"{where}: outcomes_seen_before must be true or false")

    pairs = data.get("pairs")
    if not isinstance(pairs, list):
        errors.append("pairs must be a list")
        return errors
    if not pairs:
        errors.append("pairs must not be empty")
    if frame_size is not None and len(pairs) > frame_size:
        errors.append("pairs count exceeds frame.frame_size")

    seen_ids: set[str] = set()
    seen_ranks: set[int] = set()
    cohort_counts: dict[str, int] = {}
    artifact_counts: dict[str, int] = {}
    for index, pair in enumerate(pairs):
        where = f"pairs[{index}]"
        if not isinstance(pair, dict):
            errors.append(f"{where}: must be an object")
            continue
        _check_unknown(pair, PAIR_FIELDS, where, errors)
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
        if pair.get("task") != TASK:
            errors.append(f"{where}: task is fixed to {TASK!r}")
        contract = pair.get("checkpoint_contract_id")
        if not isinstance(contract, str) or not contract:
            errors.append(f"{where}: checkpoint_contract_id is required")
            contract = ""
        family = pair.get("checkpoint_family")
        if family not in CHECKPOINT_FAMILIES:
            errors.append(
                f"{where}: checkpoint_family must be one of "
                f"{sorted(CHECKPOINT_FAMILIES)}"
            )
        else:
            expected_family = (
                "scgpt" if contract.startswith("scgpt-")
                else "geneformer" if contract.startswith("geneformer-")
                else "other_frozen_artifact"
            )
            if family != expected_family:
                errors.append(
                    f"{where}: checkpoint_family {family!r} inconsistent "
                    f"with checkpoint_contract_id {contract!r}"
                )
        if pair.get("tissue") not in TISSUES:
            errors.append(f"{where}: tissue must be one of {sorted(TISSUES)}")
        _check_hash(pair.get("artifact_hash"), f"{where}.artifact_hash", errors)
        _check_hash(pair.get("cohort_hash"), f"{where}.cohort_hash", errors)
        for field, counts in (("cohort_hash", cohort_counts),
                              ("artifact_hash", artifact_counts)):
            value = pair.get(field)
            if isinstance(value, str):
                counts[value] = counts.get(value, 0) + 1
        rank = pair.get("hash_order_rank")
        if not _is_int(rank) or rank < 1:
            errors.append(f"{where}: hash_order_rank must be a positive integer")
        else:
            if frame_size is not None and rank > frame_size:
                errors.append(
                    f"{where}: hash_order_rank exceeds frame.frame_size"
                )
            if rank in seen_ranks:
                errors.append(f"{where}: duplicate hash_order_rank {rank}")
            seen_ranks.add(rank)
        if pair.get("evidence_completion") is not True:
            errors.append(
                f"{where}: evidence_completion must be true for every "
                "pair; completing evidence for some pairs and not "
                "others confounds verdict with documentation effort"
            )
        if pair.get("as_found_overall") not in RESULTS:
            errors.append(
                f"{where}: as_found_overall must be PASS, FAIL or UNKNOWN"
            )
        if not isinstance(pair.get("same_analyst"), bool):
            errors.append(f"{where}: same_analyst must be true or false")

        verdict = pair.get("verdict")
        recorded_at = None
        gates: dict = {}
        if not isinstance(verdict, dict):
            errors.append(f"{where}: verdict object is required")
            verdict = {}
        else:
            _check_unknown(verdict, VERDICT_FIELDS, f"{where}.verdict", errors)
            recorded_at = _check_timestamp(
                verdict.get("recorded_at"),
                f"{where}.verdict.recorded_at", errors)
            if recorded_at is not None:
                if frame_frozen_at is not None and recorded_at < frame_frozen_at:
                    errors.append(
                        f"{where}: verdict recorded before the frame was frozen"
                    )
                if registered_at is not None and recorded_at < registered_at:
                    errors.append(
                        f"{where}: verdict recorded before registration; "
                        "sampling starts after registration"
                    )
            overall = verdict.get("overall")
            if overall not in RESULTS:
                errors.append(f"{where}: verdict.overall must be PASS, FAIL or UNKNOWN")
            integrity = verdict.get("evidence_integrity")
            if integrity not in EVIDENCE_INTEGRITY:
                errors.append(f"{where}: unknown evidence_integrity {integrity!r}")
            compatibility = verdict.get("checkpoint_compatibility")
            if compatibility not in CHECKPOINT_COMPATIBILITY:
                errors.append(
                    f"{where}: checkpoint_compatibility must be one of "
                    f"{sorted(CHECKPOINT_COMPATIBILITY)}"
                )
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
            elif set(gates) == set(GATE_NAMES):
                if overall in RESULTS:
                    expected = expected_overall(gates, compatibility, integrity)
                    if overall != expected:
                        errors.append(
                            f"{where}: overall {overall} inconsistent with "
                            f"gates, checkpoint compatibility and evidence "
                            f"integrity (expected {expected}); PASS requires "
                            "every gate PASS, checkpoint COMPATIBLE and "
                            "evidence integrity VERIFIED"
                        )
                recorded_families = verdict.get("family_verdicts")
                if not isinstance(recorded_families, dict):
                    errors.append(f"{where}: verdict.family_verdicts object is required")
                else:
                    _check_unknown(recorded_families, POPULATION_FIELDS,
                                   f"{where}.verdict.family_verdicts", errors)
                    if recorded_families != family_verdicts(gates):
                        errors.append(
                            f"{where}: family_verdicts do not match the "
                            "gates; degradation, optimism and documentation "
                            "families are derived, not asserted"
                        )
            _check_hash(verdict.get("report_hash"), f"{where}.verdict.report_hash", errors)
            freeze = verdict.get("freeze_hash")
            _check_hash(freeze, f"{where}.verdict.freeze_hash", errors)
            if isinstance(freeze, str) and HASH_RE.match(freeze):
                if freeze != verdict_freeze_hash(
                    pair, data.get("protocol_hash"), frame_hash
                ):
                    errors.append(
                        f"{where}: freeze_hash does not match the frozen "
                        "verdict contents; the verdict was edited after "
                        "freezing or never frozen (recompute with "
                        "hash-verdict before outcome measurement)"
                    )

        proof_at = None
        proof = verdict.get("freeze_proof") if isinstance(verdict, dict) else None
        if not isinstance(proof, dict):
            errors.append(
                f"{where}: verdict.freeze_proof object is required; "
                "self-asserted timestamps do not prove a verdict was "
                "frozen before its outcome"
            )
        else:
            _check_unknown(proof, FREEZE_PROOF_FIELDS,
                           f"{where}.verdict.freeze_proof", errors)
            proof_type = proof.get("proof_type")
            if proof_type not in PROOF_TYPES:
                errors.append(
                    f"{where}: freeze_proof.proof_type must be one of "
                    f"{sorted(PROOF_TYPES)}"
                )
            proof_hash = proof.get("proof_hash")
            if proof_type == "git_commit":
                if not isinstance(proof_hash, str) or not GIT_HASH_RE.match(
                    proof_hash
                ) or len(set(proof_hash)) == 1:
                    errors.append(
                        f"{where}: git freeze proof_hash must be a full "
                        "40 or 64 character lowercase hex commit hash"
                    )
            elif proof_type == "timestamped_store":
                _check_hash(proof_hash, f"{where}.verdict.freeze_proof.proof_hash",
                            errors)
            proof_at = _check_timestamp(
                proof.get("proof_at"), f"{where}.verdict.freeze_proof.proof_at",
                errors)
            if proof_at is not None and recorded_at is not None \
                    and proof_at < recorded_at:
                errors.append(
                    f"{where}: freeze proof predates the verdict it proves"
                )

        exclusion = pair.get("exclusion")
        if exclusion is not None:
            if not isinstance(exclusion, dict):
                errors.append(f"{where}: exclusion must be an object or null")
            else:
                _check_unknown(exclusion, EXCLUSION_FIELDS,
                               f"{where}.exclusion", errors)
                if exclusion.get("reason") not in EXCLUSION_REASONS:
                    errors.append(
                        f"{where}: exclusion.reason must be one of "
                        f"{sorted(EXCLUSION_REASONS)}"
                    )
                if exclusion.get("stage") not in EXCLUSION_STAGES:
                    errors.append(
                        f"{where}: exclusion.stage must be one of "
                        f"{sorted(EXCLUSION_STAGES)}"
                    )
                excluded_at = _check_timestamp(
                    exclusion.get("excluded_at"),
                    f"{where}.exclusion.excluded_at", errors)
                if (
                    exclusion.get("stage") == "after_verdict_before_outcome"
                    and excluded_at is not None
                    and recorded_at is not None
                    and excluded_at <= recorded_at
                ):
                    errors.append(
                        f"{where}: exclusion after the verdict must be "
                        "timestamped after verdict recorded_at"
                    )
            if pair.get("outcome") is not None:
                errors.append(f"{where}: an excluded pair must have no outcome")

        outcome = pair.get("outcome")
        if outcome is None:
            continue
        if registration_status != "registered":
            errors.append(
                f"{where}: outcome recorded while the protocol is not "
                "registered; a prepared protocol supports no "
                "prospective outcome claim"
            )
        if not isinstance(outcome, dict):
            errors.append(f"{where}: outcome must be an object or null")
            continue
        _check_unknown(outcome, OUTCOME_FIELDS, f"{where}.outcome", errors)
        measured_at = _check_timestamp(
            outcome.get("measured_at"), f"{where}.outcome.measured_at", errors)
        if measured_at is not None and recorded_at is not None \
                and measured_at <= recorded_at:
            errors.append(
                f"{where}: outcome measured_at must be strictly after "
                "verdict recorded_at; prospective means verdict first"
            )
        if measured_at is not None and proof_at is not None \
                and measured_at <= proof_at:
            errors.append(
                f"{where}: outcome measured_at must be strictly after "
                "the external freeze proof; the freeze must be "
                "provably in place before measurement"
            )
        if outcome.get("metric") != METRIC:
            errors.append(f"{where}: outcome.metric is fixed to {METRIC!r}")
        if outcome.get("reference_method") != REFERENCE_METHOD:
            errors.append(
                f"{where}: outcome.reference_method is fixed to "
                f"{REFERENCE_METHOD!r}; one reference estimand only"
            )
        if outcome.get("label_set_rule") != LABEL_SET_RULE:
            errors.append(
                f"{where}: outcome.label_set_rule is fixed to "
                f"{LABEL_SET_RULE!r}"
            )
        if outcome.get("paired_heldout_donors") is not True:
            errors.append(
                f"{where}: outcome.paired_heldout_donors must be true; "
                "transfer and reference use identical held-out donors"
            )
        if outcome.get("n_folds") != N_FOLDS or not _is_int(outcome.get("n_folds")):
            errors.append(f"{where}: outcome.n_folds is fixed to {N_FOLDS}")
        n_donors = outcome.get("n_donors")
        if not _is_int(n_donors) or n_donors < MIN_DONORS:
            errors.append(
                f"{where}: outcome.n_donors must be an integer of at "
                f"least {MIN_DONORS}"
            )
        min_cells = outcome.get("min_cells_per_donor")
        if not _is_int(min_cells) or min_cells < MIN_CELLS_PER_DONOR:
            errors.append(
                f"{where}: outcome.min_cells_per_donor must be an "
                f"integer of at least {MIN_CELLS_PER_DONOR}"
            )
        n_classes = outcome.get("n_classes")
        if not _is_int(n_classes) or n_classes < MIN_CLASSES:
            errors.append(
                f"{where}: outcome.n_classes must be an integer of at "
                f"least {MIN_CLASSES}"
            )
        numbers = {}
        for field in ("within_cohort_reference", "transfer_performance",
                      "majority_baseline_macro_f1"):
            value = outcome.get(field)
            if not _is_number(value) or not 0.0 <= float(value) <= 1.0:
                errors.append(f"{where}: outcome.{field} must be a number in [0, 1]")
            else:
                numbers[field] = float(value)
        for field in ("degradation", "degradation_ci_low", "degradation_ci_high"):
            value = outcome.get(field)
            if not _is_number(value) or not -1.0 <= float(value) <= 1.0:
                errors.append(f"{where}: outcome.{field} must be a number in [-1, 1]")
            else:
                numbers[field] = float(value)
        if "degradation_ci_low" in numbers and "degradation_ci_high" in numbers:
            if numbers["degradation_ci_low"] > numbers["degradation_ci_high"]:
                errors.append(
                    f"{where}: degradation_ci_low must not exceed "
                    "degradation_ci_high"
                )
        if all(k in numbers for k in
               ("within_cohort_reference", "transfer_performance", "degradation")):
            expected_degradation = (
                numbers["within_cohort_reference"] - numbers["transfer_performance"]
            )
            if abs(numbers["degradation"] - expected_degradation) > 1e-9:
                errors.append(
                    f"{where}: degradation must equal within_cohort_reference "
                    "minus transfer_performance"
                )
            for field, expected_flag in (
                ("material_failure",
                 numbers["degradation"] >= MATERIALITY_THRESHOLD),
                ("material_optimism",
                 numbers["degradation"] <= -MATERIALITY_THRESHOLD),
            ):
                flag = outcome.get(field)
                if not isinstance(flag, bool):
                    errors.append(f"{where}: outcome.{field} must be true or false")
                elif flag != expected_flag:
                    errors.append(
                        f"{where}: {field} inconsistent with degradation "
                        f"and the fixed {MATERIALITY_THRESHOLD} threshold"
                    )
        if "within_cohort_reference" in numbers \
                and "majority_baseline_macro_f1" in numbers:
            expected_near = (
                numbers["within_cohort_reference"]
                <= numbers["majority_baseline_macro_f1"] + MATERIALITY_THRESHOLD
                + 1e-9
            )
            near = outcome.get("reference_near_chance")
            if not isinstance(near, bool):
                errors.append(
                    f"{where}: outcome.reference_near_chance must be true or false"
                )
            elif near != expected_near:
                errors.append(
                    f"{where}: reference_near_chance inconsistent with "
                    "the reference and majority baseline values"
                )
        if not isinstance(outcome.get("reproducibility_failure"), bool):
            errors.append(
                f"{where}: outcome.reproducibility_failure must be true or false"
            )
        _check_hash(
            outcome.get("outcome_script_hash"),
            f"{where}.outcome.outcome_script_hash",
            errors,
        )
        populations = outcome.get("analysis_populations")
        if not isinstance(populations, dict):
            errors.append(f"{where}: outcome.analysis_populations object is required")
        else:
            _check_unknown(populations, POPULATION_FIELDS,
                           f"{where}.outcome.analysis_populations", errors)
            if populations != expected_populations(pair, outcome):
                errors.append(
                    f"{where}: analysis_populations do not match the "
                    "frozen family verdicts and exclusion rules; "
                    "population membership is derived, not asserted"
                )
    for field, counts in (("cohort_hash", cohort_counts),
                          ("artifact_hash", artifact_counts)):
        for value, count in counts.items():
            if count > MAX_PAIRS_PER_HASH:
                errors.append(
                    f"{field} {value} appears in {count} pairs; the "
                    f"protocol caps reuse at {MAX_PAIRS_PER_HASH} pairs"
                )
    return errors


def _load(path: str) -> object:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def main(argv: list[str]) -> int:
    if len(argv) in (3, 5) and argv[1] == "validate":
        protocol_bytes = None
        if len(argv) == 5:
            if argv[3] != "--protocol":
                print(__doc__, file=sys.stderr)
                return 2
            try:
                protocol_bytes = Path(argv[4]).read_bytes()
            except OSError as exc:
                print(f"invalid input: {exc}", file=sys.stderr)
                return 2
        try:
            data = _load(argv[2])
        except (OSError, json.JSONDecodeError) as exc:
            print(f"invalid input: {exc}", file=sys.stderr)
            return 2
        errors = validate_registry(data, protocol_bytes)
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
        frame = data.get("frame", {}) if isinstance(data, dict) else {}
        for pair in pairs:
            if isinstance(pair, dict) and pair.get("pair_id") == argv[3]:
                print(verdict_freeze_hash(
                    pair,
                    data.get("protocol_hash") if isinstance(data, dict) else None,
                    frame.get("frame_hash") if isinstance(frame, dict) else None,
                ))
                return 0
        print(f"invalid input: no pair with id {argv[3]}", file=sys.stderr)
        return 2
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
