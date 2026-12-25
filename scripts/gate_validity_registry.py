#!/usr/bin/env python3
"""Validate a prospective gate-validity registry file.

Stdlib only, no network. Implements the registry rules in
docs/gate_validity_protocol.md. The materiality threshold, outcome
metric, reference method, label set rule, fold count, and evidence
policy are fixed by the protocol and fixed here, so a registry
cannot move them after outcomes are seen. Severity is recomputed
from recorded manifest quantities, verdict flips under evidence
completion are logged by direction rather than forbidden, the
clean contrast is the undiluted overlap-minus-clean difference,
and the unmeasurable FAIL report is recomputed from the Stage 1
pairs. Stage 2 external pairs live in their own section, outside
the frame, quotas and primary analysis set, capped at 20.
Unknown fields are rejected at every level. Every pair needs
public freeze proof with a locator, recorded before its outcome.
A registry whose protocol is only prepared, not registered, may
not contain measured outcomes.

Usage:
    gate_validity_registry.py validate REGISTRY.json \
        --protocol PROTOCOL.md \
        --outcome-script scripts/gate_validity_outcome.py \
        --frame FRAME.json [--git-repo REPO]
    gate_validity_registry.py hash-verdict REGISTRY.json PAIR_ID
    gate_validity_registry.py hash-outcome REGISTRY.json PAIR_ID
    gate_validity_registry.py hash-exclusion REGISTRY.json PAIR_ID
    gate_validity_registry.py hash-frame FRAME.json

Validation without the protocol, outcome script and frame files is
refused. A registry that only agrees with itself proves nothing
about which protocol, outcome route or sampling frame it came
from. Proof hashes are still format checked unless --git-repo is
given, in which case git freeze proofs must name a real commit in
that repository that contains the pair freeze hash and is
reachable from a remote-tracking ref. Registration identifier,
URL and deposit bundle contents are pattern and contents checked.
The venue record itself is checked by a reader at the recorded
address, and the protocol says so plainly. No validator run can
turn an invented registry into a registered one.

Exit codes: 0 valid / hash printed, 10 validation errors,
2 invalid input (unreadable, malformed JSON, bad usage).
"""

from __future__ import annotations

import hashlib
import json
import random
import re
import subprocess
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
    "direct_embedding_comparison",
    "saved_probability_reuse",
    "bounded_pipeline_comparison",
}
# The only checkpoint contracts in the protocol. A new contract
# enters by amendment, never by typing a new identifier into a
# registry pair.
CHECKPOINT_CONTRACTS = {
    "scgpt-blood": "scgpt",
    "scgpt-human": "scgpt",
    "geneformer-v1-10m": "geneformer",
    "geneformer-v2-104m": "geneformer",
}
EVIDENCE_INTEGRITY = {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"}
CHECKPOINT_COMPATIBILITY = {"COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"}
CHECKPOINT_FAMILIES = {"scgpt", "geneformer"}
TISSUES = {"pbmc", "non_pbmc", "mixed_or_other"}
# Registration happens at a venue that issues a public identifier
# and timestamp for the deposited bundle. A git remote or an unnamed
# timestamped store is freeze proof, not registration.
REGISTRATION_TYPES = {
    "osf_registries",
    "institutional_repository",
}
# The deposited bundle is fixed. The frame file itself holds
# artifact and cohort identifiers, so it is not deposited. Its
# hash, size and quotas are deposited, which commits the frame
# without publishing identifiers.
DEPOSITED_ARTIFACTS = [
    "protocol",
    "frame_hash_size_and_quotas",
    "sampling_plan",
    "outcome_script",
]
PROOF_TYPES = {"git_commit", "timestamped_store"}
EXCLUSION_REASONS = {
    "licence_withdrawn",
    "donor_identifiers_absent",
    "outcome_not_measurable",
    "privacy_problem",
    "other_prespecified",
}
EXCLUSION_STAGES = {"before_verdict", "after_verdict_before_outcome"}

SCHEMA_VERSION = "gate_validity_registry_v5"
PROTOCOL_ID = "gate-validity-prospective-v5"
MATERIALITY_THRESHOLD = 0.05
EVIDENCE_POLICY = "complete_all_pairs"
TASK = "cell_type_annotation"
METRIC = "donor_mean_macro_f1"
REFERENCE_METHOD = "logistic_regression_cohort_features"
LABEL_SET_RULE = "union_true_and_both_predictions_per_donor"
N_FOLDS = 5
MIN_DONORS = 20
MAX_DONORS = 500
MAX_MIN_CELLS_PER_DONOR = 100000
MAX_CLASSES = 100
NEAR_CHANCE_MARGIN = 0.10
REFERENCE_CEILING = 0.95
TARGET_PER_GROUP = 23
CONTRACT_CAP_PER_GROUP = 6
FEASIBILITY_CHECK_AFTER = 12
BOOTSTRAP_RESAMPLES = 10000
BOOTSTRAP_SEED = 20261225
OUTCOME_SCRIPT_VERSION = "gate_validity_outcome_v3"
MIN_CELLS_PER_DONOR = 50
MIN_CLASSES = 2
MAX_PAIRS_PER_HASH = 2
MIN_CLEAN_DONORS = 10
MIN_OVERLAP_DONORS = 5
MIN_OVERLAP_FRACTION = 0.20
UNMEASURABLE_FAIL_RATE_BOUND = 0.25
EXTERNAL_PAIR_CAP = 20
# Replacement sampling is not open ended. The cap is fixed in the
# registered sampling plan and cannot exceed this ceiling, so a
# frame cannot be burned pair by pair while waiting for a rare
# verdict. Needing more than the ceiling is a feasibility finding.
MAX_SAMPLED_PAIRS_CEILING = 200
# Filling 23 per group under a cap of 6 per contract per group
# needs every one of the four contracts to contribute to both
# groups, so a frame with fewer than 12 entries for a contract
# cannot fill the design even in principle.
MIN_FRAME_PAIRS_PER_CONTRACT = 12
REFERENCE_FEATURE_ROUTE = "log1p_hvg2000_pca50_v1"
REFERENCE_FEATURE_COUNT = 50
MAJORITY_LABEL_SET_RULE = "union_true_and_majority_prediction_per_donor"

HASH_RE = re.compile(r"^sha256:[0-9a-f]{64}$")
GIT_HASH_RE = re.compile(r"^([0-9a-f]{40}|[0-9a-f]{64})$")
PAIR_ID_RE = re.compile(r"^GV-\d{4,}$")
EXTERNAL_PAIR_ID_RE = re.compile(r"^EXT-\d{4,}$")
REGISTRATION_IDENTIFIER_RE = re.compile(
    r"^(10\.\d{4,9}/\S+|https://\S+)$")
REGISTRATION_URL_RE = re.compile(r"^https://\S+$")
NUMERIC_LIBRARY_RE = re.compile(
    r"^numpy-\d+\.\d+\.\d+\+scipy-\d+\.\d+\.\d+$")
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
    "sampling_plan",
    "outcome_script",
    "amendments",
    "unmeasurable_fail_report",
    "pairs",
    "external_pairs",
}
UNMEASURABLE_REPORT_FIELDS = {
    "sampled_primary_fail_pairs",
    "unmeasurable_primary_fail_pairs",
    "unmeasurable_rate",
    "primary_result_flag",
}
REGISTRATION_FIELDS = {
    "status",
    "registration_type",
    "registered_at",
    "registration_proof_hash",
    "registration_identifier",
    "registration_url",
    "deposit_bundle_hash",
    "deposited_artifacts",
}
FRAME_FIELDS = {"frame_hash", "frame_size", "frozen_at", "quotas"}
QUOTA_FIELDS = {"checkpoint_family", "tissue", "operation",
                "frame_pairs", "sample_quota"}
SAMPLING_PLAN_FIELDS = {"target_per_group", "max_sampled_pairs",
                        "feasibility_check_after",
                        "contract_cap_per_group", "artifact_cohort_cap"}
OUTCOME_SCRIPT_FIELDS = {"script_version", "script_hash", "frozen_at"}
AMENDMENT_FIELDS = {
    "amendment_id",
    "recorded_at",
    "summary_hash",
    "outcomes_seen_before",
    "previous_amendment_hash",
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
    "stratum_rank",
    "evidence_completion",
    "as_found_overall",
    "verdict_flip_direction",
    "same_analyst",
    "exclusion",
    "verdict",
    "outcome",
}
# Stage 2 external pairs live in their own root list. They were
# never in the frozen frame, so they carry no hash order rank, no
# stratum rank and no quota. They cannot enter the primary set.
EXTERNAL_PAIR_FIELDS = PAIR_FIELDS - {"hash_order_rank", "stratum_rank"}
EXCLUSION_FIELDS = {"reason", "excluded_at", "stage", "exclusion_hash"}
VERDICT_FIELDS = {
    "recorded_at",
    "overall",
    "evidence_integrity",
    "checkpoint_compatibility",
    "gates",
    "family_verdicts",
    "degradation_severity",
    "degradation_severity_inputs",
    "degradation_dose_band",
    "report_hash",
    "freeze_hash",
    "freeze_proof",
}
FREEZE_PROOF_FIELDS = {"proof_type", "proof_hash", "proof_at",
                       "proof_locator"}
OUTCOME_FIELDS = {
    "measured_at",
    "metric",
    "reference_method",
    "reference_feature_route",
    "reference_feature_count",
    "reference_feature_names_hash",
    "embedding_dimension",
    "embedding_names_hash",
    "outcome_input_hash",
    "numeric_library_version",
    "label_set_rule",
    "majority_label_set_rule",
    "paired_heldout_donors",
    "n_folds",
    "n_donors",
    "n_donors_removed_low_cells",
    "min_cells_per_donor",
    "n_cells_total",
    "n_classes",
    "within_cohort_reference",
    "transfer_performance",
    "degradation",
    "degradation_ci_low",
    "degradation_ci_high",
    "donor_reference_macro_f1",
    "donor_transfer_macro_f1",
    "donor_majority_macro_f1",
    "material_failure",
    "transfer_advantage",
    "clean_transfer_performance",
    "clean_n_donors",
    "overlap_donor_fraction",
    "overlap_transfer_performance",
    "diluted_optimism_gap",
    "optimism_gap",
    "material_optimism",
    "majority_baseline_macro_f1",
    "reference_near_chance",
    "reference_too_high",
    "reproducibility_failure",
    "rerun_overall",
    "rerun_gates_match",
    "rerun_evidence_hash_match",
    "rerun_report_hash",
    "rerun_procedure_hash",
    "outcome_script_hash",
    "outcome_script_version",
    "verdict_freeze_hash",
    "analysis_populations",
    "primary_analysis_set",
    "primary_overflow_reason",
    "outcome_hash",
}
POPULATION_FIELDS = {"degradation", "optimism", "documentation",
                     "external_stage2"}
FAMILY_FIELDS = {"degradation", "optimism", "documentation"}
FRAME_ENTRY_FIELDS = {"artifact_id", "cohort_id",
                      "checkpoint_contract_id", "tissue", "operation"}
OVERFLOW_REASONS = {"group_full", "contract_cap", "artifact_cohort_cap",
                    "not_primary_population", "external_stage2"}
DOSE_BANDS = {"none", "single_gate_low", "single_gate_high",
              "single_gate_incomplete_dose", "multi_gate", "unknown"}
# Severity is recomputed from these recorded manifest quantities,
# never asserted as analyst judgement after the verdict. Fraction
# inputs may be null when the manifest does not record that
# quantity, but at least one quantity behind the FAIL must be
# present. Input scale and artifact compatibility are categorical
# defects, so their severity is 1 when the recorded mismatch holds.
SEVERITY_INPUT_FIELDS = {
    "gene_vocabulary": {
        "reference_coverage_fraction",
        "marker_coverage_fraction",
        "unresolved_mapping_fraction",
    },
    "input_scale": {"scale_mismatch"},
    "truncation": {
        "truncated_fraction",
        "label_flip_fraction",
        "count_mass_lost_fraction",
        "marker_genes_lost_fraction",
    },
    "batch_confounders": {"cramers_v", "max_group_exclusivity_share"},
    "stability": {"flip_rate", "min_cosine"},
    "artifact_compatibility": {"operation_supported"},
    "label_rejection": {
        "rejection_supported",
        "accepted_error_rate",
        "coverage_fraction",
    },
}
SEVERITY_BOOLEAN_INPUTS = {
    "scale_mismatch", "operation_supported", "rejection_supported"}
ALL_FIELDS = (
    ROOT_FIELDS
    | REGISTRATION_FIELDS
    | FRAME_FIELDS
    | QUOTA_FIELDS
    | SAMPLING_PLAN_FIELDS
    | OUTCOME_SCRIPT_FIELDS
    | AMENDMENT_FIELDS
    | PAIR_FIELDS
    | EXCLUSION_FIELDS
    | VERDICT_FIELDS
    | FREEZE_PROOF_FIELDS
    | OUTCOME_FIELDS
    | POPULATION_FIELDS
    | UNMEASURABLE_REPORT_FIELDS
    | set(GATE_NAMES)
    | set().union(*SEVERITY_INPUT_FIELDS.values())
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


def is_clean_pass(pair: dict) -> bool:
    """Overall PASS, with no contamination from another family."""
    verdict = pair.get("verdict") or {}
    return verdict.get("overall") == "PASS"


def is_degradation_fail_clean_elsewhere(pair: dict) -> bool:
    """Degradation FAIL with every other family clean.

    Optimism UNKNOWN, documentation FAIL, an incompatible
    checkpoint and unverified evidence all keep a pair out of the
    primary contrast, in both groups. The contrast then compares
    clean PASS pairs against pairs whose only problem is in the
    degradation family, which is the claim the report may make.
    """
    verdict = pair.get("verdict") or {}
    families = family_verdicts(verdict.get("gates") or {})
    return bool(
        families["degradation"] == "FAIL"
        and families["optimism"] == "PASS"
        and families["documentation"] == "PASS"
        and verdict.get("checkpoint_compatibility") == "COMPATIBLE"
        and verdict.get("evidence_integrity") == "VERIFIED"
    )


def expected_populations(pair: dict, outcome: dict) -> dict:
    """Recompute analysis population membership from frozen fields.

    Stage 2 external pairs are in no Stage 1 population. Their own
    external_stage2 population mirrors the degradation eligibility
    rules so the separate Stage 2 analysis has a derived membership
    flag, and pooling them into Stage 1 stays exploratory only.
    """
    verdict = pair.get("verdict") or {}
    gates = verdict.get("gates") or {}
    families = family_verdicts(gates)
    external = pair.get("stratum") == "external"
    stage1 = pair.get("stratum") == "public"
    base = (
        stage1
        and pair.get("exclusion") is None
        and outcome.get("reference_near_chance") is False
        and outcome.get("reference_too_high") is False
    )
    degradation_eligible = bool(
        is_clean_pass(pair)
        or is_degradation_fail_clean_elsewhere(pair))
    return {
        "degradation": bool(base and degradation_eligible),
        # Exploratory only. The clean contrast needs a verified
        # clean donor subset and a defined comparison. It does not
        # condition on the degradation family, because transfer
        # against clean transfer is not masked by degradation.
        "optimism": bool(
            stage1
            and pair.get("exclusion") is None
            and families["optimism"] in ("PASS", "FAIL")
            and outcome.get("material_optimism") is not None
            and gates.get("label_compatibility") != "FAIL"
            and gates.get("cell_identity") != "FAIL"
            and verdict.get("checkpoint_compatibility") == "COMPATIBLE"
        ),
        "documentation": bool(
            stage1
            and pair.get("exclusion") is None
            and families["documentation"] in ("PASS", "FAIL")
        ),
        "external_stage2": bool(
            external
            and pair.get("exclusion") is None
            and outcome.get("reference_near_chance") is False
            and outcome.get("reference_too_high") is False
            and degradation_eligible
        ),
    }


def expected_dose_band(gates: dict) -> str:
    members = GATE_FAMILIES["degradation"]
    results = [gates.get(member) for member in members]
    if "UNKNOWN" in results or None in results:
        return "unknown"
    fails = [member for member in members if gates.get(member) == "FAIL"]
    if not fails:
        return "none"
    if len(fails) >= 2:
        return "multi_gate"
    return "single_gate_high_or_low"


def severity_inputs_complete(gate: str, inputs: object) -> bool:
    """Whether every quantity behind a failing gate is recorded.

    Severity is the maximum over recorded quantities, so a missing
    quantity can only hide a larger dose. Categorical defects are
    complete from their boolean alone, and a label rejection path
    that is unsupported is severity 1 whatever else is missing.
    """
    if not isinstance(inputs, dict):
        return False
    if gate in ("input_scale", "artifact_compatibility"):
        return True
    if gate == "label_rejection" \
            and inputs.get("rejection_supported") is False:
        return True
    return all(
        isinstance(value, bool) or _is_number(value)
        for value in inputs.values())


def dose_band_with_severity(gates: dict, severity: dict,
                            severity_inputs: dict | None = None) -> str:
    band = expected_dose_band(gates)
    if band != "single_gate_high_or_low":
        return band
    failing = [m for m in GATE_FAMILIES["degradation"]
               if gates.get(m) == "FAIL"][0]
    value = severity.get(failing)
    if _is_number(value) and float(value) >= 0.5:
        # Omission can only raise the true dose, so a recorded
        # high dose stays high even with incomplete inputs.
        return "single_gate_high"
    inputs = severity_inputs.get(failing) \
        if isinstance(severity_inputs, dict) else None
    if severity_inputs is not None \
            and not severity_inputs_complete(failing, inputs):
        # A low recorded dose from partial quantities is a lower
        # bound, not a low dose. Calling it low would let omission
        # understate severity, so the band says the dose record
        # is incomplete instead.
        return "single_gate_incomplete_dose"
    return "single_gate_low"


def severity_from_inputs(gate: str, inputs: dict) -> float | None:
    """Recompute one failing gate severity from recorded quantities.

    Returns None when no quantity behind the FAIL is recorded, so
    the validator can refuse a severity it cannot check.
    """
    def available(*fields):
        return [float(inputs[field]) for field in fields
                if _is_number(inputs.get(field))]

    if gate == "gene_vocabulary":
        values = []
        for field in ("reference_coverage_fraction",
                      "marker_coverage_fraction"):
            if _is_number(inputs.get(field)):
                values.append(1.0 - float(inputs[field]))
        values += available("unresolved_mapping_fraction")
        return max(values) if values else None
    if gate == "input_scale":
        if isinstance(inputs.get("scale_mismatch"), bool):
            return 1.0 if inputs["scale_mismatch"] else 0.0
        return None
    if gate == "truncation":
        values = available("truncated_fraction", "label_flip_fraction",
                           "count_mass_lost_fraction",
                           "marker_genes_lost_fraction")
        return max(values) if values else None
    if gate == "batch_confounders":
        values = available("cramers_v", "max_group_exclusivity_share")
        return min(1.0, max(values)) if values else None
    if gate == "stability":
        values = available("flip_rate")
        if _is_number(inputs.get("min_cosine")):
            values.append(1.0 - float(inputs["min_cosine"]))
        return max(values) if values else None
    if gate == "artifact_compatibility":
        if isinstance(inputs.get("operation_supported"), bool):
            return 0.0 if inputs["operation_supported"] else 1.0
        return None
    if gate == "label_rejection":
        if not isinstance(inputs.get("rejection_supported"), bool):
            return None
        if not inputs["rejection_supported"]:
            return 1.0
        values = available("accepted_error_rate")
        if _is_number(inputs.get("coverage_fraction")):
            values.append(1.0 - float(inputs["coverage_fraction"]))
        return max(values) if values else None
    return None


def expected_flip_direction(pair: dict) -> str | None:
    """Direction of any verdict change under evidence completion."""
    as_found = pair.get("as_found_overall")
    overall = (pair.get("verdict") or {}).get("overall")
    if as_found not in RESULTS or overall not in RESULTS \
            or as_found == overall:
        return None
    return f"{as_found.lower()}_to_{overall.lower()}"


def unmeasurable_fail_report(pairs: list[dict]) -> dict:
    """Count sampled primary FAIL pairs with no measurable outcome.

    Replacement sampling keeps drawing pairs until 23 FAIL pairs
    have outcomes. Pairs whose artifact cannot support the named
    operation can never enter that group, so the analysed group is
    selected toward measurable failures. This report makes the
    selection rate impossible to leave out. Above the prespecified
    bound the primary result is flagged selected and inconclusive,
    whatever the Fisher test on the measured pairs says.
    """
    sampled = 0
    unmeasurable = 0
    for pair in pairs:
        if not isinstance(pair, dict) or pair.get("stratum") != "public":
            # Synthetic and Stage 2 external pairs never enter the
            # Stage 1 unmeasurable FAIL report.
            continue
        if not is_degradation_fail_clean_elsewhere(pair):
            continue
        exclusion = pair.get("exclusion") or {}
        if isinstance(pair.get("outcome"), dict):
            sampled += 1
        elif exclusion.get("reason") == "outcome_not_measurable":
            sampled += 1
            unmeasurable += 1
    rate = unmeasurable / sampled if sampled else None
    return {
        "sampled_primary_fail_pairs": sampled,
        "unmeasurable_primary_fail_pairs": unmeasurable,
        "unmeasurable_rate": rate,
        "primary_result_flag": (
            "selected_inconclusive"
            if rate is not None and rate > UNMEASURABLE_FAIL_RATE_BOUND
            else "clear"),
    }


def bootstrap_ci(values: list[float]) -> tuple[float, float]:
    """Same donor bootstrap as the outcome script, by design."""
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


def _canonical_hash(body: object) -> str:
    canonical = json.dumps(body, sort_keys=True, separators=(",", ":"))
    return "sha256:" + hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def outcome_hash(outcome: dict) -> str:
    body = {k: v for k, v in outcome.items() if k != "outcome_hash"}
    return _canonical_hash(body)


def exclusion_hash(pair: dict) -> str:
    exclusion = pair.get("exclusion") or {}
    body = {k: v for k, v in exclusion.items() if k != "exclusion_hash"}
    body["pair_id"] = pair.get("pair_id")
    body["freeze_hash"] = (pair.get("verdict") or {}).get("freeze_hash")
    return _canonical_hash(body)


def amendment_hash(amendment: dict) -> str:
    return _canonical_hash(amendment)


def frame_entry_sort_key(entry: dict) -> tuple:
    return (entry.get("artifact_id"), entry.get("cohort_id"),
            entry.get("checkpoint_contract_id"), entry.get("tissue"),
            entry.get("operation"))


def frame_hash_of(entries: list[dict]) -> str:
    ordered = sorted(entries, key=frame_entry_sort_key)
    return _canonical_hash(ordered)


def identity_hash(kind: str, identifier: str) -> str:
    digest = hashlib.sha256(f"{kind}\n{identifier}".encode("utf-8"))
    return "sha256:" + digest.hexdigest()


def frame_order(entries: list[dict], frame_hash: str) -> list[dict]:
    """Entries in hash order, each with global and stratum rank."""
    def order_key(entry):
        joined = "\n".join([frame_hash, entry["artifact_id"],
                             entry["cohort_id"]])
        return hashlib.sha256(joined.encode("utf-8")).hexdigest()
    ordered = sorted(entries, key=order_key)
    stratum_counts: dict[tuple, int] = {}
    result = []
    for index, entry in enumerate(ordered, start=1):
        stratum = (CHECKPOINT_CONTRACTS.get(entry.get("checkpoint_contract_id")),
                   entry.get("tissue"), entry.get("operation"))
        stratum_counts[stratum] = stratum_counts.get(stratum, 0) + 1
        result.append({**entry, "_rank": index,
                       "_stratum_rank": stratum_counts[stratum],
                       "_stratum": stratum})
    return result


def expected_primary_analysis_set(pairs: list[dict]) -> dict:
    """First 23 per group by hash order, subject to the caps.

    Pairs beyond the twenty third in a group, pairs blocked by the
    checkpoint contract cap and pairs blocked by the artifact or
    cohort cap stay in the registry and in the flow report. They
    are overflow, not silent deletions, and they enter only the
    exploratory all-pairs sensitivity analysis.
    """
    eligible = []
    result = {}
    for pair in pairs:
        outcome = pair.get("outcome")
        if not isinstance(outcome, dict):
            continue
        if pair.get("stratum") == "external":
            # Stage 2 pairs are representable and analysed
            # separately. They never govern the primary test.
            result[pair.get("pair_id")] = (False, "external_stage2")
            continue
        populations = outcome.get("analysis_populations") or {}
        if populations.get("degradation") is True:
            group = "PASS" if is_clean_pass(pair) else "FAIL"
            eligible.append((pair.get("hash_order_rank"), pair, group))
    eligible.sort(key=lambda item: item[0] if _is_int(item[0]) else 10 ** 9)
    group_counts = {"PASS": 0, "FAIL": 0}
    contract_counts: dict[tuple, int] = {}
    hash_counts: dict[str, int] = {}
    for _rank, pair, group in eligible:
        pair_id = pair.get("pair_id")
        contract_key = (group, pair.get("checkpoint_contract_id"))
        if group_counts[group] >= TARGET_PER_GROUP:
            result[pair_id] = (False, "group_full")
        elif contract_counts.get(contract_key, 0) >= CONTRACT_CAP_PER_GROUP:
            result[pair_id] = (False, "contract_cap")
        elif (hash_counts.get(pair.get("artifact_hash"), 0)
              >= MAX_PAIRS_PER_HASH
              or hash_counts.get(pair.get("cohort_hash"), 0)
              >= MAX_PAIRS_PER_HASH):
            result[pair_id] = (False, "artifact_cohort_cap")
        else:
            result[pair_id] = (True, None)
            group_counts[group] += 1
            contract_counts[contract_key] = (
                contract_counts.get(contract_key, 0) + 1)
            for field in ("artifact_hash", "cohort_hash"):
                value = pair.get(field)
                hash_counts[value] = hash_counts.get(value, 0) + 1
    return result


def verdict_freeze_hash(pair: dict, protocol_hash: object = None,
                        frame_hash: object = None,
                        registry: dict | None = None) -> str:
    """Canonical hash of everything frozen at verdict time.

    With the registry supplied, the hash also covers frame size,
    frame freeze time, stratum quotas, the sampling plan and the
    outcome script identity. Editing any of those after a verdict
    breaks every freeze hash in the registry.
    """
    verdict = pair.get("verdict", {})
    frame = (registry or {}).get("frame") or {}
    frozen = {
        "protocol_hash": protocol_hash,
        "frame_hash": frame_hash,
        "frame_size": frame.get("frame_size"),
        "frame_frozen_at": frame.get("frozen_at"),
        "frame_quotas": frame.get("quotas"),
        "sampling_plan": (registry or {}).get("sampling_plan"),
        "outcome_script": (registry or {}).get("outcome_script"),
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
        "stratum_rank": pair.get("stratum_rank"),
        "evidence_completion": pair.get("evidence_completion"),
        "as_found_overall": pair.get("as_found_overall"),
        "verdict_flip_direction": pair.get("verdict_flip_direction"),
        "same_analyst": pair.get("same_analyst"),
        "recorded_at": verdict.get("recorded_at"),
        "overall": verdict.get("overall"),
        "evidence_integrity": verdict.get("evidence_integrity"),
        "checkpoint_compatibility": verdict.get("checkpoint_compatibility"),
        "gates": verdict.get("gates"),
        "family_verdicts": verdict.get("family_verdicts"),
        "degradation_severity": verdict.get("degradation_severity"),
        "degradation_severity_inputs": verdict.get(
            "degradation_severity_inputs"),
        "degradation_dose_band": verdict.get("degradation_dose_band"),
        "report_hash": verdict.get("report_hash"),
    }
    return _canonical_hash(frozen)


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
        # Registration identifiers, registration URLs and freeze
        # proof locators are public locators by design. They are
        # pattern checked where they are validated, and exempt
        # from the identity scan that rejects paths and free text
        # everywhere else.
        if where.rsplit(".", 1)[-1] in (
                "registration_identifier", "registration_url",
                "proof_locator"):
            return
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


def _validate_frame_entries(entries, frame_hash, frame_size, quotas,
                            errors):
    """Check the frame file against the registry frame object.

    Returns entries in hash order with ranks, or None when the
    frame file is too malformed to order. The frame file holds
    artifact and cohort identifiers and stays outside the registry.
    The registry holds only their hashes, and this check ties the
    two together at validation time.
    """
    if not isinstance(entries, list) or not entries:
        errors.append("frame file must hold a non-empty list of entries")
        return None
    seen = set()
    counts: dict[tuple, int] = {}
    usable = True
    for index, entry in enumerate(entries):
        where = f"frame_entries[{index}]"
        if not isinstance(entry, dict):
            errors.append(f"{where}: must be an object")
            usable = False
            continue
        _check_unknown(entry, FRAME_ENTRY_FIELDS, where, errors)
        for field in ("artifact_id", "cohort_id"):
            value = entry.get(field)
            if not isinstance(value, str) or not value \
                    or IDENTITY_VALUE_RE.search(value):
                errors.append(
                    f"{where}.{field} must be a single identifier "
                    "with no spaces, slashes or email characters")
                usable = False
        contract = entry.get("checkpoint_contract_id")
        if contract not in CHECKPOINT_CONTRACTS:
            errors.append(
                f"{where}: checkpoint_contract_id {contract!r} is not "
                "one of the four contracts named in the protocol")
            usable = False
        if entry.get("tissue") not in TISSUES:
            errors.append(f"{where}: unknown tissue {entry.get('tissue')!r}")
            usable = False
        if entry.get("operation") not in OPERATIONS:
            errors.append(
                f"{where}: unknown operation {entry.get('operation')!r}")
            usable = False
        pair_key = (entry.get("artifact_id"), entry.get("cohort_id"))
        if pair_key in seen:
            errors.append(f"{where}: duplicate artifact and cohort pair "
                          "in the frame")
            usable = False
        seen.add(pair_key)
        stratum = (CHECKPOINT_CONTRACTS.get(contract), entry.get("tissue"),
                   entry.get("operation"))
        counts[stratum] = counts.get(stratum, 0) + 1
    if frame_size is not None and len(entries) != frame_size:
        errors.append(
            "frame file entry count does not match frame.frame_size")
    if isinstance(frame_hash, str) and HASH_RE.match(frame_hash):
        if frame_hash_of(entries) != frame_hash:
            errors.append(
                "frame.frame_hash does not match the frame file; the "
                "registry is not tied to this sampling frame")
    for stratum, quota in quotas.items():
        if _is_int(quota.get("frame_pairs")) \
                and quota["frame_pairs"] != counts.get(stratum, 0):
            errors.append(
                f"frame quota for {stratum} states "
                f"{quota['frame_pairs']} frame pairs but the frame "
                f"file holds {counts.get(stratum, 0)}")
    contract_counts: dict[str, int] = {}
    for entry in entries:
        if isinstance(entry, dict):
            contract = entry.get("checkpoint_contract_id")
            contract_counts[contract] = contract_counts.get(contract, 0) + 1
    for contract in sorted(CHECKPOINT_CONTRACTS):
        if contract_counts.get(contract, 0) < MIN_FRAME_PAIRS_PER_CONTRACT:
            errors.append(
                f"frame holds {contract_counts.get(contract, 0)} pairs "
                f"for contract {contract}, fewer than "
                f"{MIN_FRAME_PAIRS_PER_CONTRACT}. Filling 23 per group "
                "under a cap of 6 per contract per group needs every "
                "contract to contribute to both groups, so this frame "
                "cannot fill the design even in principle")
    if not usable or not isinstance(frame_hash, str):
        return None
    return frame_order(entries, frame_hash)


def _verify_git_proofs(data, git_repo, errors):
    """Check git freeze proofs against a real repository.

    Each git proof must name a commit that exists in the supplied
    repository and whose tree contains the pair freeze hash. That
    is the difference between a format-valid hash and evidence
    that the frozen verdict was committed before the outcome.
    """
    for pair in list(data.get("pairs", [])) \
            + list(data.get("external_pairs", [])):
        if not isinstance(pair, dict):
            continue
        verdict = pair.get("verdict") or {}
        proof = verdict.get("freeze_proof") or {}
        if proof.get("proof_type") != "git_commit":
            continue
        commit = proof.get("proof_hash")
        where = f"pair {pair.get('pair_id')}"
        if not isinstance(commit, str) or not GIT_HASH_RE.match(commit):
            continue
        exists = subprocess.run(
            ["git", "-C", git_repo, "cat-file", "-e",
             f"{commit}^{{commit}}"],
            capture_output=True, text=True)
        if exists.returncode != 0:
            errors.append(
                f"{where}: git freeze proof commit does not exist "
                "in the supplied repository")
            continue
        freeze = verdict.get("freeze_hash")
        found = subprocess.run(
            ["git", "-C", git_repo, "grep", "-l", "-F", str(freeze),
             commit, "--", "."],
            capture_output=True, text=True)
        if found.returncode != 0 or not found.stdout.strip():
            errors.append(
                f"{where}: git freeze proof commit does not contain "
                "the pair freeze hash, so it does not prove this "
                "verdict was frozen at that commit")
        # A local commit date is set by the committer and proves
        # nothing about prospectiveness. The proof commit must be
        # reachable from a remote-tracking ref in the supplied
        # repository, which shows it was pushed to a public remote
        # by validation time. Push time itself is not in git, so
        # the protocol states that limit plainly.
        remote = subprocess.run(
            ["git", "-C", git_repo, "branch", "-r", "--contains",
             commit],
            capture_output=True, text=True)
        if remote.returncode != 0 or not remote.stdout.strip():
            errors.append(
                f"{where}: git freeze proof commit is not reachable "
                "from any remote-tracking ref, so it is a local "
                "commit only and does not prove public timestamping")
        shown = subprocess.run(
            ["git", "-C", git_repo, "show", "-s",
             "--format=%cI", commit],
            capture_output=True, text=True)
        commit_at = _parse_timestamp(shown.stdout.strip())
        proof_at = _parse_timestamp(proof.get("proof_at"))
        if commit_at is not None and proof_at is not None:
            drift = abs((proof_at - commit_at).total_seconds())
            if drift > 86400:
                errors.append(
                    f"{where}: freeze proof_at differs from the "
                    "proof commit time by more than a day")


def validate_registry(data: object,
                      protocol_bytes: bytes | None = None,
                      outcome_script_bytes: bytes | None = None,
                      frame_entries: list[dict] | None = None,
                      git_repo: str | None = None) -> list[str]:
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
    if protocol_bytes is None or outcome_script_bytes is None \
            or frame_entries is None:
        errors.append(
            "provenance inputs required: validation needs the protocol "
            "document, the outcome script and the frame file, because "
            "a registry that only agrees with itself does not prove "
            "which protocol, outcome route or sampling frame it came "
            "from")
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
                          "registration_proof_hash",
                          "registration_identifier",
                          "registration_url", "deposit_bundle_hash",
                          "deposited_artifacts"):
                if registration.get(field) is not None:
                    errors.append(
                        f"registration.{field} must be null while the "
                        "protocol is prepared_not_registered. Fields "
                        "for a registrable deposit exist in the "
                        "schema, and this protocol is still not "
                        "registered until a real deposit fills them"
                    )
        elif registration_status == "registered":
            if registration.get("registration_type") not in REGISTRATION_TYPES:
                errors.append(
                    "registration.registration_type must be one of "
                    f"{sorted(REGISTRATION_TYPES)}. Registration is "
                    "a deposit at a venue that issues a public "
                    "identifier and timestamp, not a git remote or "
                    "an unnamed store"
                )
            registered_at = _check_timestamp(
                registration.get("registered_at"),
                "registration.registered_at", errors)
            _check_hash(registration.get("registration_proof_hash"),
                        "registration.registration_proof_hash", errors)
            identifier = registration.get("registration_identifier")
            if not isinstance(identifier, str) \
                    or not REGISTRATION_IDENTIFIER_RE.match(identifier):
                errors.append(
                    "registration.registration_identifier must be a "
                    "DOI or an https URL issued by the registration "
                    "venue, so the deposit can be found and checked")
            url = registration.get("registration_url")
            if not isinstance(url, str) \
                    or not REGISTRATION_URL_RE.match(url):
                errors.append(
                    "registration.registration_url must be the "
                    "https address of the public registration record")
            _check_hash(registration.get("deposit_bundle_hash"),
                        "registration.deposit_bundle_hash", errors)
            if registration.get("deposited_artifacts") \
                    != DEPOSITED_ARTIFACTS:
                errors.append(
                    "registration.deposited_artifacts must be "
                    f"exactly {DEPOSITED_ARTIFACTS}. The protocol, "
                    "frame hash size and quotas, sampling plan and "
                    "outcome script are deposited as one bundle. "
                    "The frame file with identifiers is not "
                    "deposited, its hash commits it")
        else:
            errors.append(
                "registration.status must be 'prepared_not_registered' "
                "or 'registered'"
            )

    frame = data.get("frame")
    frame_hash = None
    frame_size = None
    frame_frozen_at = None
    quotas: dict[tuple, dict] = {}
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
        quota_list = frame.get("quotas")
        if not isinstance(quota_list, list):
            errors.append("frame.quotas must be a list of stratum quotas")
            quota_list = []
        expected_strata = {
            (family, tissue, operation)
            for family in CHECKPOINT_FAMILIES
            for tissue in TISSUES
            for operation in OPERATIONS
        }
        for index, quota in enumerate(quota_list):
            where = f"frame.quotas[{index}]"
            if not isinstance(quota, dict):
                errors.append(f"{where}: must be an object")
                continue
            _check_unknown(quota, QUOTA_FIELDS, where, errors)
            key = (quota.get("checkpoint_family"), quota.get("tissue"),
                   quota.get("operation"))
            if key not in expected_strata:
                errors.append(f"{where}: unknown stratum {key}")
                continue
            if key in quotas:
                errors.append(f"{where}: duplicate stratum quota {key}")
            quotas[key] = quota
            for field in ("frame_pairs", "sample_quota"):
                if not _is_int(quota.get(field)) or quota[field] < 0:
                    errors.append(f"{where}.{field} must be a "
                                  "non-negative integer")
            if (_is_int(quota.get("frame_pairs"))
                    and _is_int(quota.get("sample_quota"))
                    and quota["sample_quota"] > quota["frame_pairs"]):
                errors.append(
                    f"{where}: sample_quota exceeds the pairs the "
                    "frame holds in this stratum")
        if set(quotas) != expected_strata:
            errors.append(
                "frame.quotas must state every checkpoint family, "
                "tissue and operation stratum exactly once, including "
                "strata with a zero quota, before sampling starts")
        elif frame_size is not None:
            total_frame = sum(q["frame_pairs"] for q in quotas.values()
                              if _is_int(q.get("frame_pairs")))
            if total_frame != frame_size:
                errors.append(
                    "frame quota frame_pairs must sum to frame_size")
    if (frame_frozen_at is not None and registered_at is not None
            and frame_frozen_at > registered_at):
        errors.append(
            "frame was frozen after registration; the frame, quotas "
            "and outcome script are registered together before "
            "sampling")

    sampling_plan = data.get("sampling_plan")
    max_sampled = None
    if not isinstance(sampling_plan, dict):
        errors.append("sampling_plan object is required")
        sampling_plan = {}
    else:
        _check_unknown(sampling_plan, SAMPLING_PLAN_FIELDS,
                       "sampling_plan", errors)
        fixed_plan = {
            "target_per_group": TARGET_PER_GROUP,
            "feasibility_check_after": FEASIBILITY_CHECK_AFTER,
            "contract_cap_per_group": CONTRACT_CAP_PER_GROUP,
            "artifact_cohort_cap": MAX_PAIRS_PER_HASH,
        }
        for field, expected in fixed_plan.items():
            if sampling_plan.get(field) != expected:
                errors.append(
                    f"sampling_plan.{field} is fixed at {expected} "
                    "by the protocol")
        max_sampled = sampling_plan.get("max_sampled_pairs")
        if not _is_int(max_sampled) or max_sampled < 2 * TARGET_PER_GROUP:
            errors.append(
                "sampling_plan.max_sampled_pairs must be an integer "
                f"of at least {2 * TARGET_PER_GROUP}, the primary "
                "analysis set size")
            max_sampled = None
        elif max_sampled > MAX_SAMPLED_PAIRS_CEILING:
            errors.append(
                "sampling_plan.max_sampled_pairs exceeds the "
                f"protocol ceiling of {MAX_SAMPLED_PAIRS_CEILING}. "
                "The sampling budget is fixed before registration "
                "and replacement sampling is not open ended. "
                "Needing more pairs is a feasibility finding, "
                "reported before the frame is burned")
            max_sampled = None
        elif frame_size is not None and max_sampled > frame_size:
            errors.append(
                "sampling_plan.max_sampled_pairs exceeds the frame")
        if quotas and max_sampled is not None:
            total_quota = sum(q["sample_quota"] for q in quotas.values()
                              if _is_int(q.get("sample_quota")))
            if total_quota != max_sampled:
                errors.append(
                    "stratum sample quotas must sum to "
                    "sampling_plan.max_sampled_pairs, the prespecified "
                    "cap on total sampling")

    outcome_script = data.get("outcome_script")
    outcome_script_hash = None
    if not isinstance(outcome_script, dict):
        errors.append("outcome_script object is required")
        outcome_script = {}
    else:
        _check_unknown(outcome_script, OUTCOME_SCRIPT_FIELDS,
                       "outcome_script", errors)
        if outcome_script.get("script_version") != OUTCOME_SCRIPT_VERSION:
            errors.append(
                "outcome_script.script_version is fixed to "
                f"{OUTCOME_SCRIPT_VERSION!r}")
        outcome_script_hash = outcome_script.get("script_hash")
        _check_hash(outcome_script_hash, "outcome_script.script_hash",
                    errors)
        script_frozen_at = _check_timestamp(
            outcome_script.get("frozen_at"),
            "outcome_script.frozen_at", errors)
        if (script_frozen_at is not None and registered_at is not None
                and script_frozen_at > registered_at):
            errors.append(
                "outcome script was frozen after registration; the "
                "outcome route is fixed before sampling, not after")
        if outcome_script_bytes is not None:
            actual = ("sha256:"
                      + hashlib.sha256(outcome_script_bytes).hexdigest())
            if outcome_script_hash != actual:
                errors.append(
                    "outcome_script.script_hash does not match the "
                    "outcome script file supplied for validation")

    ordered_frame = None
    if frame_entries is not None:
        ordered_frame = _validate_frame_entries(
            frame_entries, frame_hash, frame_size, quotas, errors)

    amendments = data.get("amendments")
    if not isinstance(amendments, list):
        errors.append("amendments must be a list")
        amendments = []
    seen_amendments: set[str] = set()
    amendment_times: list = []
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
        recorded = _check_timestamp(amendment.get("recorded_at"),
                                    f"{where}.recorded_at", errors)
        amendment_times.append(recorded)
        if recorded is not None and frame_frozen_at is not None \
                and recorded < frame_frozen_at:
            errors.append(
                f"{where}: amendment predates the frozen frame")
        if recorded is not None and registered_at is not None \
                and recorded < registered_at:
            errors.append(
                f"{where}: amendment predates registration; changes "
                "before registration are edits to a prepared "
                "protocol, not amendments to a registered one")
        _check_hash(amendment.get("summary_hash"),
                    f"{where}.summary_hash", errors)
        if not isinstance(amendment.get("outcomes_seen_before"), bool):
            errors.append(f"{where}: outcomes_seen_before must be true or false")
        previous = amendment.get("previous_amendment_hash")
        if index == 0:
            if previous is not None:
                errors.append(
                    f"{where}: first amendment previous_amendment_hash "
                    "must be null")
        elif previous != amendment_hash(amendments[index - 1]):
            errors.append(
                f"{where}: previous_amendment_hash does not match "
                "the preceding amendment; the amendment chain is "
                "append only")

    known_times = [t for t in amendment_times if t is not None]
    if known_times != sorted(known_times):
        errors.append("amendments must be recorded in time order")

    pairs = data.get("pairs")
    if not isinstance(pairs, list):
        errors.append("pairs must be a list")
        return errors
    if not pairs:
        errors.append("pairs must not be empty")
    if frame_size is not None and len(pairs) > frame_size:
        errors.append("pairs count exceeds frame.frame_size")
    if max_sampled is not None and len(pairs) > max_sampled:
        errors.append(
            "sampled pairs exceed sampling_plan.max_sampled_pairs; "
            "total sampling was capped before sampling started")
    external_pairs = data.get("external_pairs")
    if not isinstance(external_pairs, list):
        errors.append(
            "external_pairs must be a list, empty until Stage 2 "
            "recruitment. External pairs live in their own section, "
            "outside the frame, quotas and primary analysis set")
        external_pairs = []
    if len(external_pairs) > EXTERNAL_PAIR_CAP:
        errors.append(
            f"external_pairs holds {len(external_pairs)} pairs, "
            f"above the Stage 2 cap of {EXTERNAL_PAIR_CAP}. "
            "External recruitment stops at the cap")
    all_pairs = [(pair, False) for pair in pairs] \
        + [(pair, True) for pair in external_pairs]

    seen_ids: set[str] = set()
    seen_ranks: set[int] = set()
    cohort_counts: dict[str, int] = {}
    artifact_counts: dict[str, int] = {}
    stratum_sampled: dict[tuple, int] = {}
    stratum_ranks_seen: dict[tuple, list[int]] = {}
    external_seen_pairs: set[tuple] = set()
    external_index = 0
    for index, (pair, is_external) in enumerate(all_pairs):
        if is_external:
            external_index += 1
            pair_index = external_index - 1
            where = f"external_pairs[{pair_index}]"
        else:
            pair_index = index
            where = f"pairs[{index}]"
        if not isinstance(pair, dict):
            errors.append(f"{where}: must be an object")
            continue
        _check_unknown(
            pair,
            EXTERNAL_PAIR_FIELDS if is_external else PAIR_FIELDS,
            where, errors)
        pair_id = pair.get("pair_id")
        id_pattern = EXTERNAL_PAIR_ID_RE if is_external else PAIR_ID_RE
        id_prefix = "EXT" if is_external else "GV"
        if not isinstance(pair_id, str) or not id_pattern.match(pair_id):
            errors.append(
                f"{where}: pair_id must look like '{id_prefix}-0001'")
        elif pair_id in seen_ids:
            errors.append(f"{where}: duplicate pair_id {pair_id}")
        else:
            seen_ids.add(pair_id)
            where = f"pair {pair_id}"
            if pair_id != f"{id_prefix}-{pair_index + 1:04d}":
                errors.append(
                    f"{where}: pair identifiers are sequential, so "
                    f"this pair should be "
                    f"{id_prefix}-{pair_index + 1:04d}; gaps would "
                    "hide pairs that were dropped from the registry")
        if is_external:
            if pair.get("stratum") != "external":
                errors.append(
                    f"{where}: external_pairs entries must carry "
                    "stratum external")
        elif pair.get("stratum") not in ("public", "synthetic"):
            errors.append(
                f"{where}: Stage 1 pairs carry stratum public or "
                "synthetic. External pairs belong in external_pairs, "
                "outside the frame and the primary analysis set")
        if pair.get("operation") not in OPERATIONS:
            errors.append(f"{where}: unknown operation {pair.get('operation')!r}")
        if pair.get("task") != TASK:
            errors.append(f"{where}: task is fixed to {TASK!r}")
        contract = pair.get("checkpoint_contract_id")
        if contract not in CHECKPOINT_CONTRACTS:
            errors.append(
                f"{where}: checkpoint_contract_id {contract!r} is not "
                "one of the four contracts named in the protocol; "
                "new contracts enter by amendment only")
            contract = contract if isinstance(contract, str) else ""
        family = pair.get("checkpoint_family")
        if family not in CHECKPOINT_FAMILIES:
            errors.append(
                f"{where}: checkpoint_family must be one of "
                f"{sorted(CHECKPOINT_FAMILIES)}"
            )
        else:
            expected_family = CHECKPOINT_CONTRACTS.get(contract)
            if family != expected_family:
                errors.append(
                    f"{where}: checkpoint_family {family!r} inconsistent "
                    f"with checkpoint_contract_id {contract!r}"
                )
        if pair.get("tissue") not in TISSUES:
            errors.append(f"{where}: tissue must be one of {sorted(TISSUES)}")
        _check_hash(pair.get("artifact_hash"), f"{where}.artifact_hash", errors)
        _check_hash(pair.get("cohort_hash"), f"{where}.cohort_hash", errors)
        if is_external:
            identity = (pair.get("artifact_hash"),
                        pair.get("cohort_hash"))
            if identity in external_seen_pairs:
                errors.append(
                    f"{where}: duplicate external artifact and "
                    "cohort pair; the same pair cannot enter "
                    "Stage 2 twice")
            external_seen_pairs.add(identity)
        if not is_external:
            for field, counts in (("cohort_hash", cohort_counts),
                                  ("artifact_hash", artifact_counts)):
                value = pair.get(field)
                if isinstance(value, str):
                    counts[value] = counts.get(value, 0) + 1
        rank = pair.get("hash_order_rank") if not is_external else None
        if not is_external:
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
            stratum_key = (pair.get("checkpoint_family"), pair.get("tissue"),
                           pair.get("operation"))
            stratum_sampled[stratum_key] = stratum_sampled.get(stratum_key, 0) + 1
            stratum_rank = pair.get("stratum_rank")
            if not _is_int(stratum_rank) or stratum_rank < 1:
                errors.append(f"{where}: stratum_rank must be a positive integer")
            else:
                stratum_ranks_seen.setdefault(stratum_key, []).append(stratum_rank)
                quota = quotas.get(stratum_key)
                if quota is not None and _is_int(quota.get("sample_quota")) \
                        and stratum_rank > quota["sample_quota"]:
                    errors.append(
                        f"{where}: stratum_rank exceeds the prespecified "
                        "sample quota for its stratum")
            if ordered_frame is not None and _is_int(rank) \
                    and 1 <= rank <= len(ordered_frame):
                entry = ordered_frame[rank - 1]
                if entry["_stratum_rank"] != stratum_rank:
                    errors.append(
                        f"{where}: stratum_rank does not match the frame "
                        "hash order for this stratum")
                if entry.get("checkpoint_contract_id") != contract:
                    errors.append(
                        f"{where}: checkpoint contract does not match "
                        "the frame entry at this hash order rank")
                if entry.get("tissue") != pair.get("tissue") \
                        or entry.get("operation") != pair.get("operation"):
                    errors.append(
                        f"{where}: tissue or operation does not match "
                        "the frame entry at this hash order rank")
                if pair.get("artifact_hash") != identity_hash(
                        "artifact", entry["artifact_id"]):
                    errors.append(
                        f"{where}: artifact_hash does not match the "
                        "frame artifact at this hash order rank")
                if pair.get("cohort_hash") != identity_hash(
                        "cohort", entry["cohort_id"]):
                    errors.append(
                        f"{where}: cohort_hash does not match the frame "
                        "cohort at this hash order rank")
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
                    _check_unknown(recorded_families, FAMILY_FIELDS,
                                   f"{where}.verdict.family_verdicts", errors)
                    if recorded_families != family_verdicts(gates):
                        errors.append(
                            f"{where}: family_verdicts do not match the "
                            "gates; degradation, optimism and documentation "
                            "families are derived, not asserted"
                        )
            severity = verdict.get("degradation_severity")
            if not isinstance(severity, dict):
                errors.append(
                    f"{where}: verdict.degradation_severity object "
                    "is required; a FAIL without a dose cannot be "
                    "read for severity")
                severity = {}
            else:
                members = set(GATE_FAMILIES["degradation"])
                if set(severity) != members:
                    errors.append(
                        f"{where}: degradation_severity must cover "
                        "exactly the seven degradation gates")
                for member in sorted(members & set(severity)):
                    value = severity[member]
                    result = gates.get(member)
                    if result == "PASS" and value != 0:
                        errors.append(
                            f"{where}: severity for passing gate "
                            f"{member} must be 0")
                    elif result == "UNKNOWN" and value is not None:
                        errors.append(
                            f"{where}: severity for unknown gate "
                            f"{member} must be null")
                    elif result == "FAIL" and (
                            not _is_number(value)
                            or not 0 < float(value) <= 1):
                        errors.append(
                            f"{where}: severity for failing gate "
                            f"{member} must be a number in (0, 1], "
                            "the recorded dose of that defect")
                severity_inputs = verdict.get(
                    "degradation_severity_inputs")
                if not isinstance(severity_inputs, dict) \
                        or set(severity_inputs) != members:
                    errors.append(
                        f"{where}: degradation_severity_inputs must "
                        "cover exactly the seven degradation gates; "
                        "severity is recomputed from recorded "
                        "manifest quantities, not asserted")
                else:
                    for member in sorted(members):
                        inputs = severity_inputs[member]
                        result = gates.get(member)
                        if result != "FAIL":
                            if inputs is not None:
                                errors.append(
                                    f"{where}: severity inputs for "
                                    f"{result} gate {member} must be "
                                    "null; dose is recorded for "
                                    "failing gates only")
                            continue
                        if not isinstance(inputs, dict) or set(inputs) \
                                != SEVERITY_INPUT_FIELDS[member]:
                            errors.append(
                                f"{where}: severity inputs for "
                                f"failing gate {member} must record "
                                f"exactly {sorted(SEVERITY_INPUT_FIELDS[member])}")
                            continue
                        bad_input = False
                        for field, value in inputs.items():
                            if field in SEVERITY_BOOLEAN_INPUTS:
                                if not isinstance(value, bool):
                                    bad_input = True
                            elif value is not None and (
                                    not _is_number(value)
                                    or not -1.0 <= float(value) <= 1.0
                                    or (field != "min_cosine"
                                        and float(value) < 0)):
                                bad_input = True
                        recomputed = severity_from_inputs(member, inputs)
                        if bad_input or recomputed is None:
                            errors.append(
                                f"{where}: severity inputs for "
                                f"failing gate {member} record no "
                                "usable manifest quantity, so its "
                                "severity cannot be recomputed")
                        elif _is_number(severity.get(member)) and abs(
                                float(severity[member])
                                - recomputed) > 1e-9:
                            errors.append(
                                f"{where}: severity for failing gate "
                                f"{member} does not match the "
                                "recorded manifest quantities; "
                                "severity is recomputed, not "
                                "analyst judgement after the verdict")
                band = verdict.get("degradation_dose_band")
                if band not in DOSE_BANDS:
                    errors.append(
                        f"{where}: degradation_dose_band must be one "
                        f"of {sorted(DOSE_BANDS)}")
                elif set(gates) == set(GATE_NAMES) and band != \
                        dose_band_with_severity(
                            gates, severity, severity_inputs):
                    errors.append(
                        f"{where}: degradation_dose_band does not "
                        "match the gates and severities; dose band "
                        "is derived, not asserted")
            if overall in RESULTS:
                # Evidence completion can move a settled verdict in
                # either direction. The engine has no monotonicity
                # property that forbids it, and forbidding flips
                # would reward completing evidence in ways that
                # avoid them. Flips are allowed, recorded with
                # their direction, and analysed.
                if pair.get("verdict_flip_direction") != \
                        expected_flip_direction(pair):
                    errors.append(
                        f"{where}: verdict_flip_direction must "
                        "record the direction of any verdict change "
                        "under evidence completion, or null when "
                        "the verdict did not move; settled PASS and "
                        "FAIL verdicts may flip, but the flip is "
                        "logged, never hidden")
            _check_hash(verdict.get("report_hash"), f"{where}.verdict.report_hash", errors)
            freeze = verdict.get("freeze_hash")
            _check_hash(freeze, f"{where}.verdict.freeze_hash", errors)
            if isinstance(freeze, str) and HASH_RE.match(freeze):
                if freeze != verdict_freeze_hash(
                    pair, data.get("protocol_hash"), frame_hash, data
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
            locator = proof.get("proof_locator")
            if not isinstance(locator, str) \
                    or not REGISTRATION_URL_RE.match(locator):
                errors.append(
                    f"{where}: freeze_proof.proof_locator must be "
                    "the https address where the public freeze proof "
                    "can be checked. A hash with no locator is not "
                    "public proof")
            elif proof_type == "git_commit" and isinstance(
                    proof_hash, str) \
                    and not locator.rstrip("/").endswith(proof_hash):
                errors.append(
                    f"{where}: git freeze proof locator must end "
                    "with the proof commit hash, so the locator "
                    "names this commit and not a moving branch")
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
                if excluded_at is not None and frame_frozen_at is not None \
                        and excluded_at < frame_frozen_at:
                    errors.append(
                        f"{where}: exclusion predates the frozen frame")
                if excluded_at is not None and recorded_at is not None:
                    if exclusion.get("stage") == \
                            "after_verdict_before_outcome" \
                            and excluded_at <= recorded_at:
                        errors.append(
                            f"{where}: exclusion after the verdict "
                            "must be timestamped after verdict "
                            "recorded_at")
                    if exclusion.get("stage") == "before_verdict" \
                            and excluded_at >= recorded_at:
                        errors.append(
                            f"{where}: exclusion staged before_verdict "
                            "must be timestamped before verdict "
                            "recorded_at")
                _check_hash(exclusion.get("exclusion_hash"),
                            f"{where}.exclusion.exclusion_hash", errors)
                if exclusion.get("exclusion_hash") != exclusion_hash(pair):
                    errors.append(
                        f"{where}: exclusion_hash does not match the "
                        "exclusion and frozen verdict; exclusions "
                        "are hashed so they cannot be edited later")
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
        if outcome.get("reference_feature_route") \
                != REFERENCE_FEATURE_ROUTE:
            errors.append(
                f"{where}: outcome.reference_feature_route is "
                f"fixed to {REFERENCE_FEATURE_ROUTE!r}; the feature "
                "set is part of the estimand and is not analyst "
                "chosen per pair")
        if outcome.get("reference_feature_count") \
                != REFERENCE_FEATURE_COUNT:
            errors.append(
                f"{where}: outcome.reference_feature_count is "
                f"fixed to {REFERENCE_FEATURE_COUNT}")
        expected_names_hash = "sha256:" + hashlib.sha256(
            "\n".join(f"x_pc{index:02d}"
                      for index in range(1, 51)).encode("utf-8")
        ).hexdigest()
        if outcome.get("reference_feature_names_hash") \
                != expected_names_hash:
            errors.append(
                f"{where}: outcome.reference_feature_names_hash "
                "does not match x_pc01 to x_pc50; the recorded "
                "feature set is not the frozen route")
        if pair.get("operation") == "direct_embedding_comparison":
            dimension = outcome.get("embedding_dimension")
            if not _is_int(dimension) or not 1 <= dimension <= 100000:
                errors.append(
                    f"{where}: outcome.embedding_dimension must be "
                    "a positive integer for the embedding route")
            _check_hash(outcome.get("embedding_names_hash"),
                        f"{where}.outcome.embedding_names_hash",
                        errors)
        elif outcome.get("embedding_dimension") is not None \
                or outcome.get("embedding_names_hash") is not None:
            errors.append(
                f"{where}: embedding dimension and names hash "
                "must be null outside the embedding route")
        _check_hash(outcome.get("outcome_input_hash"),
                    f"{where}.outcome.outcome_input_hash", errors)
        library = outcome.get("numeric_library_version")
        if not isinstance(library, str) \
                or not NUMERIC_LIBRARY_RE.match(library):
            errors.append(
                f"{where}: outcome.numeric_library_version must "
                "record the numpy and scipy versions that fitted "
                "the reference, like numpy-1.26.4+scipy-1.11.4")
        if outcome.get("majority_label_set_rule") \
                != MAJORITY_LABEL_SET_RULE:
            errors.append(
                f"{where}: outcome.majority_label_set_rule is "
                f"fixed to {MAJORITY_LABEL_SET_RULE!r}; labels "
                "invented by transfer or reference do not enter "
                "the majority baseline label set")
        if outcome.get("paired_heldout_donors") is not True:
            errors.append(
                f"{where}: outcome.paired_heldout_donors must be true; "
                "transfer and reference use identical held-out donors"
            )
        if outcome.get("n_folds") != N_FOLDS or not _is_int(outcome.get("n_folds")):
            errors.append(f"{where}: outcome.n_folds is fixed to {N_FOLDS}")
        n_donors = outcome.get("n_donors")
        if not _is_int(n_donors) or not MIN_DONORS <= n_donors <= MAX_DONORS:
            errors.append(
                f"{where}: outcome.n_donors must be an integer "
                f"between {MIN_DONORS} and {MAX_DONORS}; below "
                f"{MIN_DONORS} donors the degradation noise is large "
                "against the 0.05 floor, and counts above the "
                "ceiling are not plausible for this design"
            )
        removed = outcome.get("n_donors_removed_low_cells")
        if not _is_int(removed) or not 0 <= removed <= 10000:
            errors.append(
                f"{where}: outcome.n_donors_removed_low_cells must "
                "be an integer between 0 and 10000")
        min_cells = outcome.get("min_cells_per_donor")
        if not _is_int(min_cells) or not MIN_CELLS_PER_DONOR \
                <= min_cells <= MAX_MIN_CELLS_PER_DONOR:
            errors.append(
                f"{where}: outcome.min_cells_per_donor must be an "
                f"integer between {MIN_CELLS_PER_DONOR} and "
                f"{MAX_MIN_CELLS_PER_DONOR}"
            )
        n_cells = outcome.get("n_cells_total")
        if not _is_int(n_cells) or (
                _is_int(n_donors) and _is_int(min_cells)
                and not n_donors * min_cells <= n_cells
                <= n_donors * 200000):
            errors.append(
                f"{where}: outcome.n_cells_total is inconsistent "
                "with the donor count and minimum cells per donor")
        n_classes = outcome.get("n_classes")
        if not _is_int(n_classes) or not MIN_CLASSES <= n_classes <= MAX_CLASSES:
            errors.append(
                f"{where}: outcome.n_classes must be an integer "
                f"between {MIN_CLASSES} and {MAX_CLASSES}"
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
            flag = outcome.get("material_failure")
            if not isinstance(flag, bool):
                errors.append(
                    f"{where}: outcome.material_failure must be true "
                    "or false")
            elif flag != (numbers["degradation"] >= MATERIALITY_THRESHOLD):
                errors.append(
                    f"{where}: material_failure inconsistent with "
                    f"degradation and the fixed "
                    f"{MATERIALITY_THRESHOLD} threshold")
            advantage = outcome.get("transfer_advantage")
            if not _is_number(advantage) or abs(
                    float(advantage) + numbers["degradation"]) > 1e-9:
                errors.append(
                    f"{where}: transfer_advantage must equal "
                    "transfer minus reference, the negative of "
                    "degradation; it is descriptive only and is not "
                    "the optimism outcome")
        if "within_cohort_reference" in numbers \
                and "majority_baseline_macro_f1" in numbers:
            expected_near = (
                numbers["within_cohort_reference"]
                <= numbers["majority_baseline_macro_f1"] + NEAR_CHANCE_MARGIN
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
        if "within_cohort_reference" in numbers:
            too_high = outcome.get("reference_too_high")
            expected_high = (
                numbers["within_cohort_reference"] > REFERENCE_CEILING)
            if not isinstance(too_high, bool) or too_high != expected_high:
                errors.append(
                    f"{where}: reference_too_high must record "
                    f"whether the reference exceeds "
                    f"{REFERENCE_CEILING}, where a 0.05 loss has "
                    "almost no headroom to occur in")
        # Donor-level values let the validator recompute the means
        # and interval instead of trusting the aggregates.
        donor_lists = {}
        for field, aggregate in (
                ("donor_reference_macro_f1", "within_cohort_reference"),
                ("donor_transfer_macro_f1", "transfer_performance"),
                ("donor_majority_macro_f1", "majority_baseline_macro_f1")):
            values = outcome.get(field)
            if not isinstance(values, list) or (
                    _is_int(n_donors) and len(values) != n_donors):
                errors.append(
                    f"{where}: outcome.{field} must list one value "
                    "per eligible donor, without donor identifiers")
                continue
            if any(not _is_number(v) or not 0.0 <= float(v) <= 1.0
                   for v in values):
                errors.append(
                    f"{where}: outcome.{field} values must lie in "
                    "[0, 1]")
                continue
            donor_lists[field] = [float(v) for v in values]
            if aggregate in numbers and abs(
                    sum(donor_lists[field]) / len(values)
                    - numbers[aggregate]) > 1e-9:
                errors.append(
                    f"{where}: outcome.{aggregate} does not equal "
                    f"the mean of {field}")
        if "donor_reference_macro_f1" in donor_lists \
                and "donor_transfer_macro_f1" in donor_lists \
                and "degradation" in numbers:
            donor_degradation = [
                r - t for r, t in zip(donor_lists["donor_reference_macro_f1"],
                                      donor_lists["donor_transfer_macro_f1"])]
            low, high = bootstrap_ci(donor_degradation)
            if "degradation_ci_low" in numbers and (
                    abs(numbers["degradation_ci_low"] - low) > 1e-9
                    or abs(numbers["degradation_ci_high"] - high) > 1e-9):
                errors.append(
                    f"{where}: degradation interval does not match "
                    "the donor bootstrap recomputed from the "
                    "donor-level values; the interval must contain "
                    "the estimate and carry the recorded precision")
        # Clean contrast. The estimand is the undiluted
        # overlap-minus-clean difference. The diluted gap, transfer
        # on all donors minus transfer on clean donors, equals the
        # overlap fraction times that difference, so thresholding
        # the diluted gap would mostly test how much overlap there
        # was. Both gaps are recorded and the undiluted gap is
        # recomputed. It is null, never false, when the clean
        # subset is missing or overlap is too small to estimate it.
        clean_transfer = outcome.get("clean_transfer_performance")
        clean_n = outcome.get("clean_n_donors")
        overlap = outcome.get("overlap_donor_fraction")
        overlap_transfer = outcome.get("overlap_transfer_performance")
        diluted_gap = outcome.get("diluted_optimism_gap")
        gap = outcome.get("optimism_gap")
        material_optimism = outcome.get("material_optimism")
        if clean_n is None:
            if clean_transfer is not None or gap is not None \
                    or diluted_gap is not None \
                    or overlap_transfer is not None \
                    or material_optimism is not None \
                    or overlap is not None:
                errors.append(
                    f"{where}: without clean donor records the clean "
                    "contrast fields must all be null; missing clean "
                    "evidence is not a negative optimism result")
        else:
            if not _is_int(clean_n) or not 0 <= clean_n \
                    or (_is_int(n_donors) and clean_n > n_donors):
                errors.append(
                    f"{where}: clean_n_donors must be an integer "
                    "between 0 and n_donors")
            if not _is_number(overlap) or not 0.0 <= float(overlap) <= 1.0 \
                    or (_is_int(clean_n) and _is_int(n_donors)
                        and n_donors
                        and abs(float(overlap)
                                - (1.0 - clean_n / n_donors)) > 1e-9):
                errors.append(
                    f"{where}: overlap_donor_fraction must equal "
                    "one minus clean donors over eligible donors")
            if _is_int(clean_n) and clean_n >= MIN_CLEAN_DONORS:
                if not _is_number(clean_transfer) \
                        or not 0.0 <= float(clean_transfer) <= 1.0:
                    errors.append(
                        f"{where}: clean_transfer_performance must "
                        "be a number in [0, 1] when at least 10 "
                        "clean donors exist")
                elif "transfer_performance" in numbers \
                        and _is_int(n_donors):
                    expected_diluted = (
                        numbers["transfer_performance"]
                        - float(clean_transfer))
                    if not _is_number(diluted_gap) or abs(
                            float(diluted_gap)
                            - expected_diluted) > 1e-9:
                        errors.append(
                            f"{where}: diluted_optimism_gap must "
                            "equal transfer on all donors minus "
                            "transfer on verified clean donors")
                    overlap_n = n_donors - clean_n
                    if overlap_n > 0:
                        expected_overlap_transfer = (
                            n_donors * numbers["transfer_performance"]
                            - clean_n * float(clean_transfer)) / overlap_n
                        if not _is_number(overlap_transfer) or not \
                                0.0 <= float(overlap_transfer) <= 1.0 \
                                or abs(float(overlap_transfer)
                                       - expected_overlap_transfer) > 1e-9:
                            errors.append(
                                f"{where}: "
                                "overlap_transfer_performance must "
                                "match the donor-weighted mean over "
                                "overlapping donors")
                    elif overlap_transfer is not None:
                        errors.append(
                            f"{where}: with no overlapping donors "
                            "overlap_transfer_performance must be null")
                    estimable = (
                        overlap_n >= MIN_OVERLAP_DONORS
                        and _is_number(overlap)
                        and float(overlap) >= MIN_OVERLAP_FRACTION)
                    if estimable:
                        expected_gap = expected_diluted / float(overlap)
                        if not _is_number(gap) or abs(
                                float(gap) - expected_gap) > 1e-9:
                            errors.append(
                                f"{where}: optimism_gap must equal "
                                "the diluted gap divided by the "
                                "overlap fraction, the undiluted "
                                "overlap-minus-clean difference")
                        elif not isinstance(material_optimism, bool) \
                                or material_optimism != (
                                    float(gap)
                                    >= MATERIALITY_THRESHOLD):
                            errors.append(
                                f"{where}: material_optimism must "
                                "record whether the undiluted clean "
                                "contrast gap reaches "
                                f"{MATERIALITY_THRESHOLD}; beating "
                                "the logistic reference is not "
                                "material optimism")
                    elif gap is not None or material_optimism is not None:
                        errors.append(
                            f"{where}: overlap below "
                            f"{MIN_OVERLAP_FRACTION} of donors or "
                            f"fewer than {MIN_OVERLAP_DONORS} "
                            "overlapping donors cannot support the "
                            "undiluted contrast, so optimism_gap "
                            "and material_optimism must be null "
                            "and the contrast inconclusive")
            elif clean_transfer is not None or gap is not None \
                    or diluted_gap is not None \
                    or overlap_transfer is not None \
                    or material_optimism is not None:
                errors.append(
                    f"{where}: fewer than 10 clean donors cannot "
                    "support a clean contrast, so its fields must "
                    "be null")
        # Reproducibility is derived from the blinded rerun record,
        # not asserted as a bare boolean.
        rerun_overall = outcome.get("rerun_overall")
        if rerun_overall not in RESULTS:
            errors.append(
                f"{where}: rerun_overall must be PASS, FAIL or UNKNOWN")
        for field in ("rerun_gates_match", "rerun_evidence_hash_match"):
            if not isinstance(outcome.get(field), bool):
                errors.append(f"{where}: outcome.{field} must be true or false")
        for field in ("rerun_report_hash", "rerun_procedure_hash"):
            _check_hash(outcome.get(field), f"{where}.outcome.{field}",
                        errors)
        frozen_overall = (pair.get("verdict") or {}).get("overall")
        expected_repro = bool(
            rerun_overall != frozen_overall
            or outcome.get("rerun_gates_match") is not True
            or outcome.get("rerun_evidence_hash_match") is not True)
        if outcome.get("reproducibility_failure") != expected_repro:
            errors.append(
                f"{where}: reproducibility_failure does not match "
                "the rerun record; it is derived from the rerun "
                "overall, gate match and evidence hash match")
        _check_hash(
            outcome.get("outcome_script_hash"),
            f"{where}.outcome.outcome_script_hash",
            errors,
        )
        if outcome.get("outcome_script_hash") != outcome_script_hash:
            errors.append(
                f"{where}: outcome was not measured with the frozen "
                "outcome script recorded in the registry")
        if outcome.get("outcome_script_version") != OUTCOME_SCRIPT_VERSION:
            errors.append(
                f"{where}: outcome_script_version is fixed to "
                f"{OUTCOME_SCRIPT_VERSION!r}")
        if outcome.get("verdict_freeze_hash") != \
                (pair.get("verdict") or {}).get("freeze_hash"):
            errors.append(
                f"{where}: verdict_freeze_hash does not tie this "
                "outcome to the frozen verdict it belongs to")
        _check_hash(outcome.get("outcome_hash"),
                    f"{where}.outcome.outcome_hash", errors)
        if outcome.get("outcome_hash") != outcome_hash(outcome):
            errors.append(
                f"{where}: outcome_hash does not match the outcome "
                "contents; outcome values were edited after "
                "measurement or never hashed")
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
    for stratum, count in stratum_sampled.items():
        quota = quotas.get(stratum)
        if quota is not None and _is_int(quota.get("sample_quota")) \
                and count > quota["sample_quota"]:
            errors.append(
                f"stratum {stratum} sampled {count} pairs above its "
                f"prespecified quota of {quota['sample_quota']}")
    for stratum, ranks in stratum_ranks_seen.items():
        if sorted(ranks) != list(range(1, len(ranks) + 1)):
            errors.append(
                f"stratum {stratum} sampled ranks {sorted(ranks)} "
                "are not a prefix of the hash order; pairs cannot "
                "be skipped within a stratum")
    if ordered_frame is not None and pairs:
        sampled_ranks = {pair.get("hash_order_rank") for pair in pairs
                         if isinstance(pair, dict)}
        integer_ranks = [r for r in sampled_ranks if _is_int(r)]
        if integer_ranks:
            # Sampling walks the global hash order and takes a pair
            # while its stratum quota is unfilled. Every
            # quota-eligible frame pair at or before the last
            # sampled rank must therefore be in the registry.
            taken: dict[tuple, int] = {}
            expected_sampled = set()
            for entry in ordered_frame:
                if entry["_rank"] > max(integer_ranks):
                    break
                quota = quotas.get(entry["_stratum"]) or {}
                limit = quota.get("sample_quota")
                if _is_int(limit) and taken.get(entry["_stratum"], 0) < limit:
                    expected_sampled.add(entry["_rank"])
                    taken[entry["_stratum"]] = \
                        taken.get(entry["_stratum"], 0) + 1
            if expected_sampled != set(integer_ranks):
                errors.append(
                    "sampled pairs are not the hash-order prefix "
                    "under the stratum quotas; cherry-picked ranks "
                    "or skipped pairs break the sampling rule")
    combined_pairs = [pair for pair, _ext in all_pairs
                      if isinstance(pair, dict)]
    primary_expected = expected_primary_analysis_set(combined_pairs)
    for pair in combined_pairs:
        if not isinstance(pair, dict):
            continue
        outcome = pair.get("outcome")
        if not isinstance(outcome, dict):
            continue
        where = f"pair {pair.get('pair_id')}"
        expected_in, expected_reason = primary_expected.get(
            pair.get("pair_id"), (False, "not_primary_population"))
        if outcome.get("primary_analysis_set") is not expected_in \
                or outcome.get("primary_overflow_reason") != expected_reason:
            errors.append(
                f"{where}: primary analysis set membership does not "
                "match the first 23 per group by hash order under "
                "the contract and reuse caps; overflow pairs are "
                "recorded with their reason, not dropped or "
                "promoted after outcomes are seen")
    outcome_times = []
    for pair in combined_pairs:
        if isinstance(pair, dict) and isinstance(pair.get("outcome"), dict):
            measured = _parse_timestamp(pair["outcome"].get("measured_at"))
            if measured is not None:
                outcome_times.append(measured)
    for index, amendment in enumerate(amendments):
        if not isinstance(amendment, dict):
            continue
        recorded = _parse_timestamp(amendment.get("recorded_at"))
        if recorded is None:
            continue
        if amendment.get("outcomes_seen_before") is False and any(
                t < recorded for t in outcome_times):
            errors.append(
                f"amendments[{index}]: outcomes were measured "
                "before this amendment, so outcomes_seen_before "
                "cannot be false")
    if git_repo is not None:
        _verify_git_proofs(data, git_repo, errors)
    report = data.get("unmeasurable_fail_report")
    if not isinstance(report, dict):
        errors.append(
            "unmeasurable_fail_report object is required; sampled "
            "FAIL pairs with no measurable outcome are reported "
            "with the same prominence as the primary result, "
            "because replacement sampling selects the analysed "
            "FAIL group toward measurable failures")
    else:
        _check_unknown(report, UNMEASURABLE_REPORT_FIELDS,
                       "unmeasurable_fail_report", errors)
        expected_report = unmeasurable_fail_report(combined_pairs)
        rate_matches = (
            report.get("unmeasurable_rate") is None
            and expected_report["unmeasurable_rate"] is None) or (
            _is_number(report.get("unmeasurable_rate"))
            and expected_report["unmeasurable_rate"] is not None
            and abs(float(report["unmeasurable_rate"])
                    - expected_report["unmeasurable_rate"]) <= 1e-9)
        if report.get("sampled_primary_fail_pairs") != \
                expected_report["sampled_primary_fail_pairs"] \
                or report.get("unmeasurable_primary_fail_pairs") != \
                expected_report["unmeasurable_primary_fail_pairs"] \
                or not rate_matches \
                or report.get("primary_result_flag") != \
                expected_report["primary_result_flag"]:
            errors.append(
                "unmeasurable_fail_report does not match the "
                "sampled pairs; the unmeasurable FAIL count and "
                "rate are derived, and a rate above "
                f"{UNMEASURABLE_FAIL_RATE_BOUND} flags the primary "
                "result selected_inconclusive")
    for field, counts in (("cohort_hash", cohort_counts),
                          ("artifact_hash", artifact_counts)):
        for value, count in counts.items():
            if count > MAX_PAIRS_PER_HASH:
                errors.append(
                    f"{field} {value} appears in {count} pairs; the "
                    f"protocol caps reuse at {MAX_PAIRS_PER_HASH} pairs"
                )
    return errors


def _reject_duplicate_keys(pairs_list: list) -> dict:
    data: dict = {}
    for key, value in pairs_list:
        if key in data:
            raise ValueError(f"duplicate JSON key {key!r}")
        data[key] = value
    return data


def _load(path: str) -> object:
    return json.loads(Path(path).read_text(encoding="utf-8"),
                      object_pairs_hook=_reject_duplicate_keys)


def _load_frame(path: str) -> list:
    data = _load(path)
    if isinstance(data, dict):
        entries = data.get("frame_entries")
        # A frame template may carry a synthetic notice beside the
        # entries so the file labels itself. The notice is not part
        # of the frame hash, which covers the entries only.
        if not set(data) <= {"frame_entries", "_template_notice"} \
                or not isinstance(entries, list) \
                or ("_template_notice" in data
                    and not isinstance(data["_template_notice"], str)):
            raise ValueError(
                "frame file must be an object holding frame_entries "
                "and optionally a _template_notice string, or a bare "
                "list of entries")
        return entries
    if isinstance(data, list):
        return data
    raise ValueError("frame file must hold a list of frame entries")


def _find_pair(data: object, pair_id: str) -> dict | None:
    pairs = []
    if isinstance(data, dict):
        pairs = list(data.get("pairs", [])) \
            + list(data.get("external_pairs", []))
    for pair in pairs:
        if isinstance(pair, dict) and pair.get("pair_id") == pair_id:
            return pair
    return None


def main(argv: list[str]) -> int:
    if len(argv) >= 3 and argv[1] == "validate":
        options = {}
        rest = argv[3:]
        while rest:
            if len(rest) < 2 or rest[0] not in (
                    "--protocol", "--outcome-script", "--frame",
                    "--git-repo"):
                print(__doc__, file=sys.stderr)
                return 2
            options[rest[0]] = rest[1]
            rest = rest[2:]
        missing = [flag for flag in
                   ("--protocol", "--outcome-script", "--frame")
                   if flag not in options]
        if missing:
            print(
                "invalid input: validate requires "
                + ", ".join(missing)
                + ". A registry that only agrees with itself does "
                "not prove provenance.",
                file=sys.stderr)
            return 2
        try:
            protocol_bytes = Path(options["--protocol"]).read_bytes()
            outcome_script_bytes = Path(
                options["--outcome-script"]).read_bytes()
            frame_entries = _load_frame(options["--frame"])
            data = _load(argv[2])
        except (OSError, ValueError) as exc:
            print(f"invalid input: {exc}", file=sys.stderr)
            return 2
        errors = validate_registry(
            data, protocol_bytes, outcome_script_bytes, frame_entries,
            options.get("--git-repo"))
        if errors:
            for error in errors:
                print(f"ERROR: {error}")
            print(f"{len(errors)} validation error(s)")
            return 10
        pairs = []
        if isinstance(data, dict):
            pairs = list(data.get("pairs", [])) \
                + list(data.get("external_pairs", []))
        measured = sum(1 for p in pairs if isinstance(p, dict) and p.get("outcome"))
        print(
            f"valid registry: {len(pairs)} pair(s), {measured} with outcome, "
            f"{len(pairs) - measured} awaiting outcome"
        )
        return 0
    if len(argv) == 4 and argv[1] in (
            "hash-verdict", "hash-outcome", "hash-exclusion"):
        try:
            data = _load(argv[2])
        except (OSError, ValueError) as exc:
            print(f"invalid input: {exc}", file=sys.stderr)
            return 2
        pair = _find_pair(data, argv[3])
        if pair is None:
            print(f"invalid input: no pair with id {argv[3]}",
                  file=sys.stderr)
            return 2
        if argv[1] == "hash-verdict":
            frame = data.get("frame", {}) if isinstance(data, dict) else {}
            print(verdict_freeze_hash(
                pair,
                data.get("protocol_hash") if isinstance(data, dict) else None,
                frame.get("frame_hash") if isinstance(frame, dict) else None,
                data if isinstance(data, dict) else None,
            ))
        elif argv[1] == "hash-outcome":
            outcome = pair.get("outcome")
            if not isinstance(outcome, dict):
                print("invalid input: pair has no outcome",
                      file=sys.stderr)
                return 2
            print(outcome_hash(outcome))
        else:
            if not isinstance(pair.get("exclusion"), dict):
                print("invalid input: pair has no exclusion",
                      file=sys.stderr)
                return 2
            print(exclusion_hash(pair))
        return 0
    if len(argv) == 3 and argv[1] == "hash-frame":
        try:
            entries = _load_frame(argv[2])
        except (OSError, ValueError) as exc:
            print(f"invalid input: {exc}", file=sys.stderr)
            return 2
        print(frame_hash_of(entries))
        print(f"frame_size {len(entries)}")
        return 0
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
