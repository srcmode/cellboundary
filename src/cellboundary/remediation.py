"""Guided remediation for UNKNOWN Transfer Preflight gates.

UNKNOWN is a blocking state. It means the recorded evidence does not
carry the proof a gate needs, and this module never fills that gap
from counts, memory, heuristics, or assumptions. It only turns the
missing information and corrective actions already recorded in a
report into a grouped, concrete next-step list.

Only gate names, missing-information field names, and corrective
actions from the report are shown. Findings, details, and evidence
references are not echoed, so a redacted report stays redacted.
Disposition fields come from a sidecar the caller supplies, and
those fields are shown back to the caller.
"""

from __future__ import annotations

import json
import re
import unicodedata
from collections.abc import Mapping
from datetime import date
from typing import Any

from .evidence_integrity import (
    COMPATIBLE_SCOPE, PASS_SCOPE, VERIFIED_SCOPE,
    _is_placeholder_identity, _normalise_identity)

# Category order is fixed so output is deterministic.
CATEGORIES = (
    "Cohort metadata",
    "Checkpoint identity",
    "Gene vocabulary",
    "Preprocessing and input scale",
    "Labels and label definitions",
    "Donor partitions",
    "Batch structure",
    "Stability evidence",
    "Pretraining-overlap evidence",
    "Artifact compatibility",
)

# Per gate: category, why the value is not inferred, the exact
# evidence input that resolves it, and the next action to take.
GATE_GUIDANCE: dict[str, dict[str, str]] = {
    "manifest_completeness": {
        "category": "Cohort metadata",
        "why_not_inferred": (
            "A missing manifest field is missing provenance. Guessing "
            "it would manufacture the record the gate exists to check."
        ),
        "evidence_input": (
            "The missing fields named below, recorded in the manifest "
            "from source records (dataset, organism, provenance, "
            "artifact identity)."
        ),
        "next_action": (
            "Fill the named fields from source records, rebuild the "
            "manifest with `cellboundary manifest` or `cellboundary "
            "auto`, then re-run preflight."
        ),
    },
    "cell_identity": {
        "category": "Cohort metadata",
        "why_not_inferred": (
            "Cell identity cannot be inferred from cell counts or row "
            "order. Two artifacts with the same shape may hold "
            "different cells."
        ),
        "evidence_input": (
            "Recorded cell identifiers for both artifacts in the "
            "manifest `cells.ids` field. Hashed identifiers are fine."
        ),
        "next_action": (
            "Record cell identifiers from the source artifacts "
            "(hashed if needed) and re-run preflight."
        ),
    },
    "gene_vocabulary": {
        "category": "Gene vocabulary",
        "why_not_inferred": (
            "Exact gene overlap needs the checkpoint vocabulary. No "
            "vocabulary list is bundled or invented, and symbol "
            "similarity is not overlap proof."
        ),
        "evidence_input": (
            "The checkpoint vocabulary file from your own copy of the "
            "model, plus the cohort gene identifiers and namespace "
            "in the manifest `genes` fields."
        ),
        "next_action": (
            "Re-run inspect with `--checkpoint-vocab vocab.json` "
            "(add `--vocabulary-version` and "
            "`--checkpoint-vocab-complete` only when source evidence "
            "supports them), or record both vocabularies in the "
            "manifests and re-run preflight."
        ),
    },
    "input_scale": {
        "category": "Preprocessing and input scale",
        "why_not_inferred": (
            "Input scale is never inferred from count values. Raw, "
            "normalized, log, and binned inputs can look similar "
            "after the fact."
        ),
        "evidence_input": (
            "The documented cohort input scale from preprocessing "
            "records, in the manifest `preprocessing.input_scale` "
            "field."
        ),
        "next_action": (
            "Re-run inspect with `--input-scale <documented scale>` "
            "and `--preprocessing-step` for each recorded step, or "
            "record them in the manifest and re-run preflight."
        ),
    },
    "checkpoint": {
        "category": "Checkpoint identity",
        "why_not_inferred": (
            "Agreement between two recorded manifests does not prove "
            "the actual checkpoint is the one named. Identity needs "
            "checkpoint evidence, not a matching label."
        ),
        "evidence_input": (
            "Checkpoint config, vocabulary, or file evidence from "
            "your own copy of the model. Files are hashed as bytes, "
            "weights and code are never loaded."
        ),
        "next_action": (
            "Re-run inspect with `--checkpoint-config config.json`, "
            "`--checkpoint-vocab vocab.json`, or "
            "`--checkpoint-file <local checkpoint file>` as "
            "available, then re-check this gate."
        ),
    },
    "truncation": {
        "category": "Preprocessing and input scale",
        "why_not_inferred": (
            "Truncation exposure depends on detected genes per cell "
            "against the checkpoint token limit. It cannot be read "
            "off the embedding shape."
        ),
        "evidence_input": (
            "Detected genes per cell metadata, the checkpoint "
            "sequence limit, truncated cell count, and label-flip "
            "evidence in the manifest `truncation` fields."
        ),
        "next_action": (
            "Record a detected-genes column (inspect auto-detects "
            "common names, or pass `--genes-per-cell-column`) and "
            "the truncation record, then re-run."
        ),
    },
    "label_compatibility": {
        "category": "Labels and label definitions",
        "why_not_inferred": (
            "Matching label names do not prove matching biological "
            "meanings. Definitions and mapping versions are the "
            "evidence, not the strings."
        ),
        "evidence_input": (
            "Label vocabulary, definitions, and mapping version for "
            "both sides in the manifest `labels` fields."
        ),
        "next_action": (
            "Record label definitions and the mapping version from "
            "source annotation records for both artifacts, then "
            "re-run preflight."
        ),
    },
    "label_rejection": {
        "category": "Labels and label definitions",
        "why_not_inferred": (
            "Whether unlisted labels are rejected, and how, is a "
            "property of the saved artifact. It is not assumed from "
            "the label vocabulary."
        ),
        "evidence_input": (
            "The rejection record in the manifest "
            "`labels.rejection` fields: supported or not, and the "
            "method."
        ),
        "next_action": (
            "Record the rejection behaviour from the artifact "
            "documentation or evaluation record, then re-run "
            "preflight."
        ),
    },
    "donor_leakage": {
        "category": "Donor partitions",
        "why_not_inferred": (
            "Donor overlap cannot be inferred from cell counts or "
            "split names. It needs donor identifiers per partition."
        ),
        "evidence_input": (
            "Donor identifiers and train/test partitions in the "
            "manifest `cells.donor_ids` and `cells.partitions` "
            "fields. Hashed identifiers are fine."
        ),
        "next_action": (
            "Record donor and partition columns (inspect "
            "auto-detects common names, or pass `--donor-column` "
            "and `--partition-column`), then re-run."
        ),
    },
    "pretraining_overlap": {
        "category": "Pretraining-overlap evidence",
        "why_not_inferred": (
            "A checkpoint trained on public atlases may already "
            "contain this cohort. Absence of a record is not "
            "evidence of absence."
        ),
        "evidence_input": (
            "Cohort-specific pretraining-overlap evidence with a "
            "provenance record, in the manifest "
            "`pretraining_overlap` fields."
        ),
        "next_action": (
            "Supply overlap evidence from the checkpoint training "
            "record or a documented cohort check. Without it, this "
            "gate stays UNKNOWN and blocks PASS."
        ),
    },
    "batch_confounders": {
        "category": "Batch structure",
        "why_not_inferred": (
            "Batch confounding needs the batch-by-group structure. "
            "Correction applied before recording it obscures the "
            "very signal this gate checks."
        ),
        "evidence_input": (
            "Batch and group structure in the manifest `batch` "
            "fields, recorded before correction."
        ),
        "next_action": (
            "Record the batch column (inspect auto-detects common "
            "names, or pass `--batch-column`) and group structure, "
            "then re-run."
        ),
    },
    "stability": {
        "category": "Stability evidence",
        "why_not_inferred": (
            "Stability of a saved artifact is measured, not "
            "assumed. One run cannot prove replicate behaviour."
        ),
        "evidence_input": (
            "Replicate or stability evidence in the manifest "
            "`stability` fields: exact equality, maximum absolute "
            "difference, label flips, replicate count."
        ),
        "next_action": (
            "Record stability evidence from replicate runs of the "
            "saved artifact, then re-run preflight."
        ),
    },
    "artifact_compatibility": {
        "category": "Artifact compatibility",
        "why_not_inferred": (
            "Compatibility is for the named operation. Shape alone "
            "does not prove the artifact kind supports it."
        ),
        "evidence_input": (
            "Artifact kind, shape, and the named operation in the "
            "manifest `artifact` fields and the preflight "
            "`--operation` choice."
        ),
        "next_action": (
            "Record artifact kind and shape from the saved artifact "
            "and confirm the `--operation` names the reuse you "
            "actually intend, then re-run preflight."
        ),
    },
}


# Decision risk if the missing evidence stays missing, where the
# resolving evidence can come from, and a short priority action for
# the compact work queue summary. Wording only. UNKNOWN semantics
# are unchanged and nothing here fills a gap.
GATE_RISK: dict[str, dict[str, str]] = {
    "manifest_completeness": {
        "decision_risk": "The reuse decision would rest on an incomplete record, so a reviewer cannot tell what artifact was approved for what cohort.",
        "resolution_source": "source manifest",
        "priority_action": "Complete the named manifest fields from source records.",
    },
    "cell_identity": {
        "decision_risk": "Rows may be compared across different cells, so agreement or disagreement may be an artifact of misalignment.",
        "resolution_source": "metadata",
        "priority_action": "Record cell identifiers for both artifacts, hashed if needed.",
    },
    "gene_vocabulary": {
        "decision_risk": "Genes outside the checkpoint vocabulary may be silently dropped, so the comparison may not cover the biology claimed.",
        "resolution_source": "evidence file",
        "priority_action": "Supply the checkpoint vocabulary file from your own copy of the model.",
    },
    "input_scale": {
        "decision_risk": "The artifact may receive inputs on a scale it was not built for, so outputs may be distorted before any comparison starts.",
        "resolution_source": "source manifest",
        "priority_action": "Record the cohort input scale from preprocessing provenance.",
    },
    "checkpoint": {
        "decision_risk": "The team may approve reuse of a different checkpoint than the one named in the record.",
        "resolution_source": "evidence file",
        "priority_action": "Add checkpoint identity evidence from your own copy of the model.",
    },
    "truncation": {
        "decision_risk": "Cells above the token limit may lose genes before embedding, so part of the cohort may be represented by truncated inputs.",
        "resolution_source": "metadata",
        "priority_action": "Record detected genes per cell and the truncation record.",
    },
    "label_compatibility": {
        "decision_risk": "Same named labels may mean different biology on each side, so label agreement may be a naming coincidence.",
        "resolution_source": "source manifest",
        "priority_action": "Record label definitions and mapping version for both sides.",
    },
    "label_rejection": {
        "decision_risk": "Unlisted labels may be forced into known classes instead of rejected, hiding cohort differences.",
        "resolution_source": "source manifest",
        "priority_action": "Record the label rejection behaviour from the artifact record.",
    },
    "donor_leakage": {
        "decision_risk": "The same donor may sit on both sides of an evaluation, so performance may reflect donor recognition, not transfer.",
        "resolution_source": "metadata",
        "priority_action": "Add donor separated train and test partitions.",
    },
    "pretraining_overlap": {
        "decision_risk": "The checkpoint may already have seen this cohort in pretraining, so results may not show transfer to unseen data.",
        "resolution_source": "evidence file",
        "priority_action": "Supply pretraining overlap evidence with provenance.",
    },
    "batch_confounders": {
        "decision_risk": "Batch structure may line up with the groups being compared, so a technical effect may read as biology.",
        "resolution_source": "metadata",
        "priority_action": "Record batch and group structure before correction.",
    },
    "stability": {
        "decision_risk": "The saved artifact may not reproduce itself, so the decision may rest on one unstable run.",
        "resolution_source": "new analysis",
        "priority_action": "Record replicate stability evidence for the saved artifact.",
    },
    "artifact_compatibility": {
        "decision_risk": "The artifact kind may not support the named operation, so the reuse may be invalid before evidence quality matters.",
        "resolution_source": "source manifest",
        "priority_action": "Record artifact kind and shape and confirm the named operation.",
    },
}


# Who can actually supply the missing evidence. Part of the UNKNOWN
# queue is not the cohort holder's to fix: reference side fields on a
# built in checkpoint contract belong to the checkpoint publisher or
# the maintainer, pretraining overlap belongs to whoever holds the
# training record, and stability may need new analysis by the
# artifact producer. Naming the owner stops a user chasing fields
# they cannot supply, and says plainly when an item may stay
# UNKNOWN because no source record exists.
OWNER_YOU = "you, the candidate cohort or artifact holder"
OWNER_REFERENCE = (
    "the reference side holder, meaning the checkpoint publisher "
    "or the maintainer for a built in contract")
OWNER_THIRD_PARTY = (
    "the checkpoint publisher or another third party holding "
    "the source record")
OWNER_PRODUCER = (
    "the artifact producer, and it may need new analysis")

OWNER_ORDER = (OWNER_YOU, OWNER_REFERENCE, OWNER_THIRD_PARTY,
               OWNER_PRODUCER)


def owner_for_missing(gate: str, field: str) -> tuple[str, str]:
    """Owner and resolvability for one missing information field."""
    if gate == "pretraining_overlap" or "pretraining_overlap" in field:
        return (OWNER_THIRD_PARTY,
                "third party. It may stay UNKNOWN permanently if "
                "no training record exists")
    if gate == "stability" or field.endswith(".stability"):
        return (OWNER_PRODUCER,
                "resolvable only if replicate evidence exists or "
                "is produced")
    if "gate_evidence" in field:
        return (OWNER_REFERENCE,
                "not fixable from your cohort file")
    if field.startswith("reference."):
        return (OWNER_REFERENCE,
                "not fixable from your cohort file")
    if field.startswith("candidate."):
        return (OWNER_YOU, "resolvable from your source records")
    if gate in ("gene_vocabulary", "checkpoint"):
        return (OWNER_YOU,
                "resolvable from your own copy of the model")
    return (OWNER_YOU, "resolvable from your source records")


def gate_owners(gate: str, missing: list[str]) -> list[dict[str, Any]]:
    """Missing fields grouped by owner, in fixed owner order."""
    grouped: dict[str, dict[str, Any]] = {}
    for field in missing or ["not named in report"]:
        owner, resolvability = owner_for_missing(gate, field)
        entry = grouped.setdefault(owner, {
            "owner": owner,
            "missing": [],
            "resolvability": resolvability,
        })
        entry["missing"].append(field)
    return [grouped[owner] for owner in OWNER_ORDER if owner in grouped]


def owner_summary(items: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """UNKNOWN missing field counts by owner across all gates.

    The same field can block several gates. missing_fields counts
    each field once per owner so the queue size is honest.
    field_mentions keeps the raw per gate total for anyone who
    wants to see how often fields repeat.
    """
    counts: dict[str, dict[str, Any]] = {}
    seen: dict[str, set[str]] = {}
    for item in items:
        for entry in item["owners"]:
            summary = counts.setdefault(entry["owner"], {
                "owner": entry["owner"],
                "missing_fields": 0,
                "unique_missing_fields": 0,
                "field_mentions": 0,
                "gates": [],
                "resolvability": entry["resolvability"],
            })
            fields = seen.setdefault(entry["owner"], set())
            fields.update(entry["missing"])
            summary["missing_fields"] = len(fields)
            summary["unique_missing_fields"] = len(fields)
            summary["field_mentions"] += len(entry["missing"])
            if item["gate"] not in summary["gates"]:
                summary["gates"].append(item["gate"])
    return [counts[owner] for owner in OWNER_ORDER if owner in counts]


SOURCE_RECORD_LABELS = {
    "dataset": "dataset record",
    "cells": "cell and donor record",
    "genes": "gene vocabulary record",
    "labels": "label record",
    "batch": "batch table",
    "preprocessing": "preprocessing record",
    "truncation": "truncation measurement",
    "model": "checkpoint identity record",
    "pretraining_overlap": "pretraining overlap record",
    "stability": "stability evidence",
    "artifact": "artifact record",
}


def source_records(items: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Missing fields grouped by the source record that supplies them.

    Forty four flat field names read as forty four jobs. In practice
    one dataset record, one label record and one batch table supply
    most of them. Grouping by record shows the real work queue
    without dropping or renaming any field. Counts count each field
    once per record.
    """
    grouped: dict[str, dict[str, Any]] = {}
    for item in items:
        for entry in item["owners"]:
            for field in entry["missing"]:
                parts = field.split(".")
                side = parts[0] if parts else "candidate"
                section = parts[1] if len(parts) > 1 else parts[0]
                label = SOURCE_RECORD_LABELS.get(
                    section, section.replace("_", " ") + " record")
                key = f"{side}.{section}"
                record = grouped.setdefault(key, {
                    "record": key,
                    "label": f"{side} {label}",
                    "owner": entry["owner"],
                    "fields": [],
                    "gates": [],
                })
                if field not in record["fields"]:
                    record["fields"].append(field)
                if item["gate"] not in record["gates"]:
                    record["gates"].append(item["gate"])
    records = sorted(
        grouped.values(),
        key=lambda record: (-len(record["fields"]), record["record"]))
    for record in records:
        record["fields"].sort()
        record["field_count"] = len(record["fields"])
    return records


def _clean_text(value: Any) -> str | None:
    if isinstance(value, str) and value.strip():
        return value.strip()
    return None


# Fields an approved waiver record must carry. The record binds the
# acceptance to one artifact, one cohort, one operation and one
# report, and it separates the person asking from the person
# approving. Anything missing leaves the gate blocking.
WAIVER_RECORD_FIELDS = (
    "owner", "requester", "approver", "waiver_reason", "decided_on",
    "expiry", "artifact_id", "cohort_id", "operation",
    "report_run_id",
)

# A waiver is a short lived acceptance, not a permanent exemption.
# Expiry may be at most this many days after the decision date. A
# year 9999 expiry is rejected, not honoured.
WAIVER_MAX_DAYS = 180

# Identity strings that carry no identity. A waiver signed by test,
# admin, or x records nobody accepting anything.
_PLACEHOLDER_IDENTITIES = {
    "test", "admin", "administrator", "x", "xx", "xxx", "tbd",
    "todo", "unknown", "none", "n/a", "na", "user", "owner",
    "approver", "requester", "name", "placeholder", "example",
    "foo", "bar", "aaa", "abc", "me", "someone", "anyone",
    "unassigned", "system", "root", "default",
}


def _identity_error(name: str, value: str | None) -> str | None:
    """Error text when a waiver identity is trivial or placeholder.

    Spelling variants do not rescue a placeholder. Test1, admin2,
    a zero width space inside the name, or a confusable letter
    standing in for a Latin one all normalise to the placeholder.
    """
    if value is None:
        return None
    text = value.strip()
    if not any(char.isalpha() for char in text) \
            or _is_placeholder_identity(text):
        return f"{name} identity is trivial or a placeholder"
    return None


def unknown_disposition(gate: str, dispositions: Any = None,
                        today: date | None = None,
                        report: Mapping[str, Any] | None = None,
                        ) -> dict[str, Any]:
    """Governance record for one UNKNOWN gate.

    A waiver never turns UNKNOWN into PASS and never changes the
    exit code. It records who asked to accept the gap, who approved
    that, why, when, and until when, for one named artifact, cohort,
    operation and report. Owner, requester and approver must all
    differ from each other. The person who owns the gap cannot
    approve accepting it. All three must be non trivial identity
    strings, not placeholders such as test, admin, or x. The
    decision date must not be in the future and expiry must be at
    most 180 days after it. The gate must be a known gate, and a
    scope_gates list in the record, when present, must name known
    gates including this one. An incomplete, self approved,
    expired, undated, or over long record does not cover the gate.
    Default is unassigned, no waiver, blocking. An expired waiver
    is blocking, the same state the UNKNOWN exit code reports.

    This is a sidecar record, not part of the report schema. It is
    not hashed into evidence integrity and it is not signed. The
    names are free text the caller supplies. Nothing here verifies
    who those people are.
    """
    record = {}
    record_supplied = False
    record_invalid = False
    if isinstance(dispositions, Mapping) and gate in dispositions:
        record_supplied = True
        value = dispositions.get(gate)
        if isinstance(value, Mapping):
            record = value
        else:
            record_invalid = True
    fields = {name: _clean_text(record.get(name))
              for name in WAIVER_RECORD_FIELDS}
    waiver_status = _clean_text(record.get("waiver_status")) or "none"
    current = today or date.today()
    errors: list[str] = []
    if record_invalid:
        # A bare string such as "waived" used to be dropped in
        # silence, so the user who filed it saw only unassigned
        # and blocking with no sign the record was rejected.
        errors.append(
            "disposition record is not an object. A waiver record "
            "needs owner, requester, approver, waiver_status, "
            "waiver_reason, decided_on, expiry, artifact_id, "
            "cohort_id, operation and report_run_id")
    elif record_supplied and waiver_status not in ("none", "approved"):
        errors.append(
            f"waiver_status {waiver_status!r} is not recognised. "
            "Use approved for a waiver record, with the full "
            "record fields, or omit the record")
    expired = False
    expiry_date = None
    if fields["expiry"] is not None:
        try:
            expiry_date = date.fromisoformat(fields["expiry"])
            expired = expiry_date < current
        except ValueError:
            expired = True
            waiver_status = "invalid_expiry"
    scope_gates = record.get("scope_gates", record.get("gates"))
    if waiver_status in ("approved", "invalid_expiry"):
        for name in WAIVER_RECORD_FIELDS:
            if fields[name] is None:
                errors.append(f"missing {name}")
        if gate not in GATE_GUIDANCE:
            errors.append("waiver scope gate is not a known gate")
        if scope_gates is not None:
            if not isinstance(scope_gates, list) or not scope_gates \
                    or not all(isinstance(item, str)
                               and item in GATE_GUIDANCE
                               for item in scope_gates):
                errors.append(
                    "waiver scope_gates must list known gates")
            elif gate not in scope_gates:
                errors.append(
                    "waiver scope_gates does not include this gate")
        for name in ("owner", "requester", "approver"):
            identity_error = _identity_error(name, fields[name])
            if identity_error:
                errors.append(identity_error)
        requester = fields["requester"]
        approver = fields["approver"]
        owner = fields["owner"]
        # Identities compare after normalisation. Extra spaces, a
        # zero width character, or a confusable letter do not make
        # one person into two for separation of duties.
        if requester and approver and _normalise_identity(requester) \
                == _normalise_identity(approver):
            errors.append("requester and approver must differ")
        if owner and requester and _normalise_identity(owner) \
                == _normalise_identity(requester):
            errors.append("owner and requester must differ")
        if owner and approver and _normalise_identity(owner) \
                == _normalise_identity(approver):
            errors.append("owner and approver must differ")
        reason = fields["waiver_reason"]
        if reason is not None and len(reason.strip()) < 20:
            errors.append(
                "waiver_reason must state the reason in at least "
                "20 characters")
        decided = None
        if fields["decided_on"] is not None:
            try:
                decided = date.fromisoformat(fields["decided_on"])
            except ValueError:
                errors.append("decided_on must be an ISO date")
        if decided is not None and decided > current:
            errors.append("decided_on is in the future")
        if fields["expiry"] is not None and expiry_date is None:
            errors.append("expiry must be an ISO date")
        if decided is not None and expiry_date is not None and \
                expiry_date < decided:
            errors.append("expiry is before decided_on")
        if decided is not None and expiry_date is not None and \
                (expiry_date - decided).days > WAIVER_MAX_DAYS:
            errors.append(
                f"expiry is more than {WAIVER_MAX_DAYS} days after "
                "decided_on")
        if expired and expiry_date is not None:
            errors.append("waiver has expired")
        if report is not None:
            inputs = report.get("inputs")
            inputs = inputs if isinstance(inputs, Mapping) else {}
            expected = {
                "artifact_id": inputs.get("reference_artifact_id"),
                "cohort_id": inputs.get("candidate_artifact_id"),
                "operation": report.get("operation"),
                "report_run_id": report.get("run_id"),
            }
            for name, wanted in expected.items():
                if wanted is not None and fields[name] is not None \
                        and fields[name] != str(wanted):
                    errors.append(f"{name} does not match the report")
    waived = waiver_status == "approved" and not errors
    return {
        "owner": fields["owner"] or "unassigned",
        "requester": fields["requester"],
        "approver": fields["approver"],
        "waiver_status": waiver_status,
        "waiver_reason": fields["waiver_reason"],
        "decided_on": fields["decided_on"],
        "expiry": fields["expiry"],
        "artifact_id": fields["artifact_id"],
        "cohort_id": fields["cohort_id"],
        "operation": fields["operation"],
        "report_run_id": fields["report_run_id"],
        "scope_gates": list(scope_gates) if isinstance(scope_gates, list)
        and all(isinstance(item, str) for item in scope_gates) else [gate],
        "waiver_errors": errors,
        "expired": expired,
        "waived": waived,
        "blocking": not waived,
    }


def invalid_disposition_records(report: Mapping[str, Any],
                                dispositions: Any = None,
                                ) -> list[str]:
    """Disposition records that cannot cover any gate, named plainly.

    A record filed under a gate name that does not exist, a record
    that is not an object, and a record with an unrecognised
    waiver_status are all rejected. Naming them matters because
    the person who filed one otherwise sees only unassigned and
    blocking, with no sign their record was refused. A waiver
    never changes the exit code either way.
    """
    if dispositions is None:
        dispositions = report.get("unknown_dispositions")
    if not isinstance(dispositions, Mapping):
        return []
    problems = []
    for gate in sorted(str(name) for name in dispositions):
        if gate not in GATE_GUIDANCE:
            problems.append(
                f"{gate}: not a known gate name, record ignored")
            continue
        disposition = unknown_disposition(gate, dispositions,
                                          report=report)
        for error in disposition["waiver_errors"]:
            if error.startswith(("disposition record",
                                 "waiver_status")):
                problems.append(f"{gate}: {error}")
    return problems


def _checkpoint_evidence_supplied(report):
    """True only when the report records supplied checkpoint files.

    The checkpoint gate missing list alone does not prove this.
    A baseline report with no vocabulary or config supplied has
    the same preprocessing and label fields missing, and telling
    that user evidence was supplied would be false.
    """
    if not isinstance(report, Mapping):
        return False
    compat = report.get("checkpoint_compatibility")
    if isinstance(compat, Mapping):
        for check in compat.get("checks") or []:
            if not isinstance(check, Mapping):
                continue
            if check.get("check") == "vocabulary_availability" \
                    and check.get("outcome") == "COMPATIBLE":
                return True
            details = check.get("details")
            if check.get("check") == "architecture_config" \
                    and isinstance(details, Mapping):
                observed = details.get("config_observed")
                if isinstance(observed, Mapping) and any(
                        value is not None
                        for value in observed.values()):
                    return True
    return False



def _field_aware_actions(name, missing, guidance, risk, report=None):
    """Actions that name only evidence still missing.

    Static gate text told a user to supply the checkpoint
    vocabulary file after they had supplied it and exact overlap
    was measured, and to add checkpoint identity evidence when
    only preprocessing and label fields remained. The missing
    field list is the record of what is still absent, so the
    action follows it.
    """
    priority = risk.get("priority_action", "Supply the named evidence and re-run.")
    next_action = guidance["next_action"]
    evidence = guidance["evidence_input"]
    fields = set(missing)
    if name == "gene_vocabulary" and not any(
            field.endswith(".genes.ids") for field in fields):
        priority = (
            "Record the candidate gene vocabulary fields named "
            "below from source records.")
        next_action = (
            "The checkpoint vocabulary was supplied and overlap "
            "was measured. Record the named candidate fields, "
            "coverage, panel provenance and selection scope, "
            "unmatched policy and vocabulary version, from "
            "source records, then re-run.")
        evidence = (
            "The candidate gene vocabulary fields named below, "
            "recorded from source records. The checkpoint "
            "vocabulary itself is already recorded.")
    elif name == "checkpoint" and _checkpoint_evidence_supplied(report) and not any(
            "checkpoint" in field or "sha256" in field
            or field.endswith((".model.version", ".model.id",
                               ".model.sha256"))
            for field in fields):
        priority = (
            "Record the preprocessing and label fields named "
            "below from source records.")
        next_action = (
            "Checkpoint evidence was supplied. Record the named "
            "preprocessing and label fields from source records, "
            "then re-run.")
        evidence = (
            "The preprocessing and label fields named below, "
            "recorded from source records.")
    elif name == "cell_identity" and not any(
            field.endswith(".cells.ids") for field in fields):
        priority = (
            "Record donor identifiers for the candidate cells, "
            "hashed if needed.")
        next_action = (
            "Cell identifiers are recorded. Record donor "
            "identifiers from the source cohort, hashed if "
            "needed, and re-run.")
        evidence = (
            "Recorded donor identifiers for the candidate cells "
            "in the manifest cells fields. Hashed identifiers "
            "are fine.")
    elif name == "truncation" and fields and all(
            ".truncation." in field for field in fields):
        priority = (
            "Record the truncation measurement fields named "
            "below.")
        next_action = (
            "Record the named truncation measurement fields "
            "from a measurement made after vocabulary mapping, "
            "then re-run.")
    return priority, next_action, evidence



def remediation_items(report: Mapping[str, Any],
                      dispositions: Any = None) -> list[dict[str, Any]]:
    """Grouped UNKNOWN remediation items from a report, in fixed order.

    Dispositions may be passed explicitly or recorded in the report
    under unknown_dispositions, keyed by gate name. An approved
    waiver record carries owner, requester, approver, waiver_status,
    waiver_reason, decided_on, expiry, artifact_id, cohort_id,
    operation and report_run_id. The requester and approver must
    differ from each other, and the scope fields must match this
    report.
    """
    if dispositions is None:
        dispositions = report.get("unknown_dispositions")
    gates = report.get("gates")
    if not isinstance(gates, list):
        raise ValueError("report gates must be a list")
    items: list[dict[str, Any]] = []
    for gate in gates:
        if not isinstance(gate, Mapping) or gate.get("result") != "UNKNOWN":
            continue
        name = str(gate.get("gate", ""))
        guidance = GATE_GUIDANCE.get(name, {
            "category": "Cohort metadata",
            "why_not_inferred": (
                "The recorded evidence does not carry this proof, "
                "and it is not inferred."
            ),
            "evidence_input": "The missing information named below.",
            "next_action": "Supply the named evidence and re-run.",
        })
        missing = [str(item) for item in
                   gate.get("missing_information") or []]
        risk = GATE_RISK.get(name, {})
        priority, next_action, evidence = _field_aware_actions(
            name, missing, guidance, risk, report)
        items.append({
            "gate": name,
            "category": guidance["category"],
            "missing": missing,
            "why_not_inferred": guidance["why_not_inferred"],
            "evidence_input": evidence,
            "next_action": next_action,
            "corrective_actions": [str(action) for action in
                                   gate.get("corrective_actions") or []],
            "decision_risk": GATE_RISK.get(name, {}).get(
                "decision_risk",
                "Approving reuse without this proof would rest the "
                "decision on an unrecorded assumption."),
            "resolution_source": GATE_RISK.get(name, {}).get(
                "resolution_source", "evidence file"),
            "priority_action": priority,
            "disposition": unknown_disposition(
                name, dispositions, report=report),
            "owners": gate_owners(
                name,
                [str(item) for item in
                 gate.get("missing_information") or []]),
        })
    items.sort(key=lambda item: (
        CATEGORIES.index(item["category"])
        if item["category"] in CATEGORIES else len(CATEGORIES),
        item["gate"],
    ))
    return items



# Order for the three actions a first user should take first.
# Checkpoint vocabulary and input scale come before completeness
# fields because they can change the decision, not just the record.
PRIORITY_ORDER = (
    "gene_vocabulary", "input_scale", "checkpoint",
    "donor_leakage", "pretraining_overlap", "label_compatibility",
    "cell_identity", "batch_confounders", "artifact_compatibility",
    "label_rejection", "stability", "manifest_completeness",
    "truncation",
)

# What to do about a failed gate, in plain words. Template text
# only, so nothing recorded in a report is echoed back here.
FAIL_ACTIONS = {
    "manifest_completeness": "Correct the manifest record where it contradicts itself, then re-run.",
    "cell_identity": "Align the cell identifiers between the artifacts, or stop comparing them row by row.",
    "gene_vocabulary": "Use a checkpoint whose vocabulary covers this cohort, or restrict conclusions to the covered genes.",
    "input_scale": "Rebuild the cohort input on the documented scale the artifact expects, then re-run.",
    "checkpoint": "Use the checkpoint the record names, or correct the record from checkpoint evidence.",
    "truncation": "Reduce or separately process cells above the token limit, or use a validated longer context route.",
    "label_compatibility": "Fix the label mapping from source definitions, or stop comparing labels across the two sides.",
    "label_rejection": "Add a recorded rejection route for unlisted labels, or restrict the cohort to supported labels.",
    "donor_leakage": "Rebuild the partitions so no donor sits on both sides, then re-run.",
    "pretraining_overlap": "Treat results as contaminated by pretraining overlap, or use a cohort with recorded separation.",
    "batch_confounders": "Rebuild the comparison so batch does not line up with the groups, or restrict conclusions.",
    "stability": "Stabilise the saved artifact and record replicate evidence before approving reuse.",
    "artifact_compatibility": "Use an artifact kind that supports the named operation, or name the operation it does support.",
}


def _truncation_reason(gate):
    """Blocked reason from numeric truncation details only."""
    details = gate.get("details")
    if not isinstance(details, Mapping):
        return None
    for side in ("candidate", "reference"):
        part = details.get(side)
        if not isinstance(part, Mapping):
            continue
        values = [part.get(key) for key in
                  ("truncated_cells", "total_cells", "sequence_limit")]
        if all(isinstance(v, int) and not isinstance(v, bool)
               for v in values) and values[0] > 0:
            return (f"{values[0]} of {values[1]} cells exceed the "
                    f"checkpoint token limit of {values[2]} detected "
                    "genes.")
    return None


def immediate_decision(report):
    """The decision a first user needs in thirty seconds.

    Blocked reason first, then at most three next actions, then
    what the remaining UNKNOWN gates mean. Gate names and numeric
    truncation counts only. Findings, details text and evidence
    references are never echoed, so a redacted report stays
    redacted.
    """
    gates = report.get("gates")
    if not isinstance(gates, list):
        raise ValueError("report gates must be a list")
    overall = str(report.get("overall_disposition", "UNKNOWN"))
    failed = [g for g in gates if isinstance(g, Mapping)
              and g.get("result") == "FAIL"]
    items = remediation_items(report)
    reasons = []
    actions = []
    for gate in failed:
        name = str(gate.get("gate", ""))
        reason = (_truncation_reason(gate) if name == "truncation"
                  else None)
        reasons.append(reason or
                       f"Gate {name} failed on the recorded evidence.")
        action = FAIL_ACTIONS.get(
            name, "Resolve the recorded failure, then re-run.")
        if name == "truncation":
            limit = None
            details = gate.get("details")
            if isinstance(details, Mapping):
                for side in ("candidate", "reference"):
                    part = details.get(side)
                    if isinstance(part, Mapping) and isinstance(
                            part.get("sequence_limit"), int):
                        limit = part["sequence_limit"]
            if limit:
                action = (f"Reduce or separately process cells above "
                          f"{limit} detected genes, or use a "
                          "validated longer context route.")
        if action not in actions:
            actions.append(action)
    # One owner per action. The full queue below still groups every
    # missing field by owner, but the three actions a person acts on
    # first must not name two owners for one job. The owner here is
    # who can take that action. Supplying the checkpoint vocabulary
    # file, for example, is yours to do from your own copy of the
    # model even though reference side vocabulary fields also sit in
    # the queue under the reference side holder.
    action_owners = {
        "pretraining_overlap": OWNER_THIRD_PARTY,
        "stability": OWNER_PRODUCER,
    }
    ranked = sorted(items, key=lambda item: (
        PRIORITY_ORDER.index(item["gate"])
        if item["gate"] in PRIORITY_ORDER else len(PRIORITY_ORDER),
        item["gate"]))
    for item in ranked:
        if len(actions) >= 3:
            break
        owner = action_owners.get(item["gate"], OWNER_YOU)
        action = f"{item['priority_action']} Owner: {owner}."
        if action not in actions:
            actions.append(action)
    actions = actions[:3]
    reachability = ""
    if failed:
        status = "BLOCKED"
        headline = "Do not claim checkpoint reuse until these are resolved."
        remaining = (
            f"The remaining {len(items)} UNKNOWN gates are "
            "provenance gaps. They block PASS, but they do not "
            "change the immediate blocked decision above."
            if items else
            "No UNKNOWN gates remain behind the failure above.")
    elif items:
        status = "NOT APPROVED"
        headline = ("Proof is missing. UNKNOWN is not a soft pass, "
                    "so reuse is not approved yet.")
        remaining = (
            f"{len(items)} UNKNOWN gates are provenance gaps. "
            "They are the blocker. Supplying the named evidence "
            "is what moves this decision.")
        # Say plainly when the three actions cannot approve reuse.
        # Reference side fields on a built in contract belong to
        # the maintainer and are treated as permanent until the
        # contract is updated. Pretraining evidence may not exist
        # at all. A user who does the three actions and stays NOT
        # APPROVED must have been told that here, at the top.
        by_owner = {entry["owner"]: entry["missing_fields"]
                    for entry in owner_summary(items)}
        outside = [(owner, by_owner[owner]) for owner in
                   (OWNER_REFERENCE, OWNER_THIRD_PARTY,
                    OWNER_PRODUCER) if by_owner.get(owner)]
        if outside:
            parts = []
            labels = {
                OWNER_REFERENCE: "reference side",
                OWNER_THIRD_PARTY: "third party",
                OWNER_PRODUCER: "artifact producer",
            }
            for owner, count in outside:
                parts.append(
                    f"{count} {labels[owner]} field(s)")
            remaining += (
                " Completing the actions above will not by itself "
                "approve reuse. " + ", ".join(parts) + " in this "
                "queue are not fixable from your cohort file. "
                "Reference side fields on a built in contract are "
                "a maintainer limit with no date promised, and "
                "pretraining evidence may stay UNKNOWN permanently "
                "if no training record exists. PASS is not "
                "reachable from your side alone on this report. "
                "The deliverable today is the work queue and the "
                "risk record, not approval.")
            reachability = (
                "PASS is not reachable from your side alone on "
                "this report.")
        else:
            remaining += (
                " Every missing field in this queue is yours to "
                "supply from source records. Supplying all of it "
                "may move the decision, but PASS still needs every "
                "gate to pass on the evidence supplied.")
            reachability = (
                "PASS may become reachable if all named evidence "
                "is supplied and every gate passes.")
    else:
        status = "APPROVED FOR THE NAMED OPERATION"
        headline = ("Every gate passed on the recorded evidence. "
                    + PASS_SCOPE)
        remaining = "No UNKNOWN gates remain. " + PASS_SCOPE
    return {
        "status": status,
        "overall_disposition": overall,
        "pass_scope": PASS_SCOPE,
        "verified_scope": VERIFIED_SCOPE,
        "compatible_scope": COMPATIBLE_SCOPE,
        "blocked_reasons": reasons,
        "headline": headline,
        "next_actions": actions,
        "unknown_gates": [item["gate"] for item in items],
        "unknown_owners": owner_summary(items),
        "remaining_unknown": remaining,
        "approval_reachability": reachability,
    }


def render_immediate_decision(report, fmt="text"):
    """Render the immediate decision section on its own."""
    decision = immediate_decision(report)
    markdown = fmt == "markdown"
    decision = {
        **decision,
        "blocked_reasons": [
            _escape_rendered(reason, markdown)
            for reason in decision["blocked_reasons"]],
        "next_actions": [
            _escape_rendered(action, markdown)
            for action in decision["next_actions"]],
    }
    lines = ["## Immediate decision" if markdown
             else "Immediate decision", ""]
    if decision["blocked_reasons"]:
        for reason in decision["blocked_reasons"]:
            lines.append(f"{decision['status']}: {reason}")
    else:
        lines.append(f"{decision['status']}. "
                     f"{decision['headline']}")
    lines.append("")
    if decision["next_actions"]:
        lines.append("Do these three things next:"
                     if len(decision["next_actions"]) == 3
                     else "Do this next:")
        for number, action in enumerate(
                decision["next_actions"], 1):
            lines.append(f"{number}. {action}")
        lines.append("")
    if decision["blocked_reasons"]:
        lines.append(decision["headline"])
        lines.append("")
    lines.append(decision["remaining_unknown"])
    lines.append("")
    return "\n".join(lines)


def _escape_rendered(value: Any, markdown: bool) -> str:
    """Untrusted text made safe for terminal and markdown output.

    Control characters, including ANSI escape sequences, are
    stripped. Newlines collapse so waiver text cannot inject a
    markdown heading claiming a different disposition, and
    markdown punctuation is escaped in markdown mode.
    """
    text = "" if value is None else str(value)
    text = unicodedata.normalize("NFKC", text)
    text = "".join(
        char for char in text
        if unicodedata.category(char) not in {"Cc", "Cf", "Cs"}
        or char in "\n\t")
    text = " ".join(text.split())
    if markdown:
        text = re.sub(r"([\\`*\[\]<|])", r"\\\1", text)
        if text.startswith("#"):
            text = "\\" + text
    return text


def render_remediation(report: Mapping[str, Any],
                       fmt: str = "text",
                       include_immediate: bool = True,
                       verbose: bool = False) -> str:
    """Render UNKNOWN remediation as text, markdown, or JSON."""
    overall = str(report.get("overall_disposition", "UNKNOWN"))
    items = remediation_items(report)
    if fmt == "json":
        return json.dumps({
            "overall_disposition": overall,
            "pass_scope": PASS_SCOPE,
            "verified_scope": VERIFIED_SCOPE,
            "compatible_scope": COMPATIBLE_SCOPE,
            "immediate_decision": immediate_decision(report),
            "invalid_disposition_records":
                invalid_disposition_records(report),
            "unknown_blocks_pass": True,
            "unknown_owners": owner_summary(items),
            "source_records": source_records(items),
            "remediation": items,
        }, indent=2, sort_keys=True) + "\n"
    markdown = fmt == "markdown"

    def esc(value: Any) -> str:
        return _escape_rendered(value, markdown)

    lines: list[str] = []
    if include_immediate:
        lines.append(render_immediate_decision(report, fmt).rstrip())
        lines.append("")
    title = "How to resolve UNKNOWN"
    lines.append(f"## {title}" if markdown else title)
    lines.append("")
    lines.append(PASS_SCOPE + " " + VERIFIED_SCOPE + " "
                 + COMPATIBLE_SCOPE)
    lines.append("")
    lines.append(
        f"Overall disposition {esc(overall)}. UNKNOWN means the proof is "
        "not there. It is not a soft pass, and it blocks PASS until "
        "the named evidence is supplied from source records. "
        "Nothing below is inferred or auto-filled. UNKNOWN is the "
        "work queue. It tells you exactly what evidence must be "
        "supplied before the artifact can be approved for reuse.")
    lines.append("")
    if not items:
        lines.append("No UNKNOWN gates in this report. Nothing to "
                     "resolve here.")
        lines.append("")
        return "\n".join(lines)
    lines.append(f"UNKNOWN gates: {len(items)}")
    lines.append("")
    lines.append("Who owns the missing evidence:")
    for entry in owner_summary(items):
        lines.append(
            f"- {entry['owner']}: {entry['missing_fields']} unique "
            f"missing field(s) across {len(entry['gates'])} gate(s). "
            f"Resolvability: {entry['resolvability']}.")
    lines.append(
        "Fields repeat across gates, so the counts above count each "
        "field once per owner. Reference side and third party items "
        "are not fixable from your cohort file. They stay UNKNOWN "
        "until that owner supplies the record, and some may stay "
        "UNKNOWN permanently if no source record exists.")
    invalid_records = invalid_disposition_records(report)
    if invalid_records:
        lines.append(
            "Invalid disposition records were supplied and do not "
            "cover any gate. "
            + "; ".join(esc(record) for record in invalid_records)
            + ".")
        lines.append("")
    lines.append(
        "If this report used a built in checkpoint contract, the "
        "reference side fields are a known limit of that contract "
        "today. The maintainer has not supplied them and no date is "
        "promised, so treat them as permanent until the contract is "
        "updated. They are not yours to fill from your cohort file.")
    lines.append("")
    lines.append(
        "The three actions to do first are ranked in the immediate "
        "decision at the top of this output. The full queue below "
        "is grouped by evidence type. It is not a second ranking.")
    lines.append("")
    lines.append("Source records to supply, largest first. One "
                 "record supplies every field under it, so the field "
                 "count is not the job count.")
    for record in source_records(items):
        lines.append(
            f"- {esc(record['label'])}: "
            f"{record['field_count']} field(s), blocks "
            f"{', '.join(esc(gate) for gate in record['gates'])}. "
            f"Owner: {esc(record['owner'])}.")
    lines.append("")
    if not verbose and not markdown:
        # Default text explain is the working queue, not the full
        # rationale. Each missing field is named once, with every
        # gate it blocks and who owns supplying it. Per gate
        # rationale, decision risk and waiver disposition are in
        # the markdown format, in --verbose text, and in JSON.
        lines.append(
            "Missing fields, each named once. A field can block "
            "several gates.")
        field_gates: dict[str, list[str]] = {}
        field_owner: dict[str, str] = {}
        for item in items:
            for entry in item["owners"]:
                for field in entry["missing"]:
                    field_gates.setdefault(field, [])
                    if item["gate"] not in field_gates[field]:
                        field_gates[field].append(item["gate"])
                    field_owner[field] = entry["owner"]
        for field in sorted(field_gates):
            lines.append(
                f"- {esc(field)}. Blocks "
                f"{', '.join(esc(gate) for gate in field_gates[field])}. "
                f"Owner: {esc(field_owner[field])}.")
        lines.append("")
        lines.append("Gate queue:")
        for item in items:
            lines.append(
                f"- {esc(item['gate'])}: UNKNOWN, "
                f"{len(item['missing'])} missing field(s) named "
                f"above. Next: {esc(item['priority_action'])}")
            disposition = item["disposition"]
            if disposition["waived"] or disposition["waiver_errors"] \
                    or disposition["waiver_status"] != "none":
                lines.append(
                    f"  Waiver disposition: waiver owner "
                    f"{esc(disposition['owner'])}, requester "
                    f"{esc(disposition['requester'] or 'none')}, approver "
                    f"{esc(disposition['approver'] or 'none')}, waiver "
                    f"{esc(disposition['waiver_status'])}, expiry "
                    f"{esc(disposition['expiry'] or 'none')}, "
                    f"{'waived until expiry, still UNKNOWN' if disposition['waived'] else 'blocking'}.")
            if disposition["waiver_reason"]:
                lines.append(
                    f"  Waiver reason: "
                    f"{esc(disposition['waiver_reason'])}")
            if disposition["waiver_errors"]:
                lines.append(
                    "  Waiver record does not cover this gate: "
                    + ", ".join(
                        esc(error)
                        for error in disposition["waiver_errors"])
                    + ".")
        lines.append("")
        lines.append(
            "Full per gate rationale, decision risk, evidence "
            "needed and waiver disposition are in "
            "`cellboundary explain report.json --format markdown`, "
            "in `--verbose` text, and in `--format json`.")
        lines.append("")
        lines.append(
            "After supplying evidence, re-run inspect or preflight "
            "and check the new report. Supplying a value you cannot "
            "source does not resolve UNKNOWN honestly.")
        lines.append("")
        return "\n".join(lines)
    current = None
    for item in items:
        if item["category"] != current:
            current = item["category"]
            lines.append(f"### {esc(current)}" if markdown else esc(current))
            lines.append("")
        lines.append(f"- Gate `{esc(item['gate'])}` is UNKNOWN."
                     if markdown else f"  {esc(item['gate'])}: UNKNOWN")
        missing = ", ".join(esc(name) for name in item["missing"]) or "not named in report"
        lines.append(f"  Missing: {missing}")
        for entry in item["owners"]:
            lines.append(
                f"  Owner: {esc(entry['owner'])} "
                f"({', '.join(esc(name) for name in entry['missing'])}). "
                f"Resolvability: {entry['resolvability']}.")
        lines.append(f"  Why not inferred: {item['why_not_inferred']}")
        lines.append(f"  Decision risk: {item['decision_risk']}")
        lines.append(f"  Evidence needed: {item['evidence_input']}")
        lines.append(
            f"  Resolvable from: {item['resolution_source']}")
        lines.append(f"  Next action: {item['next_action']}")
        disposition = item["disposition"]
        lines.append(
            f"  Waiver disposition: waiver owner "
            f"{esc(disposition['owner'])}, "
            f"requester {esc(disposition['requester'] or 'none')}, "
            f"approver {esc(disposition['approver'] or 'none')}, "
            f"waiver {esc(disposition['waiver_status'])}, "
            f"expiry {esc(disposition['expiry'] or 'none')}, "
            f"{'waived until expiry, still UNKNOWN' if disposition['waived'] else 'blocking'}. "
            "The evidence owner above is who can supply the proof. "
            "A waiver owner is a person who accepts the gap, and "
            "unassigned means nobody has. Waiver names are free "
            "text supplied by the caller. Nothing here verifies "
            "who those people are.")
        if disposition["waiver_reason"]:
            lines.append(
                f"  Waiver reason: {esc(disposition['waiver_reason'])}")
        if disposition["waiver_errors"]:
            lines.append(
                "  Waiver record does not cover this gate: "
                + ", ".join(esc(error) for error in disposition["waiver_errors"]) + ".")
        for action in item["corrective_actions"]:
            lines.append(f"  Report corrective action: {esc(action)}")
        lines.append("")
    lines.append(
        "After supplying evidence, re-run inspect or preflight and "
        "check the new report. Supplying a value you cannot source "
        "does not resolve UNKNOWN honestly.")
    lines.append("")
    return "\n".join(lines)
