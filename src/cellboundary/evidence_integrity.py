"""Evidence provenance and SHA-256 integrity checks.

A digest proves that bytes match a recorded digest. It does not prove
that the contents are true, complete, or scientifically valid. A record
carried inside a manifest or report is self reported until this module
recomputes the digest from the referenced local file. Missing
provenance is therefore never VERIFIED.

Only local regular files under an explicit evidence base directory are
read. Nothing is downloaded and no referenced code is executed.
Confinement is by resolved path. A hard link placed inside the base
by someone with write access to that directory is treated as inside
it, because its origin cannot be told from the inode alone. Status
and reason codes also reveal whether a guessed reference is missing,
outside the base, or present with a matching or mismatching digest.
That existence signal is inherent in reporting the result. The
observed digest of a mismatching file is never disclosed.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import stat as stat_module
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

EVIDENCE_SCHEMA_VERSION = "1.0"
EVIDENCE_STATES = ("VERIFIED", "UNVERIFIED", "MISSING", "INVALID")
VERIFICATION_BASES = ("independent_recomputation", "self_reported", "none")
DIGEST_ORIGINS = ("computed_by_framework", "supplied_by_source", "unknown")
REQUIRED_PROVENANCE_FIELDS = (
    "ref",
    "sha256",
    "created_at",
    "source_identity",
    "software_name",
    "software_version",
    "dataset_id",
    "checkpoint_id",
)
RECORD_FIELDS = {
    "schema_version",
    "ref",
    "sha256",
    "created_at",
    "source_identity",
    "software_name",
    "software_version",
    "dataset_id",
    "checkpoint_id",
    "digest_origin",
    "media_type",
    "side",
}
_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")


def utc_now_iso() -> str:
    """Return the current UTC time as an ISO 8601 timestamp."""
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | Path, *, max_bytes: int | None = None) -> str:
    """Hash a local regular file in chunks without loading it whole.

    The file is opened without blocking and checked as a regular
    file through the open descriptor, so a FIFO or device swapped in
    after a path check cannot block the hash or stream without end.
    Hashing time still grows with file size. A checkpoint file can
    legitimately be large, so there is no default size cap. Callers
    that only expect small evidence can pass max_bytes.
    """
    source = Path(path)
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(source, flags)
    except FileNotFoundError as error:
        raise FileNotFoundError("evidence file not found") from error
    except OSError as error:
        raise OSError("evidence file could not be read") from error
    digest = hashlib.sha256()
    total = 0
    with os.fdopen(fd, "rb") as handle:
        if not stat_module.S_ISREG(os.fstat(handle.fileno()).st_mode):
            raise ValueError("evidence path is not a regular file")
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            total += len(chunk)
            if max_bytes is not None and total > max_bytes:
                raise ValueError("evidence file exceeds the size cap")
            digest.update(chunk)
    return digest.hexdigest()


def _parse_timestamp(value: Any) -> datetime | None:
    if not isinstance(value, str) or not value.strip():
        return None
    text = value.strip()
    try:
        parsed = datetime.fromisoformat(text[:-1] + "+00:00" if text.endswith(("Z", "z")) else text)
    except ValueError:
        return None
    if parsed.tzinfo is None:
        return None
    return parsed.astimezone(timezone.utc)


def _clean_string(value: Any) -> bool:
    return isinstance(value, str) and bool(value.strip())


def provenance_missing_fields(record: Mapping[str, Any]) -> list[str]:
    """Fields absent or empty in a provenance record."""
    return [field for field in REQUIRED_PROVENANCE_FIELDS if not _clean_string(record.get(field))]


def validate_provenance_record(record: Any) -> list[str]:
    """Return machine readable reason codes for a malformed record.

    An empty list means the record is structurally complete. It does not
    mean the digest has been independently verified.
    """
    if not isinstance(record, Mapping):
        return ["PROVENANCE_RECORD_NOT_OBJECT"]
    codes: list[str] = []
    if set(record) - RECORD_FIELDS:
        codes.append("PROVENANCE_UNKNOWN_FIELDS")
    if record.get("schema_version", EVIDENCE_SCHEMA_VERSION) != EVIDENCE_SCHEMA_VERSION:
        codes.append("PROVENANCE_SCHEMA_VERSION_UNSUPPORTED")
    for field in provenance_missing_fields(record):
        codes.append(f"MISSING_PROVENANCE_{field.upper()}")
    digest = record.get("sha256")
    if _clean_string(digest) and not _SHA256_RE.match(str(digest).strip()):
        codes.append("PROVENANCE_SHA256_MALFORMED")
    created = record.get("created_at")
    if _clean_string(created) and _parse_timestamp(created) is None:
        codes.append("PROVENANCE_CREATED_AT_MALFORMED_OR_TIMEZONE_MISSING")
    origin = record.get("digest_origin", "unknown")
    if origin not in DIGEST_ORIGINS:
        codes.append("PROVENANCE_DIGEST_ORIGIN_UNSUPPORTED")
    if "media_type" in record and record["media_type"] is not None and not _clean_string(record["media_type"]):
        codes.append("PROVENANCE_MEDIA_TYPE_MALFORMED")
    if "side" in record and record["side"] not in (None, "reference", "candidate", "report"):
        codes.append("PROVENANCE_SIDE_UNSUPPORTED")
    return sorted(set(codes))


def make_provenance_record(
    ref: str,
    *,
    sha256: str | None = None,
    path: str | Path | None = None,
    data: bytes | None = None,
    created_at: str | None = None,
    source_identity: str | None = None,
    software_name: str | None = None,
    software_version: str | None = None,
    dataset_id: str | None = None,
    checkpoint_id: str | None = None,
    digest_origin: str | None = None,
    media_type: str | None = None,
    side: str | None = None,
) -> dict[str, Any]:
    """Build one provenance record.

    Exactly one digest source may be given. When ``path`` or ``data`` is
    given the framework computes the digest. The serialized record is
    still self reported until a later verification recomputes it from
    the referenced file, because a copied record can claim anything.
    Missing identity fields are recorded as null rather than invented,
    and such a record can never assess as VERIFIED.
    """
    supplied = sum(value is not None for value in (sha256, path, data))
    if supplied != 1:
        raise ValueError("exactly one of sha256, path, or data is required")
    if not _clean_string(ref):
        raise ValueError("evidence ref must be a non empty string")
    if path is not None:
        digest = sha256_file(path)
        origin = digest_origin or "computed_by_framework"
    elif data is not None:
        digest = sha256_bytes(data)
        origin = digest_origin or "computed_by_framework"
    else:
        digest = str(sha256).strip().lower()
        origin = digest_origin or "supplied_by_source"
    if not _SHA256_RE.match(digest):
        raise ValueError("sha256 must be 64 hexadecimal characters")
    record: dict[str, Any] = {
        "schema_version": EVIDENCE_SCHEMA_VERSION,
        "ref": ref.strip(),
        "sha256": digest.lower(),
        "created_at": created_at or utc_now_iso(),
        "source_identity": source_identity.strip() if _clean_string(source_identity) else None,
        "software_name": software_name.strip() if _clean_string(software_name) else None,
        "software_version": software_version.strip() if _clean_string(software_version) else None,
        "dataset_id": dataset_id.strip() if _clean_string(dataset_id) else None,
        "checkpoint_id": checkpoint_id.strip() if _clean_string(checkpoint_id) else None,
        "digest_origin": origin,
    }
    if media_type is not None:
        record["media_type"] = media_type
    if side is not None:
        record["side"] = side
    return record


def _resolve_under_base(ref: str, base: Path) -> Path | None:
    """Resolve ``ref`` inside ``base`` or return None when it escapes."""
    candidate = Path(ref)
    try:
        resolved_base = base.resolve()
        resolved = candidate.resolve() if candidate.is_absolute() else (resolved_base / candidate).resolve()
    except (OSError, RuntimeError):
        return None
    if resolved != resolved_base and resolved_base not in resolved.parents:
        return None
    return resolved


def _corrective_actions(codes: Sequence[str]) -> list[str]:
    actions: list[str] = []
    joined = " ".join(codes)
    if "MISSING_PROVENANCE" in joined or "NO_EVIDENCE" in joined or "EVIDENCE_REF_WITHOUT_PROVENANCE" in joined:
        actions.append("Record complete evidence provenance with digest, creation time, source identity, software version, dataset identity, and checkpoint identity.")
    if "EVIDENCE_FILE_MISSING" in joined:
        actions.append("Restore the referenced evidence file or rerun the report so the evidence set is complete.")
    if "DIGEST_MISMATCH" in joined or "CONFLICTING" in joined:
        actions.append("Treat the evidence as modified. Restore the original bytes or rerun and issue a new report.")
    if "SELF_REPORTED" in joined:
        actions.append("Verify the report against the evidence directory so digests are independently recomputed.")
    if "UNSAFE" in joined:
        actions.append("Reference evidence by a path inside the evidence directory.")
    if "MALFORMED" in joined or "UNSUPPORTED" in joined or "NOT_OBJECT" in joined or "UNKNOWN_FIELDS" in joined:
        actions.append("Correct the provenance record from source evidence. Do not edit a digest to match changed bytes.")
    return actions


def assess_evidence(
    records: Sequence[Mapping[str, Any]] = (),
    *,
    refs: Sequence[str] = (),
    evidence_base: str | Path | Sequence[str | Path] | None = None,
    now: str | None = None,
    trust_framework_computed_digests: bool = False,
) -> dict[str, Any]:
    """Assess evidence records and bare references.

    VERIFIED requires complete provenance and an independent digest
    recomputation from a file under ``evidence_base``. Without a base
    directory no file is read and complete records stay UNVERIFIED and
    self reported, unless the calling process itself computed the
    digest from source bytes and sets
    ``trust_framework_computed_digests``. That trust applies only at
    issuance. A later reader must still recompute from files. A
    referenced file that is absent is MISSING. A
    digest mismatch, conflicting duplicate, unsafe path, or malformed
    record is INVALID.
    """
    if evidence_base is None:
        bases: list[Path] = []
    elif isinstance(evidence_base, (str, Path)):
        bases = [Path(evidence_base)]
    else:
        bases = [Path(base) for base in evidence_base]
    if now and _parse_timestamp(now) is None:
        raise ValueError("now must be an ISO 8601 timestamp with timezone")
    reference_time = _parse_timestamp(now) if now else datetime.now(timezone.utc)
    items: list[dict[str, Any]] = []
    by_ref: dict[str, list[Mapping[str, Any]]] = {}
    malformed_without_ref: list[Any] = []
    for record in records:
        if isinstance(record, Mapping) and _clean_string(record.get("ref")):
            by_ref.setdefault(str(record["ref"]).strip(), []).append(record)
        else:
            malformed_without_ref.append(record)

    all_refs = sorted({str(ref).strip() for ref in refs if _clean_string(ref)} | set(by_ref))
    for ref in all_refs:
        group = by_ref.get(ref, [])
        if not group:
            codes = ["EVIDENCE_REF_WITHOUT_PROVENANCE"]
            status = "UNVERIFIED"
            if bases:
                resolved_candidates = [
                    resolved for base in bases
                    if (resolved := _resolve_under_base(ref, base)) is not None
                ]
                if not resolved_candidates:
                    status = "INVALID"
                    codes.append("UNSAFE_EVIDENCE_REF_OUTSIDE_EVIDENCE_BASE")
                elif not any(path.is_file() for path in resolved_candidates):
                    status = "MISSING"
                    codes.append("EVIDENCE_FILE_MISSING")
            items.append({
                "ref": ref,
                "status": status,
                "verification_basis": "none",
                "reason_codes": codes,
                "expected_sha256": None,
                "observed_sha256": None,
                "missing_provenance_fields": list(REQUIRED_PROVENANCE_FIELDS),
                "provenance": None,
                "corrective_actions": _corrective_actions(codes),
            })
            continue
        digests = {str(record.get("sha256", "")).strip().lower() for record in group}
        # Prefer a complete record for display, but conflicting digests
        # for one ref are invalid no matter which record is shown.
        record = sorted(group, key=lambda item: len(validate_provenance_record(item)))[0]
        codes = validate_provenance_record(record)
        # A malformed or incomplete duplicate record for the same ref
        # cannot be hidden behind a complete one. Every record for
        # the ref must be complete. Records from different recorders
        # may legitimately name different software or dataset context
        # for the same file, so identity fields are not required to
        # agree across duplicates. The digest must agree, below.
        for duplicate in group:
            codes.extend(validate_provenance_record(duplicate))
        missing_set = {
            field for duplicate in group
            for field in provenance_missing_fields(duplicate)}
        # The item records the displayed provenance missing fields,
        # so the report contract stays consistent. Incompleteness
        # in any duplicate still blocks VERIFIED below.
        missing_fields = provenance_missing_fields(record)
        any_missing_fields = [
            field for field in REQUIRED_PROVENANCE_FIELDS
            if field in missing_set]
        if any_missing_fields and not missing_fields:
            codes.append("DUPLICATE_PROVENANCE_INCOMPLETE")
        provenance = {field: record.get(field) for field in sorted(RECORD_FIELDS) if field in record}
        expected = str(record["sha256"]).strip().lower() if _clean_string(record.get("sha256")) else None
        observed: str | None = None
        status: str
        basis = "self_reported"
        structural = [
            code for code in codes
            if not code.startswith("MISSING_PROVENANCE_")
            and code != "DUPLICATE_PROVENANCE_INCOMPLETE"]
        if len(digests) > 1:
            codes.append("CONFLICTING_PROVENANCE_DIGESTS_FOR_REF")
            structural.append("CONFLICTING_PROVENANCE_DIGESTS_FOR_REF")
        for duplicate in group:
            created = _parse_timestamp(duplicate.get("created_at"))
            if created is not None and reference_time is not None and created > reference_time:
                codes.append("PROVENANCE_CREATED_AT_IN_FUTURE")
                structural.append("PROVENANCE_CREATED_AT_IN_FUTURE")
                break
        if structural:
            status = "INVALID"
        elif not bases and trust_framework_computed_digests and not any_missing_fields and record.get("digest_origin") == "computed_by_framework":
            status = "VERIFIED"
            basis = "independent_recomputation"
            observed = expected
            codes.append("DIGEST_COMPUTED_BY_FRAMEWORK_FROM_SOURCE_BYTES")
        elif not bases:
            status = "UNVERIFIED"
            codes.append("SELF_REPORTED_DIGEST_NOT_RECOMPUTED")
        else:
            resolved_candidates = [
                resolved for base in bases
                if (resolved := _resolve_under_base(ref, base)) is not None
            ]
            existing = []
            for path in resolved_candidates:
                if path.is_file() and path not in existing:
                    existing.append(path)
            if not resolved_candidates:
                status = "INVALID"
                codes.append("UNSAFE_EVIDENCE_REF_OUTSIDE_EVIDENCE_BASE")
            elif not existing:
                status = "MISSING"
                codes.append("EVIDENCE_FILE_MISSING")
            else:
                # The same name in two bases with different bytes is
                # ambiguous and must not verify against whichever
                # base happened to be listed first.
                try:
                    observed_digests = {sha256_file(path) for path in existing}
                except (OSError, ValueError):
                    observed_digests = set()
                basis = "independent_recomputation"
                if len(observed_digests) > 1:
                    status = "INVALID"
                    codes.append("AMBIGUOUS_EVIDENCE_BASE_MATCH")
                elif not observed_digests:
                    status = "INVALID"
                    codes.append("EVIDENCE_FILE_NOT_REGULAR_OR_UNREADABLE")
                elif expected is None or next(iter(observed_digests)) != expected:
                    status = "INVALID"
                    codes.append("EVIDENCE_DIGEST_MISMATCH_MODIFIED_OR_WRONG_FILE")
                else:
                    observed = expected
                    if any_missing_fields:
                        status = "UNVERIFIED"
                        codes.append("DIGEST_MATCHES_BUT_PROVENANCE_INCOMPLETE")
                    else:
                        status = "VERIFIED"
                        codes.append("DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES")
        codes = sorted(set(codes))
        items.append({
            "ref": ref,
            "status": status,
            "verification_basis": basis if status != "INVALID" or observed is not None else "self_reported",
            "reason_codes": codes,
            "expected_sha256": expected,
            # Only a matching digest is disclosed. Emitting the true
            # digest of a mismatched file would turn a hostile
            # manifest into a hash oracle for files under the
            # evidence base. Match or mismatch is all a reader needs.
            "observed_sha256": observed if observed is not None and observed == expected else None,
            "missing_provenance_fields": missing_fields,
            "provenance": provenance,
            "corrective_actions": _corrective_actions(codes),
        })

    for record in malformed_without_ref:
        codes = validate_provenance_record(record) or ["PROVENANCE_REF_MISSING"]
        items.append({
            "ref": None,
            "status": "INVALID",
            "verification_basis": "none",
            "reason_codes": sorted(set(codes)),
            "expected_sha256": None,
            "observed_sha256": None,
            "missing_provenance_fields": list(REQUIRED_PROVENANCE_FIELDS),
            # Unknown fields are never echoed. A hostile record must
            # not be able to copy arbitrary strings into a result a
            # caller may export.
            "provenance": (
                {field: record.get(field) for field in sorted(RECORD_FIELDS)
                 if field in record
                 and isinstance(record.get(field), (str, type(None)))}
                if isinstance(record, Mapping) else None),
            "corrective_actions": _corrective_actions(codes),
        })

    if not items:
        codes = ["NO_EVIDENCE_REFERENCED"]
        items.append({
            "ref": None,
            "status": "MISSING",
            "verification_basis": "none",
            "reason_codes": codes,
            "expected_sha256": None,
            "observed_sha256": None,
            "missing_provenance_fields": list(REQUIRED_PROVENANCE_FIELDS),
            "provenance": None,
            "corrective_actions": _corrective_actions(codes),
        })

    counts = {state: sum(item["status"] == state for item in items) for state in EVIDENCE_STATES}
    if counts["INVALID"]:
        overall = "INVALID"
    elif counts["MISSING"]:
        overall = "MISSING"
    elif counts["UNVERIFIED"]:
        overall = "UNVERIFIED"
    else:
        overall = "VERIFIED"
    bases = {item["verification_basis"] for item in items}
    aggregate_basis = (
        "independent_recomputation" if bases == {"independent_recomputation"}
        else "self_reported" if "self_reported" in bases
        else "none"
    )
    reason_codes = sorted({code for item in items for code in item["reason_codes"]})
    return {
        "schema_version": EVIDENCE_SCHEMA_VERSION,
        "status": overall,
        "verification_basis": aggregate_basis,
        "independently_verified": overall == "VERIFIED",
        "self_reported": aggregate_basis == "self_reported",
        "counts": counts,
        "items": items,
        "reason_codes": reason_codes,
        "corrective_actions": _corrective_actions(reason_codes),
        "digest_meaning": "SHA-256 proves integrity against the recorded digest, not truth of the contents.",
    }


def _claimed_evidence_refs(report: Mapping[str, Any]) -> tuple[set[str], list[str]]:
    """Evidence references the report gates claim, plus structure codes.

    Collects gate evidence_refs, evidence_refs_by_side, and the
    pretraining evidence references recorded in gate details. A claim
    that is not a non empty string, or a by side set that disagrees
    with the gate evidence_refs union, is a structural defect.
    """
    claimed: set[str] = set()
    codes: list[str] = []
    gates = report.get("gates") if isinstance(report, Mapping) else None
    if gates is None:
        return claimed, codes
    if not isinstance(gates, list):
        return claimed, ["REPORT_GATES_MALFORMED"]
    for gate in gates:
        if not isinstance(gate, Mapping):
            codes.append("REPORT_GATES_MALFORMED")
            continue
        gate_refs: set[str] = set()
        refs = gate.get("evidence_refs", [])
        if not isinstance(refs, list) or not all(_clean_string(ref) for ref in refs):
            codes.append("REPORT_GATE_EVIDENCE_REFS_MALFORMED")
        else:
            gate_refs = {str(ref).strip() for ref in refs}
            claimed |= gate_refs
        by_side = gate.get("evidence_refs_by_side")
        if by_side is not None:
            if not isinstance(by_side, Mapping) or not all(
                isinstance(values, list)
                and all(_clean_string(ref) for ref in values)
                for values in by_side.values()
            ):
                codes.append("REPORT_GATE_EVIDENCE_REFS_MALFORMED")
            else:
                side_refs = {
                    str(ref).strip()
                    for values in by_side.values() for ref in values
                }
                claimed |= side_refs
                if isinstance(refs, list) and side_refs != gate_refs:
                    codes.append("REPORT_GATE_EVIDENCE_REFS_BY_SIDE_MISMATCH")
        if gate.get("gate") == "pretraining_overlap":
            details = gate.get("details")
            if isinstance(details, Mapping):
                for side in ("reference", "candidate"):
                    side_details = details.get(side)
                    if not isinstance(side_details, Mapping):
                        continue
                    for field in ("evidence_refs", "resolved_evidence"):
                        entries = side_details.get(field, [])
                        if not isinstance(entries, list):
                            codes.append("REPORT_GATE_EVIDENCE_REFS_MALFORMED")
                            continue
                        for entry in entries:
                            if isinstance(entry, Mapping) and _clean_string(entry.get("ref")):
                                claimed.add(str(entry["ref"]).strip())
                            elif isinstance(entry, str) and _clean_string(entry):
                                claimed.add(entry.strip())
    return claimed, sorted(set(codes))


def verify_report_evidence(
    report: Mapping[str, Any],
    evidence_base: str | Path | Sequence[str | Path],
    *,
    now: str | None = None,
) -> dict[str, Any]:
    """Recompute evidence digests for a saved report.

    This is the after report check that detects evidence modified or
    removed since the report was issued. The report itself is not
    mutated. Legacy reports without provenance assess as UNVERIFIED or
    MISSING, never VERIFIED.

    Every evidence reference claimed by a gate, by side, or by the
    pretraining gate details must have exactly one evidence item.
    Deleting a failing item therefore does not produce a clean
    verification. The claimed reference is assessed again and the
    mismatch is INVALID. Evidence items beyond the gate claims are
    allowed because bundles legitimately carry provenance for supplied
    vocabulary, mapping, config and manifest files that no single
    gate claims. Those items are still recomputed.

    The report is unsigned. Verification covers evidence bytes against
    the digests recorded in the report. It does not authenticate the
    report, its gate results, or its claims, because an editor can
    change all of them together.
    """
    section = report.get("evidence_integrity") if isinstance(report, Mapping) else None
    records: list[Any] = []
    refs: list[str] = []
    item_refs: list[str] = []
    if isinstance(section, Mapping) and isinstance(section.get("items"), list):
        for item in section["items"]:
            if not isinstance(item, Mapping):
                # A malformed item is INVALID evidence, never silently
                # dropped so the remaining items can verify.
                records.append(item)
                continue
            if _clean_string(item.get("ref")):
                item_refs.append(str(item["ref"]).strip())
            provenance = item.get("provenance")
            if isinstance(provenance, Mapping) and provenance:
                if (
                    _clean_string(item.get("ref"))
                    and str(provenance.get("ref", "")).strip() != str(item["ref"]).strip()
                ):
                    records.append({**dict(provenance), "ref_mismatch": True})
                else:
                    records.append(provenance)
            elif _clean_string(item.get("ref")):
                refs.append(str(item["ref"]))
            else:
                records.append(item)
    claimed, crosscheck_codes = _claimed_evidence_refs(report) if isinstance(report, Mapping) else (set(), [])
    # Cross-check provenance identities against report identities
    # where the record names a side and the report records a plain
    # identity for that side. Redacted tokens and absent identities
    # cannot be compared and are not treated as mismatches. This
    # catches a record copied from another dataset or checkpoint. It
    # cannot catch a forger who edits every field together, because
    # the report is unsigned.
    identities = report.get("identities") if isinstance(report, Mapping) else None
    if isinstance(identities, Mapping):
        for record in records:
            if not isinstance(record, Mapping):
                continue
            side = record.get("side")
            if side not in ("reference", "candidate"):
                continue
            identity = identities.get(side)
            if not isinstance(identity, Mapping):
                continue
            for record_field, identity_field in (
                    ("dataset_id", "dataset_id"),
                    ("checkpoint_id", "checkpoint_id")):
                recorded = record.get(record_field)
                expected_identity = identity.get(identity_field)
                if (
                    _clean_string(recorded)
                    and _clean_string(expected_identity)
                    and not str(recorded).startswith("redacted_")
                    and not str(expected_identity).startswith("redacted_")
                    and str(recorded).strip() != str(expected_identity).strip()
                ):
                    crosscheck_codes.append(
                        "REPORT_PROVENANCE_IDENTITY_MISMATCH")
    if len(item_refs) != len(set(item_refs)):
        crosscheck_codes.append("REPORT_EVIDENCE_ITEM_DUPLICATE_REF")
    missing_claims = claimed - set(item_refs)
    if missing_claims:
        crosscheck_codes.append("REPORT_GATE_EVIDENCE_CLAIM_WITHOUT_ITEM")
        # Assess the deleted claims as bare references so the result
        # names them as missing or unverified instead of hiding them.
        refs.extend(sorted(missing_claims))
    result = assess_evidence(records, refs=refs, evidence_base=evidence_base, now=now)
    if crosscheck_codes:
        crosscheck_codes = sorted(set(crosscheck_codes))
        result["items"].append({
            "ref": None,
            "status": "INVALID",
            "verification_basis": "none",
            "reason_codes": crosscheck_codes,
            "expected_sha256": None,
            "observed_sha256": None,
            "missing_provenance_fields": [],
            "provenance": None,
            "corrective_actions": [
                "Restore the complete original report and evidence set. "
                "Gate evidence claims and evidence items must match."],
        })
        result["counts"]["INVALID"] += 1
        result["status"] = "INVALID"
        result["independently_verified"] = False
        result["reason_codes"] = sorted(
            set(result["reason_codes"]) | set(crosscheck_codes))
        for action in result["items"][-1]["corrective_actions"]:
            if action not in result["corrective_actions"]:
                result["corrective_actions"].append(action)
    result["report_run_id"] = report.get("run_id") if isinstance(report, Mapping) else None
    result["report_schema_version"] = report.get("schema_version") if isinstance(report, Mapping) else None
    result["claimed_evidence_refs"] = sorted(claimed)
    result["item_evidence_refs"] = sorted(set(item_refs))
    result["report_signed"] = False
    result["report_authenticated"] = False
    result["authentication"] = "unauthenticated_unsigned_report"
    result["verification_scope"] = (
        "Evidence bytes were recomputed against the digests recorded "
        "in this unsigned report. Verification does not authenticate "
        "the report itself, its gate results, or its overall disposition.")
    # Evidence base directories are local absolute paths and are not
    # echoed into a result that may be exported or shared.
    result["evidence_base"] = (
        "evidence_base_1" if isinstance(evidence_base, (str, Path))
        else [f"evidence_base_{index + 1}" for index, _ in enumerate(evidence_base)]
    )
    return result


def canonical_json_bytes(value: Any) -> bytes:
    """Canonical JSON bytes used when a digest covers a JSON object."""
    return json.dumps(value, sort_keys=True, separators=(",", ":"), default=str).encode()
