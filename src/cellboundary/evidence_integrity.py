"""Evidence provenance and SHA-256 integrity checks.

A digest proves that bytes match a recorded digest. It does not prove
that the contents are true, complete, or scientifically valid. A record
carried inside a manifest or report is self reported until this module
recomputes the digest from the referenced local file. Missing
provenance is therefore never VERIFIED.

Digest matching alone is not enough for VERIFIED either. When the
evidence file is present locally its content is parsed. A structured
evidence record is a JSON object with a kind, a subject_id, and a
measured object holding the values the record claims, for example
checkpoint_sha256, vocabulary_size, donor_count, label_set, and
accession_ids. Recognised structured artifacts such as a manifest, a
build record, a checkpoint config, a vocabulary, label definitions, or
a gene mapping are parsed in their own shape and the same measured
values are derived from them. A checkpoint file must at least look
like binary checkpoint bytes, not plain text. One line of free text,
or anything else that cannot be parsed into measured values, cannot
support VERIFIED. Measured values are cross checked against the
claims recorded in the provenance record and against the dataset and
checkpoint identities in that record. A contradiction is INVALID. An
unparseable file is UNVERIFIED, which caps a report at UNKNOWN.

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
    "evidence_id",
    "kind",
    "subject_id",
    "claims",
    "field_sources",
}
EVIDENCE_KINDS = (
    "gate_evidence",
    "pretraining_overlap",
    "manifest",
    "build_record",
    "inspect_record",
    "report",
    "checkpoint_config",
    "checkpoint_vocabulary",
    "vocabulary",
    "checkpoint_file",
    "label_definitions",
    "gene_mapping",
    "evidence_record",
)
# Scope qualifiers. These travel with every PASS, VERIFIED, and
# COMPATIBLE token this package prints or writes, because the tokens
# alone read as a biological safety claim and they are not one.
PASS_SCOPE = (
    "PASS covers the recorded fields only. It is not biological "
    "safety, it does not prove the gates predict transfer failure, "
    "and gate validity is unproven.")
VERIFIED_SCOPE = (
    "VERIFIED means the evidence files present locally match the "
    "recorded hashes and their parsed measured values match the "
    "recorded claims. The report itself is unsigned unless a "
    "trusted digest supplied out of band matches it.")
COMPATIBLE_SCOPE = (
    "COMPATIBLE covers recorded metadata only. It is not proof "
    "that the checkpoint and cohort are biologically compatible.")
# Evidence content is parsed only up to this size. A larger file can
# still be hashed, but its content is not cross checked, so it cannot
# support VERIFIED on content grounds.
MAX_EVIDENCE_CONTENT_BYTES = 64 * 1024 * 1024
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
    if "kind" in record and record["kind"] is not None and record["kind"] not in EVIDENCE_KINDS:
        codes.append("PROVENANCE_KIND_UNSUPPORTED")
    for field in ("evidence_id", "subject_id"):
        if field in record and record[field] is not None and not _clean_string(record[field]):
            codes.append(f"PROVENANCE_{field.upper()}_MALFORMED")
    claims = record.get("claims")
    if claims is not None and (
        not isinstance(claims, Mapping)
        or not claims
        or not all(_clean_string(name) and _claim_value_ok(value)
                   for name, value in claims.items())
    ):
        codes.append("PROVENANCE_CLAIMS_MALFORMED")
    field_sources = record.get("field_sources")
    if field_sources is not None and (
        not isinstance(field_sources, Mapping)
        or not all(
            _clean_string(name)
            and (_clean_string(value)
                 or (isinstance(value, list) and bool(value)
                     and all(_clean_string(item) for item in value)))
            for name, value in field_sources.items())
    ):
        codes.append("PROVENANCE_FIELD_SOURCES_MALFORMED")
    return sorted(set(codes))


def _claim_value_ok(value: Any) -> bool:
    """Claim values are scalars or flat lists of scalars."""
    if isinstance(value, bool) or value is None:
        return isinstance(value, bool)
    if isinstance(value, (int, float)):
        return value == value and value not in (float("inf"), float("-inf"))
    if isinstance(value, str):
        return bool(value.strip())
    if isinstance(value, list):
        return bool(value) and all(
            isinstance(item, (str, int, float)) and not isinstance(item, bool)
            and (not isinstance(item, str) or bool(item.strip()))
            for item in value)
    return False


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
    evidence_id: str | None = None,
    kind: str | None = None,
    subject_id: str | None = None,
    claims: Mapping[str, Any] | None = None,
    field_sources: Mapping[str, Any] | None = None,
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
    if evidence_id is not None:
        if not _clean_string(evidence_id):
            raise ValueError("evidence_id must be a non empty string")
        record["evidence_id"] = evidence_id.strip()
    if kind is not None:
        if kind not in EVIDENCE_KINDS:
            raise ValueError(f"kind must be one of {EVIDENCE_KINDS}")
        record["kind"] = kind
    if subject_id is not None:
        if not _clean_string(subject_id):
            raise ValueError("subject_id must be a non empty string")
        record["subject_id"] = subject_id.strip()
    if claims is not None:
        if not isinstance(claims, Mapping) or not claims or not all(
                _clean_string(name) and _claim_value_ok(value)
                for name, value in claims.items()):
            raise ValueError("claims must map field names to scalar or flat list values")
        record["claims"] = dict(claims)
    if field_sources is not None:
        record["field_sources"] = dict(field_sources)
        codes = validate_provenance_record(record)
        if "PROVENANCE_FIELD_SOURCES_MALFORMED" in codes:
            raise ValueError("field_sources must map field names to evidence ids")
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


_MEASURED_ALIASES = {
    "vocab_size": "vocabulary_size",
    "gene_count": "vocabulary_size",
    "n_genes": "vocabulary_size",
    "n_donors": "donor_count",
    "donors": "donor_count",
    "n_cells": "cell_count",
    "labels": "label_set",
    "label_vocabulary": "label_set",
    "accessions": "accession_ids",
    "accessions_checked": "accession_ids",
    "checkpoint_hash": "checkpoint_sha256",
    "genes": "gene_set",
    "gene_ids": "gene_set",
}
_KNOWN_MEASURED_FIELDS = {
    "checkpoint_sha256", "checkpoint_id", "dataset_id",
    "vocabulary_size", "donor_count", "cell_count", "label_set",
    "label_count", "accession_ids", "gene_set", "embedding_dimension",
    "sequence_limit", "overall_disposition", "gate_count",
    "mapping_rows", "overlap_level", "truncated_cells",
    "total_cells", "label_flip_cells", "replicates",
}
_SET_MEASURED_FIELDS = {"label_set", "accession_ids", "gene_set"}
_CONFIG_FIELDS = {
    "vocab_size": "vocabulary_size",
    "hidden_size": "embedding_dimension",
    "max_position_embeddings": "sequence_limit",
    "n_positions": "sequence_limit",
    "max_seq_len": "sequence_limit",
}


def _read_capped_bytes(path: Path, cap: int) -> bytes | None:
    """Read a regular file up to cap bytes. None means over the cap."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as error:
        raise OSError("evidence file could not be read") from error
    with os.fdopen(fd, "rb") as handle:
        if not stat_module.S_ISREG(os.fstat(handle.fileno()).st_mode):
            raise ValueError("evidence path is not a regular file")
        raw = handle.read(cap + 1)
    return None if len(raw) > cap else raw


def _normalise_measured(measured: Mapping[str, Any]) -> dict[str, Any]:
    normalised: dict[str, Any] = {}
    for name, value in measured.items():
        if _clean_string(name):
            normalised[_MEASURED_ALIASES.get(str(name).strip(), str(name).strip())] = value
    return normalised


def _manifest_measured(data: Mapping[str, Any]) -> dict[str, Any]:
    measured: dict[str, Any] = {}
    dataset = data.get("dataset") if isinstance(data.get("dataset"), Mapping) else {}
    model = data.get("model") if isinstance(data.get("model"), Mapping) else {}
    cells = data.get("cells") if isinstance(data.get("cells"), Mapping) else {}
    genes = data.get("genes") if isinstance(data.get("genes"), Mapping) else {}
    labels = data.get("labels") if isinstance(data.get("labels"), Mapping) else {}
    truncation = data.get("truncation") if isinstance(data.get("truncation"), Mapping) else {}
    if _clean_string(dataset.get("id")):
        measured["dataset_id"] = dataset["id"].strip()
    accessions = [dataset[field].strip() for field in ("accession", "study_accession")
                  if _clean_string(dataset.get(field))]
    if accessions:
        measured["accession_ids"] = accessions
    if _clean_string(model.get("id")):
        measured["checkpoint_id"] = model["id"].strip()
    if _clean_string(model.get("checkpoint_sha256")):
        measured["checkpoint_sha256"] = model["checkpoint_sha256"].strip().lower()
    if isinstance(model.get("input_dimension"), int):
        measured["embedding_dimension"] = model["input_dimension"]
    if isinstance(cells.get("ids"), list):
        measured["cell_count"] = len(cells["ids"])
    if isinstance(cells.get("donor_ids"), list):
        measured["donor_count"] = len({str(item) for item in cells["donor_ids"]})
    if isinstance(genes.get("ids"), list):
        measured["vocabulary_size"] = len(genes["ids"])
        measured["gene_set"] = [str(item) for item in genes["ids"]]
    if isinstance(labels.get("vocabulary"), list):
        measured["label_set"] = [str(item) for item in labels["vocabulary"]]
        measured["label_count"] = len(labels["vocabulary"])
    if isinstance(truncation.get("sequence_limit"), int):
        measured["sequence_limit"] = truncation["sequence_limit"]
    return measured


def _build_record_measured(data: Mapping[str, Any]) -> dict[str, Any]:
    measured: dict[str, Any] = {}
    sources = [data]
    for side in ("reference", "candidate"):
        if isinstance(data.get(side), Mapping):
            sources.append(data[side])
    for source in sources:
        for field in ("cell_count", "donor_count", "label_count"):
            if isinstance(source.get(field), int) and field not in measured:
                measured[field] = source[field]
        genes = source.get("genes")
        if isinstance(genes, Mapping) and isinstance(genes.get("gene_count"), int):
            measured.setdefault("vocabulary_size", genes["gene_count"])
    return measured


def _parse_structured_json(data: Any) -> tuple[str, str | None, dict[str, Any]] | None:
    """Kind, subject, and measured values from a parsed JSON value."""
    if isinstance(data, list):
        if data and all(_clean_string(item) for item in data):
            return "vocabulary", None, {
                "vocabulary_size": len({str(item) for item in data}),
                "gene_set": [str(item) for item in data],
            }
        return None
    if not isinstance(data, Mapping) or not data:
        return None
    measured_raw = data.get("measured", data.get("measured_values"))
    if _clean_string(data.get("kind")) and _clean_string(data.get("subject_id")) \
            and isinstance(measured_raw, Mapping) and measured_raw \
            and all(_claim_value_ok(value) for value in measured_raw.values()):
        return str(data["kind"]).strip(), str(data["subject_id"]).strip(), \
            _normalise_measured(measured_raw)
    if _clean_string(data.get("artifact_id")) \
            and data.get("schema_version") in ("1.0", "1.1") \
            and any(isinstance(data.get(section), Mapping)
                    for section in ("dataset", "model", "genes", "cells")):
        measured = _manifest_measured(data)
        if measured:
            return "manifest", str(data["artifact_id"]).strip(), measured
        return None
    if isinstance(data.get("gates"), list) and _clean_string(data.get("overall_disposition")):
        return "report", None, {
            "overall_disposition": data["overall_disposition"],
            "gate_count": len(data["gates"]),
        }
    if data.get("tool") == "cellboundary inspect" \
            and _clean_string(data.get("overall_disposition")):
        return "inspect_record", None, {
            "overall_disposition": data["overall_disposition"],
        }
    if _clean_string(data.get("builder")) or (
            isinstance(data.get("reference"), Mapping)
            and isinstance(data.get("candidate"), Mapping)):
        measured = _build_record_measured(data)
        if measured:
            return "build_record", None, measured
        return None
    config = {target: data[source] for source, target in _CONFIG_FIELDS.items()
              if isinstance(data.get(source), int)
              and not isinstance(data.get(source), bool)}
    if config:
        return "checkpoint_config", None, config
    if all(_clean_string(name) and isinstance(value, int)
           and not isinstance(value, bool) for name, value in data.items()):
        return "vocabulary", None, {
            "vocabulary_size": len(data),
            "gene_set": [str(name) for name in data],
        }
    if all(_clean_string(name) and _clean_string(value)
           for name, value in data.items()):
        return "label_definitions", None, {
            "label_set": [str(name) for name in data],
            "label_count": len(data),
        }
    return None


def _values_match(field: str, measured: Any, claimed: Any) -> bool:
    if field in _SET_MEASURED_FIELDS:
        if not isinstance(measured, list) or not isinstance(claimed, list):
            return False
        return {str(item) for item in measured} == {str(item) for item in claimed}
    if field == "checkpoint_sha256":
        return isinstance(measured, str) and isinstance(claimed, str) \
            and measured.strip().lower() == claimed.strip().lower()
    if isinstance(measured, bool) or isinstance(claimed, bool):
        return measured is claimed
    if isinstance(measured, (int, float)) and isinstance(claimed, (int, float)):
        return float(measured) == float(claimed)
    return measured == claimed


def _parse_evidence_content(
    path: Path,
    record: Mapping[str, Any],
    expected_claims: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Parse one evidence file and cross check its measured values.

    Returns a status of ok, unstructured, or mismatch, reason codes,
    and a summary that names the kind and the measured fields without
    echoing measured values into a report.
    """
    declared = record.get("kind") if record.get("kind") in EVIDENCE_KINDS else None
    summary: dict[str, Any] = {
        "kind": declared,
        "measured_fields": [],
        "cross_checked_fields": [],
        "subject_matches": None,
    }
    kind: str | None = None
    subject: str | None = None
    measured: dict[str, Any] = {}
    if declared == "checkpoint_file":
        # A checkpoint can be far larger than the parse cap. Only the
        # head is sniffed. The digest itself was already recomputed
        # and matched by the caller, so it is the measured value.
        try:
            flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
            with os.fdopen(os.open(path, flags), "rb") as handle:
                if not stat_module.S_ISREG(os.fstat(handle.fileno()).st_mode):
                    raise ValueError("evidence path is not a regular file")
                head = handle.read(8192)
        except (OSError, ValueError):
            return {"status": "unstructured",
                    "codes": ["EVIDENCE_CONTENT_UNREADABLE"],
                    "summary": summary}
        binary = b"\x00" in head or head.startswith(
            (b"PK\x03\x04", b"\x89HDF\r\n\x1a\n"))
        if not binary:
            return {"status": "mismatch",
                    "codes": ["EVIDENCE_CONTENT_KIND_MISMATCH"],
                    "summary": summary}
        kind = "checkpoint_file"
        recorded = record.get("sha256")
        measured = {"checkpoint_sha256": str(recorded).strip().lower()} \
            if _clean_string(recorded) else {}
        raw = b""
    else:
        try:
            raw = _read_capped_bytes(path, MAX_EVIDENCE_CONTENT_BYTES)
        except (OSError, ValueError):
            return {"status": "unstructured",
                    "codes": ["EVIDENCE_CONTENT_UNREADABLE"],
                    "summary": summary}
        if raw is None:
            return {"status": "unstructured",
                    "codes": ["EVIDENCE_CONTENT_TOO_LARGE_TO_PARSE"],
                    "summary": summary}
    if declared != "checkpoint_file":
        parsed: Any = None
        try:
            parsed = json.loads(raw.decode("utf-8"))
        except (ValueError, UnicodeDecodeError, RecursionError):
            parsed = None
        structured = _parse_structured_json(parsed) if parsed is not None else None
        if structured is not None:
            kind, subject, measured = structured
        elif declared in ("vocabulary", "checkpoint_vocabulary"):
            try:
                lines = [line.strip() for line in raw.decode("utf-8").splitlines()
                         if line.strip()]
            except UnicodeDecodeError:
                lines = []
            if lines and all(not any(char.isspace() for char in line)
                             for line in lines):
                kind = declared
                measured = {"vocabulary_size": len(set(lines)),
                            "gene_set": lines}
        elif declared == "gene_mapping":
            try:
                text_lines = [line for line in raw.decode("utf-8").splitlines()
                              if line.strip()]
            except UnicodeDecodeError:
                text_lines = []
            header = text_lines[0].casefold() if text_lines else ""
            if len(text_lines) > 1 and "source" in header and "target" in header:
                kind = "gene_mapping"
                measured = {"mapping_rows": len(text_lines) - 1}
    if kind is None or not measured:
        return {"status": "unstructured",
                "codes": ["EVIDENCE_CONTENT_NOT_STRUCTURED"],
                "summary": summary}
    summary["kind"] = kind
    summary["measured_fields"] = sorted(
        field for field in measured if field in _KNOWN_MEASURED_FIELDS)
    codes: list[str] = []
    compatible_kinds = {
        "vocabulary": {"vocabulary", "checkpoint_vocabulary"},
        "checkpoint_vocabulary": {"vocabulary", "checkpoint_vocabulary"},
    }
    if declared is not None and declared not in ("gate_evidence", "evidence_record") \
            and kind not in compatible_kinds.get(declared, {declared}):
        # A strict record naming its own kind is checked against the
        # declared kind below. Recognised artifacts must match the
        # kind the provenance record declared for them.
        if not (subject is not None and kind in EVIDENCE_KINDS):
            codes.append("EVIDENCE_CONTENT_KIND_MISMATCH")
    if subject is not None and kind in EVIDENCE_KINDS and declared is not None \
            and kind != declared and declared not in ("gate_evidence", "evidence_record"):
        codes.append("EVIDENCE_CONTENT_KIND_MISMATCH")
    identities = {
        str(record[field]).strip() for field in
        ("subject_id", "dataset_id", "checkpoint_id")
        if _clean_string(record.get(field))
        and not str(record[field]).startswith("redacted_")
    }
    if subject is not None and identities and kind not in (
            "manifest", "build_record", "report", "inspect_record"):
        summary["subject_matches"] = subject in identities
        if subject not in identities:
            codes.append("EVIDENCE_CONTENT_SUBJECT_MISMATCH")
    elif subject is not None and _clean_string(record.get("subject_id")):
        summary["subject_matches"] = subject == str(record["subject_id"]).strip()
        if not summary["subject_matches"]:
            codes.append("EVIDENCE_CONTENT_SUBJECT_MISMATCH")
    for field in ("dataset_id", "checkpoint_id"):
        recorded = record.get(field)
        if field in measured and _clean_string(recorded) \
                and not str(recorded).startswith("redacted_") \
                and str(measured[field]) != str(recorded).strip():
            codes.append("EVIDENCE_CONTENT_IDENTITY_MISMATCH")
    digest = measured.get("checkpoint_sha256")
    if digest is not None and not (isinstance(digest, str)
                                   and _SHA256_RE.match(digest.strip())):
        codes.append("EVIDENCE_CONTENT_CHECKPOINT_SHA256_MALFORMED")
    recorded_checkpoint = record.get("checkpoint_id")
    if digest is not None and _clean_string(recorded_checkpoint) \
            and _SHA256_RE.match(str(recorded_checkpoint).strip()) \
            and str(digest).strip().lower() != str(recorded_checkpoint).strip().lower():
        codes.append("EVIDENCE_CONTENT_IDENTITY_MISMATCH")
    cross_checked: list[str] = []
    claims = record.get("claims") if isinstance(record.get("claims"), Mapping) else {}
    for field, claimed in _normalise_measured(claims).items():
        if field not in measured:
            codes.append("EVIDENCE_CONTENT_CLAIM_NOT_MEASURED")
        elif not _values_match(field, measured[field], claimed):
            codes.append("EVIDENCE_CONTENT_CLAIM_MISMATCH")
        else:
            cross_checked.append(field)
    for field, claimed in _normalise_measured(expected_claims or {}).items():
        if field in measured:
            if not _values_match(field, measured[field], claimed):
                codes.append("EVIDENCE_CONTENT_CLAIM_MISMATCH")
            else:
                cross_checked.append(field)
    summary["cross_checked_fields"] = sorted(set(cross_checked))
    codes = sorted(set(codes))
    if codes:
        status = "unstructured" if codes == ["EVIDENCE_CONTENT_CLAIM_NOT_MEASURED"] \
            else "mismatch"
        return {"status": status, "codes": codes, "summary": summary}
    return {"status": "ok",
            "codes": ["EVIDENCE_CONTENT_PARSED_AND_CROSS_CHECKED"],
            "summary": summary}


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
    if "EVIDENCE_CONTENT_NOT_STRUCTURED" in joined or "CLAIM_NOT_MEASURED" in joined \
            or "TOO_LARGE_TO_PARSE" in joined or "CONTENT_UNREADABLE" in joined:
        actions.append("Supply structured evidence. A JSON record with kind, subject_id, and measured values, or a recognised structured artifact such as a manifest, build record, checkpoint config, or vocabulary. Free text cannot support VERIFIED.")
    if "EVIDENCE_CONTENT" in joined and ("MISMATCH" in joined or "MALFORMED" in joined):
        actions.append("Treat the evidence content as contradicting the recorded claims. Restore the original evidence or rerun and issue a new report with claims the evidence actually measures.")
    if "FIELD_SOURCE_DANGLING" in joined or "DUPLICATE_EVIDENCE_ID" in joined:
        actions.append("Point every provenance field_sources entry at an evidence_id that exists in the evidence list, and keep evidence ids unique.")
    return actions


def assess_evidence(
    records: Sequence[Mapping[str, Any]] = (),
    *,
    refs: Sequence[str] = (),
    evidence_base: str | Path | Sequence[str | Path] | None = None,
    now: str | None = None,
    trust_framework_computed_digests: bool = False,
    expected_claims: Mapping[str, Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    """Assess evidence records and bare references.

    VERIFIED requires complete provenance, an independent digest
    recomputation from a file under ``evidence_base``, and evidence
    content that parses into measured values matching the recorded
    claims. ``expected_claims`` maps a ref to measured values the
    caller expects, checked when the evidence measures that field.
    Claims recorded in the provenance record itself must be measured
    by the evidence. Without a base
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
    # Evidence ids name the entries a field_sources map can point at.
    # An explicit evidence_id must be unique across different refs.
    # A ref itself is also a valid target, so older records without
    # an explicit id can still be referenced.
    id_to_refs: dict[str, set[str]] = {}
    for ref_name, group_records in by_ref.items():
        for group_record in group_records:
            if _clean_string(group_record.get("evidence_id")):
                id_to_refs.setdefault(
                    str(group_record["evidence_id"]).strip(), set()).add(ref_name)
    known_evidence_ids = set(id_to_refs) | set(all_refs)
    duplicate_evidence_ids = {
        evidence_id for evidence_id, owners in id_to_refs.items()
        if len(owners) > 1}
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
                "content_check": None,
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
        content_check: dict[str, Any] | None = None
        # Provenance cross check at issuance. A field_sources entry
        # pointing at an evidence id that is not in the evidence
        # list is a dangling reference. It caps the item at
        # UNVERIFIED, which caps a report at UNKNOWN. A duplicated
        # evidence id makes references ambiguous and is INVALID.
        dangling = False
        for duplicate in group:
            if _clean_string(duplicate.get("evidence_id")) \
                    and str(duplicate["evidence_id"]).strip() in duplicate_evidence_ids:
                codes.append("DUPLICATE_EVIDENCE_ID")
                structural.append("DUPLICATE_EVIDENCE_ID")
            sources = duplicate.get("field_sources")
            if isinstance(sources, Mapping):
                for target in sources.values():
                    targets = target if isinstance(target, list) else [target]
                    if any(not _clean_string(item)
                           or str(item).strip() not in known_evidence_ids
                           for item in targets):
                        dangling = True
        if dangling:
            codes.append("PROVENANCE_FIELD_SOURCE_DANGLING")
        if structural:
            status = "INVALID"
        elif not bases and trust_framework_computed_digests and not any_missing_fields and record.get("digest_origin") == "computed_by_framework":
            basis = "independent_recomputation"
            observed = expected
            codes.append("DIGEST_COMPUTED_BY_FRAMEWORK_FROM_SOURCE_BYTES")
            content_check = {
                "kind": record.get("kind"),
                "measured_fields": [],
                "cross_checked_fields": [],
                "subject_matches": None,
                "parsed": False,
            }
            status = "UNVERIFIED" if dangling else "VERIFIED"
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
                    codes.append("DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES")
                    # The digest matches. Now the content has to
                    # parse into measured values that match the
                    # recorded claims. Free text, a contradiction,
                    # or a dangling field source cannot support
                    # VERIFIED even with a matching hash.
                    content = _parse_evidence_content(
                        existing[0], record,
                        (expected_claims or {}).get(ref))
                    content_check = {**content["summary"],
                                     "parsed": content["status"] == "ok"}
                    codes.extend(content["codes"])
                    if content["status"] == "mismatch":
                        status = "INVALID"
                    elif any_missing_fields:
                        status = "UNVERIFIED"
                        codes.append("DIGEST_MATCHES_BUT_PROVENANCE_INCOMPLETE")
                    elif content["status"] != "ok" or dangling:
                        status = "UNVERIFIED"
                    else:
                        status = "VERIFIED"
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
            "content_check": content_check,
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
            "content_check": None,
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
            "content_check": None,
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
        "pass_scope": PASS_SCOPE,
        "verified_scope": VERIFIED_SCOPE,
        "compatible_scope": COMPATIBLE_SCOPE,
    }


def crosscheck_manifest_provenance(
    manifest: Mapping[str, Any],
) -> list[tuple[str, str]]:
    """Cross check a manifest provenance record at issuance.

    Returns code and finding pairs. An empty list means the checks
    passed. The checks are the ones a manifest can fail before any
    gate runs. Provenance field_sources must point at evidence ids
    that exist in the evidence list. Evidence ids must be unique.
    Recorded hashes must be SHA-256 hex. Claims recorded in an
    evidence provenance record must match the manifest fields they
    name, where the manifest measures that field. A caller that
    issues a report from this manifest caps PASS at UNKNOWN when
    this returns findings, because the paperwork does not agree
    with itself.
    """
    findings: list[tuple[str, str]] = []
    if not isinstance(manifest, Mapping):
        return [("MANIFEST_NOT_OBJECT", "Manifest is not an object.")]
    records = manifest.get("evidence_provenance")
    records = records if isinstance(records, list) else []
    known_ids: set[str] = set()
    id_owners: dict[str, set[str]] = {}
    for record in records:
        if not isinstance(record, Mapping):
            continue
        if _clean_string(record.get("ref")):
            known_ids.add(str(record["ref"]).strip())
        if _clean_string(record.get("evidence_id")):
            evidence_id = str(record["evidence_id"]).strip()
            known_ids.add(evidence_id)
            id_owners.setdefault(evidence_id, set()).add(
                str(record.get("ref", "")).strip())
        digest = record.get("sha256")
        if digest is not None and not (
                isinstance(digest, str) and _SHA256_RE.match(digest.strip())):
            findings.append((
                "PROVENANCE_SHA256_MALFORMED",
                "An evidence provenance record carries a sha256 that "
                "is not 64 hexadecimal characters."))
    for evidence_id, owners in id_owners.items():
        if len(owners) > 1:
            findings.append((
                "DUPLICATE_EVIDENCE_ID",
                "Two evidence records share one evidence_id, so "
                "field_sources references to it are ambiguous."))
    for ref in manifest.get("evidence_refs", []) \
            if isinstance(manifest.get("evidence_refs"), list) else []:
        if _clean_string(ref):
            known_ids.add(str(ref).strip())
    gate_evidence = manifest.get("gate_evidence")
    if isinstance(gate_evidence, Mapping):
        for values in gate_evidence.values():
            if isinstance(values, list):
                known_ids.update(str(value).strip() for value in values
                                 if _clean_string(value))
    pretraining = manifest.get("pretraining_overlap")
    if isinstance(pretraining, Mapping) \
            and isinstance(pretraining.get("evidence_refs"), list):
        for entry in pretraining["evidence_refs"]:
            if isinstance(entry, Mapping):
                if _clean_string(entry.get("ref")):
                    known_ids.add(str(entry["ref"]).strip())
                digest = entry.get("sha256")
                if not (isinstance(digest, str)
                        and _SHA256_RE.match(digest.strip())):
                    findings.append((
                        "PRETRAINING_EVIDENCE_SHA256_MALFORMED",
                        "A pretraining evidence reference carries a "
                        "sha256 that is not 64 hexadecimal characters."))
    model = manifest.get("model") if isinstance(manifest.get("model"), Mapping) else {}
    checkpoint_digest = model.get("checkpoint_sha256")
    if checkpoint_digest is not None and not (
            isinstance(checkpoint_digest, str)
            and _SHA256_RE.match(checkpoint_digest.strip())):
        findings.append((
            "CHECKPOINT_SHA256_MALFORMED",
            "The recorded checkpoint_sha256 is not 64 hexadecimal "
            "characters."))
    provenance = manifest.get("provenance") \
        if isinstance(manifest.get("provenance"), Mapping) else {}
    field_sources = provenance.get("field_sources")
    if field_sources is not None:
        if not isinstance(field_sources, Mapping):
            findings.append((
                "PROVENANCE_FIELD_SOURCES_MALFORMED",
                "Manifest provenance field_sources is not an object "
                "mapping fields to evidence ids."))
        else:
            for field, target in field_sources.items():
                targets = target if isinstance(target, list) else [target]
                if not _clean_string(field) or not targets or any(
                        not _clean_string(item)
                        or str(item).strip() not in known_ids
                        for item in targets):
                    findings.append((
                        "PROVENANCE_FIELD_SOURCE_DANGLING",
                        "Manifest provenance field_sources points at "
                        "an evidence id that is not in the evidence "
                        "list."))
                    break
    measured = _manifest_measured(manifest)
    for record in records:
        if not isinstance(record, Mapping):
            continue
        sources = record.get("field_sources")
        if isinstance(sources, Mapping):
            for target in sources.values():
                targets = target if isinstance(target, list) else [target]
                if any(not _clean_string(item)
                       or str(item).strip() not in known_ids
                       for item in targets):
                    findings.append((
                        "PROVENANCE_FIELD_SOURCE_DANGLING",
                        "An evidence provenance field_sources entry "
                        "points at an evidence id that is not in "
                        "the evidence list."))
                    break
        claims = record.get("claims")
        if isinstance(claims, Mapping):
            for field, claimed in _normalise_measured(claims).items():
                if field in measured and not _values_match(
                        field, measured[field], claimed):
                    findings.append((
                        "EVIDENCE_CLAIM_MANIFEST_MISMATCH",
                        "A claim recorded in evidence provenance "
                        "does not match the manifest field it names."))
                    break
    # One finding per code is enough for a cap decision.
    seen: set[str] = set()
    unique: list[tuple[str, str]] = []
    for code, finding in findings:
        if code not in seen:
            seen.add(code)
            unique.append((code, finding))
    return unique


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

    The overall disposition is also recomputed from the gate
    results, the recomputed evidence status, and the recorded
    checkpoint compatibility, and cross checked against the stored
    overall disposition. Editing gate verdicts to PASS in an
    unsigned report therefore does not verify. Either the stored
    overall disagrees with the gates, or the evidence does not
    support the PASS the edited gates claim.

    The report is unsigned. Verification covers evidence bytes against
    the digests recorded in the report. It does not authenticate the
    report, its gate results, or its claims, because an editor can
    change all of them together. A fully consistent forged report
    with forged structured evidence still passes these checks, which
    is why callers must not call it VERIFIED without a trusted
    digest supplied out of band.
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
    # Expected measured values from the report identities. Checked
    # only where the evidence actually measures the field, so a
    # manifest evidence file without a checkpoint hash is not
    # penalised for a value it never claimed to measure.
    expected_claims: dict[str, dict[str, Any]] = {}
    if isinstance(identities, Mapping):
        for record in records:
            if not isinstance(record, Mapping) \
                    or not _clean_string(record.get("ref")):
                continue
            side = record.get("side")
            identity = identities.get(side) if side in (
                "reference", "candidate") else None
            if isinstance(identity, Mapping) \
                    and _clean_string(identity.get("checkpoint_sha256")) \
                    and not str(identity["checkpoint_sha256"]).startswith("redacted_"):
                expected_claims[str(record["ref"]).strip()] = {
                    "checkpoint_sha256": identity["checkpoint_sha256"]}
    result = assess_evidence(
        records, refs=refs, evidence_base=evidence_base, now=now,
        expected_claims=expected_claims)
    # Recompute the overall disposition from the gates. PASS needs
    # every gate PASS, VERIFIED evidence on recomputation, and
    # COMPATIBLE checkpoint compatibility. Anything else the stored
    # overall claims is a tamper or stale report signal.
    stored_overall = report.get("overall_disposition") \
        if isinstance(report, Mapping) else None
    gates = report.get("gates") if isinstance(report, Mapping) else None
    recomputed_overall: str | None = None
    if isinstance(gates, list) and gates and all(
            isinstance(gate, Mapping)
            and gate.get("result") in ("PASS", "FAIL", "UNKNOWN")
            for gate in gates):
        results = [gate["result"] for gate in gates]
        checkpoint = report.get("checkpoint_compatibility")
        checkpoint_status = checkpoint.get("status") \
            if isinstance(checkpoint, Mapping) else None
        if "FAIL" in results:
            recomputed_overall = "FAIL"
        elif "UNKNOWN" in results:
            recomputed_overall = "UNKNOWN"
        elif result["status"] == "VERIFIED" \
                and checkpoint_status == "COMPATIBLE":
            recomputed_overall = "PASS"
        else:
            recomputed_overall = "UNKNOWN"
        # Missing or invalid evidence after issuance is already
        # the finding. It also explains why a stored PASS no
        # longer recomputes, so it is not relabelled as tampering.
        if stored_overall in ("PASS", "FAIL", "UNKNOWN") \
                and stored_overall != recomputed_overall \
                and result["status"] in ("VERIFIED", "UNVERIFIED"):
            crosscheck_codes.append(
                "REPORT_OVERALL_DISPOSITION_MISMATCHES_GATES")
        quality = report.get("report_quality")
        if isinstance(quality, Mapping) \
                and quality.get("overall_disposition") in (
                    "PASS", "FAIL", "UNKNOWN") \
                and quality.get("overall_disposition") != stored_overall:
            crosscheck_codes.append(
                "REPORT_OVERALL_DISPOSITION_MISMATCHES_GATES")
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
            "content_check": None,
            "corrective_actions": [
                "Restore the complete original report and evidence set. "
                "Gate evidence claims, evidence items, gate results, "
                "and the overall disposition must match."],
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
    result["stored_overall_disposition"] = stored_overall
    result["recomputed_overall_disposition"] = recomputed_overall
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
