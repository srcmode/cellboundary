"""Metadata only checkpoint compatibility verification.

The verifier compares a recorded checkpoint contract, observed local
checkpoint metadata, and a candidate cohort gene panel. It never
downloads anything and never loads or executes checkpoint code or
weights. A checkpoint file may be hashed and a JSON config may be read
as data. Metadata merely existing is not compatibility. Every critical
check must be established from comparable recorded values before the
overall outcome can be COMPATIBLE. Missing comparable values stay
UNKNOWN and recorded contradictions are INCOMPATIBLE.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import stat
from collections import Counter
from pathlib import Path
from typing import Any, Mapping, Sequence

CHECKPOINT_VERIFICATION_VERSION = "1.0"
CHECKPOINT_OUTCOMES = ("COMPATIBLE", "INCOMPATIBLE", "UNKNOWN")
NAMESPACE_ALIASES = {
    "ensembl": "ensembl",
    "ensembl_id": "ensembl",
    "ensembl_ids": "ensembl",
    "symbol": "symbol",
    "gene_symbol": "symbol",
    "gene_symbols": "symbol",
    "hgnc_symbol": "symbol",
    "hgnc": "symbol",
}
_ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?$", re.IGNORECASE)
_ENSEMBL_VERSION_RE = re.compile(r"^(ENS[A-Z]*G\d+)\.\d+$", re.IGNORECASE)
# Legacy readthrough symbols carry one slash between name segments,
# for example THRA1/BTR in the real scGPT blood vocabulary. A slash
# anywhere else stays invalid, so a path cannot pass as a symbol.
_SYMBOL_RE = re.compile(
    r"^[A-Za-z][A-Za-z0-9._-]*(?:/[A-Za-z][A-Za-z0-9._-]*)?$")
_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")
_CONFIG_SCALAR_FIELDS = (
    "architecture",
    "architectures",
    "model_type",
    "hidden_size",
    "hidden_dim",
    "embedding_dimension",
    "d_model",
    "vocab_size",
    "vocabulary_size",
    "max_position_embeddings",
    "max_sequence_length",
    "max_len",
    "num_hidden_layers",
    "n_layer",
    "num_attention_heads",
    "n_head",
    # scGPT args.json names. The real blood checkpoint config uses
    # these, so a supplied config must not read as no config.
    "embsize",
    "ntoken",
    "max_seq_len",
    "nlayers",
    "nheads",
    "d_hid",
    "n_bins",
)
_MAX_METADATA_BYTES = 10 * 1024 * 1024
_MAX_VOCABULARY_ENTRIES = 1_000_000


def _read_capped_regular_file(path: Path, kind: str) -> bytes:
    """Read at most the metadata cap from a regular file.

    Reading one byte past the cap from the open descriptor closes
    the stat then read race where a swapped or grown file was read
    without a cap, and opening without blocking means a FIFO cannot
    hang the loader.
    """
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except FileNotFoundError as error:
        raise ValueError(f"{kind} file not found") from error
    except OSError as error:
        raise ValueError(f"{kind} file could not be read") from error
    # Check the descriptor before fdopen, which raises on a
    # directory with the descriptor number in place of a path.
    if not stat.S_ISREG(os.fstat(fd).st_mode):
        os.close(fd)
        raise ValueError(f"{kind} path is not a regular file")
    with os.fdopen(fd, "rb") as handle:
        raw = handle.read(_MAX_METADATA_BYTES + 1)
    if len(raw) > _MAX_METADATA_BYTES:
        raise ValueError(f"{kind} file exceeds the metadata size cap")
    return raw


def normalize_namespace(value: Any) -> str | None:
    if not isinstance(value, str) or not value.strip():
        return None
    key = value.strip().casefold().replace("-", "_").replace(" ", "_")
    return NAMESPACE_ALIASES.get(key)


def _is_human(organism: Any) -> bool:
    return isinstance(organism, str) and " ".join(organism.strip().casefold().split()) in {
        "human", "homo sapiens",
    }


def normalize_gene_id(value: Any, namespace: str | None = None, organism: Any = None) -> str:
    """Canonical form for comparison. The recorded identifier is kept.

    Ensembl version suffixes are removed and Ensembl identifiers are
    upper cased. Human gene symbols are upper cased. Other symbols keep
    their case because case can carry meaning in other organisms.
    """
    text = str(value).strip()
    canonical_namespace = normalize_namespace(namespace)
    if canonical_namespace == "ensembl" or _ENSEMBL_RE.match(text):
        match = _ENSEMBL_VERSION_RE.match(text)
        return (match.group(1) if match else text).upper()
    if canonical_namespace == "symbol" and _is_human(organism):
        return text.upper()
    return text


def _is_special_token(value: str) -> bool:
    text = value.strip()
    return (text.startswith("<") and text.endswith(">")) or text in {"[PAD]", "[CLS]", "[SEP]", "[MASK]", "[UNK]"}


def inspect_vocabulary(
    genes: Sequence[Any],
    *,
    namespace: str | None = None,
    organism: Any = None,
) -> dict[str, Any]:
    """Inspect a vocabulary or gene panel list without modifying it."""
    raw = [str(gene) for gene in genes]
    stripped = [gene.strip() for gene in raw]
    special = [gene for gene in stripped if _is_special_token(gene)]
    ordinary = [gene for gene in stripped if gene and not _is_special_token(gene)]
    normalized = [normalize_gene_id(gene, namespace, organism) for gene in ordinary]
    raw_counts = Counter(ordinary)
    normalized_counts = Counter(normalized)
    canonical_namespace = normalize_namespace(namespace)
    invalid: list[str] = []
    for gene in ordinary:
        if canonical_namespace == "ensembl" and not _ENSEMBL_RE.match(gene):
            invalid.append(gene)
        elif canonical_namespace == "symbol" and not _SYMBOL_RE.match(gene):
            invalid.append(gene)
    digest_payload = json.dumps(normalized, separators=(",", ":")).encode()
    return {
        "entries": len(raw),
        "gene_entries": len(ordinary),
        "special_tokens": len(special),
        "unique_genes": len(set(ordinary)),
        "unique_normalized_genes": len(set(normalized)),
        "empty_entries": sum(1 for gene in stripped if not gene),
        "duplicate_genes": sorted(gene for gene, count in raw_counts.items() if count > 1),
        "duplicate_normalized_genes": sorted(gene for gene, count in normalized_counts.items() if count > 1),
        "duplicate_gene_count": sum(count - 1 for count in raw_counts.values() if count > 1),
        "duplicate_normalized_count": sum(count - 1 for count in normalized_counts.values() if count > 1),
        "invalid_for_namespace": sorted(set(invalid)),
        "invalid_for_namespace_count": len(invalid),
        "namespace": canonical_namespace,
        "namespace_recorded": namespace,
        "normalized_genes_sha256": hashlib.sha256(digest_payload).hexdigest(),
    }


class _ParsedObject(dict):
    """JSON object carrying duplicate key evidence outside the data.

    A sentinel key inside the object would collide with a real gene
    named like the sentinel. The duplicate list lives on the object
    instead, so every string key remains available as data.
    """

    duplicate_keys: list[str]


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> _ParsedObject:
    data = _ParsedObject()
    duplicates: list[str] = []
    for key, value in pairs:
        if key in data:
            duplicates.append(key)
        data[key] = value
    data.duplicate_keys = duplicates
    return data


def _reject_constant(value: str) -> Any:
    raise ValueError("non standard JSON constant in checkpoint metadata")


def _collect_duplicate_keys(value: Any, found: list[str]) -> None:
    # Iterative. Deeply nested checkpoint metadata must not exhaust
    # the Python call stack while duplicate keys are collected.
    stack = [value]
    while stack:
        item = stack.pop()
        if isinstance(item, _ParsedObject):
            found.extend(item.duplicate_keys)
            stack.extend(item.values())
        elif isinstance(item, dict):
            stack.extend(item.values())
        elif isinstance(item, list):
            stack.extend(item)


def load_vocabulary_metadata(path: str | Path) -> dict[str, Any]:
    """Load a local vocabulary file as data and hash its exact bytes."""
    source = Path(path)
    raw_bytes = _read_capped_regular_file(source, "checkpoint vocabulary")
    suffix = source.suffix.casefold()
    if suffix != ".json":
        # Format used to be chosen by suffix alone, so a JSON
        # vocabulary saved as vocab.txt was tokenised as text
        # lines, matched nothing, and produced a confident FAIL
        # about the cohort. Sniff the content. A leading brace, a
        # bracket opening a JSON list, or a quoted first token is
        # JSON shaped. A text list starting with a special token
        # such as [PAD] is not, because the character after the
        # bracket is a letter.
        head = raw_bytes.decode("utf-8", errors="ignore").lstrip(
            " \t\r\n\ufeff")
        json_shaped = head.startswith(("{", '"')) or (
            head.startswith("[")
            and head[1:].lstrip()[:1] in ('"', "{", "[", "]")
            or head.startswith("[") and head[1:2].isdigit())
        if json_shaped:
            raise ValueError(
                "checkpoint vocabulary file looks like JSON but "
                "its name does not end in .json. Rename it to end "
                "in .json, or supply a plain text list with one "
                "gene per line.")
    genes: list[str] = []
    duplicate_keys: list[str] = []
    if suffix == ".json":
        try:
            data = json.loads(
                raw_bytes.decode("utf-8"),
                object_pairs_hook=_reject_duplicate_keys,
                parse_constant=_reject_constant,
            )
        except RecursionError as error:
            raise ValueError("checkpoint vocabulary JSON is nested too deeply") from error
        except (ValueError, UnicodeDecodeError) as error:
            raise ValueError("checkpoint vocabulary JSON could not be parsed") from error
        if isinstance(data, dict):
            _collect_duplicate_keys(data, duplicate_keys)
            genes = [str(key) for key in data] + duplicate_keys
        elif isinstance(data, list):
            genes = [str(value) for value in data]
        else:
            raise ValueError("checkpoint vocabulary JSON must be an object or a list")
    elif suffix == ".csv":
        try:
            text = raw_bytes.decode("utf-8")
        except UnicodeDecodeError as error:
            raise ValueError("checkpoint vocabulary CSV is not valid UTF-8") from error
        try:
            rows = list(csv.DictReader(text.splitlines()))
        except csv.Error as error:
            raise ValueError("checkpoint vocabulary CSV could not be parsed") from error
        if len(rows) > _MAX_VOCABULARY_ENTRIES:
            raise ValueError(
                f"checkpoint vocabulary exceeds the {_MAX_VOCABULARY_ENTRIES} entry cap")
        if not rows and not text.strip():
            raise ValueError("checkpoint vocabulary CSV is empty")
        fieldnames = list(rows[0]) if rows else []
        field = next(
            (name for name in fieldnames if name and name.casefold() in {"gene", "gene_id", "symbol", "ensembl_id", "token"}),
            fieldnames[0] if fieldnames else None,
        )
        if field is None:
            raise ValueError("checkpoint vocabulary CSV has no header")
        genes = [(row.get(field) or "").strip() for row in rows]
    else:
        try:
            text = raw_bytes.decode("utf-8")
        except UnicodeDecodeError as error:
            raise ValueError("checkpoint vocabulary file is not valid UTF-8") from error
        genes = [line.strip().split()[0] for line in text.splitlines() if line.strip()]
    genes = [gene for gene in genes if gene]
    if len(genes) > _MAX_VOCABULARY_ENTRIES:
        raise ValueError(
            f"checkpoint vocabulary exceeds the {_MAX_VOCABULARY_ENTRIES} entry cap")
    if not genes:
        raise ValueError("checkpoint vocabulary file contains no genes")
    return {
        "genes": genes,
        "file_name": source.name,
        "file_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "duplicate_json_keys": sorted(set(duplicate_keys)),
        "format": suffix.lstrip(".") or "text",
    }


def load_checkpoint_config_metadata(path: str | Path) -> dict[str, Any]:
    """Read allowlisted scalar fields from a local JSON config.

    The file is parsed as JSON data only. No checkpoint code, pickle, or
    weights are loaded.
    """
    source = Path(path)
    raw_bytes = _read_capped_regular_file(source, "checkpoint config")
    try:
        data = json.loads(
            raw_bytes.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
        )
    except RecursionError as error:
        raise ValueError("checkpoint config JSON is nested too deeply") from error
    except (OSError, ValueError, UnicodeDecodeError) as error:
        raise ValueError("checkpoint config JSON could not be read or parsed") from error
    if not isinstance(data, dict):
        raise ValueError("checkpoint config JSON must be an object")
    duplicate_keys: list[str] = []
    _collect_duplicate_keys(data, duplicate_keys)
    fields: dict[str, Any] = {}
    for name in _CONFIG_SCALAR_FIELDS:
        value = data.get(name)
        if isinstance(value, (str, int, float, bool)) or (
            isinstance(value, list) and all(isinstance(item, str) for item in value)
        ):
            fields[name] = value
    return {
        "file_name": source.name,
        "file_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "fields": fields,
        "duplicate_json_keys": sorted(set(duplicate_keys)),
        "ignored_field_count": len([key for key in data if key not in fields]),
    }


def hash_checkpoint_file(path: str | Path) -> dict[str, Any]:
    """Hash a local checkpoint file without loading its contents."""
    source = Path(path)
    digest = hashlib.sha256()
    size = 0
    try:
        fd = os.open(source, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except FileNotFoundError as error:
        raise ValueError("checkpoint file not found") from error
    except OSError as error:
        raise ValueError("checkpoint file could not be read for hashing") from error
    try:
        with os.fdopen(fd, "rb") as handle:
            if not stat.S_ISREG(os.fstat(handle.fileno()).st_mode):
                raise ValueError("checkpoint path is not a regular file")
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                size += len(chunk)
                digest.update(chunk)
    except ValueError:
        raise
    except OSError as error:
        raise ValueError("checkpoint file could not be read for hashing") from error
    return {"file_name": source.name, "file_sha256": digest.hexdigest(), "size_bytes": size}


def _check(
    name: str,
    outcome: str,
    reason_codes: Sequence[str],
    findings: Sequence[str],
    *,
    missing: Sequence[str] = (),
    actions: Sequence[str] = (),
    details: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    if outcome not in CHECKPOINT_OUTCOMES:
        raise ValueError(f"invalid checkpoint outcome {outcome}")
    check: dict[str, Any] = {
        "check": name,
        "outcome": outcome,
        "critical": True,
        "reason_codes": sorted(set(reason_codes)),
        "findings": list(findings),
        "missing_information": sorted(set(missing)),
        "corrective_actions": list(actions),
    }
    if details is not None:
        check["details"] = dict(details)
    return check


def _present(value: Any) -> bool:
    return value is not None and value != "" and value != [] and value != {}


def _positive_int(value: Any) -> int | None:
    return value if isinstance(value, int) and not isinstance(value, bool) and value > 0 else None


def _normalised_text(value: Any) -> str:
    return " ".join(str(value).strip().casefold().split())


def verify_checkpoint_compatibility(
    contract: Mapping[str, Any],
    candidate: Mapping[str, Any] | None = None,
    *,
    vocabulary: Sequence[Any] | None = None,
    vocabulary_metadata: Mapping[str, Any] | None = None,
    vocabulary_version: str | None = None,
    vocabulary_complete: bool = False,
    observed: Mapping[str, Any] | None = None,
    allow_unmatched_genes: bool = False,
    require_full_candidate_coverage: bool = False,
    declared_metadata_sufficient: bool = False,
) -> dict[str, Any]:
    """Verify candidate and observed metadata against a contract.

    ``contract`` uses registry style keys. ``candidate`` may carry
    gene_ids, gene_namespace, organism, input_scale,
    preprocessing_steps, embedding_dimension, architecture, model_id,
    model_version, and checkpoint_sha256. ``observed`` may carry
    checkpoint_sha256, model_version, architecture, config fields from
    :func:`load_checkpoint_config_metadata`, and vocabulary file
    metadata. Observed values take precedence over candidate declared
    values for checkpoint identity and configuration.

    COMPATIBLE requires every critical check to pass on comparable
    values. A contract field with no observed or candidate counterpart
    is UNKNOWN, not compatible. ``declared_metadata_sufficient`` is
    only for comparing two recorded manifests against each other, where
    agreement of declared contract fields is the named comparison. It
    must not be used to claim an independently verified checkpoint.
    """
    candidate = dict(candidate or {})
    observed = dict(observed or {})
    config = observed.get("config") if isinstance(observed.get("config"), Mapping) else {}
    config_fields = config.get("fields") if isinstance(config.get("fields"), Mapping) else config
    organism = candidate.get("organism") or contract.get("organism")
    contract_namespace = normalize_namespace(contract.get("gene_namespace") or contract.get("namespace"))
    candidate_namespace = normalize_namespace(candidate.get("gene_namespace") or candidate.get("namespace"))
    candidate_genes = candidate.get("gene_ids")
    candidate_genes = list(candidate_genes) if isinstance(candidate_genes, Sequence) and not isinstance(candidate_genes, (str, bytes)) else None
    vocab_genes = list(vocabulary) if vocabulary is not None else None
    if vocab_genes is None and isinstance(vocabulary_metadata, Mapping) and isinstance(vocabulary_metadata.get("genes"), list):
        vocab_genes = list(vocabulary_metadata["genes"])
    checks: list[dict[str, Any]] = []

    # Vocabulary availability. Size, version, or hash metadata alone
    # cannot establish which genes the checkpoint accepts.
    if vocab_genes:
        vocab_inspection = inspect_vocabulary(vocab_genes, namespace=contract_namespace, organism=organism)
        checks.append(_check(
            "vocabulary_availability", "COMPATIBLE",
            ["VOCABULARY_LIST_AVAILABLE"],
            ["A local checkpoint vocabulary list was supplied and inspected as data."],
            details={"vocabulary": vocab_inspection},
        ))
    else:
        vocab_inspection = None
        checks.append(_check(
            "vocabulary_availability", "UNKNOWN",
            ["VOCABULARY_LIST_UNAVAILABLE"],
            ["No checkpoint vocabulary list is available. Vocabulary size, version, or hash metadata alone does not establish gene compatibility."],
            missing=["checkpoint_vocabulary_list"],
            actions=["Supply the local checkpoint vocabulary file for exact overlap."],
            details={
                "contract_vocabulary_size": contract.get("vocabulary_size"),
                "contract_vocabulary_version": contract.get("vocabulary_version"),
                "contract_vocabulary_sha256_present": bool(contract.get("vocabulary_sha256")),
            },
        ))

    # Namespace and normalization.
    namespace_missing = []
    if contract_namespace is None:
        namespace_missing.append("contract.gene_namespace")
    if candidate_namespace is None:
        namespace_missing.append("candidate.gene_namespace")
    if contract_namespace and candidate_namespace and contract_namespace != candidate_namespace:
        checks.append(_check(
            "gene_namespace", "INCOMPATIBLE",
            ["GENE_NAMESPACE_MISMATCH"],
            ["Candidate gene namespace differs from the checkpoint namespace. Similar names are not assumed equivalent."],
            actions=["Map identifiers through explicit versioned provenance or use a cohort in the checkpoint namespace."],
            details={"contract_namespace": contract_namespace, "candidate_namespace": candidate_namespace},
        ))
    elif namespace_missing:
        checks.append(_check(
            "gene_namespace", "UNKNOWN",
            ["GENE_NAMESPACE_UNESTABLISHED"],
            ["Gene namespace compatibility cannot be established."],
            missing=namespace_missing,
            actions=["Record the gene namespace on both the checkpoint contract and the candidate panel."],
        ))
    else:
        checks.append(_check(
            "gene_namespace", "COMPATIBLE",
            ["GENE_NAMESPACE_MATCHES_AFTER_NORMALIZATION"],
            ["Candidate and checkpoint gene namespaces match after namespace normalization."],
            details={"namespace": contract_namespace, "normalization": "Ensembl version suffix removed. Human symbols upper cased."},
        ))

    # Duplicates and invalid identifiers on both lists.
    duplicate_findings: list[str] = []
    duplicate_details: dict[str, Any] = {}
    candidate_inspection = None
    if candidate_genes is not None:
        candidate_inspection = inspect_vocabulary(candidate_genes, namespace=candidate_namespace, organism=organism)
        duplicate_details["candidate"] = candidate_inspection
        if candidate_inspection["duplicate_normalized_count"]:
            duplicate_findings.append("Candidate gene panel contains duplicates after namespace normalization.")
        if candidate_inspection["empty_entries"]:
            duplicate_findings.append("Candidate gene panel contains empty gene identifiers.")
        if candidate_inspection["invalid_for_namespace_count"]:
            duplicate_findings.append("Candidate gene panel contains identifiers invalid for its recorded namespace.")
    if vocab_inspection is not None:
        duplicate_details["vocabulary"] = vocab_inspection
        if vocab_inspection["duplicate_normalized_count"]:
            duplicate_findings.append("Checkpoint vocabulary contains duplicates after namespace normalization.")
        if vocab_inspection["empty_entries"]:
            duplicate_findings.append("Checkpoint vocabulary contains empty entries.")
        if vocab_inspection["invalid_for_namespace_count"]:
            duplicate_findings.append("Checkpoint vocabulary contains identifiers invalid for the checkpoint namespace.")
    if duplicate_findings:
        checks.append(_check(
            "vocabulary_duplicates", "INCOMPATIBLE",
            ["DUPLICATE_OR_INVALID_GENE_IDENTIFIERS"],
            duplicate_findings,
            actions=["Remove or explicitly resolve duplicate and invalid gene identifiers before reuse."],
            details=duplicate_details,
        ))
    elif candidate_genes is None or vocab_genes is None:
        missing = []
        if candidate_genes is None:
            missing.append("candidate.gene_ids")
        if vocab_genes is None:
            missing.append("checkpoint_vocabulary_list")
        checks.append(_check(
            "vocabulary_duplicates", "UNKNOWN",
            ["DUPLICATE_CHECK_INCOMPLETE"],
            ["Duplicate gene identifiers cannot be ruled out without both gene lists."],
            missing=missing,
            details=duplicate_details,
        ))
    else:
        checks.append(_check(
            "vocabulary_duplicates", "COMPATIBLE",
            ["NO_DUPLICATE_GENE_IDENTIFIERS"],
            ["No duplicate or namespace invalid gene identifiers were found after normalization."],
            details=duplicate_details,
        ))

    # Vocabulary version, size, and file digest.
    version_codes: list[str] = []
    version_findings: list[str] = []
    version_missing: list[str] = []
    version_outcome = "COMPATIBLE"
    contract_version = contract.get("vocabulary_version")
    supplied_version = vocabulary_version or (vocabulary_metadata or {}).get("vocabulary_version")
    if _present(contract_version) and _present(supplied_version):
        if _normalised_text(contract_version) != _normalised_text(supplied_version):
            version_outcome = "INCOMPATIBLE"
            version_codes.append("VOCABULARY_VERSION_MISMATCH")
            version_findings.append("Supplied vocabulary version differs from the checkpoint contract version.")
        else:
            version_codes.append("VOCABULARY_VERSION_MATCHES")
            version_findings.append("Supplied vocabulary version matches the checkpoint contract.")
    else:
        version_outcome = "UNKNOWN"
        version_codes.append("VOCABULARY_VERSION_UNESTABLISHED")
        version_findings.append("Vocabulary version compatibility cannot be established from the recorded values.")
        if not _present(contract_version):
            version_missing.append("contract.vocabulary_version")
        if not _present(supplied_version):
            version_missing.append("supplied_vocabulary_version")
    contract_vocab_sha = contract.get("vocabulary_sha256")
    supplied_vocab_sha = (vocabulary_metadata or {}).get("file_sha256")
    if _present(contract_vocab_sha) and _present(supplied_vocab_sha):
        if not _SHA256_RE.match(str(contract_vocab_sha)) or not _SHA256_RE.match(str(supplied_vocab_sha)):
            version_outcome = "INCOMPATIBLE"
            version_codes.append("VOCABULARY_FILE_SHA256_MALFORMED")
            version_findings.append("A recorded vocabulary file digest is malformed.")
        elif str(contract_vocab_sha).casefold() != str(supplied_vocab_sha).casefold():
            version_outcome = "INCOMPATIBLE"
            version_codes.append("VOCABULARY_FILE_SHA256_MISMATCH")
            version_findings.append("Supplied vocabulary file digest differs from the contract vocabulary digest.")
        else:
            version_codes.append("VOCABULARY_FILE_SHA256_MATCHES")
            version_findings.append("Supplied vocabulary file digest matches the contract.")
    elif vocab_genes and not (declared_metadata_sufficient and version_outcome == "COMPATIBLE"):
        # A supplied list without a comparable digest or version is
        # usable for overlap but its provenance stays UNKNOWN.
        if version_outcome == "COMPATIBLE":
            version_outcome = "UNKNOWN"
        version_codes.append("VOCABULARY_FILE_DIGEST_UNESTABLISHED")
        if not _present(contract_vocab_sha):
            version_missing.append("contract.vocabulary_sha256")
        if not _present(supplied_vocab_sha):
            version_missing.append("supplied_vocabulary_file_sha256")
    contract_vocab_size = _positive_int(contract.get("vocabulary_size"))
    if vocab_inspection is not None and contract_vocab_size is not None:
        if vocab_inspection["entries"] != contract_vocab_size:
            if vocabulary_complete:
                version_outcome = "INCOMPATIBLE"
                version_codes.append("VOCABULARY_SIZE_MISMATCH")
                version_findings.append("Complete supplied vocabulary size differs from the contract vocabulary size.")
            else:
                if version_outcome == "COMPATIBLE":
                    version_outcome = "UNKNOWN"
                version_codes.append("VOCABULARY_SIZE_DIFFERS_COMPLETENESS_UNESTABLISHED")
                version_findings.append("Supplied vocabulary entry count differs from the contract size and completeness is not established. Special token handling may explain the difference.")
                version_missing.append("vocabulary_completeness")
        else:
            version_codes.append("VOCABULARY_SIZE_MATCHES")
    checks.append(_check(
        "vocabulary_version", version_outcome, version_codes, version_findings,
        missing=version_missing,
        actions=["Supply the vocabulary version and file digest from the checkpoint source."] if version_outcome != "COMPATIBLE" else [],
        details={
            "contract_vocabulary_version": contract_version,
            "supplied_vocabulary_version": supplied_version,
            "contract_vocabulary_size": contract_vocab_size,
            "supplied_vocabulary_entries": vocab_inspection["entries"] if vocab_inspection else None,
        },
    ))

    # Overlap after normalization, with exact match kept visible.
    if candidate_genes is None or not vocab_genes:
        missing = []
        if candidate_genes is None:
            missing.append("candidate.gene_ids")
        if not vocab_genes:
            missing.append("checkpoint_vocabulary_list")
        checks.append(_check(
            "vocabulary_overlap", "UNKNOWN",
            ["VOCABULARY_OVERLAP_UNESTABLISHED"],
            ["Exact vocabulary overlap cannot be computed without both gene lists."],
            missing=missing,
            actions=["Supply candidate gene identifiers and the local checkpoint vocabulary list."],
        ))
        overlap_details: dict[str, Any] = {}
    else:
        candidate_ordinary = [str(gene).strip() for gene in candidate_genes if str(gene).strip() and not _is_special_token(str(gene))]
        vocab_ordinary = [str(gene).strip() for gene in vocab_genes if str(gene).strip() and not _is_special_token(str(gene))]
        candidate_normalized = {normalize_gene_id(gene, candidate_namespace, organism) for gene in candidate_ordinary}
        vocab_normalized = {normalize_gene_id(gene, contract_namespace, organism) for gene in vocab_ordinary}
        matched = candidate_normalized & vocab_normalized
        unmatched = candidate_normalized - vocab_normalized
        exact_matched = set(candidate_ordinary) & set(vocab_ordinary)
        overlap_details = {
            "candidate_genes": len(candidate_ordinary),
            "candidate_unique_normalized_genes": len(candidate_normalized),
            "vocabulary_gene_entries": len(vocab_ordinary),
            "matched_candidate_genes": len(matched),
            "exact_matched_candidate_genes": len(exact_matched),
            "unmatched_candidate_genes": len(unmatched),
            "candidate_gene_coverage": (len(matched) / len(candidate_normalized)) if candidate_normalized else None,
            "vocabulary_genes_absent_from_candidate": len(vocab_normalized - candidate_normalized),
        }
        if not candidate_normalized:
            checks.append(_check(
                "vocabulary_overlap", "INCOMPATIBLE",
                ["CANDIDATE_GENE_PANEL_EMPTY"],
                ["Candidate gene panel is empty."],
                details=overlap_details,
            ))
        elif not matched:
            checks.append(_check(
                "vocabulary_overlap", "INCOMPATIBLE",
                ["NO_CANDIDATE_GENES_IN_CHECKPOINT_VOCABULARY"],
                ["No candidate genes are present in the checkpoint vocabulary after normalization."],
                actions=["Use a cohort panel in the checkpoint namespace or an explicit versioned mapping."],
                details=overlap_details,
            ))
        elif unmatched and require_full_candidate_coverage:
            checks.append(_check(
                "vocabulary_overlap", "INCOMPATIBLE",
                ["CANDIDATE_GENES_OUTSIDE_CHECKPOINT_VOCABULARY"],
                ["Candidate genes outside the checkpoint vocabulary would be lost and full coverage is required."],
                actions=["Restrict the panel to vocabulary genes with documented provenance or bound the claim."],
                details=overlap_details,
            ))
        elif unmatched and not allow_unmatched_genes:
            checks.append(_check(
                "vocabulary_overlap", "UNKNOWN",
                ["UNMATCHED_GENES_DROPPING_POLICY_UNESTABLISHED"],
                ["Some candidate genes are outside the checkpoint vocabulary. Bounded reuse may drop them, but no dropping policy is recorded."],
                missing=["unmatched_gene_dropping_policy"],
                actions=["Record how unmatched genes are handled or restrict the panel to vocabulary genes."],
                details=overlap_details,
            ))
        else:
            codes = ["VOCABULARY_OVERLAP_ESTABLISHED"]
            findings = ["Candidate genes overlap the checkpoint vocabulary after namespace normalization."]
            if unmatched:
                codes.append("UNMATCHED_GENES_DROPPED_UNDER_RECORDED_POLICY")
                findings.append("Unmatched candidate genes are dropped under the recorded policy.")
            checks.append(_check(
                "vocabulary_overlap", "COMPATIBLE", codes, findings,
                details=overlap_details,
            ))

    # Architecture and config. Contract text alone is not observed
    # checkpoint configuration.
    architecture_findings: list[str] = []
    architecture_codes: list[str] = []
    architecture_missing: list[str] = []
    architecture_outcome = "COMPATIBLE"
    contract_architecture = contract.get("architecture")
    observed_architecture = (
        observed.get("architecture")
        or config_fields.get("architecture")
        or (config_fields.get("architectures")[0] if isinstance(config_fields.get("architectures"), list) and config_fields["architectures"] else None)
        or candidate.get("architecture")
    )
    architecture_basis = "observed_metadata" if (
        observed.get("architecture") or config_fields.get("architecture") or config_fields.get("architectures")
    ) else "candidate_declared" if candidate.get("architecture") else "none"
    if _present(contract_architecture) and _present(observed_architecture):
        if _normalised_text(contract_architecture) != _normalised_text(observed_architecture):
            # Config architecture class names are narrower than the
            # descriptive contract string. A class name contained in
            # the contract description is comparable. Anything else is
            # unresolved rather than assumed equivalent or different.
            observed_text = _normalised_text(observed_architecture)
            if len(observed_text) >= 4 and re.search(
                r"(?<![a-z0-9])" + re.escape(observed_text) + r"(?![a-z0-9])",
                _normalised_text(contract_architecture),
            ):
                architecture_codes.append("ARCHITECTURE_CLASS_RECORDED_IN_CONTRACT")
                architecture_findings.append("Observed architecture class is recorded in the contract architecture description.")
            else:
                architecture_outcome = "UNKNOWN"
                architecture_codes.append("ARCHITECTURE_DESCRIPTION_NOT_COMPARABLE")
                architecture_findings.append("Observed architecture and contract architecture descriptions are not directly comparable.")
                architecture_missing.append("comparable_architecture_description")
        else:
            architecture_codes.append("ARCHITECTURE_MATCHES")
            architecture_findings.append("Architecture descriptions match.")
    else:
        architecture_outcome = "UNKNOWN"
        architecture_codes.append("ARCHITECTURE_UNVERIFIED")
        architecture_findings.append("Architecture compatibility cannot be established from contract metadata alone.")
        if not _present(contract_architecture):
            architecture_missing.append("contract.architecture")
        if not _present(observed_architecture):
            architecture_missing.append("observed_checkpoint_architecture")
    config_expectations = {
        "vocab_size": _positive_int(contract.get("vocabulary_size")),
        "max_sequence_length": _positive_int(contract.get("max_sequence_length")),
        "hidden_size": _positive_int(contract.get("embedding_dimension")),
    }
    config_observed = {
        "vocab_size": _positive_int(config_fields.get("vocab_size") or config_fields.get("vocabulary_size") or config_fields.get("ntoken")),
        "max_sequence_length": _positive_int(
            config_fields.get("max_position_embeddings") or config_fields.get("max_sequence_length") or config_fields.get("max_len") or config_fields.get("max_seq_len")
        ),
        "hidden_size": _positive_int(
            config_fields.get("hidden_size") or config_fields.get("hidden_dim")
            or config_fields.get("embedding_dimension") or config_fields.get("d_model")
            or config_fields.get("embsize")
        ),
    }
    config_mismatches = {
        name: {"contract": config_expectations[name], "observed": config_observed[name]}
        for name in config_expectations
        if config_expectations[name] is not None and config_observed[name] is not None
        and config_expectations[name] != config_observed[name]
    }
    if config_mismatches:
        architecture_outcome = "INCOMPATIBLE"
        architecture_codes.append("CHECKPOINT_CONFIG_MISMATCH")
        architecture_findings.append("Observed checkpoint config values differ from the contract.")
    elif config_fields:
        comparable = [name for name in config_expectations if config_expectations[name] is not None and config_observed[name] is not None]
        if comparable:
            architecture_codes.append("CHECKPOINT_CONFIG_VALUES_MATCH")
            architecture_findings.append("Comparable observed checkpoint config values match the contract.")
        else:
            if architecture_outcome == "COMPATIBLE":
                architecture_outcome = "UNKNOWN"
            architecture_codes.append("CHECKPOINT_CONFIG_NOT_COMPARABLE")
            architecture_missing.append("comparable_checkpoint_config_fields")
    else:
        if architecture_outcome == "COMPATIBLE":
            architecture_outcome = "UNKNOWN"
        architecture_codes.append("CHECKPOINT_CONFIG_UNAVAILABLE")
        architecture_missing.append("observed_checkpoint_config")
        architecture_findings.append("No observed checkpoint config metadata was supplied.")
    if config.get("duplicate_json_keys"):
        architecture_outcome = "INCOMPATIBLE"
        architecture_codes.append("CHECKPOINT_CONFIG_DUPLICATE_KEYS")
        architecture_findings.append("Checkpoint config contains duplicate JSON keys.")
    checks.append(_check(
        "architecture_config", architecture_outcome, architecture_codes, architecture_findings,
        missing=architecture_missing,
        actions=(
            ["Supply local checkpoint config JSON metadata. Weights and code are not loaded."]
            if not config_fields else
            ["Record the checkpoint architecture description and any config fields named as missing, from your own copy of the model."]
        ) if architecture_outcome != "COMPATIBLE" else [],
        details={
            "architecture_basis": architecture_basis,
            "contract_architecture": contract_architecture,
            "observed_architecture": observed_architecture,
            "config_expectations": config_expectations,
            "config_observed": config_observed,
            "config_mismatches": config_mismatches,
        },
    ))

    # Dimensionality. Contract dimension needs an observed counterpart.
    contract_dimension = _positive_int(contract.get("embedding_dimension") or contract.get("input_dimension"))
    observed_dimension = _positive_int(
        config_observed["hidden_size"]
        or observed.get("embedding_dimension")
        or candidate.get("embedding_dimension")
        or candidate.get("input_dimension")
    )
    if contract_dimension is not None and observed_dimension is not None:
        if contract_dimension != observed_dimension:
            checks.append(_check(
                "dimensionality", "INCOMPATIBLE",
                ["EMBEDDING_DIMENSION_MISMATCH"],
                ["Observed embedding dimension differs from the contract dimension."],
                details={"contract_dimension": contract_dimension, "observed_dimension": observed_dimension},
            ))
        else:
            checks.append(_check(
                "dimensionality", "COMPATIBLE",
                ["EMBEDDING_DIMENSION_MATCHES"],
                ["Observed embedding dimension matches the contract dimension."],
                details={"contract_dimension": contract_dimension, "observed_dimension": observed_dimension},
            ))
    else:
        missing = []
        if contract_dimension is None:
            missing.append("contract.embedding_dimension")
        if observed_dimension is None:
            missing.append("observed_embedding_dimension")
        checks.append(_check(
            "dimensionality", "UNKNOWN",
            ["EMBEDDING_DIMENSION_UNESTABLISHED"],
            ["Dimensionality compatibility cannot be established from contract metadata alone."],
            missing=missing,
            actions=[
                "Supply checkpoint config metadata or the declared embedding dimension from source evidence."
                if not config_fields else
                "Record the embedding dimension from your own copy of the model, the supplied config does not state it in a comparable field."
            ],
            details={"contract_dimension": contract_dimension, "observed_dimension": observed_dimension},
        ))

    # Preprocessing contract.
    expected_scale = contract.get("expected_input_scale") or contract.get("input_scale")
    candidate_scale = candidate.get("input_scale")
    expected_steps = contract.get("preprocessing_steps")
    if isinstance(expected_steps, tuple):
        expected_steps = list(expected_steps)
    candidate_steps = candidate.get("preprocessing_steps")
    if isinstance(candidate_steps, tuple):
        candidate_steps = list(candidate_steps)
    preprocessing_missing: list[str] = []
    if _present(expected_scale) and _present(candidate_scale) and expected_scale != candidate_scale:
        checks.append(_check(
            "preprocessing", "INCOMPATIBLE",
            ["INPUT_SCALE_MISMATCH"],
            ["Candidate input scale differs from the checkpoint expected input scale."],
            actions=["Reprocess under the documented checkpoint contract or bound the claim to pipeline comparison."],
            details={"expected_input_scale": expected_scale, "candidate_input_scale": candidate_scale},
        ))
    elif (
        _present(expected_scale) and _present(candidate_scale)
        and isinstance(expected_steps, list) and expected_steps
        and isinstance(candidate_steps, list) and candidate_steps
    ):
        if [_normalised_text(step) for step in expected_steps] != [_normalised_text(step) for step in candidate_steps]:
            checks.append(_check(
                "preprocessing", "UNKNOWN",
                ["PREPROCESSING_STEPS_DIFFER_EQUIVALENCE_UNESTABLISHED"],
                ["Recorded preprocessing steps differ. Equivalence is not assumed."],
                missing=["preprocessing_equivalence_evidence"],
                actions=["Record the exact checkpoint preprocessing steps or evidence that the differing steps are equivalent."],
                details={"expected_steps": list(expected_steps), "candidate_steps": list(candidate_steps)},
            ))
        else:
            checks.append(_check(
                "preprocessing", "COMPATIBLE",
                ["PREPROCESSING_CONTRACT_MATCHES"],
                ["Input scale and preprocessing steps match the checkpoint contract."],
                details={"input_scale": expected_scale, "steps": list(expected_steps)},
            ))
    else:
        if not _present(expected_scale):
            preprocessing_missing.append("contract.expected_input_scale")
        if not _present(candidate_scale):
            preprocessing_missing.append("candidate.input_scale")
        if not (isinstance(expected_steps, list) and expected_steps):
            preprocessing_missing.append("contract.preprocessing_steps")
        if not (isinstance(candidate_steps, list) and candidate_steps):
            preprocessing_missing.append("candidate.preprocessing_steps")
        checks.append(_check(
            "preprocessing", "UNKNOWN",
            ["PREPROCESSING_CONTRACT_UNESTABLISHED"],
            ["Preprocessing compatibility cannot be established. Input scale is never inferred from count values."],
            missing=preprocessing_missing,
            actions=["Record candidate input scale and preprocessing steps from source evidence."],
            details={"expected_input_scale": expected_scale, "candidate_input_scale": candidate_scale},
        ))

    # Checkpoint identity. A recorded hash with no observed file hash
    # is self reported identity, not verified identity.
    contract_sha = contract.get("checkpoint_sha256")
    observed_sha = observed.get("checkpoint_sha256") or candidate.get("checkpoint_sha256")
    # Agreement between two recorded digests is not a file hash. The
    # observed_file_hash basis must be asserted explicitly by a caller
    # that hashed an actual local checkpoint artifact, as inspect
    # does. A digest merely present in observed metadata is declared.
    identity_basis = str(observed.get("checkpoint_sha256_basis") or ("observed_declared" if observed.get("checkpoint_sha256") else "candidate_declared" if candidate.get("checkpoint_sha256") else "none"))
    contract_version = contract.get("model_version") or contract.get("version")
    observed_version = observed.get("model_version") or candidate.get("model_version") or candidate.get("version")
    identity_codes: list[str] = []
    identity_findings: list[str] = []
    identity_missing: list[str] = []
    identity_outcome = "COMPATIBLE"
    if _present(contract_sha) and _present(observed_sha):
        if not _SHA256_RE.match(str(contract_sha)) or not _SHA256_RE.match(str(observed_sha)):
            identity_outcome = "INCOMPATIBLE"
            identity_codes.append("CHECKPOINT_SHA256_MALFORMED")
            identity_findings.append("A recorded checkpoint digest is malformed.")
        elif str(contract_sha).casefold() != str(observed_sha).casefold():
            identity_outcome = "INCOMPATIBLE"
            identity_codes.append("CHECKPOINT_SHA256_MISMATCH")
            identity_findings.append("Observed checkpoint digest differs from the contract digest.")
        else:
            identity_codes.append("CHECKPOINT_SHA256_MATCHES")
            identity_findings.append("Observed checkpoint digest matches the contract digest.")
            if identity_basis != "observed_file_hash" and not declared_metadata_sufficient:
                identity_outcome = "UNKNOWN"
                identity_codes.append("CHECKPOINT_DIGEST_SELF_REPORTED_NOT_RECOMPUTED")
                identity_findings.append("Checkpoint digest agreement is declared in metadata and was not recomputed from a local checkpoint file.")
                identity_missing.append("observed_checkpoint_file_sha256")
    else:
        identity_outcome = "UNKNOWN"
        identity_codes.append("CHECKPOINT_IDENTITY_UNESTABLISHED")
        identity_findings.append("Checkpoint identity cannot be established from a model name alone.")
        if not _present(contract_sha):
            identity_missing.append("contract.checkpoint_sha256")
        if not _present(observed_sha):
            identity_missing.append("observed_checkpoint_sha256")
    if _present(contract_version) and _present(observed_version):
        if _normalised_text(contract_version) != _normalised_text(observed_version):
            identity_outcome = "INCOMPATIBLE"
            identity_codes.append("CHECKPOINT_VERSION_MISMATCH")
            identity_findings.append("Observed checkpoint version differs from the contract version.")
        else:
            identity_codes.append("CHECKPOINT_VERSION_MATCHES")
    else:
        if identity_outcome == "COMPATIBLE":
            identity_outcome = "UNKNOWN"
        identity_codes.append("CHECKPOINT_VERSION_UNESTABLISHED")
        if not _present(contract_version):
            identity_missing.append("contract.model_version")
        if not _present(observed_version):
            identity_missing.append("observed_model_version")
    checks.append(_check(
        "checkpoint_identity", identity_outcome, identity_codes, identity_findings,
        missing=identity_missing,
        actions=["Supply a local checkpoint file to hash or a pinned checkpoint digest and version from source evidence."] if identity_outcome != "COMPATIBLE" else [],
        details={
            "identity_basis": identity_basis,
            "contract_checkpoint_sha256": contract_sha,
            "observed_checkpoint_sha256": observed_sha,
            "contract_model_version": contract_version,
            "observed_model_version": observed_version,
        },
    ))

    if any(check["outcome"] == "INCOMPATIBLE" for check in checks):
        overall = "INCOMPATIBLE"
    elif any(check["outcome"] == "UNKNOWN" for check in checks):
        overall = "UNKNOWN"
    else:
        overall = "COMPATIBLE"
    missing = sorted({item for check in checks for item in check["missing_information"]})
    actions: list[str] = []
    for check in checks:
        for action in check["corrective_actions"]:
            if action not in actions:
                actions.append(action)
    return {
        "schema_version": CHECKPOINT_VERIFICATION_VERSION,
        "status": overall,
        "outcome": overall,
        "checkpoint_id": contract.get("id") or candidate.get("model_id"),
        "checks": checks,
        "missing_information": missing,
        "corrective_actions": actions,
        "reason_codes": sorted({code for check in checks for code in check["reason_codes"]}),
        "vocabulary_overlap": overlap_details,
        "candidate_vocabulary": candidate_inspection,
        "checkpoint_vocabulary": vocab_inspection,
        "comparison_basis": "recorded_manifest_comparison" if declared_metadata_sufficient else "observed_checkpoint_metadata",
        "metadata_only": True,
        "downloads_used": False,
        "untrusted_code_executed": False,
        "weights_loaded": False,
        "meaning": "COMPATIBLE requires every critical metadata check to pass on comparable values. Metadata existing alone is UNKNOWN.",
    }
