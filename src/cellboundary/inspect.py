"""Inspect one h5ad cohort against a known checkpoint contract.

Data boundary. Only obs and var metadata, allowlisted input scale scalar uns metadata, and
detected genes per cell metadata are read. X count values are never
opened, copied, summarised, or exported. There is no network use and no
telemetry. Cell and donor identifiers are hashed by the manifest
builder with a run key that is never written out.
"""

from __future__ import annotations

import hashlib
import json
import secrets
import statistics
import unicodedata
from pathlib import Path
from typing import Any, Mapping, Sequence

from ._safe_output import check_output_paths, ensure_output_dir, safe_write_bytes, safe_write_text
from .checkpoint_registry import REGISTRY_VERSION, get_checkpoint, validate_registry
from .checkpoint_verification import (
    hash_checkpoint_file,
    inspect_vocabulary,
    load_checkpoint_config_metadata,
    load_vocabulary_metadata,
    normalize_gene_id,
    verify_checkpoint_compatibility,
)
from .evidence_plan import render_evidence_plan
from .evidence_integrity import (
    COMPATIBLE_SCOPE,
    PASS_SCOPE,
    VERIFIED_SCOPE,
    make_provenance_record,
    manifest_measured_values,
    utc_now_iso,
    verify_report_evidence,
)
from .manifest_builder import (
    BuilderOptions,
    ManifestBuildError,
    _H5Metadata,
    _hash_value,
    _load_gene_mapping,
    _redacted_token,
    build_manifest,
    detect_gene_namespace,
)
from .transfer_preflight import GATE_NAMES, KNOWN_INPUT_SCALES, render_markdown, run_preflight, validate_report

INSPECT_VERSION = "1.1"
DONOR_COLUMNS = ("donor_id", "donor", "subject_id", "subject", "patient_id", "individual_id", "sample_id")
LABEL_COLUMNS = ("cell_type", "celltype", "label", "annotation", "predicted_cell_type")
BATCH_COLUMNS = ("batch", "batch_id", "library_id", "sequencing_batch", "site", "chemistry")
PARTITION_COLUMNS = ("split", "partition", "fold_partition", "train_test")
N_GENES_COLUMNS = ("n_genes_by_counts", "n_genes", "n_feature", "n_features", "detected_genes", "genes_detected")
TOTAL_COLUMNS = ("total_counts", "n_counts", "total_count", "library_size", "n_umi", "umi_counts")
SCALE_UNS_KEYS = ("input_scale", "expression_scale", "preprocessing_input_scale", "scale")


def _display_text(value: Any) -> str:
    """Untrusted name made safe for one terminal line."""
    text = unicodedata.normalize("NFKC", str(value))
    text = "".join(
        char for char in text
        if unicodedata.category(char) not in {"Cc", "Cf", "Cs"}
        or char in "\n\t")
    return " ".join(text.split())


def _pick(columns: Sequence[str], explicit: str | None, candidates: Sequence[str]) -> str | None:
    if explicit:
        if explicit not in columns:
            raise ManifestBuildError(
                f"obs column not found {_display_text(explicit)}")
        return explicit
    lowered = {name.casefold(): name for name in columns}
    return next((lowered[name] for name in candidates if name in lowered), None)


# Column names whose meaning is a per cell count, never an identity,
# label, batch or partition. Recording one under those roles would
# manufacture evidence, for example a detected genes column read as
# labels. The check is on the recorded name only. It does not prove
# that any other column truly holds the role the caller claims.
COUNT_COLUMNS = frozenset(N_GENES_COLUMNS + TOTAL_COLUMNS)


def _validate_roles(roles: Mapping[str, str | None]) -> None:
    """Refuse column assignments that cannot carry the claimed role.

    One obs column cannot be donor, batch and partition at once, and
    a known count column cannot be an identity or label column. Both
    patterns were observed earning gate credit on a real cohort.
    Refusing is fail closed. The caller records the true columns or
    leaves the role unset, which keeps the gate UNKNOWN.
    """
    seen: dict[str, str] = {}
    for role, column in roles.items():
        if column is None:
            continue
        if role != "genes_per_cell" and column.casefold() in COUNT_COLUMNS:
            raise ManifestBuildError(
                f"obs column {_display_text(column)} is a per cell "
                f"count column and cannot be recorded as {role}. "
                "Name the true column or leave the role unset.")
        other = seen.get(column)
        if other is not None:
            raise ManifestBuildError(
                f"obs column {_display_text(column)} is assigned to "
                f"both {other} and {role}. One column cannot carry "
                "two roles. Name each true column or leave a role "
                "unset.")
        seen[column] = role


def _safe_uns(root: Any, reader: _H5Metadata) -> tuple[dict[str, Any], list[str]]:
    """Read allowlisted scalar uns values only.

    Only documented input scale keys with a recognised scale value are
    retained. Every other uns entry is arbitrary user data that may
    hold a token, path or note, so its value is never read into the
    record and its key name is not echoed in skipped notes.
    """
    safe: dict[str, Any] = {}
    skipped: list[str] = []
    for key in reader.keys("uns"):
        if key not in SCALE_UNS_KEYS:
            skipped.append("uns entry outside the input scale allowlist not read")
            continue
        # Link checked access. A soft or external link named like a
        # scale key is refused by the reader instead of followed.
        obj = reader._object(f"uns/{key}", {"uns"})
        shape = getattr(obj, "shape", None)
        if shape not in ((), None) or hasattr(obj, "keys"):
            skipped.append("uns input scale entry non scalar value not read")
            continue
        try:
            values = reader.values(f"uns/{key}")
        except ManifestBuildError:
            # A scalar variable length string cannot be bounded
            # before reading, and a virtual or external dataset
            # must not be followed. The scale stays UNKNOWN.
            skipped.append("uns input scale entry could not be read safely not retained")
            continue
        value = values[0] if values else None
        if isinstance(value, str) and value in KNOWN_INPUT_SCALES:
            safe[key] = value
        else:
            skipped.append("uns input scale value not a recognised documented scale not retained")
    return safe, skipped


def _probe_h5ad(path: Path) -> dict[str, Any]:
    try:
        import h5py
    except ImportError as error:
        raise ManifestBuildError(
            "h5ad inspection needs optional h5py. Install the h5ad extra, or requirements-manifest-builder.txt for the pinned version."
        ) from error
    try:
        handle = h5py.File(path, "r")
    except OSError as error:
        raise ManifestBuildError("cohort file could not be read as h5ad metadata") from error
    with handle as root:
        reader = _H5Metadata(root)
        obs_columns, _ = reader.dataframe("obs")
        var_columns, _ = reader.dataframe("var")
        uns, skipped = _safe_uns(root, reader)
        obs_info = reader.dataframe("obs")[1]
        total_column = _pick(obs_columns, None, TOTAL_COLUMNS)
        total_values = None
        if total_column:
            try:
                total_values = [float(v) for v in reader.dataframe_column("obs", obs_info, total_column)]
            except (TypeError, ValueError):
                total_values = None
        return {
            "total_counts_column": total_column,
            "total_counts_values": total_values,
            "obs_columns": obs_columns,
            "var_columns": var_columns,
            "uns_scalar_metadata": uns,
            "uns_skipped": skipped,
            "probe_read": reader.read_paths,
        }


def load_checkpoint_vocab(path: Path) -> list[str]:
    """Load a local vocabulary from JSON object, JSON list, CSV, or text.

    Duplicate entries and duplicate JSON keys are preserved so
    checkpoint verification can report them instead of silently
    collapsing the vocabulary.
    """
    try:
        return load_vocabulary_metadata(path)["genes"]
    except (OSError, ValueError) as error:
        raise ManifestBuildError(str(error)) from error


def _distribution(values: Sequence[float]) -> dict[str, float] | None:
    if not values:
        return None
    ordered = sorted(values)
    def quantile(fraction: float) -> float:
        index = min(len(ordered) - 1, max(0, round(fraction * (len(ordered) - 1))))
        return float(ordered[index])
    return {
        "min": float(ordered[0]),
        "q25": quantile(0.25),
        "median": float(statistics.median(ordered)),
        "q75": quantile(0.75),
        "max": float(ordered[-1]),
        "mean": float(statistics.fmean(ordered)),
    }


_SCRUB_LIST_FIELDS = {
    "duplicate_genes", "duplicate_normalized_genes",
    "invalid_for_namespace", "duplicate_json_keys",
    "expected_steps", "candidate_steps", "architectures",
}
_SCRUB_STRING_FIELDS = {
    "normalized_genes_sha256", "observed_architecture",
    "supplied_vocabulary_version", "observed_model_version",
    "architecture", "model_type",
}


def _scrub_gene_lists(value: Any, key: bytes) -> Any:
    """Pseudonymize identifying strings in summaries when redacted.

    Gene lists, duplicate key names, observed config architecture,
    supplied version strings and preprocessing steps are user or
    dataset supplied strings. None may survive a redacted export.
    Contract fields from the public registry are retained.
    """
    if isinstance(value, dict):
        scrubbed = {}
        for name, item in value.items():
            if name in _SCRUB_LIST_FIELDS and isinstance(item, list):
                scrubbed[name] = [_redacted_token(entry, key) for entry in item]
            elif name in _SCRUB_STRING_FIELDS and isinstance(item, str):
                scrubbed[name] = _redacted_token(item, key)
            elif name == "steps" and isinstance(item, list):
                scrubbed[name] = [_redacted_token(entry, key) for entry in item]
            else:
                scrubbed[name] = _scrub_gene_lists(item, key)
        return scrubbed
    if isinstance(value, list):
        return [_scrub_gene_lists(item, key) for item in value]
    return value


def inspect_cohort(
    cohort: str | Path,
    checkpoint: str,
    out_dir: str | Path = "cellboundary-inspect-out",
    *,
    donor_column: str | None = None,
    label_column: str | None = None,
    batch_column: str | None = None,
    partition_column: str | None = None,
    gene_id_column: str | None = None,
    genes_per_cell_column: str | None = None,
    checkpoint_vocab: str | Path | None = None,
    gene_mapping: str | Path | None = None,
    input_scale: str | None = None,
    organism: str | None = None,
    redacted: bool = False,
    checkpoint_config: str | Path | None = None,
    checkpoint_file: str | Path | None = None,
    vocabulary_version: str | None = None,
    checkpoint_vocab_complete: bool = False,
    preprocessing_steps: Sequence[str] = (),
    allow_unmatched_genes: bool = False,
    require_verified_evidence: bool = False,
    generated_at: str | None = None,
    pseudonym_key_file: str | Path | None = None,
    evidence_sidecar: Mapping[str, Any] | None = None,
) -> tuple[dict[str, Any], dict[str, Any], Path]:
    """Inspect one h5ad file and write manifest, contract, and reports.

    Returns report, inspect record, and output directory.
    """
    source = Path(cohort)
    if source.suffix.casefold() not in {".h5ad", ".h5"}:
        raise ManifestBuildError("inspect currently accepts one h5ad cohort file")
    if not source.is_file():
        raise ManifestBuildError("cohort file not found")
    output_dir = Path(out_dir)
    if output_dir.exists() and not output_dir.is_dir():
        raise ManifestBuildError(
            "output directory path is an existing file. "
            "Choose a directory path for --out-dir.")
    output_names = (
        "candidate_manifest.json", "checkpoint_contract_manifest.json",
        "report.json", "report.md", "evidence_plan.md", "inspect_record.json",
        "evidence_integrity.json",
    )
    input_paths = [
        source,
        Path(checkpoint_vocab) if checkpoint_vocab else None,
        Path(gene_mapping) if gene_mapping else None,
        Path(checkpoint_config) if checkpoint_config else None,
        Path(checkpoint_file) if checkpoint_file else None,
        Path(pseudonym_key_file) if pseudonym_key_file else None,
    ]
    try:
        if output_dir.is_symlink():
            raise ValueError("refusing symlinked output directory")
        check_output_paths(
            [output_dir / name for name in output_names], input_paths)
    except ValueError as error:
        raise ManifestBuildError(str(error)) from error
    registry_errors = validate_registry()
    if registry_errors:
        raise ManifestBuildError("checkpoint registry is invalid. " + "; ".join(registry_errors))
    contract = get_checkpoint(checkpoint)
    timestamp = generated_at or utc_now_iso()
    # One key for every pseudonym in this bundle. It is never
    # written out, so tokens cannot be dictionary attacked from the
    # exported files. By default the key is random per run and
    # tokens do not link to other runs. A holder who must compare
    # redacted runs supplies their own key file, at least 32 bytes,
    # kept outside every output. Same key and same value then give
    # the same token across runs, which is linkability the holder
    # chose. Anyone holding the key can test candidate values, so
    # the key file is a secret, not a shareable artefact.
    if pseudonym_key_file is not None:
        key_path = Path(pseudonym_key_file)
        if key_path.is_symlink() or not key_path.is_file():
            raise ManifestBuildError(
                "pseudonym key file not found or is a symlink")
        run_key = key_path.read_bytes()
        if len(run_key) < 32:
            raise ManifestBuildError(
                "pseudonym key file must hold at least 32 bytes")
    else:
        run_key = secrets.token_bytes(32)

    def token(value: Any) -> str:
        return _redacted_token(value, run_key)
    probe = _probe_h5ad(source)
    obs_columns = probe["obs_columns"]
    donor = _pick(obs_columns, donor_column, DONOR_COLUMNS)
    label = _pick(obs_columns, label_column, LABEL_COLUMNS)
    batch = _pick(obs_columns, batch_column, BATCH_COLUMNS)
    partition = _pick(obs_columns, partition_column, PARTITION_COLUMNS)
    n_genes = _pick(obs_columns, genes_per_cell_column, N_GENES_COLUMNS)
    _validate_roles({
        "donor": donor, "label": label, "batch": batch,
        "partition": partition, "genes_per_cell": n_genes,
    })
    total_column = _pick(obs_columns, None, TOTAL_COLUMNS)

    uns = probe["uns_scalar_metadata"]
    scale = input_scale
    scale_source = "user supplied --input-scale" if input_scale else None
    if scale is None:
        for key in SCALE_UNS_KEYS:
            value = uns.get(key)
            if isinstance(value, str) and value in KNOWN_INPUT_SCALES:
                scale, scale_source = value, f"uns/{key} scalar metadata"
                break
    if scale is not None and scale not in KNOWN_INPUT_SCALES:
        raise ManifestBuildError(f"input scale must be one of {sorted(KNOWN_INPUT_SCALES)}")

    total_column_label = token(total_column) if redacted and total_column else total_column
    total_distribution = None
    if total_column and probe.get("total_counts_values") is not None:
        total_distribution = {"column": total_column_label, "distribution": _distribution(probe["total_counts_values"]), "values_retained": False}
    elif total_column:
        total_distribution = {"column": total_column_label, "distribution": None, "values_retained": False}

    source_label = token(source.name) if redacted else source.name
    vocab_genes: list[str] | None = None
    vocab_metadata: dict[str, Any] | None = None
    if checkpoint_vocab:
        try:
            vocab_metadata = load_vocabulary_metadata(Path(checkpoint_vocab))
        except (OSError, ValueError) as error:
            raise ManifestBuildError(str(error)) from error
        vocab_genes = list(vocab_metadata["genes"])
    options = BuilderOptions(
        hash_key=run_key,
        artifact_id=token(source.stem) if redacted else source.stem,
        redact_source_identity=redacted,
        artifact_kind="expression_matrix",
        donor_column=donor,
        label_column=label,
        batch_column=batch,
        partition_column=partition,
        gene_id_column=gene_id_column,
        genes_per_cell_column=n_genes,
        sequence_limit=int(contract["max_gene_tokens"]) if n_genes else None,
        checkpoint_vocabulary_genes=tuple(vocab_genes) if vocab_genes else None,
        redact_genes_and_labels=redacted,
        gene_mapping=Path(gene_mapping) if gene_mapping else None,
        organism=organism,
        input_scale=scale,
        preprocessing_steps=tuple(preprocessing_steps),
        model_id=contract["id"],
        model_version=contract["model_version"],
        model_architecture=contract["architecture"],
        checkpoint_sha256=contract["checkpoint_sha256"],
        training_vocabulary=contract["training_vocabulary"],
        model_input_dimension=int(contract["embedding_dimension"]),
        gene_vocabulary_version=None,
        evidence_sidecar=evidence_sidecar,
        evidence_ref="inspect_record.json",
        evidence_source_identity="cellboundary inspect metadata only",
        evidence_created_at=timestamp,
    )
    candidate, build_record = build_manifest(source, options)

    candidate_genes = list(candidate.get("genes", {}).get("ids", []))
    # When redacted, gene strings are hashed in the manifest. Overlap then
    # needs the unredacted gene list from a metadata only rebuild.
    raw_genes = candidate_genes
    if redacted:
        raw_manifest, _ = build_manifest(source, BuilderOptions(gene_id_column=gene_id_column, evidence_ref="inspect_record.json", redact_source_identity=redacted, hash_key=run_key))
        raw_genes = list(raw_manifest.get("genes", {}).get("ids", []))
    namespace, namespace_counts = detect_gene_namespace(raw_genes)

    overlap: dict[str, Any]
    if checkpoint_vocab:
        # Special tokens are not cohort genes. Overlap is reported both
        # exactly and after namespace normalization so an Ensembl
        # version suffix or human symbol case difference is visible
        # rather than silently treated as a different gene.
        gene_vocab = [
            gene for gene in vocab_genes
            if not ((gene.startswith("<") and gene.endswith(">")) or gene in {"[PAD]", "[CLS]", "[SEP]", "[MASK]", "[UNK]"})
        ]
        exact_matched = {gene for gene in raw_genes if gene in set(gene_vocab)}
        vocab_normalized = {
            normalize_gene_id(gene, contract["gene_namespace"], contract["organism"])
            for gene in gene_vocab
        }
        matched_raw = [
            gene for gene in raw_genes
            if normalize_gene_id(gene, namespace, organism or contract["organism"]) in vocab_normalized
        ]
        unmatched_raw = [
            gene for gene in raw_genes
            if normalize_gene_id(gene, namespace, organism or contract["organism"]) not in vocab_normalized
        ]
        matched_normalized = {
            normalize_gene_id(gene, namespace, organism or contract["organism"])
            for gene in matched_raw
        }
        candidate_normalized = {
            normalize_gene_id(gene, namespace, organism or contract["organism"])
            for gene in raw_genes
        }
        overlap = {
            "status": "exact_from_supplied_vocabulary",
            "vocabulary_file": (
                token(Path(checkpoint_vocab).name)
                if redacted else Path(checkpoint_vocab).name),
            "vocabulary_file_sha256": vocab_metadata["file_sha256"],
            "vocabulary_entries": len(vocab_genes),
            "vocabulary_gene_entries": len(set(gene_vocab)),
            "candidate_genes": len(raw_genes),
            "candidate_unique_genes": len(set(raw_genes)),
            "candidate_unique_normalized_genes": len(candidate_normalized),
            "matched_candidate_genes": len(matched_normalized),
            "exact_matched_candidate_genes": len(exact_matched),
            "unmatched_candidate_genes": len(candidate_normalized - vocab_normalized),
            "candidate_gene_coverage": (
                len(matched_normalized) / len(candidate_normalized) if candidate_normalized else None
            ),
            "vocabulary_genes_absent_from_candidate": len(vocab_normalized - candidate_normalized),
            "candidate_vocabulary_inspection": inspect_vocabulary(
                raw_genes, namespace=namespace, organism=organism or contract["organism"]
            ),
            "checkpoint_vocabulary_inspection": inspect_vocabulary(
                vocab_genes, namespace=contract["gene_namespace"], organism=contract["organism"]
            ),
            "duplicate_json_keys": vocab_metadata["duplicate_json_keys"],
            "normalization": "Ensembl version suffix removed. Human symbols upper cased.",
        }
        # Recorded in both modes. Redacted entries use the same
        # keyed gene domain as the candidate gene list, so the
        # gate sees the same facts without raw symbols leaving.
        candidate["genes"]["unresolved_mappings"] = (
            sorted({_hash_value(run_key, "gene", gene)
                    for gene in unmatched_raw})
            if redacted else sorted(set(unmatched_raw)))
    else:
        overlap = {
            "status": "UNKNOWN",
            "reason": "No verified vocabulary list is bundled for this checkpoint. Supply --checkpoint-vocab with the checkpoint vocab.json or token dictionary export for exact overlap.",
            "candidate_genes": len(raw_genes),
            "candidate_unique_genes": len(set(raw_genes)),
            "candidate_vocabulary_inspection": inspect_vocabulary(
                raw_genes, namespace=namespace, organism=organism or contract["organism"]
            ),
            "registry_vocabulary_size": contract["vocabulary_size"],
        }

    # The dropping declaration belongs in the candidate manifest,
    # not only in the checkpoint verification call, so the gene
    # gate can see that unmatched genes are declared dropped.
    # No coverage bound is set here by default. In particular no
    # min_reference_coverage_fraction is invented for the
    # checkpoint contract, because reference coverage against a
    # full checkpoint vocabulary is descriptive only and a
    # default floor would fail ordinary panels by construction.
    if allow_unmatched_genes:
        candidate["genes"]["unmatched_policy"] = (
            "drop unmatched genes and record count")

    alias: dict[str, Any]
    if gene_mapping:
        mapping = _load_gene_mapping(Path(gene_mapping))
        mapped = [gene for gene in raw_genes if len(mapping.get(gene, set())) == 1]
        ambiguous = [gene for gene in raw_genes if len(mapping.get(gene, set())) > 1]
        unmapped = [gene for gene in raw_genes if gene not in mapping]
        alias = {
            "status": "computed_from_supplied_mapping",
            "mapping_file": (
                token(Path(gene_mapping).name)
                if redacted else Path(gene_mapping).name),
            "mapped": len(set(mapped)),
            "ambiguous": len(set(ambiguous)),
            "unmapped": len(set(unmapped)),
            "note": "HGNC alias mismatch is only as complete as the supplied local mapping file.",
        }
    else:
        alias = {
            "status": "UNKNOWN",
            "reason": "No HGNC alias mapping was supplied with --gene-mapping, so alias mismatches were not guessed.",
        }

    # Reference manifest is the checkpoint contract only. It is not
    # cloned from the candidate, so it carries no candidate cells,
    # donors, labels, batches, partitions or truncation counts, and
    # no fabricated zeros. Checkpoint to cohort gate semantics judge
    # candidate evidence against this contract. A subset panel is
    # normal and does not fail on vocabulary size difference.
    reference: dict[str, Any] = {
        "schema_version": "1.1",
        "artifact_id": contract["id"] + "-contract",
        "dataset": {"organism": contract["organism"]},
        "genes": {"namespace": contract["gene_namespace"]},
        "preprocessing": {
            "input_scale": contract["expected_input_scale"],
            "steps": list(contract["preprocessing_steps"]),
        },
        "model": {
            key: value for key, value in {
                "id": contract["id"],
                "version": contract["model_version"],
                "architecture": contract["architecture"],
                "checkpoint_sha256": contract["checkpoint_sha256"],
                "training_vocabulary": contract["training_vocabulary"],
                "input_dimension": int(contract["embedding_dimension"]),
            }.items() if value is not None
        },
        "truncation": {"sequence_limit": int(contract["max_gene_tokens"])},
        "provenance": {
            "source_refs": ["built in checkpoint registry " + REGISTRY_VERSION] + list(contract["sources"]),
            "created_at": timestamp,
            "source_identity": "built in checkpoint registry " + REGISTRY_VERSION,
            "software_name": "cellboundary.inspect",
            "software_version": INSPECT_VERSION,
            "checkpoint_id": contract["id"],
        },
        "evidence_refs": ["checkpoint_contract_manifest.json"],
        "gate_evidence": {},
        "evidence_provenance": [],
    }
    if contract["vocabulary_version"]:
        reference["genes"]["vocabulary_version"] = contract["vocabulary_version"]
    if vocab_genes is not None:
        reference_gene_ids = sorted({gene for gene in vocab_genes if not (gene.startswith("<") and gene.endswith(">"))})
        if redacted:
            # Same keyed domain as candidate gene hashing, so overlap
            # gates compare pseudonyms and no raw vocabulary gene is
            # exported in the contract manifest.
            reference_gene_ids = sorted(
                {_hash_value(run_key, "gene", gene) for gene in reference_gene_ids})
        reference["genes"]["ids"] = reference_gene_ids
        reference["genes"]["unresolved_mappings"] = []
        # The candidate was measured against this vocabulary, so
        # it carries the same recorded version as the contract.
        version = (contract["vocabulary_version"] or vocabulary_version
                   or "supplied local checkpoint vocabulary file")
        reference["genes"]["vocabulary_version"] = version
        candidate["genes"]["vocabulary_version"] = version
    # Candidate preprocessing steps describe the cohort as found. They
    # are not copied from the checkpoint contract. Candidate model
    # fields are likewise not copied from the contract, because the
    # cohort does not carry a checkpoint of its own.
    candidate["preprocessing"] = {}
    if scale:
        candidate["preprocessing"]["input_scale"] = scale
    if preprocessing_steps:
        candidate["preprocessing"]["steps"] = (
            [token(step) for step in preprocessing_steps]
            if redacted else list(preprocessing_steps))
    candidate["model"] = {}
    candidate["artifact"] = {
        "kind": "expression_matrix",
        "shape": candidate["artifact"]["shape"],
    }
    dataset_identity = (
        "local-cohort:" + token(source.stem)
        if redacted else f"local-cohort:{source.stem}")
    candidate.setdefault("provenance", {})
    candidate["provenance"].update({
        "created_at": timestamp,
        "source_identity": "cellboundary inspect metadata only",
        "software_name": "cellboundary.inspect",
        "software_version": INSPECT_VERSION,
        "dataset_id": dataset_identity,
        "checkpoint_id": contract["id"],
    })
    reference["evidence_refs"] = ["checkpoint_contract_manifest.json"]
    candidate["evidence_refs"] = ["candidate_manifest.json"]
    # Gate evidence points at the hashed manifests that carry the
    # recorded facts for each side. The inspect record is written
    # after the report and is covered by evidence_integrity.json.
    candidate["gate_evidence"] = {
        key: ["candidate_manifest.json"] for key in GATE_NAMES
    }
    reference["gate_evidence"] = {
        key: ["checkpoint_contract_manifest.json"] for key in GATE_NAMES
    }

    # Strict observed metadata checkpoint verification. The candidate
    # manifest model fields were copied from the contract, so they are
    # not passed as observed checkpoint evidence.
    config_metadata: dict[str, Any] | None = None
    if checkpoint_config:
        try:
            config_metadata = load_checkpoint_config_metadata(Path(checkpoint_config))
        except (OSError, ValueError) as error:
            raise ManifestBuildError(str(error)) from error
    checkpoint_file_metadata: dict[str, Any] | None = None
    if checkpoint_file:
        try:
            checkpoint_file_metadata = hash_checkpoint_file(Path(checkpoint_file))
        except (OSError, ValueError) as error:
            raise ManifestBuildError(str(error)) from error
    checkpoint_result = verify_checkpoint_compatibility(
        contract,
        {
            "gene_ids": raw_genes,
            "gene_namespace": namespace,
            "organism": organism,
            "input_scale": scale,
            "preprocessing_steps": list(preprocessing_steps),
        },
        vocabulary=vocab_genes,
        vocabulary_metadata=vocab_metadata,
        vocabulary_version=vocabulary_version,
        vocabulary_complete=checkpoint_vocab_complete,
        observed={
            "checkpoint_sha256": checkpoint_file_metadata["file_sha256"] if checkpoint_file_metadata else None,
            "checkpoint_sha256_basis": (
                "observed_file_hash" if checkpoint_file_metadata else "none"),
            "config": config_metadata or {},
        },
        allow_unmatched_genes=allow_unmatched_genes,
    )

    if redacted:
        overlap = _scrub_gene_lists(overlap, run_key)
        checkpoint_result = _scrub_gene_lists(checkpoint_result, run_key)

    out = ensure_output_dir(Path(out_dir))
    candidate_bytes = (json.dumps(candidate, indent=2, sort_keys=True) + "\n").encode()
    reference_bytes = (json.dumps(reference, indent=2, sort_keys=True) + "\n").encode()

    def _evidence_record(ref: str, *, data: bytes | None = None,
                         path: Path | None = None,
                         kind: str | None = None,
                         claims: dict[str, Any] | None = None) -> dict[str, Any]:
        return make_provenance_record(
            ref,
            data=data,
            path=path,
            created_at=timestamp,
            source_identity="cellboundary inspect metadata only",
            software_name="cellboundary.inspect",
            software_version=INSPECT_VERSION,
            dataset_id=dataset_identity,
            checkpoint_id=contract["id"],
            evidence_id=ref,
            kind=kind,
            claims=claims,
        )

    evidence_records = [
        _evidence_record("candidate_manifest.json", data=candidate_bytes,
                         kind="manifest"),
        _evidence_record("checkpoint_contract_manifest.json",
                         data=reference_bytes, kind="manifest"),
    ]
    evidence_bases: list[Path] = [out]
    supplied_kinds = (
        (checkpoint_vocab, "checkpoint_vocabulary", None),
        (gene_mapping, "gene_mapping", None),
        (checkpoint_config, "checkpoint_config", None),
        (checkpoint_file, "checkpoint_file",
         {"checkpoint_sha256": checkpoint_file_metadata["file_sha256"]}
         if checkpoint_file_metadata else None),
    )
    for supplied, supplied_kind, supplied_claims in supplied_kinds:
        if supplied:
            supplied_path = Path(supplied)
            supplied_ref = token(supplied_path.name) if redacted else supplied_path.name
            evidence_records.append(_evidence_record(
                supplied_ref, path=supplied_path, kind=supplied_kind,
                claims=supplied_claims))
            if supplied_path.parent not in evidence_bases:
                evidence_bases.append(supplied_path.parent)
    # Write the manifests first, then issue the report through
    # the same parsed evidence check a later reader runs. Issuance
    # and after write verification are one check, so VERIFIED at
    # issuance means the content was parsed and bound to these
    # manifests. Supplied files are parsed the same way. In
    # redacted mode a supplied file reference is a pseudonym token
    # and set valued bindings are dropped, because raw evidence
    # values cannot match pseudonyms in the manifests.
    safe_write_bytes(out / "candidate_manifest.json", candidate_bytes, inputs=input_paths)
    safe_write_bytes(out / "checkpoint_contract_manifest.json", reference_bytes, inputs=input_paths)
    reference_measured = manifest_measured_values(reference)
    candidate_measured = manifest_measured_values(candidate)
    bound_claims: dict[str, Any] = {
        "candidate_manifest.json": [candidate_measured],
        "checkpoint_contract_manifest.json": [reference_measured],
    }
    for supplied, supplied_kind, _claims in supplied_kinds:
        if not supplied:
            continue
        supplied_ref = (
            token(Path(supplied).name) if redacted
            else Path(supplied).name)
        if supplied_kind == "checkpoint_vocabulary":
            # The vocabulary describes the checkpoint, not the
            # candidate panel. Binding it to the candidate made
            # every unmatched candidate gene read as evidence
            # contradicting the manifest. In redacted mode the
            # manifest gene set holds pseudonyms the raw vocabulary
            # file cannot match, so only the vocabulary size binds.
            vocab_bound = dict(reference_measured)
            if redacted:
                vocab_bound.pop("gene_set", None)
                vocab_bound.pop("label_set", None)
            bound_claims[supplied_ref] = [vocab_bound]
        elif supplied_kind in ("checkpoint_config", "checkpoint_file"):
            # A config records total sequence length. The contract
            # manifest truncation limit records gene tokens, which
            # is one less where a CLS token shares the sequence.
            # Binding the config value to the gene token limit made
            # a correct config read as contradicting the manifest.
            config_bound = dict(reference_measured)
            if contract.get("max_sequence_length") is not None:
                config_bound["sequence_limit"] = int(
                    contract["max_sequence_length"])
            if redacted:
                config_bound.pop("gene_set", None)
                config_bound.pop("label_set", None)
            bound_claims[supplied_ref] = [config_bound]
        else:
            bound_claims[supplied_ref] = [
                reference_measured, candidate_measured]
    report = run_preflight(
        reference,
        candidate,
        operation="checkpoint_to_cohort",
        input_hashes={
            "reference_manifest": hashlib.sha256(reference_bytes).hexdigest(),
            "candidate_manifest": hashlib.sha256(candidate_bytes).hexdigest(),
        },
        evidence_base=evidence_bases,
        generated_at=timestamp,
        evidence_records=evidence_records,
        evidence_bound_claims=bound_claims,
        checkpoint_verification=checkpoint_result,
        require_verified_evidence=require_verified_evidence,
    )
    errors = validate_report(report)
    if errors:
        raise ManifestBuildError("generated report is invalid. " + "; ".join(errors))
    if isinstance(report.get("checkpoint_compatibility"), dict):
        report["checkpoint_compatibility"].setdefault(
            "compatible_scope", COMPATIBLE_SCOPE)

    safe_write_text(
        out / "report.json",
        json.dumps(report, indent=2, sort_keys=True) + "\n", inputs=input_paths)
    safe_write_text(
        out / "report.md",
        render_markdown(report),
        inputs=input_paths)
    safe_write_text(
        out / "evidence_plan.md",
        render_evidence_plan(report),
        inputs=input_paths)
    # Independent after write recomputation. This is the check that
    # later detects evidence modified or removed after the report.
    evidence_verification = verify_report_evidence(report, evidence_bases)

    if redacted:
        # Evidence base directories are absolute local paths. They are
        # never part of a shareable redacted bundle.
        evidence_verification = {
            **evidence_verification,
            "evidence_base": [token(base) for base in evidence_verification.get("evidence_base", [])]
            if isinstance(evidence_verification.get("evidence_base"), list)
            else token(evidence_verification.get("evidence_base")),
        }
        for metadata in (config_metadata, checkpoint_file_metadata):
            if isinstance(metadata, dict):
                for field in list(metadata):
                    if field.endswith("_file") or field in {"file_name", "source_file", "path"}:
                        if isinstance(metadata[field], str):
                            metadata[field] = token(metadata[field])
                    elif field == "duplicate_json_keys" and isinstance(metadata[field], list):
                        metadata[field] = [token(entry) for entry in metadata[field]]
                    elif field == "fields" and isinstance(metadata[field], dict):
                        metadata[field] = {
                            name: (
                                token(value) if isinstance(value, str)
                                else [token(entry) for entry in value]
                                if isinstance(value, list)
                                else value)
                            for name, value in metadata[field].items()
                        }
    truncation = candidate.get("truncation")
    record: dict[str, Any] = {
        "tool": "cellboundary inspect",
        "inspect_version": INSPECT_VERSION,
        "registry_version": REGISTRY_VERSION,
        "generated_at": timestamp,
        "framework": report["framework"],
        "checkpoint": contract,
        "source_file": source_label,
        "local_only": True,
        "network_used": False,
        "telemetry_used": False,
        "raw_counts_read": False,
        "x_values_read": False,
        "checkpoint_weights_loaded": False,
        "untrusted_code_executed": False,
        "read": (
            [token(path_name) for path_name in probe["probe_read"]]
            + list(build_record["read"])
            if redacted else probe["probe_read"] + build_record["read"]),
        "not_read": build_record["not_read"] + probe["uns_skipped"],
        "detected_columns": {
            name: (token(value) if redacted and value else value)
            for name, value in {
                "donor": donor,
                "label": label,
                "batch": batch,
                "partition": partition,
                "n_genes": n_genes,
                "total_counts_metadata": total_column,
                "gene_id": gene_id_column,
            }.items()
        },
        "available_obs_columns": (
            [token(column) for column in obs_columns] if redacted else obs_columns),
        "available_var_columns": (
            [token(column) for column in probe["var_columns"]]
            if redacted else probe["var_columns"]),
        "redaction": {
            "mode": "redacted" if redacted else "not_redacted",
            "key_source": (
                "holder supplied key file, not exported"
                if pseudonym_key_file is not None
                else "random per run, not exported"),
            "cross_run_linkable": pseudonym_key_file is not None,
            "pseudonymization": (
                "Keyed HMAC pseudonym tokens with a key that is not "
                "exported. This is pseudonymization, not anonymization. "
                "Equal values share a token within this bundle and "
                "counts, shapes and timing can still identify a cohort. "
                + ("The holder supplied the key, so equal values also "
                   "share a token in other runs made with that key."
                   if pseudonym_key_file is not None else
                   "The key was random for this run, so tokens do not "
                   "link to other runs.")
                if redacted else
                "No redaction was requested. Column names, gene and "
                "label strings and the source file name are recorded."),
        },
        "uns_scalar_metadata": uns,
        "gene_namespace": namespace,
        "gene_namespace_counts": namespace_counts,
        "vocabulary_overlap": overlap,
        "hgnc_alias_mapping": alias,
        "checkpoint_config_metadata": config_metadata,
        "checkpoint_file_metadata": checkpoint_file_metadata,
        "checkpoint_compatibility": checkpoint_result,
        "evidence_integrity": report["evidence_integrity"],
        "evidence_verification_after_write": evidence_verification,
        "report_quality": report["report_quality"],
        "reason_codes": report["reason_codes"],
        "identities": report["identities"],
        "expression_scale": {
            "status": scale if scale else "UNKNOWN",
            "source": scale_source,
            "expected_by_checkpoint": contract["expected_input_scale"],
            "note": "Expression scale is never inferred from count values because X is not read. Total counts metadata distribution does not prove scale.",
            "total_counts_metadata": total_distribution,
        },
        "truncation": {
            "status": "exposure_upper_bound_from_n_genes_metadata" if truncation else "UNKNOWN",
            "n_genes_column": token(n_genes) if redacted and n_genes else n_genes,
            "max_gene_tokens": contract["max_gene_tokens"],
            "truncated_cells": truncation["truncated_cells"] if truncation else None,
            "total_cells": truncation["total_cells"] if truncation else build_record["cell_count"],
            "truncated_fraction": (
                truncation["truncated_cells"] / truncation["total_cells"] if truncation else None
            ),
            "note": "n_genes counts detected genes in the cohort panel before vocabulary mapping. Genes outside the checkpoint vocabulary would not enter the sequence, so this is an upper bound on truncation exposure. It caps the truncation gate at UNKNOWN and cannot support FAIL.",
        },
        "build_record": build_record,
        "overall_disposition": report["overall_disposition"],
        "pass_scope": PASS_SCOPE,
        "verified_scope": VERIFIED_SCOPE,
        "compatible_scope": COMPATIBLE_SCOPE,
        "exit_code": {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}[report["overall_disposition"]],
        "limitations": [
            "Reference manifest is the checkpoint contract only. It is not cloned from the candidate and carries no candidate cells, labels, batches or truncation counts.",
            "Exact vocabulary overlap is UNKNOWN unless a verified local vocabulary file is supplied.",
            "HGNC alias mismatch is UNKNOWN unless a local mapping file is supplied.",
            "Expression scale is UNKNOWN unless recorded in scalar uns metadata or supplied by the user.",
            "Pretraining overlap for this cohort is UNKNOWN without cohort level evidence.",
            "Checkpoint compatibility is UNKNOWN unless vocabulary, config, checkpoint digest, version, dimensionality, and preprocessing are established from comparable metadata. Metadata existing alone is not compatibility.",
            "SHA-256 proves integrity against the recorded digest, not truth of the contents.",
            "A PASS would cover recorded contract fields only. It would not prove biological validity, and gate validity is unproven.",
            "Redacted exports are pseudonymized with keyed tokens, not anonymized. Do not share them as if reidentification were impossible.",
        ],
    }
    safe_write_text(
        out / "inspect_record.json",
        json.dumps(record, indent=2, sort_keys=True) + "\n", inputs=input_paths)
    output_records = [
        _evidence_record(name, path=out / name)
        for name in (
            "candidate_manifest.json",
            "checkpoint_contract_manifest.json",
            "inspect_record.json",
            "report.json",
            "report.md",
        )
    ]
    evidence_bundle = {
        "tool": "cellboundary inspect evidence integrity",
        "generated_at": timestamp,
        "report_run_id": report["run_id"],
        "report_schema_version": report["schema_version"],
        "evidence_status_at_issuance": report["evidence_integrity"]["status"],
        "verification_after_write": evidence_verification,
        "output_file_provenance": output_records,
        "digest_meaning": "SHA-256 proves integrity against the recorded digest, not truth of the contents.",
    }
    safe_write_text(
        out / "evidence_integrity.json",
        json.dumps(evidence_bundle, indent=2, sort_keys=True) + "\n",
        inputs=input_paths)
    return report, record, out

def inspect_summary_lines(report: Mapping[str, Any], record: Mapping[str, Any], out: Path) -> list[str]:
    contract = record["checkpoint"]
    overlap = record["vocabulary_overlap"]
    truncation = record["truncation"]
    lines = [
        f"CellBoundary inspect {_display_text(record['source_file'])} against {contract['display_name']}.",
        "Metadata only. X count values were not read. No network. No telemetry.",
    ]
    if overlap["status"] == "UNKNOWN":
        lines.append(
            f"Vocabulary overlap UNKNOWN. Candidate genes {overlap['candidate_unique_genes']}. "
            "Supply --checkpoint-vocab for exact overlap."
        )
    else:
        lines.append(
            f"Vocabulary overlap exact. Matched {overlap['matched_candidate_genes']} of "
            f"{overlap['candidate_unique_genes']} candidate genes. "
            f"Unmatched {overlap['unmatched_candidate_genes']}."
        )
    if truncation["status"] == "UNKNOWN":
        lines.append(f"Truncation UNKNOWN. No n_genes metadata column was found. Limit is {truncation['max_gene_tokens']} gene tokens.")
    else:
        lines.append(
            f"Truncation exposure UNKNOWN. Upper bound {truncation['truncated_cells']} of {truncation['total_cells']} cells "
            f"above {truncation['max_gene_tokens']} detected genes before vocabulary mapping."
        )
    lines.append(f"Expression scale {record['expression_scale']['status']}. Checkpoint expects {record['expression_scale']['expected_by_checkpoint']}.")
    quality = report.get("report_quality") if isinstance(report.get("report_quality"), dict) else {}
    if quality:
        lines.append(
            f"Evidence integrity {quality['evidence_status']} {quality['evidence_verification_basis']}. "
            f"Checkpoint compatibility {quality['checkpoint_compatibility_status']}. "
            f"Reproducibility {quality['reproducibility_status']}."
        )
    for gate in report.get("gates", []):
        lines.append(f"{gate['gate']} {gate['result']}.")
    lines.append(f"Overall {report['overall_disposition']}. Exit code {record['exit_code']}.")
    lines.append(PASS_SCOPE)
    lines.append(VERIFIED_SCOPE)
    lines.append(COMPATIBLE_SCOPE)
    lines.append(f"Wrote candidate_manifest.json checkpoint_contract_manifest.json inspect_record.json report.json report.md evidence_plan.md evidence_integrity.json to {_display_text(out)}.")
    return lines
