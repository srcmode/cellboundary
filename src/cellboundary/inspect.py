"""Inspect one h5ad cohort against a known checkpoint contract.

Data boundary. Only obs and var metadata, safe scalar uns metadata, and
detected genes per cell metadata are read. X count values are never
opened, copied, summarised, or exported. There is no network use and no
telemetry. Cell and donor identifiers are hashed by the manifest
builder with a run key that is never written out.
"""

from __future__ import annotations

import csv
import hashlib
import json
import statistics
from pathlib import Path
from typing import Any, Mapping, Sequence

from .checkpoint_registry import REGISTRY_VERSION, get_checkpoint
from .manifest_builder import (
    BuilderOptions,
    ManifestBuildError,
    _H5Metadata,
    _load_gene_mapping,
    build_manifest,
    detect_gene_namespace,
)
from .transfer_preflight import KNOWN_INPUT_SCALES, render_markdown, run_preflight, validate_report

INSPECT_VERSION = "1.0"
DONOR_COLUMNS = ("donor_id", "donor", "subject_id", "subject", "patient_id", "individual_id", "sample_id")
LABEL_COLUMNS = ("cell_type", "celltype", "label", "annotation", "predicted_cell_type")
BATCH_COLUMNS = ("batch", "batch_id", "library_id", "sequencing_batch", "site", "chemistry")
PARTITION_COLUMNS = ("split", "partition", "fold_partition", "train_test")
N_GENES_COLUMNS = ("n_genes_by_counts", "n_genes", "n_feature", "n_features", "detected_genes", "genes_detected")
TOTAL_COLUMNS = ("total_counts", "n_counts", "total_count", "library_size", "n_umi", "umi_counts")
SCALE_UNS_KEYS = ("input_scale", "expression_scale", "preprocessing_input_scale", "scale")


def _pick(columns: Sequence[str], explicit: str | None, candidates: Sequence[str]) -> str | None:
    if explicit:
        if explicit not in columns:
            raise ManifestBuildError(f"obs column not found {explicit}. Available obs columns are {list(columns)}")
        return explicit
    lowered = {name.casefold(): name for name in columns}
    return next((lowered[name] for name in candidates if name in lowered), None)


def _safe_uns(root: Any, reader: _H5Metadata) -> tuple[dict[str, Any], list[str]]:
    """Read scalar uns values only. Arrays and groups contribute keys only."""
    safe: dict[str, Any] = {}
    skipped: list[str] = []
    if "uns" not in root:
        return safe, skipped
    for key in reader.keys("uns"):
        obj = root["uns"][key]
        shape = getattr(obj, "shape", None)
        if shape not in ((), None) or hasattr(obj, "keys"):
            skipped.append(f"uns/{key} non scalar value not read")
            continue
        values = reader.values(f"uns/{key}")
        value = values[0] if values else None
        if isinstance(value, (str, int, float, bool)) or value is None:
            safe[key] = value
        else:
            skipped.append(f"uns/{key} unsupported scalar type not retained")
    return safe, skipped


def _probe_h5ad(path: Path) -> dict[str, Any]:
    try:
        import h5py
    except ImportError as error:
        raise ManifestBuildError(
            "h5ad inspection needs optional h5py. Install requirements-manifest-builder.txt."
        ) from error
    with h5py.File(path, "r") as root:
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
    """Load a local vocabulary from JSON object, JSON list, CSV, or text."""
    if not path.is_file():
        raise ManifestBuildError(f"checkpoint vocabulary file not found {path}")
    suffix = path.suffix.casefold()
    genes: list[str] = []
    if suffix == ".json":
        data = json.loads(path.read_text())
        if isinstance(data, dict):
            genes = [str(key) for key in data]
        elif isinstance(data, list):
            genes = [str(value) for value in data]
        else:
            raise ManifestBuildError("checkpoint vocabulary JSON must be an object or a list")
    elif suffix == ".csv":
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames:
                raise ManifestBuildError("checkpoint vocabulary CSV has no header")
            field = next(
                (name for name in reader.fieldnames if name.casefold() in {"gene", "gene_id", "symbol", "ensembl_id", "token"}),
                reader.fieldnames[0],
            )
            genes = [(row.get(field) or "").strip() for row in reader]
    else:
        genes = [line.strip().split()[0] for line in path.read_text().splitlines() if line.strip()]
    genes = [gene for gene in genes if gene]
    if not genes:
        raise ManifestBuildError("checkpoint vocabulary file contains no genes")
    return genes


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
) -> tuple[dict[str, Any], dict[str, Any], Path]:
    """Inspect one h5ad file and write manifest, contract, and reports.

    Returns report, inspect record, and output directory.
    """
    source = Path(cohort)
    if source.suffix.casefold() not in {".h5ad", ".h5"}:
        raise ManifestBuildError("inspect currently accepts one h5ad cohort file")
    if not source.is_file():
        raise ManifestBuildError(f"cohort file not found {source}")
    contract = get_checkpoint(checkpoint)
    probe = _probe_h5ad(source)
    obs_columns = probe["obs_columns"]
    donor = _pick(obs_columns, donor_column, DONOR_COLUMNS)
    label = _pick(obs_columns, label_column, LABEL_COLUMNS)
    batch = _pick(obs_columns, batch_column, BATCH_COLUMNS)
    partition = _pick(obs_columns, partition_column, PARTITION_COLUMNS)
    n_genes = _pick(obs_columns, genes_per_cell_column, N_GENES_COLUMNS)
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

    total_distribution = None
    if total_column and probe.get("total_counts_values") is not None:
        total_distribution = {"column": total_column, "distribution": _distribution(probe["total_counts_values"]), "values_retained": False}
    elif total_column:
        total_distribution = {"column": total_column, "distribution": None, "values_retained": False}

    options = BuilderOptions(
        artifact_id=source.stem,
        artifact_kind="expression_matrix",
        donor_column=donor,
        label_column=label,
        batch_column=batch,
        partition_column=partition,
        gene_id_column=gene_id_column,
        genes_per_cell_column=n_genes,
        sequence_limit=int(contract["max_gene_tokens"]) if n_genes else None,
        redact_genes_and_labels=redacted,
        gene_mapping=Path(gene_mapping) if gene_mapping else None,
        organism=organism,
        input_scale=scale,
        preprocessing_steps=(),
        model_id=contract["id"],
        model_version=contract["model_version"],
        model_architecture=contract["architecture"],
        checkpoint_sha256=contract["checkpoint_sha256"],
        training_vocabulary=contract["training_vocabulary"],
        model_input_dimension=int(contract["embedding_dimension"]),
        gene_vocabulary_version=None,
        evidence_ref="inspect_record.json",
    )
    candidate, build_record = build_manifest(source, options)

    candidate_genes = list(candidate.get("genes", {}).get("ids", []))
    # When redacted, gene strings are hashed in the manifest. Overlap then
    # needs the unredacted gene list from a metadata only rebuild.
    raw_genes = candidate_genes
    if redacted:
        raw_manifest, _ = build_manifest(source, BuilderOptions(gene_id_column=gene_id_column, evidence_ref="inspect_record.json"))
        raw_genes = list(raw_manifest.get("genes", {}).get("ids", []))
    namespace, namespace_counts = detect_gene_namespace(raw_genes)

    vocab_genes: list[str] | None = None
    overlap: dict[str, Any]
    if checkpoint_vocab:
        vocab_genes = load_checkpoint_vocab(Path(checkpoint_vocab))
        vocab_set = set(vocab_genes)
        # Special tokens are not cohort genes.
        gene_vocab = {gene for gene in vocab_set if not (gene.startswith("<") and gene.endswith(">"))}
        matched = [gene for gene in raw_genes if gene in gene_vocab]
        unmatched = [gene for gene in raw_genes if gene not in gene_vocab]
        overlap = {
            "status": "exact_from_supplied_vocabulary",
            "vocabulary_file": Path(checkpoint_vocab).name,
            "vocabulary_entries": len(vocab_genes),
            "vocabulary_gene_entries": len(gene_vocab),
            "candidate_genes": len(raw_genes),
            "candidate_unique_genes": len(set(raw_genes)),
            "matched_candidate_genes": len(set(matched)),
            "unmatched_candidate_genes": len(set(unmatched)),
            "candidate_gene_coverage": (len(set(matched)) / len(set(raw_genes))) if raw_genes else None,
            "vocabulary_genes_absent_from_candidate": len(gene_vocab - set(raw_genes)),
        }
        if not redacted:
            candidate["genes"]["unresolved_mappings"] = sorted(set(unmatched))
    else:
        overlap = {
            "status": "UNKNOWN",
            "reason": "No verified vocabulary list is bundled for this checkpoint. Supply --checkpoint-vocab with the checkpoint vocab.json or token dictionary export for exact overlap.",
            "candidate_genes": len(raw_genes),
            "candidate_unique_genes": len(set(raw_genes)),
            "registry_vocabulary_size": contract["vocabulary_size"],
        }

    alias: dict[str, Any]
    if gene_mapping:
        mapping = _load_gene_mapping(Path(gene_mapping))
        mapped = [gene for gene in raw_genes if len(mapping.get(gene, set())) == 1]
        ambiguous = [gene for gene in raw_genes if len(mapping.get(gene, set())) > 1]
        unmapped = [gene for gene in raw_genes if gene not in mapping]
        alias = {
            "status": "computed_from_supplied_mapping",
            "mapping_file": Path(gene_mapping).name,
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

    # Reference manifest is the checkpoint contract applied to the same
    # cohort identity, labels, batch, and partitions. It is a contract
    # template, not a second artifact and not evidence about the cohort.
    reference = json.loads(json.dumps(candidate))
    reference["artifact_id"] = contract["id"] + "-contract"
    reference["genes"] = {"namespace": contract["gene_namespace"]}
    if contract["vocabulary_version"]:
        reference["genes"]["vocabulary_version"] = contract["vocabulary_version"]
    if vocab_genes is not None:
        reference["genes"]["ids"] = sorted({gene for gene in vocab_genes if not (gene.startswith("<") and gene.endswith(">"))})
        reference["genes"]["unresolved_mappings"] = []
        if contract["vocabulary_version"] is None:
            reference["genes"]["vocabulary_version"] = "supplied local checkpoint vocabulary file"
            candidate["genes"]["vocabulary_version"] = "supplied local checkpoint vocabulary file"
    reference["preprocessing"] = {
        "input_scale": contract["expected_input_scale"],
        "steps": list(contract["preprocessing_steps"]),
    }
    # Candidate preprocessing steps describe the cohort as found. They are
    # not copied from the checkpoint contract.
    candidate["preprocessing"] = {"input_scale": scale} if scale else {}
    reference["artifact"] = {
        "kind": "embedding",
        "shape": [candidate["artifact"]["shape"][0], int(contract["embedding_dimension"])],
    }
    candidate["artifact"] = {
        "kind": "expression_matrix",
        "shape": candidate["artifact"]["shape"],
    }
    if "truncation" in candidate:
        reference["truncation"] = {
            "sequence_limit": int(contract["max_gene_tokens"]),
            "rule": candidate["truncation"]["rule"],
            "truncated_cells": 0,
            "total_cells": candidate["truncation"]["total_cells"],
            "label_flip_cells": 0,
        }
    reference["provenance"] = {"source_refs": ["built in checkpoint registry " + REGISTRY_VERSION] + list(contract["sources"])}
    reference["evidence_refs"] = ["inspect_record.json"]
    candidate["evidence_refs"] = ["inspect_record.json"]
    # Gate evidence only where inspect actually derived the fact.
    candidate["gate_evidence"] = {
        key: ["inspect_record.json"]
        for key in candidate.get("gate_evidence", {})
    }
    if vocab_genes is not None:
        candidate["gate_evidence"]["gene_vocabulary"] = ["inspect_record.json"]
        reference["gate_evidence"] = {"gene_vocabulary": ["inspect_record.json"]}
    else:
        candidate["gate_evidence"].pop("gene_vocabulary", None)
        reference["gate_evidence"] = {}

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    candidate_bytes = (json.dumps(candidate, indent=2, sort_keys=True) + "\n").encode()
    reference_bytes = (json.dumps(reference, indent=2, sort_keys=True) + "\n").encode()
    report = run_preflight(
        reference,
        candidate,
        operation="bounded_pipeline_comparison",
        input_hashes={
            "reference_manifest": hashlib.sha256(reference_bytes).hexdigest(),
            "candidate_manifest": hashlib.sha256(candidate_bytes).hexdigest(),
        },
        evidence_base=Path.cwd(),
    )
    errors = validate_report(report)
    if errors:
        raise ManifestBuildError("generated report is invalid. " + "; ".join(errors))

    truncation = candidate.get("truncation")
    record: dict[str, Any] = {
        "tool": "cellboundary inspect",
        "inspect_version": INSPECT_VERSION,
        "registry_version": REGISTRY_VERSION,
        "checkpoint": contract,
        "source_file": source.name,
        "local_only": True,
        "network_used": False,
        "telemetry_used": False,
        "raw_counts_read": False,
        "x_values_read": False,
        "read": probe["probe_read"] + build_record["read"],
        "not_read": build_record["not_read"] + probe["uns_skipped"],
        "detected_columns": {
            "donor": donor,
            "label": label,
            "batch": batch,
            "partition": partition,
            "n_genes": n_genes,
            "total_counts_metadata": total_column,
        },
        "available_obs_columns": obs_columns,
        "available_var_columns": probe["var_columns"],
        "uns_scalar_metadata": uns,
        "gene_namespace": namespace,
        "gene_namespace_counts": namespace_counts,
        "vocabulary_overlap": overlap,
        "hgnc_alias_mapping": alias,
        "expression_scale": {
            "status": scale if scale else "UNKNOWN",
            "source": scale_source,
            "expected_by_checkpoint": contract["expected_input_scale"],
            "note": "Expression scale is never inferred from count values because X is not read. Total counts metadata distribution does not prove scale.",
            "total_counts_metadata": total_distribution,
        },
        "truncation": {
            "status": "computed_from_n_genes_metadata" if truncation else "UNKNOWN",
            "n_genes_column": n_genes,
            "max_gene_tokens": contract["max_gene_tokens"],
            "truncated_cells": truncation["truncated_cells"] if truncation else None,
            "total_cells": truncation["total_cells"] if truncation else build_record["cell_count"],
            "truncated_fraction": (
                truncation["truncated_cells"] / truncation["total_cells"] if truncation else None
            ),
            "note": "n_genes counts detected genes in the cohort panel. Genes outside the checkpoint vocabulary would not enter the sequence, so this is an upper bound on truncation exposure when vocabulary overlap is UNKNOWN.",
        },
        "build_record": build_record,
        "overall_disposition": report["overall_disposition"],
        "exit_code": {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}[report["overall_disposition"]],
        "limitations": [
            "Reference manifest is a checkpoint contract template applied to the same cohort identity. It is not a second measured artifact.",
            "Exact vocabulary overlap is UNKNOWN unless a verified local vocabulary file is supplied.",
            "HGNC alias mismatch is UNKNOWN unless a local mapping file is supplied.",
            "Expression scale is UNKNOWN unless recorded in scalar uns metadata or supplied by the user.",
            "Pretraining overlap for this cohort is UNKNOWN without cohort level evidence.",
            "A PASS would cover recorded contract fields only. It would not prove biological validity.",
        ],
    }
    (out / "candidate_manifest.json").write_bytes(candidate_bytes)
    (out / "checkpoint_contract_manifest.json").write_bytes(reference_bytes)
    (out / "inspect_record.json").write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    (out / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    (out / "report.md").write_text(render_markdown(report))
    return report, record, out


def inspect_summary_lines(report: Mapping[str, Any], record: Mapping[str, Any], out: Path) -> list[str]:
    contract = record["checkpoint"]
    overlap = record["vocabulary_overlap"]
    truncation = record["truncation"]
    lines = [
        f"CellBoundary inspect {record['source_file']} against {contract['display_name']}.",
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
            f"Truncation exposure {truncation['truncated_cells']} of {truncation['total_cells']} cells "
            f"above {truncation['max_gene_tokens']} detected genes."
        )
    lines.append(f"Expression scale {record['expression_scale']['status']}. Checkpoint expects {record['expression_scale']['expected_by_checkpoint']}.")
    for gate in report.get("gates", []):
        lines.append(f"{gate['gate']} {gate['result']}.")
    lines.append(f"Overall {report['overall_disposition']}. Exit code {record['exit_code']}.")
    lines.append(f"Wrote candidate_manifest.json checkpoint_contract_manifest.json inspect_record.json report.json report.md to {out}.")
    return lines
