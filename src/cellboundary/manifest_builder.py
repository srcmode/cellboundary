"""Build Transfer Preflight manifests from local artifact metadata.

The builder is deliberately narrow. For h5ad files it opens HDF5 paths for
obs and var metadata only. It never opens X, raw, layers, obsm values, or
obsp values. An explicitly selected embedding entry contributes shape only.
Cell, donor, partition, and batch identifiers are HMAC hashed by default
with a key generated for the run and never written to disk. A pair built in
one run therefore remains comparable without exporting raw identifiers.

Unknown provenance is omitted from the manifest and named in the build
record. Omission is intentional because the manifest validator treats an
empty recorded fact as malformed, while the preflight engine treats a
missing fact as UNKNOWN and blocks PASS.
"""

from __future__ import annotations

import ast
import copy
import csv
import hashlib
import hmac
import io
import json
import re
import secrets
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .transfer_preflight import validate_manifest

BUILDER_VERSION = "1.0"
FORBIDDEN_HDF5_ROOTS = {"X", "raw", "layers", "obsp"}
KNOWN_GENE_ID_COLUMNS = ("gene_ids", "ensembl_id", "ensembl_ids", "feature_id", "feature_ids")
ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?$")
SYMBOL_RE = re.compile(r"^[A-Za-z][A-Za-z0-9._-]*$")


class ManifestBuildError(ValueError):
    """Raised when metadata cannot be read safely or truthfully."""


@dataclass
class BuilderOptions:
    artifact_id: str | None = None
    artifact_kind: str | None = None
    donor_column: str | None = None
    label_column: str | None = None
    batch_column: str | None = None
    group_column: str | None = None
    partition_column: str | None = None
    cell_id_column: str | None = None
    gene_id_column: str | None = None
    genes_per_cell_column: str | None = None
    sequence_limit: int | None = None
    embedding_key: str | None = None
    identity_mode: str = "hashed"
    redact_genes_and_labels: bool = False
    gene_mapping: Path | None = None
    dataset_id: str | None = None
    dataset_version: str | None = None
    organism: str | None = None
    dataset_provenance: str | None = None
    input_scale: str | None = None
    preprocessing_steps: tuple[str, ...] = ()
    model_id: str | None = None
    model_version: str | None = None
    model_architecture: str | None = None
    checkpoint_file: Path | None = None
    checkpoint_sha256: str | None = None
    training_vocabulary: str | None = None
    model_input_dimension: int | None = None
    gene_vocabulary_version: str | None = None
    label_mapping_version: str | None = None
    label_definitions: Path | None = None
    pretraining_status: str | None = None
    pretraining_evidence: Path | None = None
    evidence_ref: str = "auto_manifest_build_record.json"
    hash_key: bytes = field(default_factory=lambda: secrets.token_bytes(32), repr=False)


@dataclass
class Extracted:
    format: str
    shape: list[int]
    artifact_kind: str
    cell_ids: list[str] = field(default_factory=list)
    donor_ids: list[str] | None = None
    labels: list[str] | None = None
    label_vocabulary: list[str] | None = None
    batch_values: list[str] | None = None
    group_values: list[str] | None = None
    partition_values: list[str] | None = None
    gene_ids: list[str] = field(default_factory=list)
    gene_id_source: str | None = None
    genes_per_cell: list[float] | None = None
    read_paths: list[str] = field(default_factory=list)
    not_read: list[str] = field(default_factory=list)
    available_columns: dict[str, list[str]] = field(default_factory=dict)
    metadata_keys: dict[str, list[str]] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)


def _text(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    return str(value)


def _hash_value(key: bytes, domain: str, value: Any) -> str:
    return hmac.new(key, f"{domain}\0{_text(value)}".encode(), hashlib.sha256).hexdigest()


def _hash_list(key: bytes, domain: str, values: Sequence[Any]) -> list[str]:
    return [_hash_value(key, domain, value) for value in values]


def _digest(values: Sequence[Any]) -> str:
    payload = json.dumps([_text(value) for value in values], separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def detect_gene_namespace(gene_ids: Sequence[str]) -> tuple[str, dict[str, int]]:
    counts = {"ensembl": 0, "symbol_like": 0, "other": 0}
    for gene in gene_ids:
        if ENSEMBL_RE.match(gene):
            counts["ensembl"] += 1
        elif SYMBOL_RE.match(gene):
            counts["symbol_like"] += 1
        else:
            counts["other"] += 1
    total = len(gene_ids)
    if total and counts["ensembl"] == total:
        namespace = "ensembl"
    elif total and counts["symbol_like"] == total:
        namespace = "symbol"
    elif total and counts["ensembl"] and counts["symbol_like"]:
        namespace = "mixed_ensembl_and_symbol"
    elif total:
        namespace = "unrecognised"
    else:
        namespace = "unknown"
    return namespace, counts


def _load_gene_mapping(path: Path) -> dict[str, set[str]]:
    mapping: dict[str, set[str]] = defaultdict(set)
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or len(reader.fieldnames) < 2:
            raise ManifestBuildError("gene mapping CSV needs source and target columns")
        fields = {name.casefold(): name for name in reader.fieldnames}
        source = next((fields[name] for name in ("source_id", "source", "from_id", "alias", "symbol") if name in fields), reader.fieldnames[0])
        target = next((fields[name] for name in ("target_id", "target", "to_id", "ensembl_id", "ensembl") if name in fields), reader.fieldnames[1])
        for row in reader:
            left, right = (row.get(source) or "").strip(), (row.get(target) or "").strip()
            if left and right:
                mapping[left].add(right)
    return dict(mapping)


def _decode_hdf5_values(values: Any) -> list[Any]:
    if hasattr(values, "tolist"):
        values = values.tolist()
    if isinstance(values, (str, bytes)):
        return [_text(values)]
    return [_text(value) if isinstance(value, bytes) else value for value in values]


class _H5Metadata:
    """Small allowlist reader. There is no generic dataset value accessor."""

    def __init__(self, root: Any):
        self.root = root
        self.read_paths: list[str] = []

    def keys(self, path: str) -> list[str]:
        if path.split("/")[0] in FORBIDDEN_HDF5_ROOTS:
            raise ManifestBuildError(f"refusing to inspect forbidden HDF5 path {path}")
        if path not in self.root:
            return []
        obj = self.root[path]
        self.read_paths.append(f"{path} keys")
        return list(obj.keys()) if hasattr(obj, "keys") else []

    def _check(self, path: str) -> None:
        parts = path.split("/")
        if parts[0] in FORBIDDEN_HDF5_ROOTS or parts[0] == "obsm":
            raise ManifestBuildError(f"refusing to read HDF5 values at {path}")

    def values(self, path: str) -> list[Any]:
        self._check(path)
        if path not in self.root:
            raise ManifestBuildError(f"metadata path not found {path}")
        obj = self.root[path]
        self.read_paths.append(path)
        return _decode_hdf5_values(obj[()])

    def shape_only(self, path: str) -> tuple[int, ...]:
        if not path.startswith("obsm/"):
            raise ManifestBuildError("shape only access is limited to a selected obsm entry")
        if path not in self.root:
            raise ManifestBuildError(f"embedding entry not found {path}")
        self.read_paths.append(f"{path} shape only")
        return tuple(int(value) for value in self.root[path].shape)

    def dataframe(self, name: str) -> tuple[list[str], dict[str, Any]]:
        """Return column names and a lazy description without reading values."""
        if name not in self.root:
            return [], {}
        obj = self.root[name]
        self.read_paths.append(f"{name} structure")
        if hasattr(obj, "keys"):
            index_name = _text(obj.attrs.get("_index", "_index"))
            columns = [key for key in obj.keys() if key not in {"__categories", index_name, "_index"}]
            return columns, {"kind": "group", "index_name": index_name}
        dtype_names = list(obj.dtype.names or ())
        index_name = "_index" if "_index" in dtype_names else "index" if "index" in dtype_names else dtype_names[0] if dtype_names else "_index"
        return [key for key in dtype_names if key != index_name], {"kind": "structured", "index_name": index_name}

    def dataframe_index(self, name: str, info: Mapping[str, Any]) -> list[str]:
        index_name = str(info.get("index_name", "_index"))
        if info.get("kind") == "structured":
            self.read_paths.append(f"{name}/{index_name}")
            return [_text(value) for value in _decode_hdf5_values(self.root[name].fields(index_name)[()])]
        for candidate in (f"{name}/{index_name}", f"{name}/_index", f"{name}/index"):
            if candidate in self.root:
                return [_text(value) for value in self.values(candidate)]
        raise ManifestBuildError(f"{name} index metadata not found")

    def dataframe_column(self, name: str, info: Mapping[str, Any], column: str) -> list[Any]:
        if info.get("kind") == "structured":
            if column not in (self.root[name].dtype.names or ()):
                raise ManifestBuildError(f"{name} column not found {column}")
            self.read_paths.append(f"{name}/{column}")
            return _decode_hdf5_values(self.root[name].fields(column)[()])
        path = f"{name}/{column}"
        if path not in self.root:
            raise ManifestBuildError(f"{name} column not found {column}")
        obj = self.root[path]
        if hasattr(obj, "keys"):
            keys = list(obj.keys())
            if "codes" in keys and "categories" in keys:
                codes = self.values(f"{path}/codes")
                categories = self.values(f"{path}/categories")
                return [categories[int(code)] if int(code) >= 0 else "" for code in codes]
            raise ManifestBuildError(f"unsupported categorical metadata at {path}")
        values = self.values(path)
        categories_path = f"{name}/__categories/{column}"
        if categories_path in self.root and values and all(isinstance(value, (int, float)) for value in values):
            categories = self.values(categories_path)
            return [categories[int(value)] if int(value) >= 0 else "" for value in values]
        return values


def _selected(values: list[Any] | None) -> list[str] | None:
    return None if values is None else [_text(value) for value in values]


def _extract_h5ad(path: Path, options: BuilderOptions) -> Extracted:
    try:
        import h5py
    except ImportError as error:
        raise ManifestBuildError(
            "h5ad metadata inspection needs optional h5py. Install requirements-manifest-builder.txt. Core preflight remains standard library only."
        ) from error
    with h5py.File(path, "r") as root:
        reader = _H5Metadata(root)
        obs_columns, obs_info = reader.dataframe("obs")
        var_columns, var_info = reader.dataframe("var")
        if not obs_info or not var_info:
            raise ManifestBuildError("h5ad file must contain obs and var metadata")
        cell_ids = reader.dataframe_index("obs", obs_info)
        var_index = reader.dataframe_index("var", var_info)
        gene_column = options.gene_id_column
        if gene_column is None:
            gene_column = next((name for name in KNOWN_GENE_ID_COLUMNS if name in var_columns), None)
        if gene_column:
            gene_ids = [_text(value) for value in reader.dataframe_column("var", var_info, gene_column)]
            gene_source = f"var/{gene_column}"
        else:
            gene_ids, gene_source = var_index, "var index"

        def obs_column(name: str | None) -> list[str] | None:
            return None if name is None else _selected(reader.dataframe_column("obs", obs_info, name))

        donor = obs_column(options.donor_column)
        labels = obs_column(options.label_column)
        batch = obs_column(options.batch_column)
        group_name = options.group_column or (options.label_column if options.batch_column else None)
        group = obs_column(group_name)
        partitions = obs_column(options.partition_column)
        genes_per_cell = None
        if options.genes_per_cell_column:
            raw = reader.dataframe_column("obs", obs_info, options.genes_per_cell_column)
            try:
                genes_per_cell = [float(value) for value in raw]
            except (TypeError, ValueError) as error:
                raise ManifestBuildError("genes per cell column must be numeric metadata") from error
        uns_keys = reader.keys("uns")
        obsm_keys = reader.keys("obsm")
        kind = options.artifact_kind or ("embedding" if options.embedding_key else "expression_matrix")
        shape = [len(cell_ids), len(var_index)]
        if options.embedding_key:
            embedding_shape = reader.shape_only(f"obsm/{options.embedding_key}")
            if len(embedding_shape) != 2 or embedding_shape[0] != len(cell_ids):
                raise ManifestBuildError("selected embedding shape does not reconcile with obs metadata")
            shape = [embedding_shape[0], embedding_shape[1]]
        return Extracted(
            format="h5ad", shape=shape, artifact_kind=kind, cell_ids=cell_ids,
            donor_ids=donor, labels=labels, batch_values=batch, group_values=group,
            partition_values=partitions, gene_ids=gene_ids, gene_id_source=gene_source,
            genes_per_cell=genes_per_cell, read_paths=reader.read_paths,
            not_read=["X values", "raw values", "layers values", "obsm values", "obsp values", "uns values", "unselected obs columns", "unselected var columns"],
            available_columns={"obs": obs_columns, "var": var_columns},
            metadata_keys={"uns": uns_keys, "obsm": obsm_keys},
            notes=["Shape came from obs and var index lengths. X was not opened."],
        )


def _column_values(rows: list[dict[str, str]], name: str | None) -> list[str] | None:
    if name is None:
        return None
    if rows and name not in rows[0]:
        raise ManifestBuildError(f"column not found {name}")
    return [row.get(name, "") for row in rows]


def _extract_csv(path: Path, options: BuilderOptions) -> Extracted:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    if not fields:
        raise ManifestBuildError("CSV artifact has no header")
    cell_column = options.cell_id_column or next((name for name in ("cell_id", "barcode", "index", "") if name in fields), None)
    cell_ids = _column_values(rows, cell_column) or [str(index) for index in range(len(rows))]
    metadata_columns = {value for value in (cell_column, options.donor_column, options.label_column, options.batch_column, options.group_column, options.partition_column, options.genes_per_cell_column) if value}
    value_columns = [name for name in fields if name not in metadata_columns]
    kind = options.artifact_kind or "embedding"
    labels = _column_values(rows, options.label_column)
    vocabulary = value_columns if kind == "probabilities" else None
    genes = value_columns if kind == "expression_matrix" else []
    genes_per_cell = None
    if options.genes_per_cell_column:
        genes_per_cell = [float(value) for value in _column_values(rows, options.genes_per_cell_column) or []]
    return Extracted(
        format="csv", shape=[len(rows), len(value_columns)], artifact_kind=kind,
        cell_ids=cell_ids, donor_ids=_column_values(rows, options.donor_column), labels=labels,
        label_vocabulary=vocabulary, batch_values=_column_values(rows, options.batch_column),
        group_values=_column_values(rows, options.group_column or (options.label_column if options.batch_column else None)),
        partition_values=_column_values(rows, options.partition_column), gene_ids=genes,
        gene_id_source="CSV value columns" if genes else None, genes_per_cell=genes_per_cell,
        read_paths=["CSV header", "selected CSV metadata columns", "CSV row count"],
        not_read=["unselected CSV values were not retained or exported"],
        available_columns={"columns": fields},
        notes=["CSV parsing necessarily scans rows. Only selected metadata and shape were retained."],
    )


def _npy_header(handle: Any) -> tuple[tuple[int, ...], str]:
    magic = handle.read(6)
    if magic != b"\x93NUMPY":
        raise ManifestBuildError("NPZ member is not an npy array")
    major = handle.read(1)[0]
    handle.read(1)
    header_length = int.from_bytes(handle.read(2 if major == 1 else 4), "little")
    header = ast.literal_eval(handle.read(header_length).decode("latin1").strip())
    return tuple(int(value) for value in header["shape"]), str(header["descr"])


def _extract_npz(path: Path, options: BuilderOptions) -> Extracted:
    try:
        import numpy as np
    except ImportError as error:
        raise ManifestBuildError("NPZ metadata inspection needs optional numpy from requirements-preflight.txt") from error
    aliases = {
        "cell_ids": ("cell_ids", "cells", "barcodes", "index"),
        "donor_ids": ("donor_ids", "donors"),
        "labels": ("labels", "label", "cell_type", "cell_types"),
        "label_vocabulary": ("label_vocabulary", "classes", "class_names"),
        "gene_ids": ("gene_ids", "genes", "var_names", "features"),
        "batch": ("batch", "batches", "batch_ids"),
        "group": ("group", "groups"),
        "partition": ("partition", "partitions", "split", "splits"),
        "genes_per_cell": ("genes_per_cell", "n_genes", "n_genes_by_counts"),
    }
    with zipfile.ZipFile(path) as archive:
        names = [name[:-4] for name in archive.namelist() if name.endswith(".npy")]
        shapes: dict[str, tuple[int, ...]] = {}
        for name in names:
            with archive.open(f"{name}.npy") as handle:
                shapes[name], _ = _npy_header(handle)
    def find(role: str) -> str | None:
        return next((name for name in aliases[role] if name in names), None)
    # Column options name NPZ keys for donor label batch partition. This is
    # explicit selection, matching the h5ad rule.
    selected_keys = {
        "donor_ids": options.donor_column, "labels": options.label_column,
        "batch": options.batch_column, "group": options.group_column,
        "partition": options.partition_column, "genes_per_cell": options.genes_per_cell_column,
        "cell_ids": options.cell_id_column,
    }
    read_paths = ["NPZ member names", "NPZ array headers and shapes"]
    values: dict[str, list[Any] | None] = {}
    with np.load(path, allow_pickle=False) as bundle:
        for role in aliases:
            key = selected_keys.get(role) or (find(role) if role in {"cell_ids", "label_vocabulary", "gene_ids"} else None)
            if key is None:
                values[role] = None
                continue
            if key not in names:
                raise ManifestBuildError(f"NPZ metadata key not found {key}")
            values[role] = _decode_hdf5_values(bundle[key])
            read_paths.append(f"NPZ metadata array {key}")
    matrix_key = next((name for name in ("embedding", "embeddings", "probabilities", "probs", "X", "matrix") if name in shapes), None)
    if matrix_key is None:
        matrix_key = next((name for name, shape in shapes.items() if len(shape) == 2), None)
    if matrix_key is None:
        raise ManifestBuildError("NPZ artifact has no two dimensional matrix shape in its headers")
    kind = options.artifact_kind or ("probabilities" if matrix_key in {"probabilities", "probs"} else "embedding")
    cell_ids = _selected(values["cell_ids"]) or [str(index) for index in range(shapes[matrix_key][0])]
    return Extracted(
        format="npz", shape=list(shapes[matrix_key]), artifact_kind=kind, cell_ids=cell_ids,
        donor_ids=_selected(values["donor_ids"]), labels=_selected(values["labels"]),
        label_vocabulary=_selected(values["label_vocabulary"]),
        batch_values=_selected(values["batch"]), group_values=_selected(values["group"]),
        partition_values=_selected(values["partition"]), gene_ids=_selected(values["gene_ids"]) or [],
        gene_id_source="NPZ gene metadata array" if values["gene_ids"] else None,
        genes_per_cell=[float(value) for value in values["genes_per_cell"]] if values["genes_per_cell"] else None,
        read_paths=read_paths, not_read=[f"NPZ matrix values {matrix_key}", "unselected NPZ arrays"],
        available_columns={"keys": names},
        notes=["Matrix shape came from the npy header. Matrix values were not loaded."],
    )


def _extract_parquet(path: Path, options: BuilderOptions) -> Extracted:
    try:
        import pyarrow.parquet as pq
    except ImportError as error:
        raise ManifestBuildError("Parquet metadata inspection needs optional pyarrow. Install it only where parquet artifacts are used.") from error
    parquet = pq.ParquetFile(path)
    fields = list(parquet.schema_arrow.names)
    selected = [name for name in (options.cell_id_column, options.donor_column, options.label_column, options.batch_column, options.group_column, options.partition_column, options.genes_per_cell_column) if name]
    missing = [name for name in selected if name not in fields]
    if missing:
        raise ManifestBuildError(f"parquet columns not found {missing}")
    table = parquet.read(columns=selected) if selected else None
    columns = {name: [_text(value) for value in table.column(name).to_pylist()] for name in selected} if table is not None else {}
    cell_column = options.cell_id_column or next((name for name in ("cell_id", "barcode", "index") if name in fields and name in selected), None)
    metadata = {value for value in selected if value}
    value_columns = [name for name in fields if name not in metadata]
    kind = options.artifact_kind or "embedding"
    rows = int(parquet.metadata.num_rows)
    return Extracted(
        format="parquet", shape=[rows, len(value_columns)], artifact_kind=kind,
        cell_ids=columns.get(cell_column, [str(index) for index in range(rows)]) if cell_column else [str(index) for index in range(rows)],
        donor_ids=columns.get(options.donor_column) if options.donor_column else None,
        labels=columns.get(options.label_column) if options.label_column else None,
        label_vocabulary=value_columns if kind == "probabilities" else None,
        batch_values=columns.get(options.batch_column) if options.batch_column else None,
        group_values=columns.get(options.group_column or options.label_column) if options.batch_column and (options.group_column or options.label_column) else None,
        partition_values=columns.get(options.partition_column) if options.partition_column else None,
        gene_ids=value_columns if kind == "expression_matrix" else [],
        gene_id_source="parquet value columns" if kind == "expression_matrix" else None,
        genes_per_cell=[float(value) for value in columns[options.genes_per_cell_column]] if options.genes_per_cell_column else None,
        read_paths=["parquet schema", "parquet row count metadata", "selected parquet metadata columns"],
        not_read=["unselected parquet value columns"], available_columns={"columns": fields},
    )


def _extract(path: Path, options: BuilderOptions) -> Extracted:
    suffix = path.suffix.casefold()
    if suffix in {".h5ad", ".h5"}:
        return _extract_h5ad(path, options)
    if suffix == ".csv":
        return _extract_csv(path, options)
    if suffix == ".npz":
        return _extract_npz(path, options)
    if suffix in {".parquet", ".pq"}:
        return _extract_parquet(path, options)
    raise ManifestBuildError(f"unsupported artifact format {suffix or 'none'}. Supported formats are h5ad csv npz parquet.")


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_manifest(path: str | Path, options: BuilderOptions | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Return a manifest and a build record. No network access is used."""
    options = options or BuilderOptions()
    if options.identity_mode not in {"hashed", "raw", "omit"}:
        raise ManifestBuildError("identity mode must be hashed raw or omit")
    source = Path(path)
    if not source.is_file():
        raise ManifestBuildError(f"artifact not found {source}")
    data = _extract(source, options)
    key = options.hash_key
    manifest: dict[str, Any] = {
        "schema_version": "1.0",
        "artifact_id": options.artifact_id or source.stem,
        "dataset": {},
        "cells": {},
        "genes": {},
        "labels": {},
        "preprocessing": {},
        "model": {},
        "pretraining_overlap": {"status": options.pretraining_status or "unknown"},
        "artifact": {"kind": data.artifact_kind, "shape": data.shape},
        "provenance": {"source_refs": [f"local file {source.name} metadata only"]},
        "evidence_refs": [options.evidence_ref],
        "gate_evidence": {},
    }
    for field_name, value in (
        ("id", options.dataset_id), ("version", options.dataset_version),
        ("organism", options.organism), ("provenance", options.dataset_provenance),
    ):
        if value:
            manifest["dataset"][field_name] = value
    if options.identity_mode != "omit":
        transform = (lambda domain, values: _hash_list(key, domain, values)) if options.identity_mode == "hashed" else (lambda domain, values: list(values))
        manifest["cells"]["ids"] = transform("cell", data.cell_ids)
        if data.donor_ids is not None:
            manifest["cells"]["donor_ids"] = transform("donor", data.donor_ids)
        if data.partition_values is not None and data.donor_ids is not None:
            partitions: dict[str, dict[str, list[str]]] = {}
            for name in sorted(set(data.partition_values)):
                indexes = [index for index, value in enumerate(data.partition_values) if value == name]
                partitions[name] = {
                    "cell_ids": transform("cell", [data.cell_ids[index] for index in indexes]),
                    "donor_ids": sorted(set(transform("donor", [data.donor_ids[index] for index in indexes]))),
                }
            manifest["cells"]["partitions"] = partitions
    namespace, namespace_counts = detect_gene_namespace(data.gene_ids)
    gene_record: dict[str, Any] = {"namespace_counts": namespace_counts, "gene_count": len(data.gene_ids), "gene_list_sha256": _digest(data.gene_ids), "source": data.gene_id_source}
    if data.gene_ids:
        manifest["genes"]["namespace"] = namespace
        manifest["genes"]["ids"] = _hash_list(key, "gene", data.gene_ids) if options.redact_genes_and_labels else list(data.gene_ids)
        if options.gene_vocabulary_version:
            manifest["genes"]["vocabulary_version"] = options.gene_vocabulary_version
    if options.gene_mapping:
        mapping = _load_gene_mapping(options.gene_mapping)
        mapped = [gene for gene in data.gene_ids if len(mapping.get(gene, set())) == 1]
        ambiguous = [gene for gene in data.gene_ids if len(mapping.get(gene, set())) > 1]
        unmapped = [gene for gene in data.gene_ids if gene not in mapping]
        manifest["genes"]["unresolved_mappings"] = (
            _hash_list(key, "gene", unmapped + ambiguous) if options.redact_genes_and_labels else unmapped + ambiguous
        )
        gene_record["mapping"] = {
            "source": options.gene_mapping.name, "mapped": len(mapped),
            "unmapped": len(unmapped), "ambiguous": len(ambiguous),
            "ensembl_target_mismatches": sum(
                1 for gene in mapped if ENSEMBL_RE.match(gene) and next(iter(mapping[gene])) != gene
            ),
        }
    vocabulary = data.label_vocabulary
    if vocabulary is None and data.labels is not None:
        vocabulary = sorted(set(data.labels))
    if vocabulary:
        manifest["labels"]["vocabulary"] = _hash_list(key, "label", vocabulary) if options.redact_genes_and_labels else list(vocabulary)
    if options.label_mapping_version:
        manifest["labels"]["mapping_version"] = options.label_mapping_version
    if options.label_definitions:
        definitions = json.loads(options.label_definitions.read_text())
        if not isinstance(definitions, dict) or not all(isinstance(k, str) and isinstance(v, str) for k, v in definitions.items()):
            raise ManifestBuildError("label definitions must be a JSON object of strings")
        if options.redact_genes_and_labels:
            definitions = {_hash_value(key, "label", name): _hash_value(key, "label_definition", value) for name, value in definitions.items()}
        manifest["labels"]["definitions"] = definitions
    if options.input_scale:
        manifest["preprocessing"]["input_scale"] = options.input_scale
    if options.preprocessing_steps:
        manifest["preprocessing"]["steps"] = list(options.preprocessing_steps)
    model_values = {
        "id": options.model_id, "version": options.model_version,
        "architecture": options.model_architecture,
        "checkpoint_sha256": options.checkpoint_sha256 or (_file_sha256(options.checkpoint_file) if options.checkpoint_file else None),
        "training_vocabulary": options.training_vocabulary,
        "input_dimension": options.model_input_dimension,
    }
    manifest["model"] = {name: value for name, value in model_values.items() if value is not None}
    if options.sequence_limit is not None and data.genes_per_cell is not None:
        manifest["truncation"] = {
            "sequence_limit": options.sequence_limit,
            "rule": "detected genes per cell above sequence limit from selected metadata column",
            "truncated_cells": sum(value > options.sequence_limit for value in data.genes_per_cell),
            "total_cells": len(data.genes_per_cell),
        }
    if data.batch_values is not None and data.group_values is not None:
        counts: dict[str, Counter[str]] = defaultdict(Counter)
        for batch, group in zip(data.batch_values, data.group_values):
            batch_key = _hash_value(key, "batch", batch) if options.identity_mode == "hashed" else batch
            group_key = _hash_value(key, "label", group) if options.redact_genes_and_labels else group
            counts[batch_key][group_key] += 1
        manifest["batch"] = {
            "batch_by_group": {name: dict(sorted(groups.items())) for name, groups in sorted(counts.items())},
            "batch_field": options.batch_column,
            "group_field": options.group_column or options.label_column,
        }
    if options.pretraining_evidence:
        manifest["pretraining_overlap"]["evidence_refs"] = [{
            "ref": str(options.pretraining_evidence),
            "sha256": _file_sha256(options.pretraining_evidence),
        }]
    # Evidence is claimed only for facts this builder actually derived.
    evidence = [options.evidence_ref]
    manifest["gate_evidence"]["artifact_compatibility"] = evidence
    if manifest["cells"].get("ids") and manifest["cells"].get("donor_ids"):
        manifest["gate_evidence"]["cell_identity"] = evidence
    if data.gene_ids and options.gene_mapping:
        manifest["gate_evidence"]["gene_vocabulary"] = evidence
    if manifest["cells"].get("partitions"):
        manifest["gate_evidence"]["donor_leakage"] = evidence
    if manifest.get("batch"):
        manifest["gate_evidence"]["batch_confounders"] = evidence
    if manifest.get("truncation"):
        manifest["gate_evidence"]["truncation"] = evidence
    errors = validate_manifest(manifest)
    if errors:
        raise ManifestBuildError("generated manifest is invalid. " + "; ".join(errors))
    unknown = []
    for path_name, present in (
        ("dataset.id", bool(options.dataset_id)), ("dataset.version", bool(options.dataset_version)),
        ("dataset.organism", bool(options.organism)), ("dataset.provenance", bool(options.dataset_provenance)),
        ("cells.donor_ids", data.donor_ids is not None), ("cells.partitions", bool(manifest["cells"].get("partitions"))),
        ("genes.vocabulary_version", bool(options.gene_vocabulary_version)),
        ("genes.unresolved_mappings", bool(options.gene_mapping)),
        ("labels.definitions", bool(options.label_definitions)),
        ("labels.mapping_version", bool(options.label_mapping_version)),
        ("preprocessing.input_scale", bool(options.input_scale)),
        ("preprocessing.steps", bool(options.preprocessing_steps)),
        ("model contract", bool(manifest["model"])),
        ("truncation", bool(manifest.get("truncation"))),
        ("pretraining_overlap evidence", bool(options.pretraining_evidence)),
        ("batch structure", bool(manifest.get("batch"))),
        ("stability", False),
    ):
        if not present:
            unknown.append(path_name)
    record = {
        "builder": "cellboundary.manifest_builder",
        "builder_version": BUILDER_VERSION,
        "source_file": source.name,
        "format": data.format,
        "local_only": True,
        "network_used": False,
        "telemetry_used": False,
        "raw_counts_read": False,
        "identity_mode": options.identity_mode,
        "raw_cell_ids_exported": options.identity_mode == "raw",
        "raw_donor_ids_exported": options.identity_mode == "raw" and data.donor_ids is not None,
        "hash_key_exported": False,
        "shape": data.shape,
        "artifact_kind": data.artifact_kind,
        "cell_count": len(data.cell_ids),
        "cell_order_sha256": _digest(manifest["cells"].get("ids", [])),
        "donor_count": len(set(data.donor_ids)) if data.donor_ids is not None else None,
        "donor_partition_sha256": _digest(manifest["cells"].get("donor_ids", [])) if data.donor_ids is not None else None,
        "label_vocabulary_sha256": _digest(vocabulary or []),
        "label_count": len(vocabulary or []),
        "genes": gene_record,
        "read": data.read_paths,
        "not_read": data.not_read,
        "available_columns": data.available_columns,
        "metadata_keys": data.metadata_keys,
        "unknown_fields": unknown,
        "notes": data.notes + ["Unknown fields were omitted from the manifest and remain UNKNOWN in preflight."],
    }
    return manifest, record


def redact_report(report: Mapping[str, Any]) -> dict[str, Any]:
    """Return a shareable report with detail strings replaced by hashes."""
    redacted = copy.deepcopy(dict(report))
    def scrub(value: Any) -> Any:
        if isinstance(value, Mapping):
            return {
                hashlib.sha256(str(name).encode()).hexdigest()[:16]: scrub(item)
                for name, item in value.items()
            }
        if isinstance(value, list):
            return [scrub(item) for item in value]
        if isinstance(value, str):
            return "redacted_" + hashlib.sha256(value.encode()).hexdigest()[:16]
        return value
    for gate in redacted.get("gates", []):
        if isinstance(gate, dict) and "details" in gate:
            gate["details"] = scrub(gate["details"])
    redacted.setdefault("warnings", []).append("Redacted report. Gate detail strings were replaced with hashes.")
    return redacted


def gate_summary_lines(report: Mapping[str, Any]) -> list[str]:
    lines = [
        "Transfer Preflight checks more than gene overlap.",
        "It checks identity, vocabulary, scale, checkpoint, truncation, labels, rejection, donor leakage, pretraining overlap, batch confounding, stability, and artifact shape.",
    ]
    for gate in report.get("gates", []):
        actions = gate.get("corrective_actions") or []
        suffix = f" Action {actions[0]}" if actions else ""
        lines.append(f"{gate['gate']} {gate['result']}.{suffix}")
    lines.append(f"Overall {report.get('overall_disposition')}. Exit codes are PASS 0 FAIL 10 UNKNOWN 11.")
    return lines


def add_builder_arguments(parser: Any) -> None:
    """Add shared metadata selection and optional provenance arguments."""
    parser.add_argument("--donor-column", help="obs or table column or NPZ key naming donors. Read only when named.")
    parser.add_argument("--label-column", help="obs or table column or NPZ key naming labels. Read only when named.")
    parser.add_argument("--batch-column", help="obs or table column or NPZ key naming batches. Read only when named.")
    parser.add_argument("--group-column", help="Group column for batch crossing. Defaults to the label column.")
    parser.add_argument("--partition-column", help="Train test partition column. Read only when named.")
    parser.add_argument("--cell-id-column", help="Cell identifier column or NPZ key.")
    parser.add_argument("--gene-id-column", help="var column naming gene identifiers. Known identifier columns are detected when omitted.")
    parser.add_argument("--genes-per-cell-column", help="Numeric metadata column with detected genes per cell. Counts are not read.")
    parser.add_argument("--sequence-limit", type=int, help="Model sequence limit used with genes per cell metadata.")
    parser.add_argument("--embedding-key", help="h5ad obsm key. Shape only is read. Values are never read.")
    parser.add_argument("--artifact-kind", choices=("embedding", "probabilities", "expression_matrix"))
    parser.add_argument("--identity-mode", choices=("hashed", "raw", "omit"), default="hashed")
    parser.add_argument("--redact-genes-and-labels", action="store_true", help="Hash gene and label strings in manifests.")
    parser.add_argument("--gene-mapping", type=Path, help="Optional local CSV with source and target gene identifier columns.")
    parser.add_argument("--organism")
    parser.add_argument("--input-scale", help="Documented input scale. It is never inferred from counts.")
    parser.add_argument("--preprocessing-step", action="append", default=[])
    parser.add_argument("--model-id")
    parser.add_argument("--model-version")
    parser.add_argument("--model-architecture")
    parser.add_argument("--checkpoint-file", type=Path, help="Local checkpoint file to hash. Weights are not loaded.")
    parser.add_argument("--training-vocabulary")
    parser.add_argument("--model-input-dimension", type=int)
    parser.add_argument("--gene-vocabulary-version")
    parser.add_argument("--label-mapping-version")
    parser.add_argument("--label-definitions", type=Path, help="Optional local JSON object mapping labels to definitions.")
    parser.add_argument("--pretraining-status", choices=("confirmed_overlap", "evidence_no_overlap", "potential_overlap", "unknown"))
    parser.add_argument("--pretraining-evidence", type=Path, help="Local evidence file to hash and reference.")


def options_from_args(args: Any, **overrides: Any) -> BuilderOptions:
    values = dict(
        donor_column=args.donor_column, label_column=args.label_column,
        batch_column=args.batch_column, group_column=args.group_column,
        partition_column=args.partition_column, cell_id_column=args.cell_id_column,
        gene_id_column=args.gene_id_column, genes_per_cell_column=args.genes_per_cell_column,
        sequence_limit=args.sequence_limit, embedding_key=args.embedding_key,
        artifact_kind=args.artifact_kind, identity_mode=args.identity_mode,
        redact_genes_and_labels=args.redact_genes_and_labels,
        gene_mapping=args.gene_mapping, organism=args.organism,
        input_scale=args.input_scale, preprocessing_steps=tuple(args.preprocessing_step),
        model_id=args.model_id, model_version=args.model_version,
        model_architecture=args.model_architecture, checkpoint_file=args.checkpoint_file,
        training_vocabulary=args.training_vocabulary,
        model_input_dimension=args.model_input_dimension,
        gene_vocabulary_version=args.gene_vocabulary_version,
        label_mapping_version=args.label_mapping_version,
        label_definitions=args.label_definitions,
        pretraining_status=args.pretraining_status,
        pretraining_evidence=args.pretraining_evidence,
    )
    values.update(overrides)
    return BuilderOptions(**values)
