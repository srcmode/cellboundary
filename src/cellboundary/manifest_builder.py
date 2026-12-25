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
import numbers
import re
import secrets
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .checkpoint_verification import inspect_vocabulary
from .evidence_integrity import assess_evidence, make_provenance_record, utc_now_iso
from .transfer_preflight import validate_manifest

BUILDER_VERSION = "1.1"
FORBIDDEN_HDF5_ROOTS = {"X", "raw", "layers", "obsp"}
KNOWN_GENE_ID_COLUMNS = ("gene_ids", "ensembl_id", "ensembl_ids", "feature_id", "feature_ids")
ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?$")
SYMBOL_RE = re.compile(r"^[A-Za-z][A-Za-z0-9._-]*$")

# Parser caps. These are deliberately generous for real cohorts and
# still bound the memory a hostile or corrupted artifact can force
# this metadata only tool to allocate. Errors name the cap that was hit.
MAX_CSV_ROWS = 5_000_000
MAX_CSV_COLUMNS = 100_000
MAX_GENE_MAPPING_ROWS = 2_000_000
MAX_LABEL_DEFINITIONS_BYTES = 10 * 1024 * 1024
MAX_LABEL_DEFINITIONS = 100_000
MAX_NPZ_MEMBERS = 10_000
MAX_NPY_HEADER_BYTES = 1024 * 1024
MAX_METADATA_ELEMENTS = 20_000_000
MAX_METADATA_BYTES = 512 * 1024 * 1024
MAX_PARQUET_ROWS = 5_000_000
MAX_PARQUET_COLUMNS = 100_000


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
    redact_source_identity: bool = False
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
    evidence_source_identity: str | None = None
    evidence_created_at: str | None = None
    evidence_records: tuple[Mapping[str, Any], ...] = ()
    # Single bundle only. Reusing one key across exports makes tokens
    # linkable across those exports. The key is excluded from pickling
    # so a cached or shared options object cannot leak it. Unpickling
    # generates a fresh key, so pseudonyms from an unpickled options
    # object will not match pseudonyms made before pickling. Create
    # options inside the process that builds the bundle instead.
    hash_key: bytes = field(default_factory=lambda: secrets.token_bytes(32), repr=False)

    def __getstate__(self) -> dict[str, Any]:
        state = dict(self.__dict__)
        state.pop("hash_key", None)
        return state

    def __setstate__(self, state: dict[str, Any]) -> None:
        self.__dict__.update(state)
        self.hash_key = secrets.token_bytes(32)


@dataclass
class Extracted:
    format: str
    shape: list[int]
    artifact_kind: str
    # Cell and donor identifiers keep their original type so an
    # integer donor and a string donor with the same digits do not
    # collapse into one pseudonym. Other metadata is text by contract.
    cell_ids: list[Any] = field(default_factory=list)
    donor_ids: list[Any] | None = None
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
        try:
            return value.decode("utf-8")
        except UnicodeDecodeError as error:
            raise ManifestBuildError(
                "identifier metadata is not valid UTF-8") from error
    return str(value)


def _encode_value(value: Any) -> bytes:
    """Type tagged length prefixed encoding for identifier hashing.

    Integer 1, string "1", float 1.0 and boolean True are different
    identifiers and must not share a pseudonym. Bytes are decoded as
    strict UTF-8 and then encoded as text, because HDF5 byte strings
    and CSV text are the same identifier in different containers.
    Invalid UTF-8 fails the build instead of collapsing distinct
    identifiers onto a replacement character.
    """
    if value is None:
        tag, payload = b"none", b""
    elif isinstance(value, bool):
        tag, payload = b"bool", b"1" if value else b"0"
    elif isinstance(value, numbers.Integral):
        tag, payload = b"int", str(int(value)).encode("ascii")
    elif isinstance(value, numbers.Real):
        tag, payload = b"float", float(value).hex().encode("ascii")
    elif isinstance(value, bytes):
        tag, payload = b"str", _text(value).encode("utf-8")
    elif isinstance(value, str):
        try:
            payload = value.encode("utf-8")
        except UnicodeEncodeError as error:
            raise ManifestBuildError(
                "identifier metadata is not valid UTF-8") from error
        tag = b"str"
    elif isinstance(value, Path):
        tag, payload = b"str", str(value).encode("utf-8")
    elif isinstance(value, (list, tuple)):
        tag = b"list"
        payload = b"".join(
            len(part).to_bytes(8, "big") + part
            for part in (_encode_value(item) for item in value))
    elif isinstance(value, Mapping):
        tag = b"dict"
        payload = b"".join(
            len(key_part).to_bytes(8, "big") + key_part
            + len(value_part).to_bytes(8, "big") + value_part
            for key, item in sorted(value.items(), key=lambda pair: _encode_value(pair[0]))
            for key_part, value_part in [(_encode_value(key), _encode_value(item))]
        )
    else:
        # NumPy scalars and similar wrappers. Convert through item()
        # when available so the underlying type is what gets tagged.
        item = getattr(value, "item", None)
        if callable(item):
            return _encode_value(item())
        tag, payload = b"str", _text(value).encode("utf-8")
    return tag + b":" + len(payload).to_bytes(8, "big") + b":" + payload


def _hash_value(key: bytes, domain: str, value: Any) -> str:
    domain_bytes = domain.encode("utf-8")
    message = (
        len(domain_bytes).to_bytes(8, "big") + domain_bytes
        + _encode_value(value))
    return hmac.new(key, message, hashlib.sha256).hexdigest()


def _hash_list(key: bytes, domain: str, values: Sequence[Any]) -> list[str]:
    return [_hash_value(key, domain, value) for value in values]


def _redacted_token(value: Any, key: bytes | None = None) -> str:
    """Pseudonym token for a redacted export.

    Keyed HMAC with a run key that is never written out, so a reader
    cannot dictionary attack low entropy names such as column names,
    file names or gene symbols by hashing guesses. This is
    pseudonymization, not anonymization. Equal values share a token
    within one bundle, and counts, shapes and timing can still
    identify a cohort. Without a key an ephemeral one is made, so
    tokens are never a bare deterministic hash of the raw value.
    """
    token_key = key if key is not None else secrets.token_bytes(32)
    return "redacted_" + _hash_value(token_key, "redacted-token", value)[:16]


def _digest(values: Sequence[Any]) -> str:
    digest = hashlib.sha256()
    for value in values:
        encoded = _encode_value(value)
        digest.update(len(encoded).to_bytes(8, "big"))
        digest.update(encoded)
    return digest.hexdigest()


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
    try:
        handle = path.open(newline="", encoding="utf-8")
    except OSError as error:
        raise ManifestBuildError("gene mapping file could not be read") from error
    with handle:
        reader = csv.DictReader(handle)
        try:
            fieldnames = reader.fieldnames
            if not fieldnames or len(fieldnames) < 2:
                raise ManifestBuildError("gene mapping CSV needs source and target columns")
            if len(fieldnames) > MAX_CSV_COLUMNS:
                raise ManifestBuildError(
                    f"gene mapping CSV exceeds the {MAX_CSV_COLUMNS} column cap")
            fields = {name.casefold(): name for name in fieldnames}
            source = next((fields[name] for name in ("source_id", "source", "from_id", "alias", "symbol") if name in fields), fieldnames[0])
            target = next((fields[name] for name in ("target_id", "target", "to_id", "ensembl_id", "ensembl") if name in fields), fieldnames[1])
            for index, row in enumerate(reader):
                if index >= MAX_GENE_MAPPING_ROWS:
                    raise ManifestBuildError(
                        f"gene mapping CSV exceeds the {MAX_GENE_MAPPING_ROWS} row cap")
                left, right = (row.get(source) or "").strip(), (row.get(target) or "").strip()
                if left and right:
                    mapping[left].add(right)
        except ManifestBuildError:
            raise
        except (csv.Error, UnicodeDecodeError) as error:
            raise ManifestBuildError("gene mapping CSV could not be parsed") from error
    return dict(mapping)


def _decode_hdf5_values(values: Any) -> list[Any]:
    if hasattr(values, "tolist"):
        values = values.tolist()
    if isinstance(values, (str, bytes)):
        return [_text(values)]
    decoded = []
    for value in values:
        if isinstance(value, bytes):
            decoded.append(_text(value))
        elif hasattr(value, "item") and not isinstance(
                value, (str, int, float, bool)):
            decoded.append(value.item())
        else:
            decoded.append(value)
    return decoded


def _selected(values: list[Any] | None) -> list[str] | None:
    return None if values is None else [_text(value) for value in values]


def _selected_typed(values: list[Any] | None) -> list[Any] | None:
    """Identifiers with type preserved and byte strings decoded."""
    if values is None:
        return None
    return [_text(value) if isinstance(value, bytes) else value for value in values]


class _H5Metadata:
    """Small allowlist reader. There is no generic dataset value accessor.

    Path names alone are not the boundary. HDF5 soft and external
    links are followed transparently by h5py, so every component of
    every path is checked with getlink before the object is opened
    and soft or external links are refused wherever they appear.
    Caller and file supplied names must be single path components.
    A name containing a slash, or equal to "." or "..", is refused
    instead of being interpolated into a path that could reach X.
    """

    _VALUE_ROOTS = {"obs", "var", "uns"}
    _KEY_ROOTS = {"obs", "var", "uns", "obsm"}

    def __init__(self, root: Any):
        self.root = root
        self.read_paths: list[str] = []

    @staticmethod
    def _validate_component(name: Any) -> str:
        if (
            not isinstance(name, str)
            or not name
            or "/" in name
            or "\x00" in name
            or name in {".", ".."}
        ):
            raise ManifestBuildError(
                "refusing unsafe HDF5 metadata name. Names must be a "
                "single path component and must not be . or ..")
        return name

    def _validate_path(self, path: str, allowed_roots: set[str]) -> list[str]:
        if not isinstance(path, str) or not path or path.startswith("/"):
            raise ManifestBuildError("refusing unsafe HDF5 metadata path")
        parts = path.split("/")
        for part in parts:
            self._validate_component(part)
        if parts[0] in FORBIDDEN_HDF5_ROOTS or parts[0] not in allowed_roots:
            raise ManifestBuildError(
                "refusing to read HDF5 values outside the metadata allowlist")
        return parts

    def _walk(self, parts: list[str]) -> Any | None:
        """Return the object at parts, refusing soft/external links.

        Returns None when a component does not exist. Link type is
        checked before the object is opened, so a soft link from an
        allowed name to X, or an external link to another file, is
        never followed.
        """
        current = self.root
        for part in parts:
            getlink = getattr(current, "getlink", None)
            get = getattr(current, "get", None)
            if not callable(getlink) and not callable(get):
                raise ManifestBuildError(
                    "HDF5 link types cannot be verified for this file")
            try:
                # h5py groups expose link objects through
                # get(name, getlink=True), not a getlink method.
                link = getlink(part) if callable(getlink) else get(part, getlink=True)
            except Exception as error:
                raise ManifestBuildError(
                    "HDF5 metadata link could not be inspected") from error
            if link is None:
                return None
            link_kind = type(link).__name__
            if link_kind in {"SoftLink", "ExternalLink"} or (
                link_kind != "HardLink"
                and (hasattr(link, "filename") or hasattr(link, "path"))
            ):
                raise ManifestBuildError(
                    "refusing HDF5 soft or external link in metadata. "
                    "Links can point at count data or another file.")
            try:
                current = current[part]
            except Exception as error:
                raise ManifestBuildError(
                    "HDF5 metadata path could not be opened") from error
        return current

    def _object(self, path: str, allowed_roots: set[str]) -> Any | None:
        return self._walk(self._validate_path(path, allowed_roots))

    @staticmethod
    def _check_size(obj: Any) -> None:
        shape = getattr(obj, "shape", None)
        if shape is None:
            return
        elements = 1
        for dimension in shape:
            elements *= int(dimension)
            if elements > MAX_METADATA_ELEMENTS:
                raise ManifestBuildError(
                    f"HDF5 metadata dataset exceeds the {MAX_METADATA_ELEMENTS} element cap")
        itemsize = int(getattr(getattr(obj, "dtype", None), "itemsize", 0) or 0)
        if itemsize and elements * itemsize > MAX_METADATA_BYTES:
            raise ManifestBuildError(
                f"HDF5 metadata dataset exceeds the {MAX_METADATA_BYTES} byte cap")

    def keys(self, path: str) -> list[str]:
        obj = self._object(path, self._KEY_ROOTS)
        if obj is None:
            return []
        self.read_paths.append(f"{path} keys")
        return list(obj.keys()) if hasattr(obj, "keys") else []

    def values(self, path: str) -> list[Any]:
        parts = self._validate_path(path, self._VALUE_ROOTS)
        if len(parts) < 2:
            raise ManifestBuildError(
                "refusing to read HDF5 values outside the metadata allowlist")
        obj = self._walk(parts)
        if obj is None:
            raise ManifestBuildError("metadata path not found")
        self._check_size(obj)
        self.read_paths.append(path)
        return _decode_hdf5_values(obj[()])

    def shape_only(self, path: str) -> tuple[int, ...]:
        parts = self._validate_path(path, {"obsm"})
        if len(parts) != 2:
            raise ManifestBuildError(
                "shape only access is limited to a selected obsm entry")
        obj = self._walk(parts)
        if obj is None:
            raise ManifestBuildError("embedding entry not found")
        self.read_paths.append(f"{path} shape only")
        return tuple(int(value) for value in obj.shape)

    def dataframe(self, name: str) -> tuple[list[str], dict[str, Any]]:
        """Return column names and a lazy description without reading values."""
        self._validate_component(name)
        if name not in {"obs", "var"}:
            raise ManifestBuildError(
                "refusing to read HDF5 values outside the metadata allowlist")
        obj = self._walk([name])
        if obj is None:
            return [], {}
        self.read_paths.append(f"{name} structure")
        if hasattr(obj, "keys"):
            index_name = self._validate_component(
                _text(obj.attrs.get("_index", "_index")))
            columns = [key for key in obj.keys() if key not in {"__categories", index_name, "_index"}]
            return columns, {"kind": "group", "index_name": index_name}
        self._check_size(obj)
        dtype_names = list(obj.dtype.names or ())
        index_name = "_index" if "_index" in dtype_names else "index" if "index" in dtype_names else dtype_names[0] if dtype_names else "_index"
        return [key for key in dtype_names if key != index_name], {"kind": "structured", "index_name": index_name}

    def dataframe_index(self, name: str, info: Mapping[str, Any]) -> list[Any]:
        index_name = self._validate_component(str(info.get("index_name", "_index")))
        if info.get("kind") == "structured":
            obj = self._walk([name])
            if obj is None:
                raise ManifestBuildError(f"{name} index metadata not found")
            self._check_size(obj)
            self.read_paths.append(f"{name}/{index_name}")
            return _decode_hdf5_values(obj.fields(index_name)[()])
        for candidate_name in (index_name, "_index", "index"):
            self._validate_component(candidate_name)
            if self._object(f"{name}/{candidate_name}", self._VALUE_ROOTS) is not None:
                return self.values(f"{name}/{candidate_name}")
        raise ManifestBuildError(f"{name} index metadata not found")

    def dataframe_column(self, name: str, info: Mapping[str, Any], column: str) -> list[Any]:
        self._validate_component(column)
        if info.get("kind") == "structured":
            obj = self._walk([name])
            if obj is None or column not in (obj.dtype.names or ()):
                raise ManifestBuildError(f"{name} column not found")
            self._check_size(obj)
            self.read_paths.append(f"{name}/{column}")
            return _decode_hdf5_values(obj.fields(column)[()])
        path = f"{name}/{column}"
        obj = self._object(path, self._VALUE_ROOTS)
        if obj is None:
            raise ManifestBuildError(f"{name} column not found")
        if hasattr(obj, "keys"):
            keys = list(obj.keys())
            if "codes" in keys and "categories" in keys:
                codes = self.values(f"{path}/codes")
                categories = self.values(f"{path}/categories")
                return [categories[int(code)] if int(code) >= 0 else "" for code in codes]
            raise ManifestBuildError("unsupported categorical metadata")
        values = self.values(path)
        categories_path = f"{name}/__categories/{column}"
        if (
            self._object(categories_path, self._VALUE_ROOTS) is not None
            and values
            and all(isinstance(value, (int, float)) and not isinstance(value, bool) for value in values)
        ):
            categories = self.values(categories_path)
            return [categories[int(value)] if int(value) >= 0 else "" for value in values]
        return values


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
            gene_ids, gene_source = [_text(value) for value in var_index], "var index"

        def obs_column(name: str | None) -> list[str] | None:
            return None if name is None else _selected(reader.dataframe_column("obs", obs_info, name))

        donor = (
            None if options.donor_column is None
            else _selected_typed(reader.dataframe_column("obs", obs_info, options.donor_column)))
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


def _extract_csv(path: Path, options: BuilderOptions) -> Extracted:
    group_column = options.group_column or (
        options.label_column if options.batch_column else None)
    selected_names = {
        "cell": options.cell_id_column,
        "donor": options.donor_column,
        "label": options.label_column,
        "batch": options.batch_column,
        "group": group_column,
        "partition": options.partition_column,
        "genes_per_cell": options.genes_per_cell_column,
    }
    columns: dict[str, list[str]] = {role: [] for role in selected_names}
    row_count = 0
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = list(reader.fieldnames or [])
            if not fields:
                raise ManifestBuildError("CSV artifact has no header")
            if len(fields) > MAX_CSV_COLUMNS:
                raise ManifestBuildError(
                    f"CSV artifact exceeds the {MAX_CSV_COLUMNS} column cap")
            if len(set(fields)) != len(fields):
                raise ManifestBuildError("CSV artifact has duplicate column names")
            cell_column = options.cell_id_column or next(
                (name for name in ("cell_id", "barcode", "index", "") if name in fields),
                None)
            selected_names["cell"] = cell_column
            for name in selected_names.values():
                if name is not None and name not in fields:
                    raise ManifestBuildError("selected CSV column not found")
            # Stream rows and retain only selected metadata columns.
            # Unselected values are scanned by the parser but never
            # retained, and the row cap bounds retained metadata.
            for row in reader:
                row_count += 1
                if row_count > MAX_CSV_ROWS:
                    raise ManifestBuildError(
                        f"CSV artifact exceeds the {MAX_CSV_ROWS} row cap")
                if None in row:
                    raise ManifestBuildError(
                        "CSV artifact has a row wider than its header")
                for role, name in selected_names.items():
                    if name is not None:
                        columns[role].append(row.get(name) or "")
    except ManifestBuildError:
        raise
    except (csv.Error, UnicodeDecodeError) as error:
        raise ManifestBuildError("CSV artifact could not be parsed") from error
    metadata_columns = {name for name in selected_names.values() if name}
    value_columns = [name for name in fields if name not in metadata_columns]
    kind = options.artifact_kind or "embedding"
    vocabulary = value_columns if kind == "probabilities" else None
    genes = value_columns if kind == "expression_matrix" else []
    genes_per_cell = None
    if options.genes_per_cell_column:
        try:
            genes_per_cell = [float(value) for value in columns["genes_per_cell"]]
        except ValueError as error:
            raise ManifestBuildError(
                "genes per cell column must be numeric metadata") from error

    def chosen(role: str) -> list[str] | None:
        return columns[role] if selected_names[role] is not None else None

    return Extracted(
        format="csv", shape=[row_count, len(value_columns)], artifact_kind=kind,
        cell_ids=chosen("cell") or [str(index) for index in range(row_count)],
        donor_ids=chosen("donor"), labels=chosen("label"),
        label_vocabulary=vocabulary, batch_values=chosen("batch"),
        group_values=chosen("group"),
        partition_values=chosen("partition"), gene_ids=genes,
        gene_id_source="CSV value columns" if genes else None,
        genes_per_cell=genes_per_cell,
        read_paths=["CSV header", "selected CSV metadata columns", "CSV row count"],
        not_read=["unselected CSV values were not retained or exported"],
        available_columns={"columns": fields},
        notes=["CSV parsing necessarily scans rows. Only selected metadata and shape were retained."],
    )


def _read_exact(handle: Any, count: int) -> bytes:
    data = handle.read(count)
    if len(data) != count:
        raise ManifestBuildError("NPZ member npy header is truncated")
    return data


def _npy_header(handle: Any, member_size: int) -> tuple[tuple[int, ...], str]:
    """Parse and size check one npy header inside an NPZ member.

    The claimed shape is gate evidence, so it is only trusted when
    the member is at least as large as header plus shape times dtype
    size. A fabricated header in a tiny member is refused.
    """
    magic = _read_exact(handle, 6)
    if magic != b"\x93NUMPY":
        raise ManifestBuildError("NPZ member is not an npy array")
    major = _read_exact(handle, 1)[0]
    _read_exact(handle, 1)
    if major not in (1, 2, 3):
        raise ManifestBuildError("NPZ member npy version is not supported")
    length_bytes = 2 if major == 1 else 4
    header_length = int.from_bytes(_read_exact(handle, length_bytes), "little")
    if header_length > MAX_NPY_HEADER_BYTES:
        raise ManifestBuildError(
            f"NPZ member npy header exceeds the {MAX_NPY_HEADER_BYTES} byte cap")
    header_start = 6 + 2 + length_bytes
    if member_size < header_start + header_length:
        raise ManifestBuildError(
            "NPZ member is smaller than its claimed npy header")
    try:
        header = ast.literal_eval(
            _read_exact(handle, header_length).decode("latin1").strip())
    except (SyntaxError, ValueError, MemoryError, RecursionError) as error:
        raise ManifestBuildError("NPZ member npy header could not be parsed") from error
    if not isinstance(header, dict) or not {"descr", "fortran_order", "shape"} <= set(header):
        raise ManifestBuildError("NPZ member npy header is malformed")
    shape = header["shape"]
    if (
        not isinstance(shape, tuple)
        or len(shape) > 8
        or any(not isinstance(value, int) or isinstance(value, bool) or value < 0
               for value in shape)
    ):
        raise ManifestBuildError("NPZ member npy shape is malformed")
    try:
        import numpy as np

        dtype = np.dtype(header["descr"])
    except Exception as error:
        raise ManifestBuildError("NPZ member npy dtype is malformed") from error
    elements = 1
    for dimension in shape:
        elements *= dimension
    if member_size < header_start + header_length + elements * dtype.itemsize:
        raise ManifestBuildError(
            "NPZ member is smaller than its claimed npy shape and dtype")
    return tuple(int(value) for value in shape), str(header["descr"])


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
    shapes: dict[str, tuple[int, ...]] = {}
    member_sizes: dict[str, int] = {}
    try:
        with zipfile.ZipFile(path) as archive:
            infos = archive.infolist()
            if len(infos) > MAX_NPZ_MEMBERS:
                raise ManifestBuildError(
                    f"NPZ artifact exceeds the {MAX_NPZ_MEMBERS} member cap")
            member_names = [info.filename for info in infos]
            if len(set(member_names)) != len(member_names):
                raise ManifestBuildError(
                    "NPZ artifact has duplicate members. Refusing to "
                    "choose between two arrays with one name.")
            for info in infos:
                if not info.filename.endswith(".npy"):
                    continue
                name = info.filename[:-4]
                if not name or "/" in name:
                    raise ManifestBuildError("NPZ member name is not a plain array name")
                with archive.open(info) as handle:
                    shapes[name], _ = _npy_header(handle, info.file_size)
                member_sizes[name] = info.file_size
    except ManifestBuildError:
        raise
    except (zipfile.BadZipFile, RuntimeError, NotImplementedError) as error:
        raise ManifestBuildError("NPZ artifact could not be read as a zip archive") from error
    names = list(shapes)

    def find(role: str) -> str | None:
        return next((name for name in aliases[role] if name in names), None)

    # Column options name NPZ keys for donor label batch partition. This is
    # explicit selection, matching the h5ad rule.
    selected_keys = {
        "donor_ids": options.donor_column, "labels": options.label_column,
        "batch": options.batch_column,
        "group": options.group_column or (options.label_column if options.batch_column else None),
        "partition": options.partition_column, "genes_per_cell": options.genes_per_cell_column,
        "cell_ids": options.cell_id_column,
    }
    read_paths = ["NPZ member names", "NPZ array headers and shapes"]
    values: dict[str, list[Any] | None] = {}
    try:
        with np.load(path, allow_pickle=False) as bundle:
            for role in aliases:
                key = selected_keys.get(role) or (find(role) if role in {"cell_ids", "label_vocabulary", "gene_ids"} else None)
                if key is None:
                    values[role] = None
                    continue
                if key not in names:
                    raise ManifestBuildError("NPZ metadata key not found")
                elements = 1
                for dimension in shapes[key]:
                    elements *= dimension
                if elements > MAX_METADATA_ELEMENTS:
                    raise ManifestBuildError(
                        f"NPZ metadata array exceeds the {MAX_METADATA_ELEMENTS} element cap")
                if member_sizes[key] > MAX_METADATA_BYTES:
                    raise ManifestBuildError(
                        f"NPZ metadata array exceeds the {MAX_METADATA_BYTES} byte cap")
                values[role] = _decode_hdf5_values(bundle[key])
                read_paths.append(f"NPZ metadata array {key}")
    except ManifestBuildError:
        raise
    except (ValueError, OSError, RuntimeError, zipfile.BadZipFile) as error:
        raise ManifestBuildError("NPZ metadata arrays could not be read safely") from error
    matrix_key = next((name for name in ("embedding", "embeddings", "probabilities", "probs", "X", "matrix") if name in shapes), None)
    if matrix_key is None:
        matrix_key = next((name for name, shape in shapes.items() if len(shape) == 2), None)
    if matrix_key is None:
        raise ManifestBuildError("NPZ artifact has no two dimensional matrix shape in its headers")
    kind = options.artifact_kind or ("probabilities" if matrix_key in {"probabilities", "probs"} else "embedding")
    cell_ids = _selected_typed(values["cell_ids"]) or [str(index) for index in range(shapes[matrix_key][0])]
    return Extracted(
        format="npz", shape=list(shapes[matrix_key]), artifact_kind=kind, cell_ids=cell_ids,
        donor_ids=_selected_typed(values["donor_ids"]), labels=_selected(values["labels"]),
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
        raise ManifestBuildError("Parquet metadata inspection needs optional pyarrow, which is not installed. Install the cellboundary[parquet] extra where parquet artifacts are used. Parquet behaviour is UNKNOWN without it.") from error
    parquet = pq.ParquetFile(path)
    fields = list(parquet.schema_arrow.names)
    if len(fields) > MAX_PARQUET_COLUMNS:
        raise ManifestBuildError(
            f"parquet artifact exceeds the {MAX_PARQUET_COLUMNS} column cap")
    if len(set(fields)) != len(fields):
        raise ManifestBuildError("parquet artifact has duplicate column names")
    rows = int(parquet.metadata.num_rows)
    if rows > MAX_PARQUET_ROWS:
        raise ManifestBuildError(
            f"parquet artifact exceeds the {MAX_PARQUET_ROWS} row cap")
    selected = [name for name in (options.cell_id_column, options.donor_column, options.label_column, options.batch_column, options.group_column, options.partition_column, options.genes_per_cell_column) if name]
    missing = [name for name in selected if name not in fields]
    if missing:
        raise ManifestBuildError("parquet columns not found")
    if rows * max(len(selected), 1) > MAX_METADATA_ELEMENTS:
        raise ManifestBuildError(
            f"selected parquet metadata exceeds the {MAX_METADATA_ELEMENTS} element cap")
    table = parquet.read(columns=selected) if selected else None
    raw_columns = (
        {name: table.column(name).to_pylist() for name in selected}
        if table is not None else {})
    columns = {name: _selected(values) or [] for name, values in raw_columns.items()}
    cell_column = options.cell_id_column or next((name for name in ("cell_id", "barcode", "index") if name in fields and name in selected), None)
    metadata = {value for value in selected if value}
    value_columns = [name for name in fields if name not in metadata]
    kind = options.artifact_kind or "embedding"
    return Extracted(
        format="parquet", shape=[rows, len(value_columns)], artifact_kind=kind,
        cell_ids=(
            _selected_typed(raw_columns.get(cell_column))
            if cell_column and cell_column in raw_columns
            else [str(index) for index in range(rows)]),
        donor_ids=(
            _selected_typed(raw_columns.get(options.donor_column))
            if options.donor_column else None),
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
    try:
        if suffix in {".h5ad", ".h5"}:
            return _extract_h5ad(path, options)
        if suffix == ".csv":
            return _extract_csv(path, options)
        if suffix == ".npz":
            return _extract_npz(path, options)
        if suffix in {".parquet", ".pq"}:
            return _extract_parquet(path, options)
    except ManifestBuildError:
        raise
    except (
        OSError, ValueError, KeyError, IndexError, TypeError,
        csv.Error, RecursionError, SyntaxError, UnicodeDecodeError,
        zipfile.BadZipFile, RuntimeError,
    ) as error:
        # Parser errors can embed file paths or cell values. Report the
        # failure class only, never the underlying message.
        raise ManifestBuildError(
            "artifact metadata could not be read safely") from error
    raise ManifestBuildError(f"unsupported artifact format {suffix or 'none'}. Supported formats are h5ad csv npz parquet.")


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as error:
        raise ManifestBuildError("a supplied local file could not be read for hashing") from error
    return digest.hexdigest()


def build_manifest(path: str | Path, options: BuilderOptions | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Return a manifest and a build record. No network access is used."""
    options = options or BuilderOptions()
    if options.identity_mode not in {"hashed", "raw", "omit"}:
        raise ManifestBuildError("identity mode must be hashed raw or omit")
    source = Path(path)
    if not source.is_file():
        raise ManifestBuildError("artifact file not found")
    data = _extract(source, options)
    key = options.hash_key
    redacted = options.redact_source_identity or options.redact_genes_and_labels
    created_at = options.evidence_created_at or utc_now_iso()
    source_label = _redacted_token(source.name, key) if options.redact_source_identity else source.name
    artifact_identity = (
        _redacted_token(options.artifact_id, key)
        if options.artifact_id and options.redact_source_identity
        else options.artifact_id or (
            _redacted_token(source.stem, key) if options.redact_source_identity else source.stem))
    source_identity = (
        _redacted_token(options.evidence_source_identity, key)
        if options.evidence_source_identity and options.redact_source_identity
        else options.evidence_source_identity or f"local file {source_label} metadata only")
    dataset_identity = (
        _redacted_token(options.dataset_id, key)
        if options.dataset_id and options.redact_source_identity
        else options.dataset_id or f"local-artifact:{artifact_identity}")
    checkpoint_identity = (
        _redacted_token(options.model_id, key)
        if options.model_id and options.redact_source_identity
        else options.model_id or options.checkpoint_sha256)
    manifest: dict[str, Any] = {
        "schema_version": "1.1",
        "artifact_id": artifact_identity,
        "dataset": {},
        "cells": {},
        "genes": {},
        "labels": {},
        "preprocessing": {},
        "model": {},
        "pretraining_overlap": {"status": options.pretraining_status or "unknown"},
        "artifact": {"kind": data.artifact_kind, "shape": data.shape},
        "provenance": {
            "source_refs": [f"local file {source_label} metadata only"],
            "created_at": created_at,
            "source_identity": source_identity,
            "software_name": "cellboundary.manifest_builder",
            "software_version": BUILDER_VERSION,
            "dataset_id": dataset_identity,
            "checkpoint_id": checkpoint_identity,
        },
        "evidence_refs": [options.evidence_ref],
        "gate_evidence": {},
        "evidence_provenance": [
            {
                name: (
                    _redacted_token(value, key)
                    if options.redact_source_identity
                    and name in {"ref", "source_identity", "dataset_id"}
                    and isinstance(value, str)
                    else value)
                for name, value in dict(record).items()
            }
            for record in options.evidence_records
        ],
    }
    for field_name, value in (
        ("id", options.dataset_id), ("version", options.dataset_version),
        ("organism", options.organism), ("provenance", options.dataset_provenance),
    ):
        if value:
            manifest["dataset"][field_name] = (
                _redacted_token(value, key) if options.redact_source_identity else value)
    if options.identity_mode != "omit":
        transform = (lambda domain, values: _hash_list(key, domain, values)) if options.identity_mode == "hashed" else (lambda domain, values: list(values))
        manifest["cells"]["ids"] = transform("cell", data.cell_ids)
        if data.donor_ids is not None:
            manifest["cells"]["donor_ids"] = transform("donor", data.donor_ids)
        if data.partition_values is not None and data.donor_ids is not None:
            partitions: dict[str, dict[str, list[str]]] = {}
            for name in sorted(set(data.partition_values)):
                indexes = [index for index, value in enumerate(data.partition_values) if value == name]
                # Canonical partition names are the gate contract and
                # carry no identity. Custom partition values are
                # identifiers and are pseudonymized like donor ids.
                partition_key = (
                    _hash_value(key, "partition", name)
                    if options.identity_mode == "hashed"
                    and name not in {
                        "train", "test", "validation", "val", "dev",
                        "development", "holdout", "eval", "evaluation",
                        "calibration",
                    }
                    else name)
                partitions[partition_key] = {
                    "cell_ids": transform("cell", [data.cell_ids[index] for index in indexes]),
                    "donor_ids": sorted(
                        set(transform("donor", [data.donor_ids[index] for index in indexes])),
                        key=lambda value: (type(value).__name__, str(value))),
                }
            manifest["cells"]["partitions"] = partitions
    namespace, namespace_counts = detect_gene_namespace(data.gene_ids)
    gene_record: dict[str, Any] = {
        "namespace_counts": namespace_counts,
        "gene_count": len(data.gene_ids),
        "gene_list_sha256": (
            _hash_value(key, "gene-list", json.dumps(data.gene_ids, separators=(",", ":")))
            if redacted else _digest(data.gene_ids)),
        "source": data.gene_id_source,
        "vocabulary_inspection": inspect_vocabulary(
            data.gene_ids, namespace=namespace, organism=options.organism
        ),
    }
    if data.gene_ids:
        manifest["genes"]["namespace"] = namespace
        manifest["genes"]["ids"] = _hash_list(key, "gene", data.gene_ids) if options.redact_genes_and_labels else list(data.gene_ids)
        if options.gene_vocabulary_version:
            manifest["genes"]["vocabulary_version"] = (
                _redacted_token(options.gene_vocabulary_version, key)
                if options.redact_source_identity else options.gene_vocabulary_version)
    if options.gene_mapping:
        mapping = _load_gene_mapping(options.gene_mapping)
        mapped = [gene for gene in data.gene_ids if len(mapping.get(gene, set())) == 1]
        ambiguous = [gene for gene in data.gene_ids if len(mapping.get(gene, set())) > 1]
        unmapped = [gene for gene in data.gene_ids if gene not in mapping]
        manifest["genes"]["unresolved_mappings"] = (
            _hash_list(key, "gene", unmapped + ambiguous) if options.redact_genes_and_labels else unmapped + ambiguous
        )
        gene_record["mapping"] = {
            "source": _redacted_token(options.gene_mapping.name, key) if redacted else options.gene_mapping.name, "mapped": len(mapped),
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
        manifest["labels"]["mapping_version"] = (
            _redacted_token(options.label_mapping_version, key)
            if options.redact_source_identity else options.label_mapping_version)
    if options.label_definitions:
        try:
            with options.label_definitions.open("rb") as handle:
                raw_definitions = handle.read(MAX_LABEL_DEFINITIONS_BYTES + 1)
        except OSError as error:
            raise ManifestBuildError("label definitions file could not be read") from error
        if len(raw_definitions) > MAX_LABEL_DEFINITIONS_BYTES:
            raise ManifestBuildError(
                f"label definitions file exceeds the {MAX_LABEL_DEFINITIONS_BYTES} byte cap")
        try:
            definitions = json.loads(raw_definitions.decode("utf-8"))
        except RecursionError as error:
            raise ManifestBuildError("label definitions JSON is nested too deeply") from error
        except (ValueError, UnicodeDecodeError) as error:
            raise ManifestBuildError("label definitions file could not be read as JSON") from error
        if not isinstance(definitions, dict) or not all(isinstance(k, str) and isinstance(v, str) for k, v in definitions.items()):
            raise ManifestBuildError("label definitions must be a JSON object of strings")
        if len(definitions) > MAX_LABEL_DEFINITIONS:
            raise ManifestBuildError(
                f"label definitions exceed the {MAX_LABEL_DEFINITIONS} entry cap")
        if options.redact_genes_and_labels:
            definitions = {_hash_value(key, "label", name): _hash_value(key, "label_definition", value) for name, value in definitions.items()}
        manifest["labels"]["definitions"] = definitions
    if options.input_scale:
        manifest["preprocessing"]["input_scale"] = options.input_scale
    if options.preprocessing_steps:
        manifest["preprocessing"]["steps"] = (
            [_redacted_token(step, key) for step in options.preprocessing_steps]
            if options.redact_source_identity else list(options.preprocessing_steps))
    def _model_string(value: str | None) -> str | None:
        return (
            _redacted_token(value, key)
            if value and options.redact_source_identity else value)

    model_values = {
        "id": _model_string(options.model_id),
        "version": _model_string(options.model_version),
        "architecture": _model_string(options.model_architecture),
        "checkpoint_sha256": options.checkpoint_sha256 or (_file_sha256(options.checkpoint_file) if options.checkpoint_file else None),
        "training_vocabulary": _model_string(options.training_vocabulary),
        "input_dimension": options.model_input_dimension,
    }
    manifest["model"] = {name: value for name, value in model_values.items() if value is not None}
    if options.sequence_limit is not None and data.genes_per_cell is not None:
        manifest["truncation"] = {
            "sequence_limit": options.sequence_limit,
            "rule": "detected genes per cell above sequence limit from selected metadata column",
            "truncated_cells": sum(value > options.sequence_limit for value in data.genes_per_cell),
            "total_cells": len(data.genes_per_cell),
            # Counted in the cohort panel before vocabulary mapping.
            # Genes outside the checkpoint vocabulary never enter the
            # sequence, so this is an upper bound on exposure. The
            # truncation gate caps it at UNKNOWN, never FAIL.
            "measurement_basis": "upper_bound_pre_vocabulary",
        }
    if data.batch_values is not None and data.group_values is not None:
        counts: dict[str, Counter[str]] = defaultdict(Counter)
        for batch, group in zip(data.batch_values, data.group_values):
            batch_key = _hash_value(key, "batch", batch) if options.identity_mode in {"hashed", "omit"} else batch
            group_key = _hash_value(key, "label", group) if options.redact_genes_and_labels else group
            counts[batch_key][group_key] += 1
        manifest["batch"] = {
            "batch_by_group": {name: dict(sorted(groups.items())) for name, groups in sorted(counts.items())},
            "batch_field": (
                _redacted_token(options.batch_column, key) if redacted else options.batch_column),
            "group_field": (
                _redacted_token(options.group_column or options.label_column, key)
                if redacted else options.group_column or options.label_column),
        }
    if options.pretraining_evidence:
        manifest["pretraining_overlap"]["evidence_refs"] = [{
            "ref": _redacted_token(str(options.pretraining_evidence), key) if options.redact_source_identity else str(options.pretraining_evidence),
            "sha256": _file_sha256(options.pretraining_evidence),
        }]
    # Provenance is recorded only for local files this builder hashed.
    # The source artifact itself is not hashed because hashing an h5ad
    # would read count matrix bytes outside the metadata boundary.
    def _record_for(path_value: Path | None, ref: str | None = None) -> None:
        if path_value is None:
            return
        record_ref = ref or path_value.name
        if options.redact_source_identity:
            record_ref = _redacted_token(record_ref, key)
        manifest["evidence_provenance"].append(make_provenance_record(
            record_ref,
            path=path_value,
            created_at=created_at,
            source_identity=source_identity,
            software_name="cellboundary.manifest_builder",
            software_version=BUILDER_VERSION,
            dataset_id=dataset_identity,
            checkpoint_id=checkpoint_identity or (manifest["model"].get("checkpoint_sha256") if isinstance(manifest.get("model"), Mapping) else None),
        ))
    _record_for(options.gene_mapping)
    _record_for(options.label_definitions)
    _record_for(options.checkpoint_file)
    if options.pretraining_evidence:
        _record_for(options.pretraining_evidence, ref=str(options.pretraining_evidence))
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
        ("evidence_provenance", bool(manifest["evidence_provenance"])),
    ):
        if not present:
            unknown.append(path_name)
    record = {
        "builder": "cellboundary.manifest_builder",
        "builder_version": BUILDER_VERSION,
        "source_file": source_label,
        "format": data.format,
        "local_only": True,
        "network_used": False,
        "telemetry_used": False,
        "raw_counts_read": False,
        "identity_mode": options.identity_mode,
        "raw_cell_ids_exported": options.identity_mode == "raw",
        "raw_donor_ids_exported": options.identity_mode == "raw" and data.donor_ids is not None,
        "raw_batch_ids_exported": options.identity_mode == "raw" and data.batch_values is not None,
        "hash_key_exported": False,
        "shape": data.shape,
        "artifact_kind": data.artifact_kind,
        "cell_count": len(data.cell_ids),
        "cell_order_sha256": _digest(manifest["cells"].get("ids", [])),
        "donor_count": len(set(data.donor_ids)) if data.donor_ids is not None else None,
        "donor_partition_sha256": _digest(manifest["cells"].get("donor_ids", [])) if data.donor_ids is not None else None,
        "label_vocabulary_sha256": (
            _hash_value(key, "label-vocabulary", json.dumps(vocabulary or [], separators=(",", ":")))
            if redacted else _digest(vocabulary or [])),
        "label_count": len(vocabulary or []),
        "genes": gene_record,
        "read": data.read_paths,
        "not_read": data.not_read,
        "available_columns": data.available_columns,
        "metadata_keys": data.metadata_keys,
        "unknown_fields": unknown,
        "evidence_integrity": assess_evidence(
            manifest["evidence_provenance"],
            refs=[options.evidence_ref],
        ),
        "provenance": dict(manifest["provenance"]),
        "notes": data.notes + ["Unknown fields were omitted from the manifest and remain UNKNOWN in preflight."],
    }
    if data.batch_values is not None and data.group_values is None:
        record["notes"].append(
            "Batch values were selected without group or label values. Batch by group counts remain UNKNOWN.")
    if redacted:
        record["available_columns"] = {
            name: [_redacted_token(column, key) for column in columns]
            for name, columns in data.available_columns.items()
        }
        record["metadata_keys"] = {
            name: [_redacted_token(key_name, key) for key_name in keys]
            for name, keys in data.metadata_keys.items()
        }
        record["read"] = [_redacted_token(path_name, key) for path_name in data.read_paths]
        record["not_read"] = [_redacted_token(item, key) for item in data.not_read]
        if record["genes"].get("source"):
            record["genes"]["source"] = _redacted_token(record["genes"]["source"], key)
        # Vocabulary inspection may list duplicate or invalid gene
        # strings. Hash those lists in redacted records.
        def _scrub_gene_lists(value: Any) -> Any:
            if isinstance(value, dict):
                return {
                    name: ([_redacted_token(item, key) for item in item_value]
                           if name in {"duplicate_genes", "duplicate_normalized_genes",
                                       "invalid_for_namespace", "duplicate_json_keys"}
                           and isinstance(item_value, list)
                           else _redacted_token(item_value, key)
                           if name == "normalized_genes_sha256" and isinstance(item_value, str)
                           else _scrub_gene_lists(item_value))
                    for name, item_value in value.items()
                }
            if isinstance(value, list):
                return [_scrub_gene_lists(item) for item in value]
            return value
        record["genes"] = _scrub_gene_lists(record["genes"])
    return manifest, record


def redact_report(
    report: Mapping[str, Any], hash_key: bytes | None = None
) -> dict[str, Any]:
    """Return a shareable report with identifying strings hashed.

    Every section is scrubbed, not only gate details. Artifact and
    dataset and checkpoint identities, evidence references, gate
    findings, missing information, checkpoint check findings and
    vocabulary lists are replaced with keyed pseudonym tokens. This is
    pseudonymization, not anonymization.
    Statuses, reason codes, timestamps, counts and digests are
    retained so the redacted report still validates. Retained digests
    are a confirmation oracle for a reader who already holds a
    candidate manifest or evidence file. Corrective actions are
    generic templates and are retained after scrubbing any collected
    identifying substring, including short identifiers matched as
    whole words. Fields this function does not recognise are stripped
    rather than passed through, so a future report field cannot leak
    by being added to the report before it is added here.
    """
    redacted = copy.deepcopy(dict(report))
    key = hash_key if hash_key is not None else secrets.token_bytes(32)

    def token(value: Any) -> str:
        return _redacted_token(value, key)

    def scrub(value: Any) -> Any:
        if isinstance(value, Mapping):
            return {
                _hash_value(key, "redacted-field", name)[:16]: scrub(item)
                for name, item in value.items()
            }
        if isinstance(value, list):
            return [scrub(item) for item in value]
        if isinstance(value, str):
            return token(value)
        return value

    # Collect identifying strings so generic text fields can be
    # scrubbed of any embedded occurrence.
    sensitive: set[str] = set()

    structural_keys = {
        "gate", "result", "findings", "details", "evidence_refs",
        "evidence_refs_by_side", "missing_information",
        "corrective_actions", "critical", "reason_codes", "status",
        "reference", "candidate", "ref", "provenance", "sha256",
        "created_at", "source_identity", "dataset_id", "checkpoint_id",
        "software_name", "software_version", "media_type", "side",
        "schema_version", "digest_origin", "check", "outcome",
        "checkpoint_id", "vocabulary_overlap", "candidate_vocabulary",
        "checkpoint_vocabulary", "comparison_basis", "metadata_only",
        "downloads_used", "untrusted_code_executed", "weights_loaded",
        "meaning", "entries", "gene_entries", "special_tokens",
        "unique_genes", "unique_normalized_genes", "empty_entries",
        "duplicate_genes", "duplicate_normalized_genes",
        "duplicate_gene_count", "duplicate_normalized_count",
        "invalid_for_namespace", "invalid_for_namespace_count",
        "namespace", "namespace_recorded", "normalized_genes_sha256",
    }
    structural_values = {
        "PASS", "FAIL", "UNKNOWN", "VERIFIED", "UNVERIFIED", "MISSING",
        "INVALID", "COMPATIBLE", "INCOMPATIBLE", "reference", "candidate",
    }

    def collect(value: Any) -> None:
        if isinstance(value, Mapping):
            for name, item in value.items():
                if isinstance(name, str) and name and name not in structural_keys:
                    sensitive.add(name)
                collect(item)
        elif isinstance(value, list):
            for item in value:
                collect(item)
        elif isinstance(value, str) and value and value not in structural_values:
            sensitive.add(value)

    def collect_unknown(value: Any, allowed: set[str]) -> None:
        if isinstance(value, dict):
            for name, item in value.items():
                if name not in allowed:
                    collect(name)
                    collect(item)

    collect(redacted.get("inputs"))
    collect(redacted.get("identities"))
    for gate in redacted.get("gates", []):
        if isinstance(gate, dict):
            collect(gate.get("details"))
            collect(gate.get("evidence_refs"))
            collect(gate.get("evidence_refs_by_side"))
    evidence = redacted.get("evidence_integrity")
    if isinstance(evidence, dict):
        for item in evidence.get("items", []):
            if isinstance(item, dict):
                collect(item.get("ref"))
                collect(item.get("provenance"))
    checkpoint = redacted.get("checkpoint_compatibility")
    if isinstance(checkpoint, dict):
        collect(checkpoint.get("checkpoint_id"))
        for check in checkpoint.get("checks", []):
            if isinstance(check, dict):
                collect(check.get("details"))
        collect(checkpoint.get("candidate_vocabulary"))
        collect(checkpoint.get("checkpoint_vocabulary"))

    top_fields = {
        "schema_version", "run_id", "generated_at", "framework",
        "operation", "inputs", "identities", "gates",
        "overall_disposition", "evidence_integrity",
        "checkpoint_compatibility", "report_quality", "reason_codes",
        "warnings", "missing_information", "reproducibility",
    }
    gate_fields = {
        "gate", "result", "findings", "evidence_refs",
        "evidence_refs_by_side", "missing_information",
        "corrective_actions", "details", "critical", "reason_codes",
    }
    evidence_fields = {
        "schema_version", "status", "verification_basis",
        "independently_verified", "self_reported", "counts", "items",
        "reason_codes", "corrective_actions", "digest_meaning",
    }
    evidence_item_fields = {
        "ref", "status", "verification_basis", "reason_codes",
        "expected_sha256", "observed_sha256",
        "missing_provenance_fields", "provenance", "corrective_actions",
    }
    provenance_fields = {
        "schema_version", "ref", "sha256", "created_at",
        "source_identity", "software_name", "software_version",
        "dataset_id", "checkpoint_id", "digest_origin", "media_type",
        "side",
    }
    checkpoint_fields = {
        "schema_version", "status", "outcome", "checkpoint_id",
        "checks", "missing_information", "corrective_actions",
        "reason_codes", "vocabulary_overlap", "candidate_vocabulary",
        "checkpoint_vocabulary", "comparison_basis", "metadata_only",
        "downloads_used", "untrusted_code_executed", "weights_loaded",
        "meaning",
    }
    check_fields = {
        "check", "outcome", "critical", "reason_codes", "findings",
        "missing_information", "corrective_actions", "details",
    }
    vocabulary_fields = {
        "entries", "gene_entries", "special_tokens", "unique_genes",
        "unique_normalized_genes", "empty_entries", "duplicate_genes",
        "duplicate_normalized_genes", "duplicate_gene_count",
        "duplicate_normalized_count", "invalid_for_namespace",
        "invalid_for_namespace_count", "namespace", "namespace_recorded",
        "normalized_genes_sha256", "status",
    }
    quality_fields = {
        "schema_version", "overall_disposition", "gate_counts",
        "critical_gates", "critical_failed_gates",
        "critical_unknown_gates", "evidence_status",
        "evidence_verification_basis", "checkpoint_compatibility_status",
        "missing_critical_information", "warnings",
        "reproducibility_status", "corrective_actions", "reason_codes",
        "framework_name", "framework_version", "report_schema_version",
        "generated_at", "dataset_identities", "checkpoint_identities",
        "migration",
    }
    # Unknown values are collected first so an identifier that only
    # appears in an unknown field is still scrubbed from retained
    # text, then the unknown fields themselves are stripped.
    collect_unknown(redacted, top_fields)
    collect_unknown(redacted.get("inputs"), {
        "reference_artifact_id", "candidate_artifact_id", "input_hashes"})
    collect_unknown(redacted.get("report_quality"), quality_fields)
    collect_unknown(evidence, evidence_fields)
    collect_unknown(checkpoint, checkpoint_fields)
    for gate in redacted.get("gates", []):
        if isinstance(gate, dict):
            collect_unknown(gate, gate_fields)
    if isinstance(evidence, dict):
        for item in evidence.get("items", []):
            if isinstance(item, dict):
                collect_unknown(item, evidence_item_fields)
                collect_unknown(item.get("provenance"), provenance_fields)
    if isinstance(checkpoint, dict):
        for check in checkpoint.get("checks", []):
            if isinstance(check, dict):
                collect_unknown(check, check_fields)
        for field in ("candidate_vocabulary", "checkpoint_vocabulary"):
            collect_unknown(checkpoint.get(field), vocabulary_fields)

    def strip_unknown(value: Any, allowed: set[str]) -> None:
        if isinstance(value, dict):
            for name in list(value):
                if name not in allowed:
                    del value[name]

    strip_unknown(redacted, top_fields)
    strip_unknown(redacted.get("inputs"), {
        "reference_artifact_id", "candidate_artifact_id", "input_hashes"})
    strip_unknown(redacted.get("framework"), {"name", "version"})
    strip_unknown(redacted.get("reproducibility"), {
        "engine", "schema_version", "engine_version",
        "framework_version", "generated_at", "status",
        "deterministic_run_id", "foundation_inference_run",
        "network_used"})
    strip_unknown(redacted.get("report_quality"), quality_fields)
    strip_unknown(evidence, evidence_fields)
    strip_unknown(checkpoint, checkpoint_fields)
    identities_section = redacted.get("identities")
    if isinstance(identities_section, dict):
        strip_unknown(identities_section, {"reference", "candidate"})
        for identity in identities_section.values():
            strip_unknown(identity, {
                "artifact_id", "dataset_id", "dataset_version", "organism",
                "checkpoint_id", "checkpoint_version", "checkpoint_sha256",
                "manifest_schema_version"})
    for gate in redacted.get("gates", []):
        if isinstance(gate, dict):
            strip_unknown(gate, gate_fields)
            strip_unknown(gate.get("evidence_refs_by_side"),
                          {"reference", "candidate"})
    if isinstance(evidence, dict):
        for item in evidence.get("items", []):
            if isinstance(item, dict):
                strip_unknown(item, evidence_item_fields)
                strip_unknown(item.get("provenance"), provenance_fields)
    if isinstance(checkpoint, dict):
        for check in checkpoint.get("checks", []):
            if isinstance(check, dict):
                strip_unknown(check, check_fields)
        for field in ("candidate_vocabulary", "checkpoint_vocabulary"):
            strip_unknown(checkpoint.get(field), vocabulary_fields)
    quality_section = redacted.get("report_quality")
    if isinstance(quality_section, dict):
        strip_unknown(quality_section.get("migration"), {
            "current_report_schema_version",
            "legacy_report_schema_versions_supported",
            "manifest_schema_versions_supported", "migrated_from",
            "original_overall_disposition", "original_run_id"})

    def scrub_text(text: Any) -> Any:
        if not isinstance(text, str):
            return text
        result = text
        for secret in sorted(sensitive, key=len, reverse=True):
            if len(secret) >= 4:
                if secret in result:
                    result = result.replace(secret, token(secret))
            else:
                # Short identifiers are matched as whole words so a
                # two letter donor code is removed without replacing
                # every occurrence of those letters inside other words.
                result = re.sub(
                    r"(?<![A-Za-z0-9_])" + re.escape(secret)
                    + r"(?![A-Za-z0-9_])",
                    token(secret), result)
        return result

    inputs = redacted.get("inputs")
    if isinstance(inputs, dict):
        for field in ("reference_artifact_id", "candidate_artifact_id"):
            if isinstance(inputs.get(field), str):
                inputs[field] = token(inputs[field])
        hashes = inputs.get("input_hashes")
        if isinstance(hashes, dict):
            inputs["input_hashes"] = {
                (name if name in {"reference_manifest", "candidate_manifest"}
                 else token(name)): value
                for name, value in hashes.items()
            }

    identities = redacted.get("identities")
    if isinstance(identities, dict):
        for identity in identities.values():
            if not isinstance(identity, dict):
                continue
            for field in ("artifact_id", "dataset_id", "dataset_version",
                          "organism", "checkpoint_id", "checkpoint_version"):
                if isinstance(identity.get(field), str):
                    identity[field] = token(identity[field])

    for gate in redacted.get("gates", []):
        if not isinstance(gate, dict):
            continue
        if "details" in gate:
            gate["details"] = scrub(gate["details"])
        gate["findings"] = [token(finding) for finding in gate.get("findings", [])]
        gate["missing_information"] = sorted(
            {token(item) for item in gate.get("missing_information", [])})
        gate["evidence_refs"] = sorted(
            {token(ref) for ref in gate.get("evidence_refs", [])})
        by_side = gate.get("evidence_refs_by_side")
        if isinstance(by_side, dict):
            gate["evidence_refs_by_side"] = {
                side: sorted({token(ref) for ref in values})
                if isinstance(values, list) else values
                for side, values in by_side.items()
            }
            gate["evidence_refs"] = sorted(
                set(gate["evidence_refs_by_side"].get("reference", []))
                | set(gate["evidence_refs_by_side"].get("candidate", [])))
        gate["corrective_actions"] = [
            scrub_text(action) for action in gate.get("corrective_actions", [])]

    if isinstance(redacted.get("missing_information"), list):
        redacted["missing_information"] = sorted(
            {item for gate in redacted.get("gates", [])
             if isinstance(gate, dict)
             for item in gate.get("missing_information", [])})

    if isinstance(evidence, dict):
        for item in evidence.get("items", []):
            if not isinstance(item, dict):
                continue
            if isinstance(item.get("ref"), str):
                item["ref"] = token(item["ref"])
            if item.get("observed_sha256") != item.get("expected_sha256"):
                # A mismatched observed digest is a hash oracle for
                # the file that was actually present. Never share it.
                item["observed_sha256"] = None
            provenance = item.get("provenance")
            if isinstance(provenance, dict):
                for field in ("ref", "source_identity", "dataset_id",
                              "checkpoint_id", "software_name",
                              "software_version", "media_type"):
                    if isinstance(provenance.get(field), str):
                        provenance[field] = token(provenance[field])
            if isinstance(item.get("corrective_actions"), list):
                item["corrective_actions"] = [
                    scrub_text(action) for action in item["corrective_actions"]]
        if isinstance(evidence.get("corrective_actions"), list):
            evidence["corrective_actions"] = [
                scrub_text(action) for action in evidence["corrective_actions"]]

    if isinstance(checkpoint, dict):
        if isinstance(checkpoint.get("checkpoint_id"), str):
            checkpoint["checkpoint_id"] = token(checkpoint["checkpoint_id"])
        for check in checkpoint.get("checks", []):
            if not isinstance(check, dict):
                continue
            if "details" in check:
                check["details"] = scrub(check["details"])
            if isinstance(check.get("findings"), list):
                check["findings"] = [token(finding) for finding in check["findings"]]
            if isinstance(check.get("missing_information"), list):
                check["missing_information"] = [
                    token(item) for item in check["missing_information"]]
            if isinstance(check.get("corrective_actions"), list):
                check["corrective_actions"] = [
                    scrub_text(action) for action in check["corrective_actions"]]
        for field in ("candidate_vocabulary", "checkpoint_vocabulary"):
            section = checkpoint.get(field)
            if isinstance(section, dict):
                checkpoint[field] = {
                    name: (scrub(value) if isinstance(value, (dict, list))
                           else token(value) if isinstance(value, str)
                           and name not in {"status", "namespace"}
                           else value)
                    for name, value in section.items()
                }
        if isinstance(checkpoint.get("corrective_actions"), list):
            checkpoint["corrective_actions"] = [
                scrub_text(action) for action in checkpoint["corrective_actions"]]
        if isinstance(checkpoint.get("missing_information"), list):
            checkpoint["missing_information"] = [
                token(item) for item in checkpoint["missing_information"]]
        if isinstance(checkpoint.get("vocabulary_overlap"), dict):
            checkpoint["vocabulary_overlap"] = scrub(
                checkpoint["vocabulary_overlap"])

    quality = redacted.get("report_quality")
    if isinstance(quality, dict):
        if isinstance(identities, dict):
            quality["dataset_identities"] = {
                side: {
                    "dataset_id": identity.get("dataset_id"),
                    "dataset_version": identity.get("dataset_version"),
                    "organism": identity.get("organism"),
                }
                for side, identity in identities.items()
                if isinstance(identity, dict)
            }
            quality["checkpoint_identities"] = {
                side: {
                    "checkpoint_id": identity.get("checkpoint_id"),
                    "checkpoint_version": identity.get("checkpoint_version"),
                    "checkpoint_sha256": identity.get("checkpoint_sha256"),
                }
                for side, identity in identities.items()
                if isinstance(identity, dict)
            }
        if isinstance(quality.get("missing_critical_information"), list):
            quality["missing_critical_information"] = sorted(
                {token(item) for item in quality["missing_critical_information"]}
                | {item for gate in redacted.get("gates", [])
                   if isinstance(gate, dict)
                   for item in gate.get("missing_information", [])})
        if isinstance(quality.get("corrective_actions"), list):
            quality["corrective_actions"] = [
                scrub_text(action) for action in quality["corrective_actions"]]

    if isinstance(evidence, dict) and isinstance(evidence.get("digest_meaning"), str):
        evidence["digest_meaning"] = scrub_text(evidence["digest_meaning"])
    if isinstance(checkpoint, dict) and isinstance(checkpoint.get("meaning"), str):
        checkpoint["meaning"] = scrub_text(checkpoint["meaning"])
    reproducibility = redacted.get("reproducibility")
    if isinstance(reproducibility, dict) and isinstance(
            reproducibility.get("deterministic_run_id"), str):
        reproducibility["deterministic_run_id"] = scrub_text(
            reproducibility["deterministic_run_id"])

    warnings = [scrub_text(warning) for warning in redacted.get("warnings", [])]
    warning = (
        "Redacted report. Identifying strings in every section were replaced "
        "with keyed pseudonym tokens. This is pseudonymization, not "
        "anonymization. Equal values share a token within this report and "
        "counts, shapes and timing can still identify a cohort.")
    if warning not in warnings:
        warnings.append(warning)
    redacted["warnings"] = warnings
    if isinstance(quality, dict):
        quality["warnings"] = list(warnings)
        # Quality corrective actions must include gate actions.
        gate_actions = [action for gate in redacted.get("gates", [])
                        if isinstance(gate, dict)
                        for action in gate.get("corrective_actions", [])]
        merged = list(quality.get("corrective_actions", []))
        for action in gate_actions:
            if action not in merged:
                merged.append(action)
        quality["corrective_actions"] = merged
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
    parser.add_argument("--identity-mode", choices=("hashed", "raw", "omit"), default="hashed", help="How cell, donor and batch identifiers are written. hashed is the default. raw writes real identifiers into outputs, so only use it where sharing them is intended. omit leaves them out.")
    parser.add_argument("--redact-genes-and-labels", action="store_true", help="Pseudonymize gene and label strings and column names in manifests and records with keyed tokens.")
    parser.add_argument("--redact-source-identity", action="store_true", help="Pseudonymize source and supplied file names, dataset identity and preprocessing steps in manifests and records with keyed tokens. Pseudonymization is not anonymization.")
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
        redact_source_identity=getattr(args, "redact_source_identity", False),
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
