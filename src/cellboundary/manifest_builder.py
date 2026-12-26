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
import unicodedata
import zipfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from .checkpoint_verification import inspect_vocabulary
from .evidence_integrity import (
    COMPATIBLE_SCOPE,
    EVIDENCE_KINDS,
    PASS_SCOPE,
    VERIFIED_SCOPE,
    assess_evidence,
    json_element_cap_exceeded,
    make_provenance_record,
    sha256_file,
    utc_now_iso,
)
from .transfer_preflight import GATE_NAMES, OPERATIONS, validate_manifest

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
# Cumulative budgets across every selected metadata column in one
# build, so several columns cannot each spend the per column cap.
MAX_TOTAL_METADATA_ELEMENTS = 100_000_000
MAX_TOTAL_METADATA_BYTES = 1024 * 1024 * 1024
MAX_HDF5_KEYS = 100_000
MAX_HDF5_FORBIDDEN_OBJECTS = 100_000
MAX_CSV_HEADER_BYTES = 16 * 1024 * 1024
MAX_NPZ_TOTAL_HEADER_BYTES = 16 * 1024 * 1024
MAX_NPZ_MEMBER_NAME_BYTES = 1024 * 1024
# Manifest field names that may stay as keys in a redacted
# supplied record. Any other key is a supplied string and is
# tokenised, so a secret used as a key cannot survive redaction.
_SUPPLIED_FIELD_NAMES = {
    "status", "corpus_name", "corpus_version", "accessions_checked",
    "cutoff_date", "checked_by", "method", "overlap_level",
    "evidence_refs", "ref", "sha256", "sequence_limit", "rule",
    "truncated_cells", "total_cells", "label_flip_cells",
    "measurement_basis", "prespecified_max_truncated_fraction",
    "prespecified_max_label_flip_fraction", "excess_genes_median",
    "count_mass_lost_fraction", "count_mass_lost_numerator",
    "count_mass_lost_denominator",
    "prespecified_max_count_mass_lost_fraction",
    "marker_genes_lost_fraction", "marker_genes_lost_numerator",
    "marker_genes_lost_denominator",
    "prespecified_max_marker_genes_lost_fraction",
    "flip_counts_by_label", "truncated_counts_by_label",
    "exact_equal", "maximum_absolute_difference", "tolerance",
    "tolerance_basis", "cosine_threshold", "replicates",
    "median_cosine", "minimum_cosine", "any_replicate_flip_rate",
    "perturbation", "prespecified_max_flip_rate",
    "prespecified_max_tolerance", "embedding_scale", "supported",
    "threshold", "coverage_fraction", "coverage_numerator",
    "coverage_denominator", "accepted_error_rate",
    "accepted_error_numerator", "accepted_error_denominator",
    "accepted_error_counts_by_label", "accepted_counts_by_label",
    "prespecified_max_error_rate", "prespecified_min_coverage_fraction",
    "normalisation", "feature_selection",
    "accepted_error_counts_by_donor", "accepted_counts_by_donor",
    "accepted_error_counts_by_batch", "accepted_counts_by_batch",
    "flip_counts_by_donor", "truncated_counts_by_donor",
    "flip_counts_by_batch", "truncated_counts_by_batch",
    "donor_comparison", "candidate_donors_checked",
    "corpus_donors_checked", "overlapping_donors",
    "donor_identity_namespace", "corpus_release_id",
    "corpus_release_date", "excess_genes_p95", "total_counts",
    "perturbation_magnitude", "embedding_scale_basis",
}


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
    # Checkpoint vocabulary genes, when supplied, let the builder
    # derive a lower bound on truncated cells: detected genes minus
    # every unmatched panel gene still above the limit must enter
    # the sequence and be cut.
    checkpoint_vocabulary_genes: tuple[str, ...] | None = None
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
    # Context and gate evidence the builder cannot derive from the
    # artifact. Supplying these is what makes a PASSable manifest
    # reachable from real data. Anything left out stays UNKNOWN.
    assay: str | None = None
    chemistry: str | None = None
    tissue: str | None = None
    accession: str | None = None
    study_accession: str | None = None
    taxon_id: str | None = None
    genome_build: str | None = None
    median_genes_per_cell: float | None = None
    median_genes_per_cell_basis: str | None = None
    dataset_release_date: str | None = None
    fit_scope: Mapping[str, str] | None = None
    fit_scope_reasons: Mapping[str, str] | None = None
    donor_identity_basis: str | None = None
    donor_identity_namespace: str | None = None
    panel_provenance: str | None = None
    panel_selection_scope: str | None = None
    marker_coverage_fraction: float | None = None
    marker_coverage_numerator: int | None = None
    marker_coverage_denominator: int | None = None
    expressed_coverage_fraction: float | None = None
    expressed_coverage_numerator: int | None = None
    expressed_coverage_denominator: int | None = None
    marker_universe_size: int | None = None
    expressed_universe_size: int | None = None
    min_candidate_coverage_fraction: float | None = None
    min_reference_coverage_fraction: float | None = None
    min_marker_coverage_fraction: float | None = None
    min_expressed_coverage_fraction: float | None = None
    unmatched_policy: str | None = None
    ontology_ids: Mapping[str, str] | None = None
    annotation_provenance: str | None = None
    excluded_labels: tuple[str, ...] | None = None
    unlisted_labels: tuple[str, ...] | None = None
    excluded_scope: str | None = None
    label_mapping: Mapping[str, str] | None = None
    rejection: Mapping[str, Any] | None = None
    scale_detail: str | None = None
    preprocessing_parameters: Mapping[str, Any] | None = None
    model_label_vocabulary: tuple[str, ...] | None = None
    truncation_record: Mapping[str, Any] | None = None
    pretraining_record: Mapping[str, Any] | None = None
    batch_claim_scope: str | None = None
    stability_record: Mapping[str, Any] | None = None
    # A sidecar mapping with the same keys as the options above, for
    # values that are awkward on a command line. Explicit options win.
    evidence_sidecar: Mapping[str, Any] | None = None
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
    return "redacted_" + _hash_value(token_key, "redacted-token", value)[:32]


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
    # A handful of atypical identifiers, such as 7SK.2 in a symbol
    # panel, does not change the namespace of the panel. One
    # namespace at 99 percent or more with none of the other is
    # that namespace; the counts stay recorded beside it.
    if total and not counts["symbol_like"] and counts["ensembl"] / total >= 0.99:
        namespace = "ensembl"
    elif total and not counts["ensembl"] and counts["symbol_like"] / total >= 0.99:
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
    if not path.is_file():
        raise ManifestBuildError("gene mapping file could not be read")
    retained_bytes = 0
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
            if len(fieldnames) > MAX_CSV_COLUMNS or sum(
                    len(name.encode("utf-8")) for name in fieldnames
            ) > MAX_CSV_HEADER_BYTES:
                raise ManifestBuildError(
                    "gene mapping CSV exceeds the column or header byte cap")
            fields = {name.casefold(): name for name in fieldnames}
            source = next((fields[name] for name in ("source_id", "source", "from_id", "alias", "symbol") if name in fields), fieldnames[0])
            target = next((fields[name] for name in ("target_id", "target", "to_id", "ensembl_id", "ensembl") if name in fields), fieldnames[1])
            for index, row in enumerate(reader):
                if index >= MAX_GENE_MAPPING_ROWS:
                    raise ManifestBuildError(
                        f"gene mapping CSV exceeds the {MAX_GENE_MAPPING_ROWS} row cap")
                if None in row:
                    raise ManifestBuildError(
                        "gene mapping CSV has a row wider than its header")
                left, right = (row.get(source) or "").strip(), (row.get(target) or "").strip()
                retained_bytes += len(left.encode("utf-8")) + len(right.encode("utf-8"))
                if retained_bytes > MAX_METADATA_BYTES:
                    raise ManifestBuildError(
                        "gene mapping CSV exceeds the retained metadata byte cap")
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

    Hard links are checked by object identity. The addresses of
    every object under X, raw, layers and obsp, and under obsm, are
    collected from object headers only. No forbidden dataset values,
    shape or dtype are read. An allowlisted object whose address
    matches a forbidden object is refused, so obs/donor_id hard
    linked to X cannot be read as donor metadata. The one exception
    is shape only access to a selected obsm entry, which may match
    an obsm object but never an X, raw, layers or obsp object.
    """

    _VALUE_ROOTS = {"obs", "var", "uns"}
    _KEY_ROOTS = {"obs", "var", "uns", "obsm"}

    def __init__(self, root: Any):
        self.root = root
        self.read_paths: list[str] = []
        self._total_elements = 0
        self._total_bytes = 0
        self._forbidden_addresses: set[tuple[Any, Any]] = set()
        self._obsm_addresses: set[tuple[Any, Any]] = set()
        self._collect_forbidden_addresses()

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

    @staticmethod
    def _link(parent: Any, name: str) -> Any | None:
        getlink = getattr(parent, "getlink", None)
        get = getattr(parent, "get", None)
        if not callable(getlink) and not callable(get):
            raise ManifestBuildError(
                "HDF5 link types cannot be verified for this file")
        try:
            # h5py groups expose link objects through
            # get(name, getlink=True), not a getlink method.
            return getlink(name) if callable(getlink) else get(name, getlink=True)
        except Exception as error:
            raise ManifestBuildError(
                "HDF5 metadata link could not be inspected") from error

    @staticmethod
    def _is_soft_or_external(link: Any) -> bool:
        link_kind = type(link).__name__
        return link_kind in {"SoftLink", "ExternalLink"} or (
            link_kind != "HardLink"
            and (hasattr(link, "filename") or hasattr(link, "path")))

    @staticmethod
    def _address(obj: Any) -> tuple[Any, Any] | None:
        """Object identity as file number and object address.

        Returns None for test doubles without an HDF5 object id.
        Real h5py objects always carry one, and a failure to read it
        fails closed rather than skipping the hard link check.
        """
        obj_id = getattr(obj, "id", None)
        if obj_id is None:
            return None
        try:
            import h5py

            info = h5py.h5o.get_info(obj_id)
            return (info.fileno, info.addr)
        except Exception as error:
            raise ManifestBuildError(
                "HDF5 object identity could not be verified") from error

    def _collect_forbidden_addresses(self) -> None:
        """Collect forbidden object addresses from headers only.

        Soft and external links inside a forbidden tree are not
        followed. A soft link from X to a metadata object does not
        make that metadata object count data. A hard link from
        metadata to a forbidden object shares its address and is
        caught by the comparison in _walk.
        """
        for root_name, target in (
                [(name, self._forbidden_addresses)
                 for name in sorted(FORBIDDEN_HDF5_ROOTS)]
                + [("obsm", self._obsm_addresses)]):
            link = self._link(self.root, root_name)
            if link is None or self._is_soft_or_external(link):
                continue
            try:
                root_obj = self.root[root_name]
            except Exception:
                continue
            # No depth cap. A forbidden object nested deeper than
            # any fixed depth would escape this collection, and a
            # hard link from metadata to it would then bypass the
            # check. The visited set stops cycles and the object
            # cap bounds the walk.
            stack = [root_obj]
            visited: set[tuple[Any, Any]] = set()
            while stack:
                obj = stack.pop()
                address = self._address(obj)
                if address is not None:
                    if address in visited:
                        continue
                    visited.add(address)
                    target.add(address)
                    if len(visited) > MAX_HDF5_FORBIDDEN_OBJECTS:
                        raise ManifestBuildError(
                            "HDF5 forbidden tree exceeds the object cap")
                if not hasattr(obj, "keys"):
                    continue
                for key in self._capped_keys(obj):
                    child_link = self._link(obj, key)
                    if child_link is None or self._is_soft_or_external(child_link):
                        continue
                    try:
                        stack.append(obj[key])
                    except Exception:
                        continue

    @staticmethod
    def _capped_keys(obj: Any) -> list[str]:
        keys: list[str] = []
        for key in obj.keys():
            keys.append(key)
            if len(keys) > MAX_HDF5_KEYS:
                raise ManifestBuildError(
                    f"HDF5 metadata group exceeds the {MAX_HDF5_KEYS} key cap")
        return keys

    def _check_address(self, obj: Any, purpose: str) -> None:
        address = self._address(obj)
        if address is None:
            return
        if address in self._forbidden_addresses:
            raise ManifestBuildError(
                "refusing HDF5 metadata hard linked to count or "
                "forbidden data. Object identity matches X, raw, "
                "layers or obsp.")
        if purpose == "values" and address in self._obsm_addresses:
            raise ManifestBuildError(
                "refusing HDF5 metadata hard linked to obsm values. "
                "Only a selected obsm shape may be read.")

    def _walk(self, parts: list[str], purpose: str = "values") -> Any | None:
        """Return the object at parts, refusing unsafe links.

        Returns None when a component does not exist. Link type is
        checked before the object is opened, so a soft link from an
        allowed name to X, or an external link to another file, is
        never followed. Hard links are checked by object address
        against the forbidden trees after opening the header.
        """
        current = self.root
        for part in parts:
            link = self._link(current, part)
            if link is None:
                return None
            if self._is_soft_or_external(link):
                raise ManifestBuildError(
                    "refusing HDF5 soft or external link in metadata. "
                    "Links can point at count data or another file.")
            try:
                current = current[part]
            except Exception as error:
                raise ManifestBuildError(
                    "HDF5 metadata path could not be opened") from error
            self._check_address(current, purpose)
            self._check_dataset_storage(current)
        return current

    @staticmethod
    def _check_dataset_storage(obj: Any) -> None:
        """Refuse virtual, external storage and plugin datasets.

        A virtual dataset is a new object whose values are read
        from another dataset, in this file or another file. An
        external storage dataset reads its bytes from a named
        external file. Both bypass the metadata only boundary and
        the hard link address check, because the dataset object
        itself is new. A dataset with a filter outside the built
        in allowlist can make HDF5 search for a filter plugin
        before any value is read, so it is refused too. Only
        compact, contiguous and chunked storage with no external
        file and built in filters may be read.
        """
        if hasattr(obj, "keys") or not hasattr(obj, "dtype"):
            return
        obj_id = getattr(obj, "id", None)
        if obj_id is None:
            return
        try:
            plist = obj_id.get_create_plist()
            layout = plist.get_layout()
            external_count = plist.get_external_count()
            filters = [plist.get_filter(index)[0]
                       for index in range(plist.get_nfilters())]
        except Exception as error:
            raise ManifestBuildError(
                "HDF5 dataset storage layout could not be verified") from error
        # Layout values are the HDF5 constants compact 0,
        # contiguous 1, chunked 2 and virtual 3.
        if layout not in (0, 1, 2):
            raise ManifestBuildError(
                "refusing HDF5 virtual dataset in metadata. Virtual "
                "datasets read values from another dataset or file, "
                "outside the metadata only boundary.")
        if external_count:
            raise ManifestBuildError(
                "refusing HDF5 dataset with external storage in "
                "metadata. Its values live in another file.")
        # Built in HDF5 filters: deflate, shuffle, fletcher32,
        # szip, nbit and scale offset. Anything else needs a
        # plugin this reader will not load.
        if any(filter_id not in (1, 2, 3, 4, 5, 6)
               for filter_id in filters):
            raise ManifestBuildError(
                "refusing HDF5 dataset with a non built in filter "
                "in metadata. Filter plugins are not loaded.")

    def _object(
            self, path: str, allowed_roots: set[str],
            purpose: str = "values") -> Any | None:
        return self._walk(self._validate_path(path, allowed_roots), purpose)

    def _charge(self, elements: int, byte_count: int) -> None:
        self._total_elements += elements
        self._total_bytes += byte_count
        if self._total_elements > MAX_TOTAL_METADATA_ELEMENTS:
            raise ManifestBuildError(
                "selected HDF5 metadata exceeds the cumulative "
                f"{MAX_TOTAL_METADATA_ELEMENTS} element cap")
        if self._total_bytes > MAX_TOTAL_METADATA_BYTES:
            raise ManifestBuildError(
                "selected HDF5 metadata exceeds the cumulative "
                f"{MAX_TOTAL_METADATA_BYTES} byte cap")

    def _check_size(self, obj: Any, *, charge: bool = True) -> int:
        shape = getattr(obj, "shape", None)
        if shape is None:
            return 0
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
        if charge:
            # Variable length strings report a pointer sized itemsize.
            # Their real bytes are charged as they are read, in
            # chunks, by _read_values.
            self._charge(elements, elements * itemsize)
        return elements

    def _read_values(self, obj: Any) -> list[Any]:
        shape = tuple(getattr(obj, "shape", ()) or ())
        dtype = getattr(obj, "dtype", None)
        kind = getattr(dtype, "kind", None)
        if not shape and kind == "O":
            # A scalar variable length string reports a pointer
            # sized itemsize and its real length cannot be known
            # before reading it, so one scalar could allocate far
            # beyond the byte cap. Refuse it. Callers that only
            # wanted a short documented value treat this as
            # not read and stay UNKNOWN.
            raise ManifestBuildError(
                "refusing scalar variable length HDF5 string. Its "
                "length cannot be bounded before reading it.")
        if shape and kind == "O":
            # Read variable length data in chunks and charge the
            # actual string bytes before reading more, so a dataset
            # of very long strings is refused part way rather than
            # after it has all been allocated.
            row_elements = 1
            for dimension in shape[1:]:
                row_elements *= int(dimension)
            # Small chunks. Variable length bytes are charged
            # after each chunk is decoded, because HDF5 does not
            # report their length in advance. A chunk is therefore
            # the allocation bound, and one single very long
            # string can still exceed the cap before it is
            # charged. That residual is stated plainly.
            chunk_rows = max(1, 1024 // max(1, row_elements))
            decoded: list[Any] = []
            for start in range(0, int(shape[0]), chunk_rows):
                chunk = _decode_hdf5_values(
                    obj[start:start + chunk_rows])
                self._charge(0, sum(
                    len(value.encode("utf-8", "surrogatepass"))
                    if isinstance(value, str)
                    else len(value) if isinstance(value, bytes) else 0
                    for value in chunk))
                decoded.extend(chunk)
            return decoded
        values = _decode_hdf5_values(obj[()])
        if kind == "O":
            self._charge(0, sum(
                len(value.encode("utf-8", "surrogatepass"))
                if isinstance(value, str)
                else len(value) if isinstance(value, bytes) else 0
                for value in values))
        return values

    def keys(self, path: str) -> list[str]:
        obj = self._object(path, self._KEY_ROOTS, purpose="keys")
        if obj is None:
            return []
        self.read_paths.append(f"{path} keys")
        return self._capped_keys(obj) if hasattr(obj, "keys") else []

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
        return self._read_values(obj)

    def shape_only(self, path: str) -> tuple[int, ...]:
        parts = self._validate_path(path, {"obsm"})
        if len(parts) != 2:
            raise ManifestBuildError(
                "shape only access is limited to a selected obsm entry")
        obj = self._walk(parts, purpose="shape")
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
            columns = [key for key in self._capped_keys(obj) if key not in {"__categories", index_name, "_index"}]
            return columns, {"kind": "group", "index_name": index_name}
        self._check_size(obj, charge=False)
        dtype_names = list(obj.dtype.names or ())
        if len(dtype_names) > MAX_HDF5_KEYS:
            raise ManifestBuildError(
                f"HDF5 metadata group exceeds the {MAX_HDF5_KEYS} key cap")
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
            return self._read_values(obj.fields(index_name))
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
            values = self._read_values(obj.fields(column))
            return self._legacy_categories(name, column, values)
        path = f"{name}/{column}"
        obj = self._object(path, self._VALUE_ROOTS)
        if obj is None:
            raise ManifestBuildError(f"{name} column not found")
        if hasattr(obj, "keys"):
            keys = self._capped_keys(obj)
            if "codes" in keys and "categories" in keys:
                codes = self.values(f"{path}/codes")
                categories = self.values(f"{path}/categories")
                if len(codes) > MAX_METADATA_ELEMENTS:
                    raise ManifestBuildError(
                        "categorical metadata exceeds the element cap")
                return [categories[int(code)] if int(code) >= 0 else "" for code in codes]
            raise ManifestBuildError("unsupported categorical metadata")
        values = self.values(path)
        legacy = self._legacy_categories(name, column, values)
        if legacy is not values:
            return legacy
        categories_path = f"{name}/__categories/{column}"
        if (
            self._object(categories_path, self._VALUE_ROOTS) is not None
            and values
            and all(isinstance(value, (int, float)) and not isinstance(value, bool) for value in values)
        ):
            categories = self.values(categories_path)
            return [categories[int(value)] if int(value) >= 0 else "" for value in values]
        return values

    def _legacy_categories(self, name, column, values):
        """Decode legacy AnnData categorical codes.

        Old writers stored integer codes in obs and the labels in
        uns/<column>_categories. Exporting the codes would silently
        rename cell types to numbers, so decode when the stored
        categories cover every code. Out of range codes stay as
        recorded rather than guessing.
        """
        if name != "obs" or not values:
            return values
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool)
                   for v in values):
            return values
        path = f"uns/{column}_categories"
        if self._object(path, self._VALUE_ROOTS) is None:
            return values
        categories = self.values(path)
        if not categories or not all(
                isinstance(c, str) for c in categories):
            return values
        if any(int(v) < -1 or int(v) >= len(categories) for v in values):
            return values
        return [categories[int(v)] if int(v) >= 0 else "" for v in values]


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
            not_read=["X values", "raw values", "layers values", "obsm values", "obsp values", "uns values not named as a metadata column", "unselected obs columns", "unselected var columns"],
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
            if len(fields) > MAX_CSV_COLUMNS or sum(
                    len(name.encode("utf-8")) for name in fields
            ) > MAX_CSV_HEADER_BYTES:
                raise ManifestBuildError(
                    "CSV artifact exceeds the column or header byte cap")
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
            retained_bytes = sum(
                len(name.encode("utf-8")) for name in fields)
            retained_elements = len(fields)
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
                        value = row.get(name) or ""
                        retained_bytes += len(value.encode("utf-8"))
                        retained_elements += 1
                        if retained_bytes > MAX_TOTAL_METADATA_BYTES or (
                                retained_elements
                                > MAX_TOTAL_METADATA_ELEMENTS):
                            raise ManifestBuildError(
                                "selected CSV metadata exceeds the "
                                "cumulative metadata cap")
                        columns[role].append(value)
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


def _npy_header(handle: Any, member_size: int) -> tuple[tuple[int, ...], str, int]:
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
    return tuple(int(value) for value in shape), str(header["descr"]), header_start + header_length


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
    dtypes: dict[str, str] = {}
    member_sizes: dict[str, int] = {}
    try:
        with zipfile.ZipFile(path) as archive:
            infos = archive.infolist()
            if len(infos) > MAX_NPZ_MEMBERS:
                raise ManifestBuildError(
                    f"NPZ artifact exceeds the {MAX_NPZ_MEMBERS} member cap")
            member_names = [info.filename for info in infos]
            if sum(len(name.encode("utf-8")) for name in member_names) > MAX_NPZ_MEMBER_NAME_BYTES:
                raise ManifestBuildError(
                    "NPZ artifact member names exceed the byte cap")
            if len(set(member_names)) != len(member_names):
                raise ManifestBuildError(
                    "NPZ artifact has duplicate members. Refusing to "
                    "choose between two arrays with one name.")
            total_header_bytes = 0
            for info in infos:
                if not info.filename.endswith(".npy"):
                    continue
                name = info.filename[:-4]
                if not name or "/" in name:
                    raise ManifestBuildError("NPZ member name is not a plain array name")
                with archive.open(info) as handle:
                    shapes[name], dtype_descr, header_bytes = _npy_header(
                        handle, info.file_size)
                    dtypes[name] = dtype_descr
                total_header_bytes += header_bytes
                if total_header_bytes > MAX_NPZ_TOTAL_HEADER_BYTES:
                    raise ManifestBuildError(
                        "NPZ artifact headers exceed the cumulative byte cap")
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
    total_selected_elements = 0
    total_selected_bytes = 0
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
                total_selected_elements += elements
                total_selected_bytes += member_sizes[key]
                if total_selected_elements > MAX_TOTAL_METADATA_ELEMENTS or total_selected_bytes > MAX_TOTAL_METADATA_BYTES:
                    raise ManifestBuildError(
                        "selected NPZ metadata exceeds the cumulative cap")
                try:
                    dtype = np.dtype(dtypes[key])
                except (TypeError, ValueError) as error:
                    raise ManifestBuildError(
                        f"NPZ metadata array {key!r} has an unsupported dtype") from error
                if dtype.hasobject:
                    raise ManifestBuildError(
                        f"NPZ metadata array {key!r} uses object dtype; "
                        "rewrite string metadata as fixed-width Unicode "
                        "(for example dtype='<U...') because CellBoundary "
                        "never enables pickle loading")
                values[role] = _decode_hdf5_values(bundle[key])
                total_selected_bytes += sum(
                    len(value.encode("utf-8"))
                    if isinstance(value, str)
                    else len(value) if isinstance(value, bytes) else 0
                    for value in values[role] or [])
                if total_selected_bytes > MAX_TOTAL_METADATA_BYTES:
                    raise ManifestBuildError(
                        "selected NPZ metadata exceeds the cumulative cap")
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
    if rows * max(len(selected), 1) > MAX_TOTAL_METADATA_ELEMENTS:
        raise ManifestBuildError(
            "selected parquet metadata exceeds the cumulative element cap")
    # Bound selected columns by their recorded uncompressed size
    # before pyarrow materialises them. Footer parsing itself is
    # pyarrow work on the file as supplied and cannot be capped here.
    try:
        uncompressed = 0
        metadata = parquet.metadata
        for group_index in range(metadata.num_row_groups):
            group = metadata.row_group(group_index)
            for column_index in range(group.num_columns):
                column = group.column(column_index)
                if column.path_in_schema in selected:
                    uncompressed += int(column.total_uncompressed_size)
        if uncompressed > MAX_TOTAL_METADATA_BYTES:
            raise ManifestBuildError(
                "selected parquet metadata exceeds the cumulative byte cap")
    except ManifestBuildError:
        raise
    except Exception as error:
        # Fail closed. If the recorded uncompressed size cannot
        # be established, the byte cap cannot be enforced before
        # pyarrow materialises the columns.
        raise ManifestBuildError(
            "parquet selected column size could not be established, "
            "so the metadata byte cap cannot be enforced") from error
    table = parquet.read(columns=selected) if selected else None
    raw_columns = (
        {name: table.column(name).to_pylist() for name in selected}
        if table is not None else {})
    if sum(
            len(value.encode("utf-8")) if isinstance(value, str)
            else len(value) if isinstance(value, bytes) else 0
            for values in raw_columns.values() for value in values
    ) > MAX_TOTAL_METADATA_BYTES:
        raise ManifestBuildError(
            "selected parquet metadata exceeds the cumulative byte cap")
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
    raise ManifestBuildError(
        "unsupported artifact format. Supported formats are "
        "h5ad csv npz parquet.")


def _file_sha256(path: Path) -> str:
    try:
        return sha256_file(path)
    except (OSError, ValueError) as error:
        raise ManifestBuildError(
            "a supplied local file could not be read for hashing") from error


def build_manifest(path: str | Path, options: BuilderOptions | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Return a manifest and a build record. No network access is used."""
    options = options or BuilderOptions()
    if options.evidence_sidecar:
        # Sidecar values fill options the caller left unset. Unknown
        # sidecar keys are an error, not silently dropped evidence.
        # dataclasses.replace, not copy.copy. Copying goes through
        # pickling, which deliberately regenerates the hash key and
        # would split one bundle into two donor namespaces.
        updates = {}
        for name, value in options.evidence_sidecar.items():
            if name not in BuilderOptions.__dataclass_fields__ or name in (
                    "evidence_sidecar", "hash_key"):
                raise ManifestBuildError(
                    "unknown evidence sidecar field. Field names "
                    "must be BuilderOptions fields.")
            if getattr(options, name) is None:
                updates[name] = value
        options = replace(options, **updates)
    if options.identity_mode not in {"hashed", "raw", "omit"}:
        raise ManifestBuildError("identity mode must be hashed raw or omit")
    if options.identity_mode == "raw" and (
            options.redact_genes_and_labels
            or options.redact_source_identity):
        raise ManifestBuildError(
            "raw identity mode cannot be combined with redaction. "
            "Raw mode writes real cell, donor and batch identifiers.")
    if options.evidence_created_at is not None:
        # A creation time is a timestamp, not free text. Refusing a
        # value that is not one keeps an arbitrary supplied string
        # out of provenance in plain and redacted exports alike.
        from datetime import datetime as _datetime

        _created = options.evidence_created_at
        try:
            _parsed = _datetime.fromisoformat(
                _created[:-1] + "+00:00"
                if isinstance(_created, str)
                and _created.endswith(("Z", "z")) else _created)
        except (TypeError, ValueError):
            _parsed = None
        if _parsed is None or _parsed.tzinfo is None:
            raise ManifestBuildError(
                "evidence created at must be an ISO 8601 timestamp "
                "with timezone")
    source = Path(path)
    if not source.is_file():
        raise ManifestBuildError("artifact file not found")
    data = _extract(source, options)
    key = options.hash_key
    redacted = options.redact_source_identity or options.redact_genes_and_labels
    # Supplied strings are tokenised in redacted mode, not only
    # gene and label strings. A sidecar can carry a secret in any
    # free text field, and the manifests sit beside the redacted
    # report in an auto bundle. Recognised enum values are kept,
    # because the gates judge them and they carry no identity. A
    # supplied value outside the enum is tokenised and the gate
    # then stays UNKNOWN, which is the honest result.
    _enum_values = {
        "train_only", "reference_only", "frozen_external",
        "not_applicable", "all_cells", "train_and_test",
        "candidate_cohort", "evaluation_donors", "unknown",
        "confirmed_overlap", "evidence_no_overlap", "no_pretraining",
        "potential_overlap", "none", "same_cells", "same_donor",
        "same_study", "near_duplicate_library",
        "same_consortium_tissue", "measured_after_vocabulary_mapping",
        "upper_bound_pre_vocabulary", "exposure_only",
        "no_truncation_possible", "cross_batch", "within_cohort",
        "raw_counts", "normalized_counts", "log1p_normalized",
        "scaled", "rank_value_encoding", "quantile_binned_log1p",
        "other_documented", "threshold", "accession_list_comparison",
        "corpus_manifest_search", "donor_identifier_comparison",
        "study_accession_comparison", "gene_dropout_resampling",
        "count_downsampling", "sequencing_depth_downsampling",
        "cell_order_permutation", "gene_order_permutation",
        "deterministic_rerun", "exact_rerun",
        "preprocessing", "feature_selection", "integration",
        "clustering", "labels", "head", "calibration", "thresholds",
        "panel_detected_genes", "transcriptome_detected_genes",
        "measured_embedding_norm", "measured_coordinate_range",
        "probability_scale", "recorded_donor_identifier_column",
        "recorded donor identifier column", "study_donor_registry",
        "biobank_donor_identifier",
        "genotype_verified_donor_identity",
        "site_donor_registry_with_shared_namespace",
    }

    def _tok(value: Any) -> Any:
        return (_redacted_token(value, key)
                if redacted and isinstance(value, str) else value)

    def _tok_enum(value: Any) -> Any:
        return value if value in _enum_values else _tok(value)

    def _scrub_supplied(value: Any) -> Any:
        if not redacted:
            return copy.deepcopy(value)
        if isinstance(value, Mapping):
            return {
                (name if name in _enum_values or (
                    isinstance(name, str) and (
                        re.fullmatch(r"[0-9a-fA-F]{64}", name)
                        or (re.fullmatch(r"[a-z][a-z0-9_]*", name)
                            and name in _SUPPLIED_FIELD_NAMES)))
                 else _redacted_token(name, key)): _scrub_supplied(item)
                for name, item in value.items()}
        if isinstance(value, (list, tuple)):
            return [_scrub_supplied(item) for item in value]
        if isinstance(value, str):
            if value in _enum_values:
                return value
            if re.fullmatch(r"[0-9a-fA-F]{64}", value):
                return value
            if re.fullmatch(r"\d{4}-\d{2}-\d{2}", value):
                return value
            return _redacted_token(value, key)
        return value

    created_at = options.evidence_created_at or utc_now_iso()
    source_label = _redacted_token(source.name, key) if options.redact_source_identity else source.name
    # A supplied artifact kind outside the known kinds is a supplied
    # string. Tokenise it in redacted mode like every other supplied
    # string, so it cannot carry a secret into a shareable bundle.
    artifact_kind_label = (
        data.artifact_kind
        if data.artifact_kind in {
            "embedding", "probabilities", "expression_matrix"}
        else _tok(data.artifact_kind))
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
        "pretraining_overlap": {"status": _tok_enum(options.pretraining_status or "unknown")},
        "artifact": {"kind": artifact_kind_label, "shape": data.shape},
        "provenance": {
            "source_refs": [f"local file {source_label} metadata only"],
            "created_at": created_at,
            "source_identity": source_identity,
            "software_name": "cellboundary.manifest_builder",
            "software_version": BUILDER_VERSION,
            "dataset_id": dataset_identity,
            "checkpoint_id": checkpoint_identity,
        },
        "evidence_refs": [
            options.evidence_ref
            if options.evidence_ref in {
                "auto_manifest_build_record.json", "inspect_record.json"}
            else _tok(options.evidence_ref)],
        "gate_evidence": {},
        # Supplied records are filtered to known provenance fields.
        # Unknown fields are never copied into a manifest, and every
        # identity string is tokenised in redacted mode.
        "evidence_provenance": [
            {
                name: (
                    _redacted_token(value, key)
                    if redacted
                    and name in {
                        "ref", "source_identity", "dataset_id",
                        "checkpoint_id", "software_name",
                        "software_version", "media_type",
                        "evidence_id", "subject_id"}
                    and isinstance(value, str)
                    else value)
                for name, value in dict(record).items()
                if name in {
                    "schema_version", "ref", "sha256", "created_at",
                    "source_identity", "software_name",
                    "software_version", "dataset_id", "checkpoint_id",
                    "digest_origin", "media_type", "side",
                    "evidence_id", "kind", "subject_id"}
                and isinstance(value, (str, type(None)))
            }
            for record in options.evidence_records
        ],
    }
    for field_name, value in (
        ("id", options.dataset_id), ("version", options.dataset_version),
        ("organism", options.organism), ("provenance", options.dataset_provenance),
        ("assay", options.assay), ("chemistry", options.chemistry),
        ("tissue", options.tissue), ("accession", options.accession),
        ("study_accession", options.study_accession),
        ("taxon_id", options.taxon_id), ("genome_build", options.genome_build),
        ("release_date", options.dataset_release_date),
    ):
        if value:
            # A known organism name is not identifying and must stay
            # comparable with the checkpoint contract. Tokenising it
            # made a redacted human cohort read as an organism
            # mismatch against a human contract. Free text organism
            # values still tokenise.
            manifest["dataset"][field_name] = (
                value if isinstance(value, str) and (
                    (field_name == "taxon_id"
                     and re.fullmatch(r"NCBITaxon:\d+", value))
                    or (field_name == "release_date"
                        and re.fullmatch(r"\d{4}-\d{2}-\d{2}", value))
                    or (field_name == "organism"
                        and " ".join(value.strip().casefold().split())
                        in {"human", "homo sapiens", "mouse",
                            "mus musculus"}))
                else _tok(value))
    if options.median_genes_per_cell_basis:
        manifest["dataset"]["median_genes_per_cell_basis"] = _tok_enum(
            options.median_genes_per_cell_basis)
    if options.median_genes_per_cell is not None:
        manifest["dataset"]["median_genes_per_cell"] = options.median_genes_per_cell
    elif data.genes_per_cell:
        ordered = sorted(data.genes_per_cell)
        middle = len(ordered) // 2
        manifest["dataset"]["median_genes_per_cell"] = (
            ordered[middle] if len(ordered) % 2
            else (ordered[middle - 1] + ordered[middle]) / 2)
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
            if data.labels is not None:
                # Partition by label counts are derived from the
                # partition and label columns already read, with
                # the same partition and label token rules.
                table: dict[str, dict[str, int]] = {}
                for name in sorted(set(data.partition_values)):
                    partition_key = (
                        _hash_value(key, "partition", name)
                        if options.identity_mode == "hashed"
                        and name not in {
                            "train", "test", "validation", "val", "dev",
                            "development", "holdout", "eval",
                            "evaluation", "calibration",
                        }
                        else name)
                    counts = Counter(
                        _hash_value(key, "label", label)
                        if options.redact_genes_and_labels else label
                        for partition, label in zip(
                            data.partition_values, data.labels)
                        if partition == name)
                    table[partition_key] = dict(sorted(counts.items()))
                manifest["cells"]["partition_by_label"] = table
    if options.fit_scope:
        manifest["cells"]["fit_scope"] = _scrub_supplied(options.fit_scope)
    if options.fit_scope_reasons:
        manifest["cells"]["fit_scope_reasons"] = _scrub_supplied(
            options.fit_scope_reasons)
    if data.donor_ids is not None and options.identity_mode != "omit":
        # The builder read a named donor column, so the basis is a
        # fact about the build, not a claim supplied after the fact.
        manifest["cells"]["donor_identity_basis"] = _tok(
            options.donor_identity_basis
            or "recorded donor identifier column")
        if options.donor_identity_namespace:
            manifest["cells"]["donor_identity_namespace"] = (
                _redacted_token(options.donor_identity_namespace, key)
                if redacted
                else options.donor_identity_namespace)
        elif options.identity_mode == "hashed":
            # Tokens from separate builds use different keys and must
            # not read as one namespace. A digest of the bundle key
            # names the namespace without exporting the key. Manifests
            # built in one bundle share it, separate builds do not.
            manifest["cells"]["donor_identity_namespace"] = (
                "builder-hmac-" + hashlib.sha256(key).hexdigest()[:16])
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
    # Blank gene identifiers stay in genes.ids as found. The gene
    # vocabulary gate fails on them by name, and a descriptive
    # unresolved entry per blank feature keeps the count visible
    # even when redaction hashes the identifier itself into a
    # token. The position is feature metadata, not an identifier.
    blank_gene_entries = [
        f"blank gene identifier at feature position {position}"
        for position, gene in enumerate(data.gene_ids)
        if not str(gene).strip()
    ]
    if blank_gene_entries:
        gene_record["blank_gene_identifiers"] = len(blank_gene_entries)
    if options.gene_mapping:
        mapping = _load_gene_mapping(options.gene_mapping)
        mapped = [gene for gene in data.gene_ids if len(mapping.get(gene, set())) == 1]
        ambiguous = [gene for gene in data.gene_ids if len(mapping.get(gene, set())) > 1]
        unmapped = [gene for gene in data.gene_ids
                    if gene not in mapping and str(gene).strip()]
        manifest["genes"]["unresolved_mappings"] = (
            _hash_list(key, "gene", unmapped + ambiguous) if options.redact_genes_and_labels else unmapped + ambiguous
        ) + blank_gene_entries
        gene_record["mapping"] = {
            "source": _redacted_token(options.gene_mapping.name, key) if redacted else options.gene_mapping.name, "mapped": len(mapped),
            "unmapped": len(unmapped), "ambiguous": len(ambiguous),
            "ensembl_target_mismatches": sum(
                1 for gene in mapped if ENSEMBL_RE.match(gene) and next(iter(mapping[gene])) != gene
            ),
        }
    elif blank_gene_entries:
        manifest["genes"]["unresolved_mappings"] = blank_gene_entries
    for field_name, value in (
        ("panel_provenance", options.panel_provenance),
        ("panel_selection_scope", options.panel_selection_scope),
        ("marker_coverage_fraction", options.marker_coverage_fraction),
        ("marker_coverage_numerator", options.marker_coverage_numerator),
        ("marker_coverage_denominator", options.marker_coverage_denominator),
        ("expressed_coverage_fraction", options.expressed_coverage_fraction),
        ("expressed_coverage_numerator", options.expressed_coverage_numerator),
        ("expressed_coverage_denominator", options.expressed_coverage_denominator),
        ("marker_universe_size", options.marker_universe_size),
        ("expressed_universe_size", options.expressed_universe_size),
        ("min_candidate_coverage_fraction", options.min_candidate_coverage_fraction),
        ("min_reference_coverage_fraction", options.min_reference_coverage_fraction),
        ("min_marker_coverage_fraction", options.min_marker_coverage_fraction),
        ("min_expressed_coverage_fraction", options.min_expressed_coverage_fraction),
        ("unmatched_policy", options.unmatched_policy),
    ):
        if value is not None:
            manifest["genes"][field_name] = (
                _tok_enum(value)
                if field_name == "panel_selection_scope"
                else _tok(value))
    vocabulary = data.label_vocabulary
    if vocabulary is None and data.labels is not None:
        vocabulary = sorted(set(data.labels))
    if artifact_kind_label == "probabilities" and data.labels is not None and vocabulary:
        observed_labels = set(data.labels)
        vocabulary_set = set(vocabulary)
        unlisted_labels = sorted(observed_labels - vocabulary_set)
        allowed_unlisted = set(options.unlisted_labels or ())
        unexpected = [label for label in unlisted_labels if label not in allowed_unlisted]
        if unexpected:
            preview = ", ".join(repr(label) for label in unexpected[:5])
            suffix = "" if len(unexpected) <= 5 else ", ..."
            raise ManifestBuildError(
                "probability artifact labels are not in label_vocabulary: "
                f"{preview}{suffix}. Store predicted labels using the declared "
                "vocabulary, or explicitly record these labels as unlisted.")
    if vocabulary:
        manifest["labels"]["vocabulary"] = _hash_list(key, "label", vocabulary) if options.redact_genes_and_labels else list(vocabulary)
    if options.label_mapping_version:
        manifest["labels"]["mapping_version"] = (
            _redacted_token(options.label_mapping_version, key)
            if options.redact_source_identity else options.label_mapping_version)
    if options.label_definitions:
        if not options.label_definitions.is_file():
            raise ManifestBuildError("label definitions file could not be read")
        try:
            with options.label_definitions.open("rb") as handle:
                raw_definitions = handle.read(MAX_LABEL_DEFINITIONS_BYTES + 1)
        except OSError as error:
            raise ManifestBuildError("label definitions file could not be read") from error
        if len(raw_definitions) > MAX_LABEL_DEFINITIONS_BYTES:
            raise ManifestBuildError(
                f"label definitions file exceeds the {MAX_LABEL_DEFINITIONS_BYTES} byte cap")
        def _reject_duplicate_label_keys(pairs):
            data = {}
            for name, value in pairs:
                if name in data:
                    raise ValueError("duplicate label definition key")
                data[name] = value
            return data

        def _reject_label_constant(value):
            raise ValueError("non standard JSON constant")

        try:
            definitions = json.loads(
                raw_definitions.decode("utf-8"),
                object_pairs_hook=_reject_duplicate_label_keys,
                parse_constant=_reject_label_constant)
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
    if data.labels is not None and vocabulary:
        # Per label counts are derived from the label column the
        # builder already read.
        label_counts = Counter(data.labels)
        if options.redact_genes_and_labels:
            manifest["labels"]["counts"] = {
                _hash_value(key, "label", name): label_counts.get(name, 0)
                for name in vocabulary}
        else:
            manifest["labels"]["counts"] = {
                name: label_counts.get(name, 0) for name in vocabulary}
    if options.ontology_ids:
        manifest["labels"]["ontology_ids"] = (
            {_hash_value(key, "label", name): _tok(value)
             for name, value in options.ontology_ids.items()}
            if redacted
            else dict(options.ontology_ids))
    if options.annotation_provenance:
        manifest["labels"]["annotation_provenance"] = _tok(
            options.annotation_provenance)
    if options.excluded_labels is not None:
        manifest["labels"]["excluded"] = [
            _hash_value(key, "label", value) if redacted else value
            for value in options.excluded_labels]
    if options.unlisted_labels is not None:
        manifest["labels"]["unlisted"] = [
            _hash_value(key, "label", value) if redacted else value
            for value in options.unlisted_labels]
    if options.excluded_scope:
        manifest["labels"]["excluded_scope"] = _tok_enum(
            options.excluded_scope)
    if options.label_mapping:
        manifest["labels"]["label_mapping"] = (
            {_hash_value(key, "label", name):
             _hash_value(key, "label", value)
             for name, value in options.label_mapping.items()}
            if redacted else dict(options.label_mapping))
    def _tokenise_breakdown_keys(record):
        # Supplied harm breakdowns name raw donors, batches and
        # labels. Hash those keys with the same domains as the
        # identity and vocabulary tables, or the breakdowns would
        # name donors, batches and labels the manifest does not
        # record, and would not match the recorded tables. The
        # scrub after this tokenises every other supplied string
        # and keeps the hashed keys and field names.
        record = dict(record)
        fields = []
        if options.identity_mode in {"hashed", "omit"}:
            fields += [
                ("accepted_error_counts_by_donor", "donor"),
                ("accepted_counts_by_donor", "donor"),
                ("flip_counts_by_donor", "donor"),
                ("truncated_counts_by_donor", "donor"),
                ("accepted_error_counts_by_batch", "batch"),
                ("accepted_counts_by_batch", "batch"),
                ("flip_counts_by_batch", "batch"),
                ("truncated_counts_by_batch", "batch")]
        if options.redact_genes_and_labels:
            fields += [
                ("accepted_error_counts_by_label", "label"),
                ("accepted_counts_by_label", "label"),
                ("flip_counts_by_label", "label"),
                ("truncated_counts_by_label", "label")]
        for field, domain in fields:
            value = record.get(field)
            if isinstance(value, Mapping):
                record[field] = {
                    _hash_value(key, domain, name): count
                    for name, count in value.items()}
        return record
    if options.rejection:
        manifest["labels"]["rejection"] = _scrub_supplied(
            _tokenise_breakdown_keys(options.rejection))
    if options.input_scale:
        manifest["preprocessing"]["input_scale"] = _tok_enum(
            options.input_scale)
    if options.scale_detail:
        manifest["preprocessing"]["scale_detail"] = _tok(options.scale_detail)
    if options.preprocessing_parameters:
        manifest["preprocessing"]["parameters"] = _scrub_supplied(
            options.preprocessing_parameters)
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
    if options.model_label_vocabulary:
        manifest["model"]["label_vocabulary"] = (
            _hash_list(key, "label", list(options.model_label_vocabulary))
            if redacted else list(options.model_label_vocabulary))
    if options.truncation_record:
        # A measured truncation record supplied by the caller replaces
        # the upper bound exposure count. The gate judges it as
        # recorded, including its basis.
        manifest["truncation"] = _scrub_supplied(
            _tokenise_breakdown_keys(options.truncation_record))
    elif options.sequence_limit is not None and data.genes_per_cell is not None:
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
        if options.checkpoint_vocabulary_genes is not None and data.gene_ids:
            unmatched = len(set(data.gene_ids)
                            - set(options.checkpoint_vocabulary_genes))
            manifest["truncation"]["unmatched_panel_genes"] = unmatched
            manifest["truncation"]["truncated_cells_lower_bound"] = sum(
                value - unmatched > options.sequence_limit
                for value in data.genes_per_cell)
    if data.batch_values is not None and data.group_values is not None:
        def _batch_table(values, domain, redact_values):
            table: dict[str, Counter[str]] = defaultdict(Counter)
            for batch, value in zip(data.batch_values, values):
                batch_key = _hash_value(key, "batch", batch) if options.identity_mode in {"hashed", "omit"} else batch
                value_key = _hash_value(key, domain, value) if redact_values else str(value)
                table[batch_key][value_key] += 1
            return {name: dict(sorted(groups.items()))
                    for name, groups in sorted(table.items())}
        manifest["batch"] = {
            "batch_by_group": _batch_table(
                data.group_values, "label", options.redact_genes_and_labels),
            "batch_field": (
                _redacted_token(options.batch_column, key) if redacted else options.batch_column),
            "group_field": (
                _redacted_token(options.group_column or options.label_column, key)
                if redacted else options.group_column or options.label_column),
            # Naming a batch and group column for a transfer check is
            # a cross batch claim unless the caller says otherwise.
            "claim_scope": _tok_enum(options.batch_claim_scope or "cross_batch"),
        }
        if data.labels is not None:
            manifest["batch"]["batch_by_label"] = _batch_table(
                data.labels, "label", options.redact_genes_and_labels)
        if data.donor_ids is not None and options.identity_mode != "omit":
            # Omit mode leaves donor identifiers out. A per donor
            # batch table would export the same hashed donor under
            # each batch and keep the linkage omit promises to drop.
            manifest["batch"]["batch_by_donor"] = _batch_table(
                data.donor_ids, "donor",
                options.identity_mode in {"hashed", "omit"})
        if data.labels is not None:
            three_way: dict[str, dict[str, Counter[str]]] = defaultdict(
                lambda: defaultdict(Counter))
            for batch, label, group in zip(
                    data.batch_values, data.labels, data.group_values):
                batch_key = (
                    _hash_value(key, "batch", batch)
                    if options.identity_mode in {"hashed", "omit"}
                    else batch)
                label_key = (
                    _hash_value(key, "label", label)
                    if options.redact_genes_and_labels else str(label))
                group_key = (
                    _hash_value(key, "label", group)
                    if options.redact_genes_and_labels else str(group))
                three_way[batch_key][label_key][group_key] += 1
            manifest["batch"]["batch_by_label_by_group"] = {
                batch: {
                    label: dict(sorted(groups.items()))
                    for label, groups in sorted(labels.items())}
                for batch, labels in sorted(three_way.items())}
    if options.pretraining_record:
        record = _scrub_supplied(options.pretraining_record)
        comparison = record.get("donor_comparison")
        if isinstance(comparison, Mapping):
            comparison = dict(comparison)
            # The namespace is a fact about this build. Fill it from
            # the manifest when the supplied comparison omits it,
            # after scrubbing, so the filled value matches the
            # namespace recorded in cells exactly.
            namespace = manifest["cells"].get("donor_identity_namespace")
            if namespace and not comparison.get(
                    "donor_identity_namespace"):
                comparison["donor_identity_namespace"] = namespace
            record["donor_comparison"] = comparison
        manifest["pretraining_overlap"].update(record)
    if options.stability_record:
        manifest["stability"] = _scrub_supplied(
            _tokenise_breakdown_keys(options.stability_record))
    if options.pretraining_evidence:
        manifest["pretraining_overlap"]["evidence_refs"] = [{
            # Name only. An absolute path echoes a local username
            # and directory layout into a shared manifest.
            "ref": _redacted_token(options.pretraining_evidence.name, key) if redacted else options.pretraining_evidence.name,
            "sha256": _file_sha256(options.pretraining_evidence),
        }]
    # Provenance is recorded only for local files this builder hashed.
    # The source artifact itself is not hashed because hashing an h5ad
    # would read count matrix bytes outside the metadata boundary.
    def _record_for(path_value: Path | None, ref: str | None = None,
                    kind: str | None = None) -> None:
        if path_value is None:
            return
        record_ref = ref or path_value.name
        if redacted:
            record_ref = _redacted_token(record_ref, key)
        claims = None
        if kind == "checkpoint_file":
            claims = {"checkpoint_sha256": _file_sha256(path_value)}
        elif kind == "pretraining_overlap" and not redacted:
            # Claims derived from the manifest, so deleting them
            # cannot make irrelevant evidence verify. In redacted
            # mode the accession strings are tokenised in the
            # manifest and cannot be claimed in plain text, so
            # redacted pretraining evidence stays UNVERIFIED.
            pretraining = manifest.get("pretraining_overlap", {})
            derived = {}
            checked = pretraining.get("accessions_checked")
            if isinstance(checked, list) and checked:
                derived["accession_ids"] = list(checked)
            if pretraining.get("overlap_level"):
                derived["overlap_level"] = pretraining["overlap_level"]
            checkpoint_digest = manifest.get("model", {}).get(
                "checkpoint_sha256")
            if checkpoint_digest:
                derived["checkpoint_sha256"] = checkpoint_digest
            claims = derived or None
        manifest["evidence_provenance"].append(make_provenance_record(
            record_ref,
            path=path_value,
            created_at=created_at,
            source_identity=source_identity,
            software_name="cellboundary.manifest_builder",
            software_version=BUILDER_VERSION,
            dataset_id=dataset_identity,
            checkpoint_id=checkpoint_identity or (manifest["model"].get("checkpoint_sha256") if isinstance(manifest.get("model"), Mapping) else None),
            evidence_id=record_ref,
            kind=kind,
            claims=claims,
        ))
    _record_for(options.gene_mapping, kind="gene_mapping")
    _record_for(options.label_definitions, kind="label_definitions")
    _record_for(options.checkpoint_file, kind="checkpoint_file")
    if options.pretraining_evidence:
        _record_for(options.pretraining_evidence,
                    ref=options.pretraining_evidence.name,
                    kind="pretraining_overlap")
    # Evidence is claimed only for facts this builder derived or the
    # caller supplied through options or the sidecar. The build record
    # is the evidence file. Its provenance still has to verify before
    # any gate can PASS.
    evidence = list(manifest["evidence_refs"])
    manifest["gate_evidence"]["artifact_compatibility"] = evidence
    if manifest["cells"].get("ids") and manifest["cells"].get("donor_ids"):
        manifest["gate_evidence"]["cell_identity"] = evidence
    if data.gene_ids and (options.gene_mapping or options.panel_provenance):
        manifest["gate_evidence"]["gene_vocabulary"] = evidence
    if manifest["cells"].get("partitions"):
        manifest["gate_evidence"]["donor_leakage"] = evidence
    if manifest.get("batch"):
        manifest["gate_evidence"]["batch_confounders"] = evidence
    if manifest.get("truncation"):
        manifest["gate_evidence"]["truncation"] = evidence
    if options.assay and options.taxon_id:
        manifest["gate_evidence"]["manifest_completeness"] = evidence
    if options.input_scale and options.preprocessing_steps:
        manifest["gate_evidence"]["input_scale"] = evidence
    if manifest["model"].get("checkpoint_sha256"):
        manifest["gate_evidence"]["checkpoint"] = evidence
    if options.ontology_ids and options.annotation_provenance:
        manifest["gate_evidence"]["label_compatibility"] = evidence
    if options.rejection:
        manifest["gate_evidence"]["label_rejection"] = evidence
    if options.pretraining_record or options.pretraining_evidence:
        manifest["gate_evidence"]["pretraining_overlap"] = evidence
    if options.stability_record:
        manifest["gate_evidence"]["stability"] = evidence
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
        ("stability", bool(options.stability_record)),
        ("dataset context", bool(options.assay and options.taxon_id)),
        ("fit scope", bool(options.fit_scope)),
        ("panel coverage", all(value is not None for value in (
            options.marker_coverage_fraction,
            options.marker_coverage_numerator,
            options.marker_coverage_denominator,
            options.expressed_coverage_fraction,
            options.expressed_coverage_numerator,
            options.expressed_coverage_denominator,
            options.min_marker_coverage_fraction,
            options.min_expressed_coverage_fraction,
            options.min_candidate_coverage_fraction,
            options.min_reference_coverage_fraction))),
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
        "artifact_kind": artifact_kind_label,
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
        # Which evidence each derived field came from. The build
        # record is the evidence file for builder derived fields.
        # Supplied files name themselves by evidence_id.
        "field_sources": {
            field: options.evidence_ref
            for field in (
                "cells.ids", "cells.donor_ids", "cells.partitions",
                "genes.ids", "labels.vocabulary", "labels.counts",
                "batch.batch_by_group", "truncation.truncated_cells",
                "artifact.shape")
        } | {
            f"evidence.{record_item['kind']}": record_item["evidence_id"]
            for record_item in manifest["evidence_provenance"]
            if record_item.get("kind") and record_item.get("evidence_id")
        },
        "pass_scope": PASS_SCOPE,
        "verified_scope": VERIFIED_SCOPE,
        "compatible_scope": COMPATIBLE_SCOPE,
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
    Known statuses, known reason codes, timestamps, counts and
    digests are retained so the redacted report still validates.
    Retained fields are checked against their known vocabularies.
    A value outside the vocabulary, including a secret placed in a
    known field such as operation or a reason code, is tokenised
    rather than retained. Retained digests
    are a confirmation oracle for a reader who already holds a
    candidate manifest or evidence file. Free text fields such as
    warnings and corrective actions are retained only when they
    match a known template exactly. Anything else is tokenised
    whole, because a secret that appears only in that field was
    never collected for scrubbing. Fields this function does not
    recognise are stripped
    rather than passed through, so a future report field cannot leak
    by being added to the report before it is added here.
    """
    redacted = copy.deepcopy(dict(report))
    key = hash_key if hash_key is not None else secrets.token_bytes(32)

    def token(value: Any) -> str:
        return _redacted_token(value, key)

    sensitive_numbers: set[Any] = set()

    def scrub(value: Any, field_name: Any = None) -> Any:
        if isinstance(value, Mapping):
            return {
                _hash_value(key, "redacted-field", name)[:32]: scrub(item, name)
                for name, item in value.items()
            }
        if isinstance(value, list):
            return [scrub(item, field_name) for item in value]
        if isinstance(value, str):
            return token(value)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            # A numeric identifier under an identifier field is
            # tokenised. Plain counts under other fields are retained,
            # because a count is not an identifier.
            name_text = str(field_name or "").casefold()
            if value in sensitive_numbers or any(
                    hint in name_text for hint in (
                        "donor", "cell_id", "batch_id", "partition_id",
                        "subject", "patient", "sample_id", "identifier")):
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

    def collect_numbers(value: Any, field_name: Any = None) -> None:
        if isinstance(value, Mapping):
            for name, item in value.items():
                collect_numbers(item, name)
        elif isinstance(value, list):
            for item in value:
                collect_numbers(item, field_name)
        elif isinstance(value, (int, float)) and not isinstance(value, bool):
            name_text = str(field_name or "").casefold()
            if any(hint in name_text for hint in (
                    "donor", "cell_id", "batch_id", "partition_id",
                    "subject", "patient", "sample_id", "identifier",
                    "artifact_id", "dataset_id", "checkpoint_id")):
                sensitive_numbers.add(value)

    collect(redacted.get("inputs"))
    collect(redacted.get("identities"))
    collect_numbers(redacted.get("inputs"))
    collect_numbers(redacted.get("identities"))
    for gate in redacted.get("gates", []):
        if isinstance(gate, dict):
            collect_numbers(gate.get("details"))
    quality_for_collect = redacted.get("report_quality")
    if isinstance(quality_for_collect, dict):
        collect(quality_for_collect.get("dataset_identities"))
        collect(quality_for_collect.get("checkpoint_identities"))
        collect(quality_for_collect.get("migration"))
    collect(redacted.get("operation"))
    collect(redacted.get("run_id"))
    checkpoint_for_collect = redacted.get("checkpoint_compatibility")
    if isinstance(checkpoint_for_collect, dict):
        collect(checkpoint_for_collect.get("comparison_basis"))
        collect(checkpoint_for_collect.get("meaning"))
    # Known structural values are not secrets and must not be
    # scrubbed out of generic template text.
    sensitive.difference_update(structural_values)
    sensitive.difference_update(OPERATIONS)
    sensitive.difference_update(GATE_NAMES)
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
        "pass_scope", "verified_scope", "compatible_scope",
    }
    evidence_item_fields = {
        "ref", "status", "verification_basis", "reason_codes",
        "expected_sha256", "observed_sha256",
        "missing_provenance_fields", "provenance", "corrective_actions",
        "content_check",
    }
    provenance_fields = {
        "schema_version", "ref", "sha256", "created_at",
        "source_identity", "software_name", "software_version",
        "dataset_id", "checkpoint_id", "digest_origin", "media_type",
        "side", "evidence_id", "kind", "subject_id", "claims",
        "field_sources",
    }
    checkpoint_fields = {
        "schema_version", "status", "outcome", "checkpoint_id",
        "checks", "missing_information", "corrective_actions",
        "reason_codes", "vocabulary_overlap", "candidate_vocabulary",
        "checkpoint_vocabulary", "comparison_basis", "metadata_only",
        "downloads_used", "untrusted_code_executed", "weights_loaded",
        "meaning", "compatible_scope",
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

    # One combined pattern for every sensitive string, built
    # once. Scanning the text once per secret made redaction
    # quadratic in the number of collected strings.
    _scrub_patterns: list[tuple[Any, dict[str, str]]] = []
    _normalised_secrets: dict[str, str] = {}
    for secret in sensitive:
        normalised = unicodedata.normalize("NFKC", secret)
        if normalised:
            _normalised_secrets.setdefault(normalised.casefold(), secret)
    if _normalised_secrets:
        long_secrets = sorted(
            (name for name in _normalised_secrets if len(name) >= 4),
            key=len, reverse=True)
        short_secrets = sorted(
            (name for name in _normalised_secrets if len(name) < 4),
            key=len, reverse=True)
        if long_secrets:
            _scrub_patterns.append((
                re.compile(
                    "|".join(re.escape(name) for name in long_secrets),
                    re.IGNORECASE),
                _normalised_secrets))
        if short_secrets:
            _scrub_patterns.append((
                re.compile(
                    r"(?<![A-Za-z0-9])(?:"
                    + "|".join(re.escape(name) for name in short_secrets)
                    + r")(?![A-Za-z0-9])",
                    re.IGNORECASE),
                _normalised_secrets))

    def scrub_text(text: Any) -> Any:
        if not isinstance(text, str):
            return text
        result = unicodedata.normalize("NFKC", text)
        for pattern, lookup in _scrub_patterns:
            result = pattern.sub(
                lambda match: token(
                    lookup.get(match.group(0).casefold(),
                               match.group(0))),
                result)
        return result

    # Free text fields are templates. A value that is not a known
    # template is tokenised whole, because a secret that appears
    # only in that field was never collected for scrubbing.
    _known_warnings = {
        "Overall disposition does not conceal individual FAIL or UNKNOWN gates.",
        "Compatibility on recorded fields is not proof of biological validity.",
        "No numerical trust score is produced.",
        "SHA-256 proves integrity against the recorded digest, not truth of the contents.",
        "Report quality reason codes record any PASS blocked by evidence or checkpoint status.",
        "Legacy report migrated to schema 1.3 without inventing evidence provenance, checkpoint compatibility, identities, or timestamp.",
        "Synthetic tutorial fixture. Mechanics only. This report is not a biological cohort verdict and is not biological evidence.",
    }
    _warning_patterns = [
        re.compile(r"Evidence integrity is (?:VERIFIED|UNVERIFIED|MISSING|INVALID) on a (?:independent_recomputation|framework_generated|self_reported|none) basis\."),
        re.compile(r"Checkpoint compatibility is (?:COMPATIBLE|INCOMPATIBLE|UNKNOWN)\."),
        re.compile(r"Joint harm budget exceeded\. These harm fractions each sit above 80 percent of their materiality cap at once\. [a-z_, ]+\. Overall PASS is blocked until the combined burden is reduced or bounded by evidence\."),
        re.compile(r"Provenance cross check [A-Z_]+\. [A-Za-z0-9 ,.]+ PASS is capped at UNKNOWN until the provenance record agrees with the evidence list\."),
    ]
    _known_actions = {
        "Record complete evidence provenance with digest, creation time, source identity, software version, dataset identity, and checkpoint identity.",
        "Restore the referenced evidence file or rerun the report so the evidence set is complete.",
        "Treat the evidence as modified. Restore the original bytes or rerun and issue a new report.",
        "Verify the report against the evidence directory so digests are independently recomputed.",
        "Reference evidence by a path inside the evidence directory.",
        "Correct the provenance record from source evidence. Do not edit a digest to match changed bytes.",
        "Supply structured evidence. A JSON record with kind, subject_id, and measured values, or a recognised structured artifact such as a manifest, build record, checkpoint config, or vocabulary. Free text cannot support VERIFIED.",
        "Treat the evidence content as contradicting the recorded claims. Restore the original evidence or rerun and issue a new report with claims the evidence actually measures.",
        "Supply evidence that measures the manifest fields it supports, with recorded claims for those fields. Evidence measuring unrelated values cannot support PASS.",
        "Reduce the evidence set to the files the decision needs, or raise the hashing budget knowingly for large checkpoint files.",
        "Point every provenance field_sources entry at an evidence_id that exists in the evidence list, and keep evidence ids unique.",
        "Record gate evidence references from both artifacts with complete provenance inside the evidence base.",
        "Supply structured evidence measuring the fields this gate judges, with claims matching the manifest on each side.",
    }

    def scrub_warning(text: Any) -> Any:
        if not isinstance(text, str):
            return token(text) if text is not None else text
        scrubbed = scrub_text(text)
        if scrubbed in _known_warnings or any(
                pattern.fullmatch(scrubbed)
                for pattern in _warning_patterns):
            return scrubbed
        return token(text)

    def scrub_action(text: Any) -> Any:
        if not isinstance(text, str):
            return token(text) if text is not None else text
        scrubbed = scrub_text(text)
        return scrubbed if scrubbed in _known_actions else token(text)

    def scrub_template(text: Any, known: set[str]) -> Any:
        if not isinstance(text, str):
            return token(text) if text is not None else text
        scrubbed = scrub_text(text)
        return scrubbed if scrubbed in known else token(text)

    inputs = redacted.get("inputs")
    if isinstance(inputs, dict):
        for field in ("reference_artifact_id", "candidate_artifact_id"):
            if inputs.get(field) is not None:
                inputs[field] = token(inputs[field])
        hashes = inputs.get("input_hashes")
        if isinstance(hashes, dict):
            inputs["input_hashes"] = {
                (name if name in {"reference_manifest", "candidate_manifest"}
                 else token(name)): (
                     value if isinstance(value, str)
                     and re.fullmatch(r"[0-9a-fA-F]{64}", value)
                     else token(value))
                for name, value in hashes.items()
            }

    identities = redacted.get("identities")
    if isinstance(identities, dict):
        for identity in identities.values():
            if not isinstance(identity, dict):
                continue
            for field in ("artifact_id", "dataset_id", "dataset_version",
                          "organism", "checkpoint_id", "checkpoint_version"):
                if identity.get(field) is not None:
                    identity[field] = token(identity[field])
            checkpoint_digest = identity.get("checkpoint_sha256")
            if checkpoint_digest is not None and not (
                    isinstance(checkpoint_digest, str)
                    and re.fullmatch(r"[0-9a-fA-F]{64}", checkpoint_digest)):
                identity["checkpoint_sha256"] = token(checkpoint_digest)
            if identity.get("manifest_schema_version") not in (
                    None, "1.0", "1.1"):
                identity["manifest_schema_version"] = token(
                    identity["manifest_schema_version"])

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
            scrub_action(action) for action in gate.get("corrective_actions", [])]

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
                              "software_version", "media_type",
                              "evidence_id", "subject_id"):
                    if isinstance(provenance.get(field), str):
                        provenance[field] = token(provenance[field])
                if isinstance(provenance.get("claims"), dict):
                    provenance["claims"] = scrub(provenance["claims"])
                if isinstance(provenance.get("field_sources"), dict):
                    provenance["field_sources"] = scrub(
                        provenance["field_sources"])
            content_check = item.get("content_check")
            if isinstance(content_check, dict):
                item["content_check"] = {
                    name: (
                        [field if field in {
                            "checkpoint_sha256", "checkpoint_id",
                            "dataset_id", "vocabulary_size",
                            "donor_count", "cell_count", "label_set",
                            "label_count", "accession_ids", "gene_set",
                            "embedding_dimension", "sequence_limit",
                            "overall_disposition", "gate_count",
                            "mapping_rows", "overlap_level",
                            "truncated_cells", "total_cells",
                            "label_flip_cells", "replicates"}
                         else token(field) for field in value]
                        if name in ("measured_fields",
                                    "cross_checked_fields")
                        and isinstance(value, list)
                        else value if name in (
                            "subject_matches", "parsed")
                        and isinstance(value, (bool, type(None)))
                        else value if name == "kind"
                        and value in EVIDENCE_KINDS
                        else token(value) if value is not None else None)
                    for name, value in content_check.items()
                    if name in ("kind", "measured_fields",
                                "cross_checked_fields",
                                "subject_matches", "parsed")
                }
            if isinstance(item.get("corrective_actions"), list):
                item["corrective_actions"] = [
                    scrub_action(action) for action in item["corrective_actions"]]
            if isinstance(item.get("missing_provenance_fields"), list):
                item["missing_provenance_fields"] = [
                    field if field in {
                        "ref", "sha256", "created_at",
                        "source_identity", "software_name",
                        "software_version", "dataset_id",
                        "checkpoint_id"}
                    else token(field)
                    for field in item["missing_provenance_fields"]]
        if isinstance(evidence.get("corrective_actions"), list):
            evidence["corrective_actions"] = [
                scrub_action(action) for action in evidence["corrective_actions"]]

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
                    scrub_action(action) for action in check["corrective_actions"]]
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
                scrub_action(action) for action in checkpoint["corrective_actions"]]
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
        if not isinstance(identities, dict):
            # Quality identity copies must not survive just because
            # the top level identities section is absent.
            for section_name in ("dataset_identities", "checkpoint_identities"):
                section = quality.get(section_name)
                if isinstance(section, dict):
                    quality[section_name] = {
                        side: {
                            field: (
                                value if field == "checkpoint_sha256"
                                and isinstance(value, str)
                                and re.fullmatch(r"[0-9a-fA-F]{64}", value)
                                else token(value) if value is not None
                                else None)
                            for field, value in identity.items()
                        } if isinstance(identity, dict) else token(identity)
                        for side, identity in section.items()
                    }
        if isinstance(quality.get("missing_critical_information"), list):
            quality["missing_critical_information"] = sorted(
                {token(item) for item in quality["missing_critical_information"]}
                | {item for gate in redacted.get("gates", [])
                   if isinstance(gate, dict)
                   for item in gate.get("missing_information", [])})
        if isinstance(quality.get("corrective_actions"), list):
            quality["corrective_actions"] = [
                scrub_action(action) for action in quality["corrective_actions"]]

    if isinstance(evidence, dict) and isinstance(evidence.get("digest_meaning"), str):
        evidence["digest_meaning"] = scrub_template(
            evidence["digest_meaning"],
            {"SHA-256 proves integrity against the recorded digest, not truth of the contents."})
    if isinstance(evidence, dict):
        for scope_field, scope_text in (
                ("pass_scope", PASS_SCOPE),
                ("verified_scope", VERIFIED_SCOPE),
                ("compatible_scope", COMPATIBLE_SCOPE)):
            if isinstance(evidence.get(scope_field), str):
                evidence[scope_field] = scrub_template(
                    evidence[scope_field], {scope_text})
    if isinstance(checkpoint, dict) and isinstance(
            checkpoint.get("compatible_scope"), str):
        checkpoint["compatible_scope"] = scrub_template(
            checkpoint["compatible_scope"], {COMPATIBLE_SCOPE})
    if isinstance(checkpoint, dict) and isinstance(checkpoint.get("meaning"), str):
        checkpoint["meaning"] = scrub_template(
            checkpoint["meaning"],
            {COMPATIBLE_SCOPE,
             "Checkpoint compatibility covers recorded metadata only.",
             "COMPATIBLE requires every critical metadata check to pass on comparable values. Metadata existing alone is UNKNOWN."})
    reproducibility = redacted.get("reproducibility")
    if isinstance(reproducibility, dict) and isinstance(
            reproducibility.get("deterministic_run_id"), str):
        reproducibility["deterministic_run_id"] = scrub_template(
            reproducibility["deterministic_run_id"],
            {"sha256 of canonical manifests, operation, input hashes, engine and schema versions, resolved pretraining evidence content hashes, evidence status and digests, checkpoint status and reason codes, and overall disposition. Generated timestamp is excluded.",
             "sha256 of canonical manifests, operation, input hashes and engine version"})

    warnings = [scrub_warning(warning) for warning in redacted.get("warnings", [])]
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

    # Retained known fields are checked against known vocabularies.
    # Anything outside is tokenised, so a secret placed only in a
    # retained field does not survive.
    known_reason_codes = {
        "AMBIGUOUS_EVIDENCE_BASE_MATCH", "ARCHITECTURE_CLASS_RECORDED_IN_CONTRACT", "ARCHITECTURE_DESCRIPTION_NOT_COMPARABLE",
        "ARCHITECTURE_MATCHES", "ARCHITECTURE_UNVERIFIED", "CANDIDATE_GENES_OUTSIDE_CHECKPOINT_VOCABULARY",
        "CANDIDATE_GENE_PANEL_EMPTY", "CHECKPOINT_CONFIG_DUPLICATE_KEYS", "CHECKPOINT_CONFIG_MISMATCH",
        "CHECKPOINT_CONFIG_NOT_COMPARABLE", "CHECKPOINT_CONFIG_UNAVAILABLE", "CHECKPOINT_CONFIG_VALUES_MATCH",
        "CHECKPOINT_DIGEST_SELF_REPORTED_NOT_RECOMPUTED", "CHECKPOINT_IDENTITY_UNESTABLISHED", "CHECKPOINT_SHA256_MALFORMED",
        "CHECKPOINT_SHA256_MATCHES", "CHECKPOINT_SHA256_MISMATCH", "CHECKPOINT_VERSION_MATCHES",
        "CHECKPOINT_VERSION_MISMATCH", "CHECKPOINT_VERSION_UNESTABLISHED", "COMPATIBLE",
        "CONFLICTING", "CONFLICTING_PROVENANCE_DIGESTS_FOR_REF", "CRITICAL_INFORMATION_MISSING",
        "DIGEST_COMPUTED_BY_FRAMEWORK_FROM_SOURCE_BYTES", "DIGEST_INDEPENDENTLY_RECOMPUTED_AND_MATCHES", "DIGEST_MATCHES_BUT_PROVENANCE_INCOMPLETE", "DUPLICATE_PROVENANCE_INCOMPLETE",
        "DIGEST_MISMATCH", "DUPLICATE_CHECK_INCOMPLETE", "DUPLICATE_OR_INVALID_GENE_IDENTIFIERS",
        "EMBEDDING_DIMENSION_MATCHES", "EMBEDDING_DIMENSION_MISMATCH", "EMBEDDING_DIMENSION_UNESTABLISHED",
        "DUPLICATE_EVIDENCE_ID", "EVIDENCE_CONTENT_CLAIM_MISMATCH", "EVIDENCE_CONTENT_CLAIM_NOT_MEASURED",
        "EVIDENCE_CONTENT_CHECKPOINT_SHA256_MALFORMED", "EVIDENCE_CONTENT_IDENTITY_MISMATCH",
        "EVIDENCE_CONTENT_CLAIMS_MISSING", "EVIDENCE_CONTENT_EXPECTED_CLAIM_NOT_MEASURED",
        "EVIDENCE_CONTENT_MANIFEST_MISMATCH", "EVIDENCE_CONTENT_NO_BINDING_CLAIM",
        "EVIDENCE_CONTENT_NOT_BOUND_TO_MANIFEST", "EVIDENCE_CONTENT_NOT_PARSED_AT_ISSUANCE",
        "EVIDENCE_HASH_BUDGET_EXCEEDED", "EVIDENCE_ITEM_COUNT_CAP_EXCEEDED",
        "DUPLICATE_PROVENANCE_CONFLICT", "PROVENANCE_FIELD_SOURCE_CYCLE",
        "PROVENANCE_FIELD_SOURCE_SELF_REFERENCE",
        "PROVENANCE_SOURCE_IDENTITY_PLACEHOLDER",
        "EVIDENCE_CONTENT_KIND_MISMATCH", "EVIDENCE_CONTENT_NOT_STRUCTURED",
        "EVIDENCE_CONTENT_PARSED_AND_CROSS_CHECKED", "EVIDENCE_CONTENT_SUBJECT_MISMATCH",
        "EVIDENCE_CONTENT_TOO_LARGE_TO_PARSE", "EVIDENCE_CONTENT_UNREADABLE",
        "EVIDENCE_DIGEST_MISMATCH_MODIFIED_OR_WRONG_FILE", "EVIDENCE_FILE_MISSING", "EVIDENCE_FILE_NOT_REGULAR_OR_UNREADABLE",
        "EVIDENCE_REF_WITHOUT_PROVENANCE", "FAIL", "GATE_EVIDENCE_MISSING_FROM_ONE_OR_BOTH_ARTIFACTS",
        "GENE_NAMESPACE_MATCHES_AFTER_NORMALIZATION", "GENE_NAMESPACE_MISMATCH", "GENE_NAMESPACE_UNESTABLISHED",
        "INCOMPATIBLE", "INPUT_SCALE_MISMATCH", "INVALID",
        "LEGACY_REPORT_MIGRATED", "LEGACY_TIMESTAMP_MISSING", "MALFORMED",
        "MISSING", "MISSING_PROVENANCE", "NOT_OBJECT",
        "NO_CANDIDATE_GENES_IN_CHECKPOINT_VOCABULARY", "NO_DUPLICATE_GENE_IDENTIFIERS", "NO_EVIDENCE",
        "NO_EVIDENCE_REFERENCED", "PARTIALLY_REPRODUCIBLE", "PASS",
        "PASS_BLOCKED_BY_CHECKPOINT_COMPATIBILITY_NOT_COMPATIBLE", "PASS_BLOCKED_BY_EVIDENCE_INVALID_OR_MISSING", "PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED",
        "PREPROCESSING_CONTRACT_MATCHES", "PREPROCESSING_CONTRACT_UNESTABLISHED", "PREPROCESSING_STEPS_DIFFER_EQUIVALENCE_UNESTABLISHED",
        "PROVENANCE_CLAIMS_MALFORMED", "PROVENANCE_CREATED_AT_IN_FUTURE", "PROVENANCE_CREATED_AT_MALFORMED_OR_TIMEZONE_MISSING", "PROVENANCE_DIGEST_ORIGIN_UNSUPPORTED",
        "PROVENANCE_EVIDENCE_ID_MALFORMED", "PROVENANCE_FIELD_SOURCE_DANGLING",
        "PROVENANCE_FIELD_SOURCES_MALFORMED", "PROVENANCE_KIND_UNSUPPORTED",
        "PROVENANCE_SUBJECT_ID_MALFORMED",
        "PROVENANCE_MEDIA_TYPE_MALFORMED", "PROVENANCE_RECORD_NOT_OBJECT", "PROVENANCE_REF_MISSING",
        "PROVENANCE_SCHEMA_VERSION_UNSUPPORTED", "PROVENANCE_SHA256_MALFORMED", "PROVENANCE_SIDE_UNSUPPORTED",
        "PROVENANCE_UNKNOWN_FIELDS", "REPORT_EVIDENCE_ITEM_DUPLICATE_REF", "REPORT_GATES_MALFORMED",
        "REPORT_GATE_EVIDENCE_CLAIM_WITHOUT_ITEM", "REPORT_GATE_EVIDENCE_REFS_BY_SIDE_MISMATCH", "REPORT_GATE_EVIDENCE_REFS_MALFORMED",
        "REPORT_OVERALL_DISPOSITION_MISMATCHES_GATES",
        "REPORT_PROVENANCE_IDENTITY_MISMATCH", "REPRODUCIBLE", "SELF_REPORTED",
        "SELF_REPORTED_DIGEST_NOT_RECOMPUTED", "UNKNOWN", "UNKNOWN_FIELDS",
        "UNMATCHED_GENES_DROPPED_UNDER_RECORDED_POLICY", "UNMATCHED_GENES_DROPPING_POLICY_UNESTABLISHED", "UNSAFE",
        "UNSAFE_EVIDENCE_REF_OUTSIDE_EVIDENCE_BASE", "UNSUPPORTED", "UNVERIFIED",
        "VERIFIED", "VOCABULARY_FILE_DIGEST_UNESTABLISHED", "VOCABULARY_FILE_SHA256_MALFORMED",
        "VOCABULARY_FILE_SHA256_MATCHES", "VOCABULARY_FILE_SHA256_MISMATCH", "VOCABULARY_LIST_AVAILABLE",
        "VOCABULARY_LIST_UNAVAILABLE", "VOCABULARY_OVERLAP_ESTABLISHED", "VOCABULARY_OVERLAP_UNESTABLISHED",
        "VOCABULARY_SIZE_DIFFERS_COMPLETENESS_UNESTABLISHED", "VOCABULARY_SIZE_MATCHES", "VOCABULARY_SIZE_MISMATCH",
        "VOCABULARY_VERSION_MATCHES", "VOCABULARY_VERSION_MISMATCH", "VOCABULARY_VERSION_UNESTABLISHED",
    }

    def clean_bool(value: Any, expected: bool | None = None) -> Any:
        if isinstance(value, bool) and (
                expected is None or value is expected):
            return value
        return token(value) if value is not None else value

    def clean_reason_codes(value: Any) -> Any:
        if not isinstance(value, list):
            return token(value) if value is not None else value
        cleaned = []
        for code in value:
            if isinstance(code, str) and (
                    code in known_reason_codes
                    or re.fullmatch(
                        r"(?:OVERALL|"
                        + "|".join(gate.upper() for gate in GATE_NAMES)
                        + r")_(?:PASS|FAIL|UNKNOWN)", code)
                    or re.fullmatch(
                        r"MISSING_PROVENANCE_(?:REF|SHA256|CREATED_AT|"
                        r"SOURCE_IDENTITY|SOFTWARE_NAME|SOFTWARE_VERSION|"
                        r"DATASET_ID|CHECKPOINT_ID)", code)):
                cleaned.append(code)
            else:
                cleaned.append(
                    "REDACTED_REASON_CODE_"
                    + _hash_value(key, "redacted-reason-code", code)[:16].upper())
        return sorted(set(cleaned))

    def clean_timestamp(value: Any) -> Any:
        if value is None:
            return None
        if isinstance(value, str) and re.fullmatch(
                r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}"
                r"(?:\.\d+)?(?:Z|[+-]\d{2}:\d{2})", value):
            return value
        return token(value)

    def clean_digest(value: Any) -> Any:
        if value is None:
            return None
        if isinstance(value, str) and re.fullmatch(
                r"[0-9a-fA-F]{64}", value):
            return value
        return token(value)

    def clean_choice(value: Any, choices: set[str]) -> Any:
        if value is None or value in choices:
            return value
        return token(value)

    if redacted.get("schema_version") not in ("1.0", "1.1", "1.2", "1.3"):
        if redacted.get("schema_version") is not None:
            redacted["schema_version"] = token(redacted["schema_version"])
    if isinstance(redacted.get("run_id"), str):
        # Keyed hex keeps the report shape while removing the
        # original run identifier confirmation oracle.
        redacted["run_id"] = _hash_value(
            key, "redacted-run-id", redacted["run_id"])
    elif redacted.get("run_id") is not None:
        redacted["run_id"] = token(redacted["run_id"])
    redacted["generated_at"] = clean_timestamp(redacted.get("generated_at"))
    redacted["operation"] = clean_choice(
        redacted.get("operation"), set(OPERATIONS))
    redacted["overall_disposition"] = clean_choice(
        redacted.get("overall_disposition"), {"PASS", "FAIL", "UNKNOWN"})
    if "reason_codes" in redacted:
        redacted["reason_codes"] = clean_reason_codes(redacted["reason_codes"])
    framework = redacted.get("framework")
    if isinstance(framework, dict):
        if framework.get("name") != "cellboundary.transfer_preflight":
            if framework.get("name") is not None:
                framework["name"] = token(framework["name"])
        if not (isinstance(framework.get("version"), str)
                and re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", framework["version"])):
            if framework.get("version") is not None:
                framework["version"] = token(framework["version"])
    reproducibility = redacted.get("reproducibility")
    if isinstance(reproducibility, dict):
        if reproducibility.get("engine") != "cellboundary.transfer_preflight":
            if reproducibility.get("engine") is not None:
                reproducibility["engine"] = token(reproducibility["engine"])
        for field in ("schema_version", "engine_version", "framework_version"):
            value = reproducibility.get(field)
            if value is not None and not (
                    isinstance(value, str)
                    and re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", value)):
                reproducibility[field] = token(value)
        reproducibility["generated_at"] = clean_timestamp(
            reproducibility.get("generated_at"))
        reproducibility["status"] = clean_choice(
            reproducibility.get("status"),
            {"REPRODUCIBLE", "PARTIALLY_REPRODUCIBLE", "UNKNOWN"})
        for field in ("foundation_inference_run", "network_used"):
            if field in reproducibility:
                reproducibility[field] = clean_bool(
                    reproducibility[field], False)
        if isinstance(reproducibility.get("deterministic_run_id"), str):
            reproducibility["deterministic_run_id"] = scrub_template(
                reproducibility["deterministic_run_id"],
                {"sha256 of canonical manifests, operation, input hashes, engine and schema versions, resolved pretraining evidence content hashes, evidence status and digests, checkpoint status and reason codes, and overall disposition. Generated timestamp is excluded.",
                 "sha256 of canonical manifests, operation, input hashes and engine version"})
    for gate in redacted.get("gates", []):
        if not isinstance(gate, dict):
            continue
        if "critical" in gate:
            gate["critical"] = clean_bool(gate["critical"], True)
        gate["gate"] = clean_choice(gate.get("gate"), set(GATE_NAMES))
        gate["result"] = clean_choice(
            gate.get("result"), {"PASS", "FAIL", "UNKNOWN"})
        if "reason_codes" in gate:
            gate["reason_codes"] = clean_reason_codes(gate["reason_codes"])
    if isinstance(evidence, dict):
        for field in ("independently_verified", "self_reported"):
            if field in evidence:
                evidence[field] = clean_bool(evidence[field])
        evidence["status"] = clean_choice(
            evidence.get("status"),
            {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"})
        evidence["verification_basis"] = clean_choice(
            evidence.get("verification_basis"),
            {"independent_recomputation", "framework_generated", "self_reported", "none"})
        if evidence.get("schema_version") not in (None, "1.0"):
            evidence["schema_version"] = token(evidence["schema_version"])
        if "reason_codes" in evidence:
            evidence["reason_codes"] = clean_reason_codes(
                evidence["reason_codes"])
        for item in evidence.get("items", []):
            if not isinstance(item, dict):
                continue
            item["status"] = clean_choice(
                item.get("status"),
                {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"})
            item["verification_basis"] = clean_choice(
                item.get("verification_basis"),
                {"independent_recomputation", "framework_generated", "self_reported", "none"})
            if "reason_codes" in item:
                item["reason_codes"] = clean_reason_codes(item["reason_codes"])
            item["expected_sha256"] = clean_digest(item.get("expected_sha256"))
            item["observed_sha256"] = clean_digest(item.get("observed_sha256"))
            provenance = item.get("provenance")
            if isinstance(provenance, dict):
                if provenance.get("schema_version") not in (None, "1.0"):
                    provenance["schema_version"] = token(
                        provenance["schema_version"])
                provenance["sha256"] = clean_digest(provenance.get("sha256"))
                provenance["created_at"] = clean_timestamp(
                    provenance.get("created_at"))
                provenance["digest_origin"] = clean_choice(
                    provenance.get("digest_origin"),
                    {"computed_by_framework", "supplied_by_source", "unknown"})
                provenance["side"] = clean_choice(
                    provenance.get("side"),
                    {"reference", "candidate", "report"})
                if "kind" in provenance:
                    provenance["kind"] = clean_choice(
                        provenance.get("kind"), set(EVIDENCE_KINDS))
    if isinstance(checkpoint, dict):
        if "metadata_only" in checkpoint:
            checkpoint["metadata_only"] = clean_bool(
                checkpoint["metadata_only"], True)
        for field in ("downloads_used", "untrusted_code_executed",
                      "weights_loaded"):
            if field in checkpoint:
                checkpoint[field] = clean_bool(checkpoint[field], False)
        checkpoint["status"] = clean_choice(
            checkpoint.get("status"),
            {"COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"})
        checkpoint["outcome"] = clean_choice(
            checkpoint.get("outcome"),
            {"COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"})
        if checkpoint.get("schema_version") not in (None, "1.0"):
            checkpoint["schema_version"] = token(checkpoint["schema_version"])
        checkpoint["comparison_basis"] = clean_choice(
            checkpoint.get("comparison_basis"),
            {"recorded_manifest_comparison",
              "observed_checkpoint_metadata"})
        if isinstance(checkpoint.get("meaning"), str):
            checkpoint["meaning"] = scrub_template(
                checkpoint["meaning"],
                {COMPATIBLE_SCOPE,
                 "Checkpoint compatibility covers recorded metadata only.",
             "COMPATIBLE requires every critical metadata check to pass on comparable values. Metadata existing alone is UNKNOWN."})
        if "reason_codes" in checkpoint:
            checkpoint["reason_codes"] = clean_reason_codes(
                checkpoint["reason_codes"])
        for check in checkpoint.get("checks", []):
            if not isinstance(check, dict):
                continue
            if "critical" in check:
                check["critical"] = clean_bool(check["critical"], True)
            if not (isinstance(check.get("check"), str)
                    and re.fullmatch(r"[a-z][a-z0-9_]*", check["check"])):
                if check.get("check") is not None:
                    check["check"] = token(check["check"])
            check["outcome"] = clean_choice(
                check.get("outcome"),
                {"COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"})
            if "reason_codes" in check:
                check["reason_codes"] = clean_reason_codes(
                    check["reason_codes"])
        for field in ("candidate_vocabulary", "checkpoint_vocabulary"):
            section = checkpoint.get(field)
            if isinstance(section, dict):
                if section.get("namespace") not in (
                        None, "ensembl", "symbol", "mixed_ensembl_and_symbol",
                        "unrecognised", "unknown"):
                    section["namespace"] = token(section["namespace"])
                if "status" in section:
                    section["status"] = clean_choice(
                        section.get("status"),
                        {"PASS", "FAIL", "UNKNOWN", "VERIFIED",
                          "UNVERIFIED", "MISSING", "INVALID"})
    if isinstance(quality, dict):
        quality["overall_disposition"] = clean_choice(
            quality.get("overall_disposition"),
            {"PASS", "FAIL", "UNKNOWN"})
        quality["evidence_status"] = clean_choice(
            quality.get("evidence_status"),
            {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"})
        quality["evidence_verification_basis"] = clean_choice(
            quality.get("evidence_verification_basis"),
            {"independent_recomputation", "framework_generated", "self_reported", "none"})
        quality["checkpoint_compatibility_status"] = clean_choice(
            quality.get("checkpoint_compatibility_status"),
            {"COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"})
        quality["reproducibility_status"] = clean_choice(
            quality.get("reproducibility_status"),
            {"REPRODUCIBLE", "PARTIALLY_REPRODUCIBLE", "UNKNOWN"})
        for field in ("critical_gates", "critical_failed_gates",
                      "critical_unknown_gates"):
            if isinstance(quality.get(field), list):
                quality[field] = [
                    gate if gate in GATE_NAMES else token(gate)
                    for gate in quality[field]]
        if quality.get("framework_name") != "cellboundary.transfer_preflight":
            if quality.get("framework_name") is not None:
                quality["framework_name"] = token(quality["framework_name"])
        for field in ("framework_version", "report_schema_version",
                      "schema_version"):
            value = quality.get(field)
            if value is not None and not (
                    isinstance(value, str)
                    and re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", value)):
                quality[field] = token(value)
        quality["generated_at"] = clean_timestamp(quality.get("generated_at"))
        if "reason_codes" in quality:
            quality["reason_codes"] = clean_reason_codes(quality["reason_codes"])
        migration = quality.get("migration")
        if isinstance(migration, dict):
            if isinstance(migration.get("original_run_id"), str):
                migration["original_run_id"] = _hash_value(
                    key, "redacted-run-id", migration["original_run_id"])
            elif migration.get("original_run_id") is not None:
                migration["original_run_id"] = token(
                    migration["original_run_id"])
            if migration.get("migrated_from") not in (
                    None, "1.0", "1.1", "1.2", "1.3"):
                migration["migrated_from"] = token(migration["migrated_from"])
            migration["original_overall_disposition"] = clean_choice(
                migration.get("original_overall_disposition"),
                {"PASS", "FAIL", "UNKNOWN"})
            for field in ("current_report_schema_version",):
                value = migration.get(field)
                if value is not None and not (
                        isinstance(value, str)
                        and re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", value)):
                    migration[field] = token(value)
            for field in ("legacy_report_schema_versions_supported",
                          "manifest_schema_versions_supported"):
                if isinstance(migration.get(field), list):
                    migration[field] = [
                        value if isinstance(value, str)
                        and re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", value)
                        else token(value)
                        for value in migration[field]]
    # Count keys are a fixed vocabulary. A secret used as a count
    # key is tokenised, and non integer count values are dropped
    # to a token rather than retained.
    if isinstance(evidence, dict) and isinstance(evidence.get("counts"), dict):
        evidence["counts"] = {
            (name if name in {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"}
             else token(name)): (
                value if isinstance(value, int)
                and not isinstance(value, bool) else token(value))
            for name, value in evidence["counts"].items()}
    if isinstance(quality, dict) and isinstance(quality.get("gate_counts"), dict):
        quality["gate_counts"] = {
            (name if name in {"PASS", "FAIL", "UNKNOWN"}
             else token(name)): (
                value if isinstance(value, int)
                and not isinstance(value, bool) else token(value))
            for name, value in quality["gate_counts"].items()}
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
    lines.append(PASS_SCOPE)
    lines.append(VERIFIED_SCOPE)
    lines.append(COMPATIBLE_SCOPE)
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
    parser.add_argument("--identity-mode", choices=("hashed", "raw", "omit"), default="hashed", help="How cell, donor and batch identifiers are written. hashed is the default. raw writes real identifiers into outputs, so only use it where sharing them is intended. omit leaves cell and donor identifiers and per donor tables out. Hashed batch counts remain.")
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
    parser.add_argument("--pretraining-status", choices=("confirmed_overlap", "evidence_no_overlap", "no_pretraining", "potential_overlap", "unknown"))
    parser.add_argument("--pretraining-evidence", type=Path, help="Local evidence file to hash and reference.")
    parser.add_argument("--assay")
    parser.add_argument("--chemistry")
    parser.add_argument("--tissue")
    parser.add_argument("--accession", help="Dataset accession the pretraining check must cover.")
    parser.add_argument("--study-accession")
    parser.add_argument("--taxon-id", help="For example NCBITaxon:9606.")
    parser.add_argument("--genome-build")
    parser.add_argument("--median-genes-per-cell-basis", choices=("panel_detected_genes", "transcriptome_detected_genes"), help="What the median detected genes value counts.")
    parser.add_argument("--dataset-release-date", help="Dataset release date, for example 2019-06-01.")
    parser.add_argument("--batch-claim-scope", choices=("cross_batch", "within_cohort"))
    parser.add_argument("--panel-provenance", help="Recorded source of the gene panel. The builder does not invent it.")
    parser.add_argument("--panel-selection-scope", help="How the gene panel was selected, for example frozen_external.")
    parser.add_argument("--marker-coverage-fraction", type=float, help="Measured marker coverage fraction from source evidence.")
    parser.add_argument("--marker-coverage-numerator", type=int, help="Markers covered, the numerator behind the marker coverage fraction.")
    parser.add_argument("--marker-coverage-denominator", type=int, help="Markers assessed, the denominator behind the marker coverage fraction.")
    parser.add_argument("--expressed-coverage-fraction", type=float, help="Measured expressed gene coverage fraction from source evidence.")
    parser.add_argument("--expressed-coverage-numerator", type=int, help="Expressed genes covered, the numerator behind the expressed coverage fraction.")
    parser.add_argument("--expressed-coverage-denominator", type=int, help="Expressed genes assessed, the denominator behind the expressed coverage fraction.")
    parser.add_argument("--marker-universe-size", type=int, help="Recorded marker universe the marker denominator was assessed against.")
    parser.add_argument("--expressed-universe-size", type=int, help="Recorded expressed gene universe the expressed denominator was assessed against.")
    parser.add_argument("--min-marker-coverage-fraction", type=float, help="Recorded minimum marker coverage bound.")
    parser.add_argument("--min-expressed-coverage-fraction", type=float, help="Recorded minimum expressed gene coverage bound.")
    parser.add_argument("--min-candidate-coverage-fraction", type=float, help="Recorded minimum candidate panel coverage bound.")
    parser.add_argument("--min-reference-coverage-fraction", type=float, help="Recorded minimum reference vocabulary coverage bound.")
    parser.add_argument("--unmatched-policy", help="What happens to genes with no match in the other vocabulary.")
    parser.add_argument("--evidence-sidecar", type=Path,
                        help="Local JSON object with BuilderOptions field names for gate evidence that cannot be derived from the artifact, such as fit_scope, ontology_ids, rejection, truncation_record, pretraining_record and stability_record.")


def load_evidence_sidecar(sidecar_path: Any) -> dict[str, Any]:
    # Same discipline as every other JSON input. Capped,
    # regular file only so a FIFO cannot hang the build,
    # duplicate keys and non standard constants refused.
    import os as _os
    import stat as _stat

    max_sidecar_bytes = 10 * 1024 * 1024
    try:
        fd = _os.open(
            Path(sidecar_path),
            _os.O_RDONLY | getattr(_os, "O_NONBLOCK", 0))
    except OSError as error:
        raise ManifestBuildError(
            "evidence sidecar could not be read as JSON") from error
    try:
        with _os.fdopen(fd, "rb") as handle:
            if not _stat.S_ISREG(_os.fstat(handle.fileno()).st_mode):
                raise ManifestBuildError(
                    "evidence sidecar is not a regular file")
            raw_sidecar = handle.read(max_sidecar_bytes + 1)
    except ManifestBuildError:
        raise
    except OSError as error:
        raise ManifestBuildError(
            "evidence sidecar is not a regular file") from error
    if len(raw_sidecar) > max_sidecar_bytes:
        raise ManifestBuildError(
            "evidence sidecar exceeds the size cap")
    if json_element_cap_exceeded(raw_sidecar):
        raise ManifestBuildError(
            "evidence sidecar exceeds the element cap")

    def _reject_sidecar_duplicates(pairs):
        data = {}
        for name, value in pairs:
            if name in data:
                raise ValueError("duplicate evidence sidecar key")
            data[name] = value
        return data

    def _reject_sidecar_constant(value):
        raise ValueError("non standard JSON constant in evidence sidecar")

    try:
        sidecar = json.loads(
            raw_sidecar.decode("utf-8"),
            object_pairs_hook=_reject_sidecar_duplicates,
            parse_constant=_reject_sidecar_constant)
    except RecursionError as error:
        raise ManifestBuildError(
            "evidence sidecar JSON is nested too deeply") from error
    except (ValueError, UnicodeDecodeError) as error:
        raise ManifestBuildError("evidence sidecar could not be read as JSON") from error
    if not isinstance(sidecar, dict):
        raise ManifestBuildError("evidence sidecar must be a JSON object")
    return sidecar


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
        assay=getattr(args, "assay", None),
        chemistry=getattr(args, "chemistry", None),
        tissue=getattr(args, "tissue", None),
        accession=getattr(args, "accession", None),
        study_accession=getattr(args, "study_accession", None),
        taxon_id=getattr(args, "taxon_id", None),
        genome_build=getattr(args, "genome_build", None),
        median_genes_per_cell_basis=getattr(args, "median_genes_per_cell_basis", None),
        dataset_release_date=getattr(args, "dataset_release_date", None),
        batch_claim_scope=getattr(args, "batch_claim_scope", None),
        panel_provenance=getattr(args, "panel_provenance", None),
        panel_selection_scope=getattr(args, "panel_selection_scope", None),
        marker_coverage_fraction=getattr(args, "marker_coverage_fraction", None),
        marker_coverage_numerator=getattr(args, "marker_coverage_numerator", None),
        marker_coverage_denominator=getattr(args, "marker_coverage_denominator", None),
        expressed_coverage_fraction=getattr(args, "expressed_coverage_fraction", None),
        expressed_coverage_numerator=getattr(args, "expressed_coverage_numerator", None),
        expressed_coverage_denominator=getattr(args, "expressed_coverage_denominator", None),
        marker_universe_size=getattr(args, "marker_universe_size", None),
        expressed_universe_size=getattr(args, "expressed_universe_size", None),
        min_marker_coverage_fraction=getattr(args, "min_marker_coverage_fraction", None),
        min_expressed_coverage_fraction=getattr(args, "min_expressed_coverage_fraction", None),
        min_candidate_coverage_fraction=getattr(args, "min_candidate_coverage_fraction", None),
        min_reference_coverage_fraction=getattr(args, "min_reference_coverage_fraction", None),
        unmatched_policy=getattr(args, "unmatched_policy", None),
    )
    sidecar_path = getattr(args, "evidence_sidecar", None)
    if sidecar_path is not None:
        values["evidence_sidecar"] = load_evidence_sidecar(sidecar_path)
    values.update(overrides)
    return BuilderOptions(**values)
