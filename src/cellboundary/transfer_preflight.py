"""Conservative transfer preflight for saved biological AI artifacts.

The engine inspects manifests and recorded evidence only. It never runs a
foundation model, never fills missing facts, and never emits a trust score.
PASS means the recorded evidence supports the named gate for the named
operation. FAIL means recorded evidence contradicts safe reuse. UNKNOWN means
the available evidence cannot establish the gate.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any, Mapping, Sequence

from .checkpoint_verification import verify_checkpoint_compatibility
from .remediation import render_immediate_decision, render_remediation
from .evidence_integrity import (
    assess_evidence,
    provenance_missing_fields,
    utc_now_iso,
    validate_provenance_record,
)

SCHEMA_VERSION = "1.3"
MANIFEST_SCHEMA_VERSION = "1.1"
SUPPORTED_MANIFEST_SCHEMA_VERSIONS = ("1.0", "1.1")
ENGINE_VERSION = "1.3"
FRAMEWORK_NAME = "cellboundary.transfer_preflight"
FRAMEWORK_VERSION = ENGINE_VERSION
LEGACY_SCHEMA_VERSIONS = {"1.0": "1.0", "1.1": "1.1", "1.2": "1.2"}
OPERATIONS = ("direct_embedding_comparison", "saved_probability_reuse", "bounded_pipeline_comparison")
GATE_NAMES = ("manifest_completeness", "cell_identity", "gene_vocabulary", "input_scale", "checkpoint", "truncation", "label_compatibility", "label_rejection", "donor_leakage", "pretraining_overlap", "batch_confounders", "stability", "artifact_compatibility")
RESULTS = ("PASS", "FAIL", "UNKNOWN")
KNOWN_INPUT_SCALES = {
    "raw_counts",
    "normalized_counts",
    "log1p_normalized",
    "scaled",
    "rank_value_encoding",
    "quantile_binned_log1p",
    "other_documented",
}

REQUIRED_PATHS = (
    "dataset.id",
    "dataset.version",
    "dataset.organism",
    "dataset.provenance",
    "cells.ids",
    "cells.donor_ids",
    "genes.namespace",
    "genes.vocabulary_version",
    "genes.ids",
    "labels.vocabulary",
    "labels.definitions",
    "preprocessing.input_scale",
    "preprocessing.steps",
    "model.id",
    "model.version",
    "model.architecture",
    "model.checkpoint_sha256",
    "model.training_vocabulary",
    "model.input_dimension",
    "artifact.kind",
    "artifact.shape",
    "provenance.source_refs",
)


def _get(data: Mapping[str, Any], path: str) -> Any:
    value: Any = data
    for part in path.split("."):
        if not isinstance(value, Mapping) or part not in value:
            return None
        value = value[part]
    return value


def _missing(value: Any) -> bool:
    return value is None or value == "" or value == [] or value == {}


GATE_CORRECTIVE_ACTIONS = {
    "manifest_completeness": "Supply the missing or corrected manifest fields from source evidence before claiming compatibility.",
    "cell_identity": "Record verified cell and donor identifiers for both artifacts and align artifacts by that identity before reuse.",
    "gene_vocabulary": "Record namespace, vocabulary version and explicit gene identifiers with mapping provenance.",
    "input_scale": "Record the exact input scale and preprocessing steps from source evidence.",
    "checkpoint": "Record the full checkpoint contract from source evidence and use the same verified checkpoint contract for direct comparison or state a bounded pipeline comparison.",
    "truncation": "Record sequence limit, truncation rule, truncated cells, total cells and label flip cells from source evidence, or restrict conclusions for truncation burden.",
    "label_compatibility": "Record label vocabulary, definitions, mapping version, excluded and unlisted labels, and use a versioned complete label map.",
    "label_rejection": "Record whether rejection or abstention is supported and the method used, or state that novel and unsupported states are forced into known classes.",
    "donor_leakage": "Record cell, donor and train and test partition identifiers and rebuild partitions with donor separation before claiming held out evaluation.",
    "pretraining_overlap": "Record pretraining overlap status with evidence files inside the evidence base and matching digests, or do not present the result as clean unseen cohort generalisation.",
    "batch_confounders": "Record batch and group fields with crossed batch by group counts, or restrict claims to descriptive association.",
    "stability": "Record repeat stability evidence across at least two replicates with exact equality or a recorded tolerance and basis, and report instability.",
    "artifact_compatibility": "Record artifact kind and shape compatible with the named operation and the recorded model dimension, or bound the claim to a compatible operation.",
}


def _gate(
    name: str,
    result: str,
    findings: Sequence[str],
    evidence_refs: Sequence[str] = (),
    missing: Sequence[str] = (),
    actions: Sequence[str] = (),
    details: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    if result not in RESULTS:
        raise ValueError(f"invalid gate result {result}")
    action_list = list(actions)
    if result != "PASS" and not action_list:
        action_list = [GATE_CORRECTIVE_ACTIONS[name]]
    gate = {
        "gate": name,
        "result": result,
        "findings": list(findings),
        "evidence_refs": sorted(set(evidence_refs)),
        "missing_information": sorted(set(missing)),
        "corrective_actions": action_list,
    }
    if details is not None:
        gate["details"] = dict(details)
    return gate


def _refs(*manifests: Mapping[str, Any]) -> list[str]:
    refs: list[str] = []
    for manifest in manifests:
        values = manifest.get("evidence_refs", [])
        if isinstance(values, list):
            refs.extend(str(value) for value in values)
    return refs


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value: Any) -> bool:
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and value == value and value not in (float("inf"), float("-inf")))


def validate_manifest(manifest: Mapping[str, Any]) -> list[str]:
    """Return structural errors. Missing scientific facts are not errors."""
    errors: list[str] = []
    if manifest.get("schema_version") not in SUPPORTED_MANIFEST_SCHEMA_VERSIONS:
        errors.append("schema_version must be 1.0 or 1.1")
    if not isinstance(manifest.get("artifact_id"), str) or not manifest["artifact_id"].strip():
        errors.append("artifact_id must be a non empty string")
    for section in ("dataset", "cells", "genes", "labels", "preprocessing", "model", "truncation", "pretraining_overlap", "batch", "stability", "artifact", "provenance"):
        if section in manifest and not isinstance(manifest[section], Mapping):
            errors.append(f"{section} must be an object")
    if "evidence_refs" in manifest and (not isinstance(manifest["evidence_refs"], list) or not all(isinstance(x, str) for x in manifest["evidence_refs"])):
        errors.append("evidence_refs must be an array of strings")
    if "gate_evidence" in manifest:
        ge = manifest["gate_evidence"]
        if not isinstance(ge, Mapping) or not all(k in GATE_NAMES and isinstance(v, list) and all(isinstance(x, str) for x in v) for k, v in ge.items()):
            errors.append("gate_evidence must map known gates to arrays of strings")
    if "evidence_provenance" in manifest:
        if manifest.get("schema_version") != "1.1":
            errors.append("evidence_provenance requires manifest schema_version 1.1")
        records = manifest["evidence_provenance"]
        if not isinstance(records, list) or not all(isinstance(record, Mapping) for record in records):
            errors.append("evidence_provenance must be an array of objects")
        else:
            for record in records:
                # Incomplete provenance is allowed in the file and
                # assesses as UNVERIFIED. Malformed provenance is a
                # structural error so it cannot masquerade as missing.
                codes = [
                    code for code in validate_provenance_record(record)
                    if not code.startswith("MISSING_PROVENANCE_")
                ]
                if codes:
                    errors.append("evidence_provenance record is malformed: " + ", ".join(codes))
    cells = manifest.get("cells") if isinstance(manifest.get("cells"), Mapping) else {}
    for field in ("ids", "donor_ids"):
        if field in cells and (not isinstance(cells[field], list) or not all(isinstance(x, (str, int)) and not isinstance(x, bool) for x in cells[field])):
            errors.append(f"cells.{field} must be an array of strings or integers")
    if isinstance(cells.get("ids"), list) and isinstance(cells.get("donor_ids"), list) and len(cells["ids"]) != len(cells["donor_ids"]):
        errors.append("cells.donor_ids length must equal cells.ids length")
    partitions = cells.get("partitions")
    if partitions is not None:
        if not isinstance(partitions, Mapping):
            errors.append("cells.partitions must be an object")
        else:
            for name, part in partitions.items():
                if not isinstance(part, Mapping):
                    errors.append("cells.partitions entry must be an object")
                    continue
                for field in ("cell_ids", "donor_ids"):
                    if field in part and (not isinstance(part[field], list) or not all(isinstance(x, (str, int)) and not isinstance(x, bool) for x in part[field])):
                        errors.append(f"cells.partitions entry {field} must be an array of strings or integers")
    genes = manifest.get("genes") if isinstance(manifest.get("genes"), Mapping) else {}
    for field in ("ids", "unresolved_mappings"):
        if field in genes and (not isinstance(genes[field], list) or not all(isinstance(x, str) for x in genes[field])):
            errors.append(f"genes.{field} must be an array of strings")
    labels = manifest.get("labels") if isinstance(manifest.get("labels"), Mapping) else {}
    for field in ("vocabulary", "excluded", "unlisted"):
        if field in labels and (not isinstance(labels[field], list) or not all(isinstance(x, str) for x in labels[field])):
            errors.append(f"labels.{field} must be an array of strings")
    if "definitions" in labels and (not isinstance(labels["definitions"], Mapping) or not all(isinstance(k, str) and isinstance(v, str) for k, v in labels["definitions"].items())):
        errors.append("labels.definitions must map strings to strings")
    rejection = labels.get("rejection")
    if rejection is not None:
        if not isinstance(rejection, Mapping):
            errors.append("labels.rejection must be an object")
        elif "supported" in rejection and not isinstance(rejection["supported"], bool):
            errors.append("labels.rejection.supported must be boolean")
    preprocessing = manifest.get("preprocessing") if isinstance(manifest.get("preprocessing"), Mapping) else {}
    if "input_scale" in preprocessing and not isinstance(preprocessing["input_scale"], str):
        errors.append("preprocessing.input_scale must be a string")
    if "steps" in preprocessing and (not isinstance(preprocessing["steps"], list) or not all(isinstance(x, str) for x in preprocessing["steps"])):
        errors.append("preprocessing.steps must be an array of strings")
    model = manifest.get("model") if isinstance(manifest.get("model"), Mapping) else {}
    if "input_dimension" in model and (not _is_int(model["input_dimension"]) or model["input_dimension"] <= 0):
        errors.append("model.input_dimension must be a positive integer")
    truncation = manifest.get("truncation") if isinstance(manifest.get("truncation"), Mapping) else {}
    for field in ("sequence_limit", "truncated_cells", "total_cells", "label_flip_cells"):
        if field in truncation and (not _is_int(truncation[field]) or truncation[field] < 0):
            errors.append(f"truncation.{field} must be a non negative integer")
    if _is_int(truncation.get("sequence_limit")) and truncation["sequence_limit"] == 0:
        errors.append("truncation.sequence_limit must be positive")
    if _is_int(truncation.get("truncated_cells")) and _is_int(truncation.get("total_cells")) and truncation["truncated_cells"] > truncation["total_cells"]:
        errors.append("truncation.truncated_cells must not exceed total_cells")
    pretraining = manifest.get("pretraining_overlap") if isinstance(manifest.get("pretraining_overlap"), Mapping) else {}
    if "evidence_refs" in pretraining:
        refs = pretraining["evidence_refs"]
        if not isinstance(refs, list) or not all(isinstance(x, Mapping) and isinstance(x.get("ref"), str) and isinstance(x.get("sha256"), str) and len(x["sha256"]) == 64 and all(c in "0123456789abcdefABCDEF" for c in x["sha256"]) for x in refs):
            errors.append("pretraining_overlap.evidence_refs must contain ref and sha256 objects")
    batch = manifest.get("batch") if isinstance(manifest.get("batch"), Mapping) else {}
    counts = batch.get("batch_by_group")
    if counts is not None:
        if not isinstance(counts, Mapping) or not all(isinstance(groups, Mapping) and all(_is_int(count) and count >= 0 for count in groups.values()) for groups in counts.values()):
            errors.append("batch.batch_by_group counts must be non negative integers")
    stability = manifest.get("stability") if isinstance(manifest.get("stability"), Mapping) else {}
    if "exact_equal" in stability and not isinstance(stability["exact_equal"], bool):
        errors.append("stability.exact_equal must be boolean")
    for field in ("maximum_absolute_difference", "tolerance", "cosine_threshold", "median_cosine", "minimum_cosine", "any_replicate_flip_rate"):
        if field in stability and (not _is_number(stability[field]) or stability[field] < 0):
            errors.append(f"stability.{field} must be a finite non negative number")
    for field in ("label_flip_cells", "replicates"):
        if field in stability and (not _is_int(stability[field]) or stability[field] < 0):
            errors.append(f"stability.{field} must be a non negative integer")
    artifact = manifest.get("artifact") if isinstance(manifest.get("artifact"), Mapping) else {}
    if "shape" in artifact:
        shape = artifact["shape"]
        if not isinstance(shape, list) or len(shape) != 2 or not all(_is_int(x) and x > 0 for x in shape):
            errors.append("artifact.shape must be two positive integers")
        elif isinstance(cells.get("ids"), list) and shape[0] != len(cells["ids"]):
            errors.append("artifact.shape rows must equal cells.ids length")
    allowed_top = {"schema_version", "artifact_id", "dataset", "cells", "genes", "labels", "preprocessing", "model", "truncation", "pretraining_overlap", "batch", "stability", "artifact", "provenance", "evidence_refs", "gate_evidence", "evidence_provenance"}
    if set(manifest) - allowed_top:
        errors.append("manifest contains unknown top level fields")
    allowed_sections = {
        "dataset": {"id", "version", "organism", "provenance"},
        "cells": {"ids", "donor_ids", "partitions"},
        "genes": {"namespace", "vocabulary_version", "ids", "unresolved_mappings"},
        "labels": {"vocabulary", "definitions", "mapping_version", "excluded", "unlisted", "rejection"},
        "preprocessing": {"input_scale", "scale_detail", "steps"},
        "model": {"id", "version", "architecture", "checkpoint_sha256", "training_vocabulary", "input_dimension"},
        "truncation": {"sequence_limit", "rule", "truncated_cells", "total_cells", "label_flip_cells"},
        "pretraining_overlap": {"status", "evidence_refs"},
        "batch": {"batch_by_group", "batch_field", "group_field"},
        "stability": {"exact_equal", "maximum_absolute_difference", "tolerance", "tolerance_basis", "cosine_threshold", "label_flip_cells", "replicates", "median_cosine", "minimum_cosine", "any_replicate_flip_rate"},
        "artifact": {"kind", "shape"},
    }
    for section, allowed in allowed_sections.items():
        value = manifest.get(section)
        if isinstance(value, Mapping) and set(value) - allowed:
            errors.append(f"{section} contains unknown fields")
    string_paths = ("dataset.id", "dataset.version", "dataset.organism", "dataset.provenance", "genes.namespace", "genes.vocabulary_version", "labels.mapping_version", "preprocessing.scale_detail", "model.id", "model.version", "model.architecture", "model.checkpoint_sha256", "model.training_vocabulary", "truncation.rule", "batch.batch_field", "batch.group_field", "artifact.kind")
    for path in string_paths:
        value = _get(manifest, path)
        if value is not None and (not isinstance(value, str) or not value.strip()):
            errors.append(f"{path} must be a non empty string")
    provenance = manifest.get("provenance") if isinstance(manifest.get("provenance"), Mapping) else {}
    if "source_refs" in provenance and (not isinstance(provenance["source_refs"], list) or not all(isinstance(x, str) and x.strip() for x in provenance["source_refs"])):
        errors.append("provenance.source_refs must be an array of non empty strings")
    if set(provenance) - {"source_refs", "created_at", "source_identity", "software_name", "software_version", "dataset_id", "checkpoint_id"}:
        errors.append("provenance contains unknown fields")
    for field in ("created_at", "source_identity", "software_name", "software_version", "dataset_id", "checkpoint_id"):
        if field in provenance and provenance[field] is not None and (not isinstance(provenance[field], str) or not provenance[field].strip()):
            errors.append(f"provenance.{field} must be a non empty string or null")
    if isinstance(manifest.get("evidence_refs"), list) and not all(isinstance(x, str) and x.strip() for x in manifest["evidence_refs"]):
        errors.append("evidence_refs must contain non empty strings")
    if isinstance(manifest.get("gate_evidence"), Mapping) and not all(all(isinstance(x, str) and x.strip() for x in values) for values in manifest["gate_evidence"].values() if isinstance(values, list)):
        errors.append("gate_evidence must contain non empty strings")
    if isinstance(labels.get("vocabulary"), list) and isinstance(artifact.get("shape"), list) and artifact.get("kind") == "probabilities" and len(artifact["shape"]) == 2 and artifact["shape"][1] != len(labels["vocabulary"]):
        errors.append("probability artifact width must equal label vocabulary size")
    if isinstance(cells.get("ids"), list) and _is_int(truncation.get("total_cells")) and truncation["total_cells"] != len(cells["ids"]):
        errors.append("truncation.total_cells must equal cells.ids length")
    if stability.get("exact_equal") is True and _is_number(stability.get("maximum_absolute_difference")) and stability["maximum_absolute_difference"] != 0:
        errors.append("exact stability requires maximum_absolute_difference 0")
    for field in ("median_cosine", "minimum_cosine", "any_replicate_flip_rate"):
        if _is_number(stability.get(field)) and stability[field] > 1:
            errors.append(f"stability.{field} must not exceed 1")
    if stability.get("exact_equal") is True:
        for field in ("median_cosine", "minimum_cosine"):
            if _is_number(stability.get(field)) and stability[field] < 0.999999999:
                errors.append(f"exact stability requires {field} near 1")
    if _is_int(stability.get("label_flip_cells")) and _is_number(stability.get("any_replicate_flip_rate")):
        if (stability["label_flip_cells"] == 0) != (stability["any_replicate_flip_rate"] == 0):
            errors.append("stability flip count and rate contradict each other")
    if isinstance(partitions, Mapping):
        for name, part in partitions.items():
            if isinstance(part, Mapping):
                if set(part) - {"cell_ids", "donor_ids"}:
                    errors.append("cells.partitions entry contains unknown fields")
                for field in ("cell_ids", "donor_ids"):
                    values = part.get(field)
                    if isinstance(values, list) and len(values) != len(set(map(str, values))):
                        errors.append(f"cells.partitions entry {field} contains duplicates")
    # Empty identifiers and empty label definitions carry no identity or meaning.
    for path, values in (("cells.ids", cells.get("ids")), ("cells.donor_ids", cells.get("donor_ids")),
                         ("genes.ids", genes.get("ids")), ("genes.unresolved_mappings", genes.get("unresolved_mappings")),
                         ("labels.vocabulary", labels.get("vocabulary")), ("labels.excluded", labels.get("excluded")),
                         ("labels.unlisted", labels.get("unlisted")),
                         ("preprocessing.steps", preprocessing.get("steps"))):
        if isinstance(values, list) and any(isinstance(x, str) and not x.strip() for x in values):
            errors.append(f"{path} must not contain empty strings")
    if isinstance(labels.get("definitions"), Mapping) and any(
            not k.strip() or not v.strip() for k, v in labels["definitions"].items()
            if isinstance(k, str) and isinstance(v, str)):
        errors.append("labels.definitions must not contain empty keys or values")
    if isinstance(rejection, Mapping):
        if set(rejection) - {"supported", "method"}:
            errors.append("labels.rejection contains unknown fields")
        if "method" in rejection and (not isinstance(rejection["method"], str) or not rejection["method"].strip()):
            errors.append("labels.rejection.method must be a non empty string")
    if isinstance(manifest.get("pretraining_overlap"), Mapping):
        status = manifest["pretraining_overlap"].get("status")
        if status is not None and status not in ("confirmed_overlap", "evidence_no_overlap", "potential_overlap", "unknown"):
            errors.append("pretraining_overlap.status is not recognised")
        refs = manifest["pretraining_overlap"].get("evidence_refs")
        if isinstance(refs, list) and any(isinstance(x, Mapping) and (set(x) - {"ref", "sha256"} or not str(x.get("ref", "")).strip()) for x in refs):
            errors.append("pretraining_overlap.evidence_refs must contain only non empty ref and sha256")
    if isinstance(counts, Mapping) and any(
            not str(batch_id).strip() or (isinstance(groups, Mapping) and any(not str(g).strip() for g in groups))
            for batch_id, groups in counts.items()):
        errors.append("batch.batch_by_group keys must be non empty strings")
    if _is_number(stability.get("median_cosine")) and _is_number(stability.get("minimum_cosine")) and stability["median_cosine"] < stability["minimum_cosine"]:
        errors.append("stability.median_cosine must not be below minimum_cosine")
    if isinstance(cells.get("ids"), list) and _is_int(stability.get("label_flip_cells")) and stability["label_flip_cells"] > len(cells["ids"]):
        errors.append("stability.label_flip_cells must not exceed cells.ids length")
    if _is_int(truncation.get("label_flip_cells")) and _is_int(truncation.get("total_cells")) and truncation["label_flip_cells"] > truncation["total_cells"]:
        errors.append("truncation.label_flip_cells must not exceed total_cells")
    return errors


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    data: dict[str, Any] = {}
    for key, value in pairs:
        if key in data:
            raise ValueError("duplicate JSON key in manifest or report")
        data[key] = value
    return data


def _reject_json_constant(value: str) -> Any:
    raise ValueError("non standard JSON constant in manifest or report")


def load_manifest(path: str | Path) -> dict[str, Any]:
    data = json.loads(
        Path(path).read_text(),
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_json_constant,
    )
    if not isinstance(data, dict):
        raise ValueError("manifest must be a JSON object")
    errors = validate_manifest(data)
    if errors:
        raise ValueError("invalid manifest: " + "; ".join(errors))
    return data


def migrate_manifest(
    manifest: Mapping[str, Any],
    *,
    evidence_provenance: Sequence[Mapping[str, Any]] | None = None,
) -> dict[str, Any]:
    """Explicitly migrate a manifest to schema 1.1.

    A 1.0 manifest gains an empty evidence provenance list unless
    records are supplied. Empty provenance assesses as UNVERIFIED. It
    is never upgraded to verified by migration.
    """
    errors = validate_manifest(manifest)
    if errors:
        raise ValueError("invalid manifest: " + "; ".join(errors))
    migrated = copy.deepcopy(dict(manifest))
    migrated["schema_version"] = MANIFEST_SCHEMA_VERSION
    if evidence_provenance is not None:
        migrated["evidence_provenance"] = copy.deepcopy(list(evidence_provenance))
    elif "evidence_provenance" not in migrated:
        migrated["evidence_provenance"] = []
    errors = validate_manifest(migrated)
    if errors:
        raise ValueError("invalid migrated manifest: " + "; ".join(errors))
    return migrated


def load_report(path: str | Path) -> dict[str, Any]:
    """Load a saved report with strict JSON parsing."""
    data = json.loads(
        Path(path).read_text(),
        object_pairs_hook=_reject_duplicate_keys,
        parse_constant=_reject_json_constant,
    )
    if not isinstance(data, dict):
        raise ValueError("report must be a JSON object")
    errors = validate_report(data)
    if errors:
        raise ValueError("invalid report: " + "; ".join(errors))
    return data


def _normalise_organism(value: Any) -> str:
    return " ".join(str(value).strip().casefold().split())


def _manifest_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing: list[str] = []
    invalid: list[str] = []
    for side, manifest in (("reference", ref), ("candidate", cand)):
        for path in REQUIRED_PATHS:
            if _missing(_get(manifest, path)):
                missing.append(f"{side}.{path}")
        checkpoint = _get(manifest, "model.checkpoint_sha256")
        if not _missing(checkpoint) and (
            not isinstance(checkpoint, str)
            or len(checkpoint) != 64
            or any(char not in "0123456789abcdefABCDEF" for char in checkpoint)
        ):
            invalid.append(f"{side}.model.checkpoint_sha256")
    dataset_values = {
        field: [_get(ref, f"dataset.{field}"), _get(cand, f"dataset.{field}")]
        for field in ("id", "version")
    }
    for field, values in dataset_values.items():
        if all(isinstance(x, str) and x.strip() for x in values) and values[0].strip() != values[1].strip():
            missing.append(f"dataset.{field}_compatibility")
    organisms = [_get(ref, "dataset.organism"), _get(cand, "dataset.organism")]
    organism_alias_unresolved = False
    if all(isinstance(x, str) and x.strip() for x in organisms):
        normalised = [_normalise_organism(x) for x in organisms]
        if normalised[0] != normalised[1]:
            # "human" and "Homo sapiens" can denote the same species, but
            # the manifest carries no shared taxon identifier or ontology
            # reference to establish that equivalence. That is unresolved
            # compatibility (UNKNOWN, blocking PASS), not proven mismatch
            # (FAIL) and not assumed equivalence (PASS). Other differing
            # organism names remain a recorded mismatch.
            if set(normalised) == {"human", "homo sapiens"}:
                organism_alias_unresolved = True
                missing.append("dataset.organism_alias_compatibility")
            else:
                invalid.append("dataset.organism mismatch")
    if invalid:
        return _gate(
            "manifest_completeness", "FAIL",
            ["Recorded manifest fields are structurally invalid."],
            _refs(ref, cand), missing,
            ["Correct invalid manifest fields from source evidence."],
            {"invalid_fields": invalid},
        )
    if missing:
        findings = []
        actions = []
        if organism_alias_unresolved:
            findings.append("Recorded organism names may be aliases for the same species, but no shared taxon identifier or ontology reference establishes equivalence.")
            actions.append("Record the same organism name on both artifacts or a shared taxon identifier from source evidence.")
        if any(item.startswith("dataset.") and item.endswith("_compatibility") and item != "dataset.organism_alias_compatibility" for item in missing):
            findings.append("Recorded dataset identity or version differs. Cross dataset reuse compatibility is not established by coincident cell identifiers.")
            actions.append("Record a shared dataset identity and version or a documented cross dataset identity mapping from source evidence.")
        if any(not item.endswith("_compatibility") for item in missing):
            findings.append("Required provenance fields are missing and remain UNKNOWN.")
            actions.append("Supply the missing fields from source evidence before claiming compatibility.")
        return _gate(
            "manifest_completeness", "UNKNOWN",
            findings,
            _refs(ref, cand), missing,
            actions,
            {"organism_values": organisms} if organism_alias_unresolved else None,
        )
    return _gate(
        "manifest_completeness", "PASS",
        ["All required manifest fields are recorded. This is completeness only, not biological validity."],
        _refs(ref, cand),
    )


def _as_list(value: Any) -> list[Any] | None:
    return list(value) if isinstance(value, list) else None


def _identity_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    ref_ids = _as_list(_get(ref, "cells.ids"))
    cand_ids = _as_list(_get(cand, "cells.ids"))
    missing = []
    if ref_ids is None:
        missing.append("reference.cells.ids")
    if cand_ids is None:
        missing.append("candidate.cells.ids")
    if ref_ids == []:
        missing.append("reference.cells.ids")
    if cand_ids == []:
        missing.append("candidate.cells.ids")
    if _as_list(_get(ref, "cells.donor_ids")) is None:
        missing.append("reference.cells.donor_ids")
    if _as_list(_get(cand, "cells.donor_ids")) is None:
        missing.append("candidate.cells.donor_ids")
    if missing:
        return _gate("cell_identity", "UNKNOWN", ["Cell identity cannot be established."], _refs(ref, cand), missing)
    findings = []
    details: dict[str, Any] = {
        "reference_cells": len(ref_ids),
        "candidate_cells": len(cand_ids),
        "reference_duplicate_ids": len(ref_ids) - len(set(map(str, ref_ids))),
        "candidate_duplicate_ids": len(cand_ids) - len(set(map(str, cand_ids))),
        "same_order": ref_ids == cand_ids,
        "same_set": set(map(str, ref_ids)) == set(map(str, cand_ids)),
    }
    ref_donors = _as_list(_get(ref, "cells.donor_ids"))
    cand_donors = _as_list(_get(cand, "cells.donor_ids"))
    if ref_donors is not None:
        details["reference_donors"] = len(set(map(str, ref_donors)))
    if cand_donors is not None:
        details["candidate_donors"] = len(set(map(str, cand_donors)))
    if ref_donors is not None and cand_donors is not None and len(ref_donors) == len(ref_ids) and len(cand_donors) == len(cand_ids):
        ref_map = {str(cell): str(donor) for cell, donor in zip(ref_ids, ref_donors)}
        cand_map = {str(cell): str(donor) for cell, donor in zip(cand_ids, cand_donors)}
        shared = set(ref_map) & set(cand_map)
        details["donor_mapping_mismatches"] = sum(ref_map[cell] != cand_map[cell] for cell in shared)
        if details["donor_mapping_mismatches"]:
            findings.append("Same cells carry different donor identifiers across artifacts.")
    if details["reference_duplicate_ids"] or details["candidate_duplicate_ids"]:
        findings.append("Duplicate cell identifiers are present.")
    if not details["same_set"]:
        findings.append("Cell identifier sets differ.")
    elif not details["same_order"]:
        findings.append("Cell identifiers match as a set but row order differs.")
    if findings:
        return _gate("cell_identity", "FAIL", findings, _refs(ref, cand), details=details,
                     actions=["Align artifacts by verified cell identity before reuse."])
    return _gate("cell_identity", "PASS", ["Cell identifiers are unique and identical in order."], _refs(ref, cand), details=details)


def _gene_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    fields = ("genes.namespace", "genes.vocabulary_version", "genes.ids")
    missing = [f"{side}.{path}" for side, m in (("reference", ref), ("candidate", cand)) for path in fields if _missing(_get(m, path))]
    findings: list[str] = []
    if not _missing(_get(ref, "genes.namespace")) and not _missing(_get(cand, "genes.namespace")) and _get(ref, "genes.namespace") != _get(cand, "genes.namespace"):
        findings.append("Gene identifier namespaces differ. Similar names are not assumed equivalent.")
    if not _missing(_get(ref, "genes.vocabulary_version")) and not _missing(_get(cand, "genes.vocabulary_version")) and _get(ref, "genes.vocabulary_version") != _get(cand, "genes.vocabulary_version"):
        findings.append("Gene vocabulary versions differ.")
    ref_ids = _get(ref, "genes.ids") if isinstance(_get(ref, "genes.ids"), list) else None
    cand_ids = _get(cand, "genes.ids") if isinstance(_get(cand, "genes.ids"), list) else None
    details: dict[str, Any] = {}
    if ref_ids is not None and cand_ids is not None:
        details = {"reference_genes": len(ref_ids), "candidate_genes": len(cand_ids),
            "reference_duplicate_ids": len(ref_ids) - len(set(ref_ids)),
            "candidate_duplicate_ids": len(cand_ids) - len(set(cand_ids)),
            "missing_from_candidate": len(set(ref_ids) - set(cand_ids)),
            "missing_from_reference": len(set(cand_ids) - set(ref_ids)),
            "same_order": ref_ids == cand_ids}
        if details["reference_duplicate_ids"] or details["candidate_duplicate_ids"]:
            findings.append("Duplicate gene identifiers are present.")
        if details["missing_from_candidate"] or details["missing_from_reference"]:
            findings.append("Gene identifier sets differ.")
        elif not details["same_order"]:
            findings.append("Gene identifiers match as a set but feature order differs.")
    for side, manifest in (("reference", ref), ("candidate", cand)):
        value = _get(manifest, "genes.unresolved_mappings")
        if value is None:
            missing.append(f"{side}.genes.unresolved_mappings")
        if isinstance(value, list) and value:
            findings.append(f"{side} records unresolved gene mappings.")
    if findings:
        return _gate("gene_vocabulary", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Resolve identifiers through explicit versioned mapping provenance or restrict the claim."])
    if missing:
        return _gate("gene_vocabulary", "UNKNOWN", ["Gene identity or vocabulary evidence is incomplete."], _refs(ref, cand), missing,
                     ["Record namespace, vocabulary version and explicit gene identifiers with mapping provenance."], details)
    return _gate("gene_vocabulary", "PASS", ["Gene namespace, vocabulary version, identifiers and order match on recorded evidence."], _refs(ref, cand), details=details)


def _input_scale_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    values = {}
    missing = []
    unknown = []
    for side, manifest in (("reference", ref), ("candidate", cand)):
        value = _get(manifest, "preprocessing.input_scale")
        values[side] = value
        if _missing(value):
            missing.append(f"{side}.preprocessing.input_scale")
        elif value not in KNOWN_INPUT_SCALES:
            unknown.append(f"{side}.preprocessing.input_scale={value}")
    if missing or unknown:
        return _gate("input_scale", "UNKNOWN", ["Input scale is missing or not a recognised documented scale. No transformation was inferred."], _refs(ref, cand), missing + unknown,
                     ["Record the exact input scale and preprocessing steps from source evidence."],
                     {"values": values})
    if values["reference"] == values["candidate"] == "other_documented":
        details = [_get(ref, "preprocessing.scale_detail"), _get(cand, "preprocessing.scale_detail")]
        if _missing(details[0]) or _missing(details[1]) or details[0] != details[1]:
            return _gate("input_scale", "UNKNOWN", ["Other documented scale requires identical recorded scale detail."], _refs(ref, cand), ["preprocessing.scale_detail"], details={"values": values})
    if values["reference"] != values["candidate"]:
        return _gate("input_scale", "FAIL", ["Documented input scales differ."], _refs(ref, cand), details={"values": values},
                     actions=["Do not reuse outputs as if input scales matched. Reprocess under a documented common contract or bound the claim to pipeline comparison."])
    details_recorded = [_get(ref, "preprocessing.scale_detail"), _get(cand, "preprocessing.scale_detail")]
    if all(not _missing(x) for x in details_recorded) and details_recorded[0] != details_recorded[1]:
        return _gate("input_scale", "UNKNOWN", ["Recorded scale details differ. No transformation was inferred."], _refs(ref, cand),
                     ["preprocessing.scale_detail"], details={"values": values})
    return _gate("input_scale", "PASS", ["Documented input scales match."], _refs(ref, cand), details={"values": values})


def _checkpoint_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], operation: str) -> dict[str, Any]:
    fields = ("model.id", "model.version", "model.architecture", "model.checkpoint_sha256", "model.training_vocabulary", "model.input_dimension", "preprocessing.steps")
    missing = []
    differences = {}
    for field in fields:
        left, right = _get(ref, field), _get(cand, field)
        if _missing(left):
            missing.append(f"reference.{field}")
        if _missing(right):
            missing.append(f"candidate.{field}")
        comparable = (str(left).casefold(), str(right).casefold()) if field == "model.checkpoint_sha256" else (left, right)
        if not _missing(left) and not _missing(right) and comparable[0] != comparable[1]:
            differences[field] = {"reference": left, "candidate": right}
    if differences:
        result = "FAIL" if operation == "direct_embedding_comparison" else "UNKNOWN"
        finding = (
            "Checkpoint or preprocessing contract differs, so direct embedding comparison is invalid."
            if result == "FAIL" else
            "Checkpoint or preprocessing contract differs. Compatibility for the named operation cannot be assumed."
        )
        return _gate("checkpoint", result, [finding], _refs(ref, cand), missing,
                     ["Use the same verified checkpoint contract for direct comparison or state a bounded pipeline comparison."],
                     {"differences": differences})
    if missing:
        return _gate("checkpoint", "UNKNOWN", ["Checkpoint identity cannot be established from model names alone."], _refs(ref, cand), missing)
    return _gate("checkpoint", "PASS", ["Recorded checkpoint and preprocessing contract fields match."], _refs(ref, cand))


def _truncation_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing = []
    findings = []
    details: dict[str, Any] = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        trunc = manifest.get("truncation") if isinstance(manifest.get("truncation"), Mapping) else {}
        details[side] = dict(trunc)
        for field in ("sequence_limit", "rule", "truncated_cells", "total_cells", "label_flip_cells"):
            if _missing(trunc.get(field)):
                missing.append(f"{side}.truncation.{field}")
        truncated = trunc.get("truncated_cells")
        flips = trunc.get("label_flip_cells")
        if isinstance(truncated, (int, float)) and truncated > 0:
            findings.append(f"{side} records {int(truncated)} truncated cells.")
        if isinstance(flips, (int, float)) and flips > 0:
            findings.append(f"{side} records {int(flips)} cells with truncation related label flips.")
    if findings:
        return _gate("truncation", "FAIL", findings + ["Truncation information loss is present and must bound reuse."], _refs(ref, cand), missing,
                     ["Report truncation burden and stability, use a validated longer context route, or restrict conclusions."],
                     details)
    if missing:
        return _gate("truncation", "UNKNOWN", ["Truncation burden cannot be established."], _refs(ref, cand), missing, details=details)
    return _gate("truncation", "PASS", ["Recorded evidence shows no truncated cells under the stated limit and rule."], _refs(ref, cand), details=details)


def _label_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing = []
    findings = []
    details: dict[str, Any] = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        labels = manifest.get("labels") if isinstance(manifest.get("labels"), Mapping) else {}
        details[side] = {
            "vocabulary_size": len(labels.get("vocabulary", [])) if isinstance(labels.get("vocabulary"), list) else None,
            "excluded_labels": labels.get("excluded", []),
            "unlisted_labels": labels.get("unlisted", []),
        }
        for field in ("vocabulary", "definitions", "mapping_version"):
            if _missing(labels.get(field)):
                missing.append(f"{side}.labels.{field}")
        for field in ("excluded", "unlisted"):
            if labels.get(field) is None:
                missing.append(f"{side}.labels.{field}")
        if labels.get("excluded"):
            findings.append(f"{side} excludes recorded source labels, so unrestricted label reuse is invalid.")
        if labels.get("unlisted"):
            findings.append(f"{side} contains unlisted source labels.")
    for side, manifest in (("reference", ref), ("candidate", cand)):
        vocab = _get(manifest, "labels.vocabulary")
        definitions = _get(manifest, "labels.definitions")
        if isinstance(vocab, list) and len(vocab) != len(set(vocab)):
            findings.append(f"{side} label vocabulary contains duplicates.")
        if isinstance(vocab, list) and isinstance(definitions, Mapping) and set(definitions) != set(vocab):
            findings.append(f"{side} label definition keys do not match its vocabulary.")
    ref_vocab, cand_vocab = _get(ref, "labels.vocabulary"), _get(cand, "labels.vocabulary")
    ref_defs, cand_defs = _get(ref, "labels.definitions"), _get(cand, "labels.definitions")
    if isinstance(ref_vocab, list) and isinstance(cand_vocab, list) and set(map(str, ref_vocab)) != set(map(str, cand_vocab)):
        findings.append("Label vocabularies differ.")
    elif isinstance(ref_vocab, list) and isinstance(cand_vocab, list) and ref_vocab != cand_vocab:
        findings.append("Label vocabulary order differs, so probability columns do not align.")
    if isinstance(ref_defs, Mapping) and isinstance(cand_defs, Mapping) and dict(ref_defs) != dict(cand_defs):
        findings.append("Label definitions differ. Identical names are not assumed to have identical meanings.")
    if _get(ref, "labels.mapping_version") != _get(cand, "labels.mapping_version") and not _missing(_get(ref, "labels.mapping_version")) and not _missing(_get(cand, "labels.mapping_version")):
        findings.append("Label mapping versions differ.")
    if findings:
        return _gate("label_compatibility", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Use a versioned complete label map and state excluded or unsupported states."])
    if missing:
        return _gate("label_compatibility", "UNKNOWN", ["Label semantics cannot be established from names alone."], _refs(ref, cand), missing, details=details)
    return _gate("label_compatibility", "PASS", ["Recorded label vocabulary, definitions and mapping version match with no excluded or unlisted labels."], _refs(ref, cand), details=details)


def _rejection_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing = []
    findings = []
    for side, manifest in (("reference", ref), ("candidate", cand)):
        labels = manifest.get("labels") if isinstance(manifest.get("labels"), Mapping) else {}
        rejection = labels.get("rejection") if isinstance(labels.get("rejection"), Mapping) else None
        if rejection is None or _missing(rejection.get("supported")):
            missing.append(f"{side}.labels.rejection.supported")
        elif rejection.get("supported") is False:
            findings.append(f"{side} forces classification without a recorded rejection or abstention path.")
        elif rejection.get("supported") is True and _missing(rejection.get("method")):
            missing.append(f"{side}.labels.rejection.method")
    if findings:
        return _gate("label_rejection", "FAIL", findings, _refs(ref, cand), missing,
                     ["Add a validated rejection path or state that novel and unsupported states are forced into known classes."])
    if missing:
        return _gate("label_rejection", "UNKNOWN", ["Rejection behaviour cannot be established."], _refs(ref, cand), missing)
    return _gate("label_rejection", "PASS", ["A rejection method is recorded for both artifacts."], _refs(ref, cand))


def _donor_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing = []
    findings = []
    details: dict[str, Any] = {}
    parsed: dict[str, dict[str, dict[str, set[str]]]] = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        cells = manifest.get("cells") if isinstance(manifest.get("cells"), Mapping) else {}
        ids = cells.get("ids") if isinstance(cells.get("ids"), list) else None
        donors = cells.get("donor_ids") if isinstance(cells.get("donor_ids"), list) else None
        partitions = cells.get("partitions") if isinstance(cells.get("partitions"), Mapping) else None
        if ids is None:
            missing.append(f"{side}.cells.ids")
        if donors is None:
            missing.append(f"{side}.cells.donor_ids")
        if not partitions or not {"train", "test"}.issubset(partitions):
            missing.append(f"{side}.cells.partitions.train_and_test")
            continue
        parsed[side] = {}
        cell_to_donor = {str(cell): str(donor) for cell, donor in zip(ids or [], donors or [])}
        covered_cells: set[str] = set()
        for name, part in partitions.items():
            if not isinstance(part, Mapping):
                missing.append(f"{side}.cells.partitions.{name}")
                continue
            part_cells = set(map(str, part.get("cell_ids", []))) if isinstance(part.get("cell_ids"), list) else set()
            part_donors = set(map(str, part.get("donor_ids", []))) if isinstance(part.get("donor_ids"), list) else set()
            if not isinstance(part.get("cell_ids"), list):
                missing.append(f"{side}.cells.partitions.{name}.cell_ids")
            if not isinstance(part.get("donor_ids"), list):
                missing.append(f"{side}.cells.partitions.{name}.donor_ids")
            # Coverage and disjointness are vacuous for an empty required
            # partition. Donor separation evidence needs at least one cell
            # and one donor in each of train and test on each side. An
            # empty required partition is therefore UNKNOWN, not PASS.
            # Extra partitions are not required partitions and are
            # unchanged by this rule.
            if (str(name) in ("train", "test")
                    and isinstance(part.get("cell_ids"), list)
                    and isinstance(part.get("donor_ids"), list)
                    and (not part_cells or not part_donors)):
                missing.append(f"{side}.cells.partitions.{name}.non_empty_cell_and_donor_ids")
            parsed[side][str(name)] = {"cells": part_cells, "donors": part_donors}
            covered_cells |= part_cells
            expected_donors = {cell_to_donor[cell] for cell in part_cells if cell in cell_to_donor}
            if part_cells - set(cell_to_donor):
                findings.append(f"{side} partition {name} contains cells absent from recorded cell identity.")
            if expected_donors != part_donors:
                findings.append(f"{side} partition {name} donor list does not match donors of its recorded cells.")
        details[side] = {name: {"donors": len(value["donors"]), "cells": len(value["cells"])} for name, value in parsed[side].items()}
        if ids is not None and covered_cells != set(map(str, ids)):
            findings.append(f"{side} partitions do not cover exactly the recorded cells.")
        names = sorted(parsed[side])
        for index, left in enumerate(names):
            for right in names[index + 1:]:
                if parsed[side][left]["donors"] & parsed[side][right]["donors"]:
                    findings.append(f"{side} donor overlap between {left} and {right}.")
                if parsed[side][left]["cells"] & parsed[side][right]["cells"]:
                    findings.append(f"{side} cell overlap between {left} and {right}.")
    if "reference" in parsed and "candidate" in parsed:
        for left in parsed["reference"]:
            for right in parsed["candidate"]:
                if left == right:
                    continue
                if parsed["reference"][left]["donors"] & parsed["candidate"][right]["donors"]:
                    findings.append(f"Cross artifact donor overlap between reference {left} and candidate {right}.")
                if parsed["reference"][left]["cells"] & parsed["candidate"][right]["cells"]:
                    findings.append(f"Cross artifact cell overlap between reference {left} and candidate {right}.")
    if findings:
        return _gate("donor_leakage", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Rebuild partitions with donor separation and rerun evaluation."])
    if missing:
        findings = ["Donor separation is unverified, not confirmed absent leakage."]
        if any(item.endswith(".non_empty_cell_and_donor_ids") for item in missing):
            findings.append("A required train or test partition is empty, so there is no held out donor separation to verify for that partition.")
        return _gate("donor_leakage", "UNKNOWN", findings, _refs(ref, cand), missing, details=details)
    return _gate("donor_leakage", "PASS", ["Recorded train and test partitions cover recorded cells and have disjoint donor and cell identifiers within and across artifacts."], _refs(ref, cand), details=details)


def _pretraining_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], evidence_base: str | Path | None = None) -> dict[str, Any]:
    findings = []
    missing = []
    details = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        item = manifest.get("pretraining_overlap") if isinstance(manifest.get("pretraining_overlap"), Mapping) else {}
        status = item.get("status")
        evidence = item.get("evidence_refs", [])
        details[side] = {"status": status, "evidence_refs": evidence}
        if status == "confirmed_overlap":
            findings.append(f"{side} has confirmed pretraining overlap.")
        elif status == "evidence_no_overlap" and evidence:
            resolved = []
            for item in evidence:
                if isinstance(item, Mapping):
                    raw_ref = str(item.get("ref", ""))
                    if evidence_base is None:
                        missing.append(f"{side}.pretraining_overlap.evidence_base")
                        resolved.append({"ref": raw_ref, "state": "missing_evidence_base"})
                        continue
                    bases = [evidence_base] if isinstance(evidence_base, (str, Path)) else list(evidence_base)
                    path = None
                    for base in bases:
                        try:
                            resolved_base = Path(base).resolve()
                            candidate = Path(raw_ref).resolve() if Path(raw_ref).is_absolute() else (resolved_base / raw_ref).resolve()
                        except (OSError, RuntimeError):
                            continue
                        if candidate == resolved_base or resolved_base in candidate.parents:
                            path = candidate
                            break
                    if path is None:
                        missing.append(f"{side}.pretraining_overlap.evidence_refs.inside_evidence_base")
                        resolved.append({"ref": raw_ref, "state": "outside_evidence_base"})
                        continue
                    if not path.is_file():
                        missing.append(f"{side}.pretraining_overlap.evidence_refs.local_file")
                        resolved.append({"ref": raw_ref, "state": "missing_file"})
                    else:
                        digest = hashlib.sha256(path.read_bytes()).hexdigest()
                        resolved.append({"ref": raw_ref, "sha256": digest, "state": "hash_match" if digest == str(item.get("sha256", "")).lower() else "hash_mismatch"})
                        if digest != str(item.get("sha256", "")).lower():
                            findings.append(f"{side} pretraining evidence hash does not match the referenced local file.")
            details[side]["resolved_evidence"] = resolved
        elif status == "evidence_no_overlap":
            missing.append(f"{side}.pretraining_overlap.evidence_refs")
        else:
            missing.append(f"{side}.pretraining_overlap.status")
    if findings:
        return _gate("pretraining_overlap", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Do not present the result as clean unseen cohort generalisation."])
    if missing:
        return _gate("pretraining_overlap", "UNKNOWN", ["Pretraining overlap is potential or UNKNOWN. Missing documentation is not evidence of absence."], _refs(ref, cand), missing, details=details)
    return _gate("pretraining_overlap", "PASS", ["Evidence of no overlap is recorded for both artifacts."], _refs(ref, cand), details=details)


def _batch_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing = []
    findings = []
    details: dict[str, Any] = {}
    group_vocabulary: dict[str, set[str] | None] = {}
    batch_vocabulary: dict[str, set[str] | None] = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        batch = manifest.get("batch") if isinstance(manifest.get("batch"), Mapping) else {}
        counts = batch.get("batch_by_group") if isinstance(batch.get("batch_by_group"), Mapping) else None
        details[side] = dict(batch)
        group_vocabulary[side] = (
            {str(group) for groups in counts.values() if isinstance(groups, Mapping)
             for group in groups}
            if counts else None
        )
        batch_vocabulary[side] = {str(batch_id) for batch_id in counts} if counts else None
        if _missing(batch.get("batch_field")):
            missing.append(f"{side}.batch.batch_field")
        if _missing(batch.get("group_field")):
            missing.append(f"{side}.batch.group_field")
        if not counts:
            missing.append(f"{side}.batch.batch_by_group")
            continue
        group_batches: dict[str, set[str]] = {}
        batch_groups: dict[str, set[str]] = {}
        for batch_id, groups in counts.items():
            if isinstance(groups, Mapping):
                for group, count in groups.items():
                    if isinstance(count, (int, float)) and count > 0:
                        group_batches.setdefault(str(group), set()).add(str(batch_id))
                        batch_groups.setdefault(str(batch_id), set()).add(str(group))
        total = sum(count for groups in counts.values() if isinstance(groups, Mapping) for count in groups.values() if _is_int(count))
        details[side]["total_count"] = total
        cell_ids = _get(manifest, "cells.ids")
        if isinstance(cell_ids, list) and total != len(cell_ids):
            findings.append(f"{side} batch counts do not reconcile with recorded cell count.")
        if len(group_batches) > 1 and len(batch_groups) > 1 and all(len(values) == 1 for values in group_batches.values()) and all(len(values) == 1 for values in batch_groups.values()):
            findings.append(f"{side} group is perfectly associated with batch in recorded counts. Association is not proof of causation, but group claims are confounded.")
    # Crossed structure inside each manifest is not compatibility. Both
    # artifacts must record the same batch field, group field and group
    # vocabulary before the batch gate can pass. Differing names could be
    # aliases, so compatibility is UNKNOWN rather than proven incompatible.
    incompatible: list[str] = []
    for field in ("batch_field", "group_field"):
        left, right = _get(ref, f"batch.{field}"), _get(cand, f"batch.{field}")
        if not _missing(left) and not _missing(right) and left != right:
            incompatible.append(f"Recorded batch.{field} differs across artifacts ({left} versus {right}), so a shared batch definition cannot be established.")
            missing.append(f"batch.{field}_compatibility")
    if (group_vocabulary["reference"] is not None and group_vocabulary["candidate"] is not None
            and group_vocabulary["reference"] != group_vocabulary["candidate"]):
        incompatible.append("Recorded batch group vocabulary differs across artifacts, so a shared group definition cannot be established.")
        missing.append("batch.group_vocabulary_compatibility")
    if (batch_vocabulary["reference"] is not None and batch_vocabulary["candidate"] is not None
            and batch_vocabulary["reference"] != batch_vocabulary["candidate"]):
        incompatible.append("Recorded batch vocabulary differs across artifacts, so a shared batch definition cannot be established.")
        missing.append("batch.batch_vocabulary_compatibility")
    crossed = True
    for side, manifest in (("reference", ref), ("candidate", cand)):
        counts = _get(manifest, "batch.batch_by_group")
        if not isinstance(counts, Mapping) or not counts:
            crossed = False
            continue
        group_batches: dict[str, set[str]] = {}
        batch_groups: dict[str, set[str]] = {}
        zero_entries = 0
        for batch_id, groups in counts.items():
            if isinstance(groups, Mapping):
                for group, count in groups.items():
                    if _is_int(count) and count > 0:
                        group_batches.setdefault(str(group), set()).add(str(batch_id))
                        batch_groups.setdefault(str(batch_id), set()).add(str(group))
                    elif count == 0:
                        zero_entries += 1
        details[side]["groups"] = len(group_batches)
        details[side]["batches"] = len(batch_groups)
        details[side]["zero_count_entries"] = zero_entries
        if len(group_batches) < 2 or len(batch_groups) < 2 or not all(len(values) >= 2 for values in group_batches.values()) or not all(len(values) >= 2 for values in batch_groups.values()):
            crossed = False
    if findings:
        return _gate("batch_confounders", "FAIL", findings + incompatible, _refs(ref, cand), missing, details=details,
                     actions=["Use crossed batches or restrict claims to descriptive association."])
    if missing or not crossed:
        unknown_findings = list(incompatible)
        if not crossed or any(not item.endswith("_compatibility") for item in missing):
            unknown_findings.append("Batch and confounder structure is not fully crossed in recorded counts.")
        return _gate("batch_confounders", "UNKNOWN", unknown_findings, _refs(ref, cand), missing, details=details)
    return _gate("batch_confounders", "PASS", ["Recorded batch by group counts are crossed. This does not prove absence of batch effects."], _refs(ref, cand), details=details)


def _stability_gate(ref: Mapping[str, Any], cand: Mapping[str, Any]) -> dict[str, Any]:
    missing = []
    findings = []
    details: dict[str, Any] = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        stability = manifest.get("stability") if isinstance(manifest.get("stability"), Mapping) else {}
        details[side] = dict(stability)
        if not stability:
            missing.append(f"{side}.stability")
            continue
        flips = stability.get("label_flip_cells")
        if _is_int(flips) and flips > 0:
            findings.append(f"{side} records {flips} label flip cells across saved replicates.")
        flip_rate = stability.get("any_replicate_flip_rate")
        if _is_number(flip_rate) and flip_rate > 0:
            findings.append(f"{side} records any replicate flip rate {flip_rate} across saved replicates.")
        replicates = stability.get("replicates")
        if not _is_int(replicates) or replicates < 2:
            missing.append(f"{side}.stability.replicates_at_least_2")
            continue
        exact = stability.get("exact_equal")
        max_diff = stability.get("maximum_absolute_difference")
        tolerance = stability.get("tolerance")
        cosines = [stability.get(field) for field in ("median_cosine", "minimum_cosine") if _is_number(stability.get(field))]
        if exact is False and max_diff == 0:
            findings.append(f"{side} records exact_equal false with maximum difference zero.")
        if exact is True and _is_number(max_diff) and max_diff != 0:
            findings.append(f"{side} records exact_equal true with nonzero maximum difference.")
        if (exact is True or max_diff == 0) and any(value < 0.999999999 for value in cosines):
            findings.append(f"{side} records exact repeat evidence with cosine below one.")
        if any(value <= 0 for value in cosines):
            findings.append(f"{side} records cosine at or below zero, which is severe repeat dissimilarity.")
        if findings:
            continue
        if exact is True:
            continue
        if max_diff == 0:
            continue
        if cosines and any(value < 0.999999999 for value in cosines):
            threshold = stability.get("cosine_threshold")
            if not _is_number(threshold):
                missing.append(f"{side}.stability.cosine_threshold")
                continue
            if any(value < threshold for value in cosines):
                findings.append(f"{side} repeat cosine is below its recorded threshold.")
                continue
        if _is_number(max_diff) and _is_number(tolerance):
            if max_diff > tolerance:
                findings.append(f"{side} repeat difference exceeds its recorded tolerance.")
            elif _missing(stability.get("tolerance_basis")):
                missing.append(f"{side}.stability.tolerance_basis")
            continue
        missing.append(f"{side}.stability.exact_equal_or_recorded_tolerance")
    if findings:
        return _gate("stability", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Report instability and test whether donor level conclusions change."])
    if missing:
        return _gate("stability", "UNKNOWN", ["Prediction or embedding stability cannot be established. No tolerance was invented."], _refs(ref, cand), missing, details=details)
    return _gate("stability", "PASS", ["Recorded repeat evidence is exact or within its recorded tolerance across at least two replicates. Label flips are claimed only where recorded."], _refs(ref, cand), details=details)


def _artifact_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], operation: str) -> dict[str, Any]:
    missing = []
    findings = []
    details = {}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        artifact = manifest.get("artifact") if isinstance(manifest.get("artifact"), Mapping) else {}
        details[side] = dict(artifact)
        for field in ("kind", "shape"):
            if _missing(artifact.get(field)):
                missing.append(f"{side}.artifact.{field}")
    ref_shape, cand_shape = _get(ref, "artifact.shape"), _get(cand, "artifact.shape")
    ref_kind, cand_kind = _get(ref, "artifact.kind"), _get(cand, "artifact.kind")
    # Shared recorded dimension against embedding width. When the
    # recorded dimensions differ across artifacts the checkpoint gate
    # already blocks compatibility, so this check is conditioned on a
    # shared dimension to avoid double counting that difference. A
    # shared dimension that contradicts embedding width is recorded
    # evidence contradicting itself and must not pass.
    ref_dimension = _get(ref, "model.input_dimension")
    cand_dimension = _get(cand, "model.input_dimension")
    if _is_int(ref_dimension) and ref_dimension == cand_dimension:
        for side, manifest in (("reference", ref), ("candidate", cand)):
            shape = _get(manifest, "artifact.shape")
            if (_get(manifest, "artifact.kind") == "embedding"
                    and isinstance(shape, list) and len(shape) == 2
                    and _is_int(shape[1]) and shape[1] != ref_dimension):
                findings.append(
                    f"{side} embedding width {shape[1]} contradicts recorded model input dimension {ref_dimension}.")
                details[side] = {**details[side], "model_input_dimension": ref_dimension}
    for side, kind in (("reference", ref_kind), ("candidate", cand_kind)):
        if kind and kind not in ("embedding", "probabilities", "expression_matrix"):
            findings.append(f"{side} artifact kind {kind} is not recognised.")
    if operation == "direct_embedding_comparison":
        if ref_kind and cand_kind and (ref_kind != "embedding" or cand_kind != "embedding"):
            findings.append("Direct embedding comparison requires embedding artifacts on both sides.")
        if isinstance(ref_shape, list) and isinstance(cand_shape, list) and ref_shape != cand_shape:
            findings.append("Embedding shapes differ, so direct geometry comparison is invalid.")
    elif operation == "saved_probability_reuse":
        if ref_kind and cand_kind and (ref_kind != "probabilities" or cand_kind != "probabilities"):
            findings.append("Saved probability reuse requires probability artifacts on both sides.")
        if isinstance(ref_shape, list) and isinstance(cand_shape, list) and ref_shape != cand_shape:
            findings.append("Probability shapes differ, so saved probability reuse is invalid.")
    if findings:
        return _gate("artifact_compatibility", "FAIL", findings, _refs(ref, cand), missing, details=details)
    if missing:
        return _gate("artifact_compatibility", "UNKNOWN", ["Artifact kind or shape is missing."], _refs(ref, cand), missing, details=details)
    return _gate("artifact_compatibility", "PASS", ["Recorded artifact kind and shape are compatible with the named operation."], _refs(ref, cand), details=details)


def _valid_timestamp(value: Any) -> bool:
    if not isinstance(value, str) or not value.strip():
        return False
    text = value.strip()
    try:
        parsed = datetime.fromisoformat(text[:-1] + "+00:00" if text.endswith(("Z", "z")) else text)
    except ValueError:
        return False
    return parsed.tzinfo is not None


def _manifest_identity(manifest: Mapping[str, Any]) -> dict[str, Any]:
    checkpoint_sha256 = _get(manifest, "model.checkpoint_sha256")
    if not (isinstance(checkpoint_sha256, str) and len(checkpoint_sha256) == 64
            and all(char in "0123456789abcdefABCDEF" for char in checkpoint_sha256)):
        # A malformed recorded hash is a gate FAIL, not a report the
        # validator rejects. Identity records null rather than copying
        # a value that is not a sha256 digest.
        checkpoint_sha256 = None
    return {
        "artifact_id": manifest.get("artifact_id"),
        "dataset_id": _get(manifest, "dataset.id"),
        "dataset_version": _get(manifest, "dataset.version"),
        "organism": _get(manifest, "dataset.organism"),
        "checkpoint_id": _get(manifest, "model.id"),
        "checkpoint_version": _get(manifest, "model.version"),
        "checkpoint_sha256": checkpoint_sha256,
        "manifest_schema_version": manifest.get("schema_version"),
    }


def _evidence_for_manifests(
    reference: Mapping[str, Any],
    candidate: Mapping[str, Any],
    *,
    evidence_base: str | Path | None,
    extra_records: Sequence[Mapping[str, Any]] = (),
    trust_framework_computed_digests: bool = False,
    now: str | None = None,
) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    refs: list[str] = []
    for side, manifest in (("reference", reference), ("candidate", candidate)):
        for record in manifest.get("evidence_provenance", []) if isinstance(manifest.get("evidence_provenance"), list) else []:
            if isinstance(record, Mapping):
                copied = dict(record)
                copied.setdefault("side", side)
                records.append(copied)
        for ref in manifest.get("evidence_refs", []) if isinstance(manifest.get("evidence_refs"), list) else []:
            refs.append(str(ref))
        gate_evidence = manifest.get("gate_evidence")
        if isinstance(gate_evidence, Mapping):
            for values in gate_evidence.values():
                if isinstance(values, list):
                    refs.extend(str(ref) for ref in values)
        pretraining = manifest.get("pretraining_overlap")
        if isinstance(pretraining, Mapping) and isinstance(pretraining.get("evidence_refs"), list):
            for item in pretraining["evidence_refs"]:
                if isinstance(item, Mapping) and isinstance(item.get("ref"), str):
                    # Pretraining evidence carries a digest but
                    # no creation time, source, software, or identity
                    # provenance. It can match a file and still stay
                    # UNVERIFIED.
                    records.append({
                        "schema_version": "1.0",
                        "ref": item["ref"],
                        "sha256": item.get("sha256"),
                        "created_at": None,
                        "source_identity": None,
                        "software_name": None,
                        "software_version": None,
                        "dataset_id": _get(manifest, "dataset.id"),
                        "checkpoint_id": _get(manifest, "model.id"),
                        "digest_origin": "supplied_by_source",
                        "side": side,
                    })
    for record in extra_records:
        if isinstance(record, Mapping):
            records.append(dict(record))
    return assess_evidence(
        records,
        refs=refs,
        evidence_base=evidence_base,
        trust_framework_computed_digests=trust_framework_computed_digests,
        now=now,
    )


def _checkpoint_for_manifests(
    reference: Mapping[str, Any],
    candidate: Mapping[str, Any],
) -> dict[str, Any]:
    """Compare the two recorded checkpoint contracts.

    This is a recorded manifest comparison. It does not independently
    verify a checkpoint file. Inspect uses the strict observed
    metadata mode instead.
    """
    reference_genes = _get(reference, "genes.ids")
    candidate_genes = _get(candidate, "genes.ids")
    contract = {
        "id": _get(reference, "model.id"),
        "gene_namespace": _get(reference, "genes.namespace"),
        "vocabulary_size": len(reference_genes) if isinstance(reference_genes, list) and reference_genes else None,
        "vocabulary_version": _get(reference, "genes.vocabulary_version"),
        "vocabulary_sha256": None,
        "max_sequence_length": _get(reference, "truncation.sequence_limit"),
        "embedding_dimension": _get(reference, "model.input_dimension"),
        "architecture": _get(reference, "model.architecture"),
        "model_version": _get(reference, "model.version"),
        "checkpoint_sha256": _get(reference, "model.checkpoint_sha256"),
        "expected_input_scale": _get(reference, "preprocessing.input_scale"),
        "preprocessing_steps": _get(reference, "preprocessing.steps"),
        "organism": _get(reference, "dataset.organism"),
    }
    candidate_record = {
        "gene_ids": candidate_genes if isinstance(candidate_genes, list) else None,
        "gene_namespace": _get(candidate, "genes.namespace"),
        "organism": _get(candidate, "dataset.organism"),
        "input_scale": _get(candidate, "preprocessing.input_scale"),
        "preprocessing_steps": _get(candidate, "preprocessing.steps"),
        "embedding_dimension": _get(candidate, "model.input_dimension"),
        "architecture": _get(candidate, "model.architecture"),
        "model_id": _get(candidate, "model.id"),
        "model_version": _get(candidate, "model.version"),
        "checkpoint_sha256": _get(candidate, "model.checkpoint_sha256"),
    }
    observed = {
        "checkpoint_sha256": _get(candidate, "model.checkpoint_sha256"),
        "checkpoint_sha256_basis": "candidate_declared",
        "architecture": _get(candidate, "model.architecture"),
        "model_version": _get(candidate, "model.version"),
        "config": {
            "fields": {
                "vocab_size": len(candidate_genes) if isinstance(candidate_genes, list) and candidate_genes else None,
                "max_position_embeddings": _get(candidate, "truncation.sequence_limit"),
                "hidden_size": _get(candidate, "model.input_dimension"),
            }
        },
    }
    return verify_checkpoint_compatibility(
        contract,
        candidate_record,
        vocabulary=reference_genes if isinstance(reference_genes, list) and reference_genes else None,
        vocabulary_version=_get(reference, "genes.vocabulary_version"),
        vocabulary_complete=True,
        observed=observed,
        declared_metadata_sufficient=True,
    )


def _gate_reason_codes(gate: Mapping[str, Any]) -> list[str]:
    codes = [f"{str(gate['gate']).upper()}_{gate['result']}"]
    if any("gate_evidence" in item for item in gate.get("missing_information", [])):
        codes.append("GATE_EVIDENCE_MISSING_FROM_ONE_OR_BOTH_ARTIFACTS")
    if gate.get("missing_information"):
        codes.append("CRITICAL_INFORMATION_MISSING")
    return sorted(set(codes))


def _report_quality(
    *,
    overall: str,
    gates: Sequence[Mapping[str, Any]],
    evidence: Mapping[str, Any],
    checkpoint: Mapping[str, Any],
    identities: Mapping[str, Any],
    generated_at: str | None,
    warnings: Sequence[str],
    reproducibility_status: str,
    disposition_reason_codes: Sequence[str] = (),
    migration: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    counts = Counter(str(gate["result"]) for gate in gates)
    missing_critical = sorted(
        {str(item) for gate in gates for item in gate.get("missing_information", [])}
        | {f"evidence.{field}" for item in evidence.get("items", []) if isinstance(item, Mapping)
           for field in item.get("missing_provenance_fields", [])}
        | {f"checkpoint.{item}" for item in checkpoint.get("missing_information", [])}
    )
    actions: list[str] = []
    for source in (
        [action for gate in gates for action in gate.get("corrective_actions", [])],
        list(evidence.get("corrective_actions", [])),
        list(checkpoint.get("corrective_actions", [])),
    ):
        for action in source:
            if action not in actions:
                actions.append(str(action))
    reason_codes = sorted(
        {code for gate in gates for code in gate.get("reason_codes", [])}
        | set(evidence.get("reason_codes", []))
        | set(checkpoint.get("reason_codes", []))
        | set(disposition_reason_codes)
        | {f"OVERALL_{overall}"}
    )
    return {
        "schema_version": "1.0",
        "overall_disposition": overall,
        "gate_counts": {result: counts.get(result, 0) for result in RESULTS},
        "critical_gates": list(GATE_NAMES),
        "critical_failed_gates": [gate["gate"] for gate in gates if gate["result"] == "FAIL"],
        "critical_unknown_gates": [gate["gate"] for gate in gates if gate["result"] == "UNKNOWN"],
        "evidence_status": evidence.get("status"),
        "evidence_verification_basis": evidence.get("verification_basis"),
        "checkpoint_compatibility_status": checkpoint.get("status"),
        "missing_critical_information": missing_critical,
        "warnings": list(warnings),
        "reproducibility_status": reproducibility_status,
        "corrective_actions": actions,
        "reason_codes": reason_codes,
        "framework_name": FRAMEWORK_NAME,
        "framework_version": FRAMEWORK_VERSION,
        "report_schema_version": SCHEMA_VERSION,
        "generated_at": generated_at,
        "dataset_identities": {
            side: {
                "dataset_id": identity.get("dataset_id"),
                "dataset_version": identity.get("dataset_version"),
                "organism": identity.get("organism"),
            }
            for side, identity in identities.items()
        },
        "checkpoint_identities": {
            side: {
                "checkpoint_id": identity.get("checkpoint_id"),
                "checkpoint_version": identity.get("checkpoint_version"),
                "checkpoint_sha256": identity.get("checkpoint_sha256"),
            }
            for side, identity in identities.items()
        },
        "migration": dict(migration) if migration is not None else {
            "current_report_schema_version": SCHEMA_VERSION,
            "legacy_report_schema_versions_supported": sorted(LEGACY_SCHEMA_VERSIONS),
            "manifest_schema_versions_supported": list(SUPPORTED_MANIFEST_SCHEMA_VERSIONS),
            "migrated_from": None,
        },
    }


def run_preflight(
    reference: Mapping[str, Any],
    candidate: Mapping[str, Any],
    operation: str = "direct_embedding_comparison",
    input_hashes: Mapping[str, str] | None = None,
    evidence_base: str | Path | None = None,
    *,
    generated_at: str | None = None,
    evidence_records: Sequence[Mapping[str, Any]] = (),
    trust_framework_computed_digests: bool = False,
    checkpoint_verification: Mapping[str, Any] | None = None,
    require_verified_evidence: bool = False,
) -> dict[str, Any]:
    """Run all gates and return a versioned report.

    Existing gate fields, gate order, and disposition meaning are
    preserved. Schema 1.3 adds evidence integrity, checkpoint
    compatibility, identities, timestamp, framework version, machine
    reason codes, and a report quality summary. Overall PASS requires
    every gate PASS, checkpoint compatibility COMPATIBLE, and evidence
    integrity VERIFIED. Missing or unverified evidence caps the
    overall disposition at UNKNOWN for every manifest schema version,
    legacy schema 1.0 included. Legacy manifests still parse and
    report UNKNOWN. They do not preserve a PASS disposition.
    ``require_verified_evidence`` is retained for call compatibility
    and is now always in effect.
    """
    if operation not in OPERATIONS:
        raise ValueError(f"operation must be one of {OPERATIONS}")
    for name, manifest in (("reference", reference), ("candidate", candidate)):
        if not isinstance(manifest, Mapping):
            raise ValueError(f"invalid {name} manifest: manifest must be an object")
        errors = validate_manifest(manifest)
        if errors:
            raise ValueError(f"invalid {name} manifest: " + "; ".join(errors))
    timestamp = generated_at or utc_now_iso()
    if not _valid_timestamp(timestamp):
        raise ValueError("generated_at must be an ISO 8601 timestamp with timezone")
    gates = [
        _manifest_gate(reference, candidate),
        _identity_gate(reference, candidate),
        _gene_gate(reference, candidate),
        _input_scale_gate(reference, candidate),
        _checkpoint_gate(reference, candidate, operation),
        _truncation_gate(reference, candidate),
        _label_gate(reference, candidate),
        _rejection_gate(reference, candidate),
        _donor_gate(reference, candidate),
        _pretraining_gate(reference, candidate, evidence_base),
        _batch_gate(reference, candidate),
        _stability_gate(reference, candidate),
        _artifact_gate(reference, candidate, operation),
    ]
    for gate in gates:
        # Evidence is attributed by side. A PASS requires non empty gate
        # evidence from each artifact. One artifact cannot borrow the
        # other artifact evidence, and top level evidence_refs do not
        # substitute for per gate evidence on either side.
        by_side: dict[str, list[str]] = {}
        for side, manifest in (("reference", reference), ("candidate", candidate)):
            gate_evidence = manifest.get("gate_evidence")
            values = gate_evidence.get(gate["gate"]) if isinstance(gate_evidence, Mapping) else None
            by_side[side] = sorted(set(values)) if isinstance(values, list) else []
        gate["evidence_refs_by_side"] = by_side
        gate["evidence_refs"] = sorted(set(by_side["reference"]) | set(by_side["candidate"]))
        if gate["result"] == "PASS":
            lacking = [side for side in ("reference", "candidate") if not by_side[side]]
            if lacking:
                gate["result"] = "UNKNOWN"
                gate["findings"] = gate["findings"] + ["Gate evidence is not recorded for both artifacts, so PASS is blocked. Evidence from one artifact does not cover the other."]
                gate["missing_information"] = sorted(set(
                    gate["missing_information"]
                    + [f"{side}.gate_evidence.{gate['gate']}" for side in lacking]))
                if not gate["corrective_actions"]:
                    gate["corrective_actions"] = [
                        "Record gate evidence references from both artifacts with complete provenance inside the evidence base."]
                gate["findings"] = gate["findings"]
        gate["critical"] = True
        gate["reason_codes"] = _gate_reason_codes(gate)

    evidence = _evidence_for_manifests(
        reference,
        candidate,
        evidence_base=evidence_base,
        extra_records=evidence_records,
        trust_framework_computed_digests=trust_framework_computed_digests,
        now=timestamp,
    )
    if checkpoint_verification is not None and (
        not isinstance(checkpoint_verification, Mapping)
        or checkpoint_verification.get("status") not in ("COMPATIBLE", "INCOMPATIBLE", "UNKNOWN")
        or not isinstance(checkpoint_verification.get("checks"), list)
        or not checkpoint_verification.get("checks")
    ):
        raise ValueError("checkpoint_verification must be a checkpoint verification result")
    checkpoint = (
        copy.deepcopy(dict(checkpoint_verification))
        if checkpoint_verification is not None
        else _checkpoint_for_manifests(reference, candidate)
    )
    results = Counter(gate["result"] for gate in gates)
    gate_overall = "FAIL" if results["FAIL"] else "UNKNOWN" if results["UNKNOWN"] else "PASS"
    overall = gate_overall
    disposition_codes: list[str] = []
    if overall == "PASS" and checkpoint.get("status") != "COMPATIBLE":
        overall = "UNKNOWN"
        disposition_codes.append("PASS_BLOCKED_BY_CHECKPOINT_COMPATIBILITY_NOT_COMPATIBLE")
    if overall == "PASS" and evidence.get("status") != "VERIFIED":
        overall = "UNKNOWN"
        item_statuses = {item.get("status") for item in evidence.get("items", [])
                         if isinstance(item, Mapping)}
        if evidence.get("status") in ("INVALID", "MISSING") or item_statuses & {"INVALID", "MISSING"}:
            disposition_codes.append("PASS_BLOCKED_BY_EVIDENCE_INVALID_OR_MISSING")
        if evidence.get("status") == "UNVERIFIED" or "UNVERIFIED" in item_statuses:
            disposition_codes.append("PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED")

    missing = sorted({item for gate in gates for item in gate["missing_information"]})
    identities = {
        "reference": _manifest_identity(reference),
        "candidate": _manifest_identity(candidate),
    }
    warnings = [
        "Overall disposition does not conceal individual FAIL or UNKNOWN gates.",
        "Compatibility on recorded fields is not proof of biological validity.",
        "No numerical trust score is produced.",
        "SHA-256 proves integrity against the recorded digest, not truth of the contents.",
    ]
    if evidence.get("status") != "VERIFIED":
        warnings.append(f"Evidence integrity is {evidence.get('status')} on a {evidence.get('verification_basis')} basis.")
    if checkpoint.get("status") != "COMPATIBLE":
        warnings.append(f"Checkpoint compatibility is {checkpoint.get('status')}.")
    if disposition_codes:
        warnings.append("Report quality reason codes record any PASS blocked by evidence or checkpoint status.")
    reproducibility_status = (
        "UNKNOWN" if evidence.get("status") in ("INVALID", "MISSING") or checkpoint.get("status") == "INCOMPATIBLE"
        else "REPRODUCIBLE" if evidence.get("status") == "VERIFIED" and checkpoint.get("status") == "COMPATIBLE"
        else "PARTIALLY_REPRODUCIBLE"
    )
    quality = _report_quality(
        overall=overall,
        gates=gates,
        evidence=evidence,
        checkpoint=checkpoint,
        identities=identities,
        generated_at=timestamp,
        warnings=warnings,
        reproducibility_status=reproducibility_status,
        disposition_reason_codes=disposition_codes,
    )
    canonical = json.dumps(
        {
            "reference": reference,
            "candidate": candidate,
            "operation": operation,
            "input_hashes": dict(input_hashes or {}),
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "resolved_pretraining_evidence": next(gate.get("details", {}) for gate in gates if gate["gate"] == "pretraining_overlap"),
            "evidence_status": evidence.get("status"),
            "evidence_items": [
                {
                    "ref": item.get("ref"),
                    "status": item.get("status"),
                    "expected_sha256": item.get("expected_sha256"),
                    "observed_sha256": item.get("observed_sha256"),
                }
                for item in evidence.get("items", [])
            ],
            "checkpoint_status": checkpoint.get("status"),
            "checkpoint_reason_codes": checkpoint.get("reason_codes", []),
            "overall_disposition": overall,
        },
        sort_keys=True, separators=(",", ":"), default=str,
    ).encode()
    return {
        "schema_version": SCHEMA_VERSION,
        "run_id": hashlib.sha256(canonical).hexdigest(),
        "generated_at": timestamp,
        "framework": {"name": FRAMEWORK_NAME, "version": FRAMEWORK_VERSION},
        "operation": operation,
        "inputs": {
            "reference_artifact_id": reference.get("artifact_id"),
            "candidate_artifact_id": candidate.get("artifact_id"),
            "input_hashes": dict(input_hashes or {}),
        },
        "identities": identities,
        "gates": gates,
        "overall_disposition": overall,
        "evidence_integrity": evidence,
        "checkpoint_compatibility": checkpoint,
        "report_quality": quality,
        "reason_codes": quality["reason_codes"],
        "warnings": warnings,
        "missing_information": missing,
        "reproducibility": {
            "engine": FRAMEWORK_NAME,
            "schema_version": SCHEMA_VERSION,
            "engine_version": ENGINE_VERSION,
            "framework_version": FRAMEWORK_VERSION,
            "generated_at": timestamp,
            "status": reproducibility_status,
            "deterministic_run_id": "sha256 of canonical manifests, operation, input hashes, engine and schema versions, resolved pretraining evidence content hashes, evidence status and digests, checkpoint status and reason codes, and overall disposition. Generated timestamp is excluded.",
            "foundation_inference_run": False,
            "network_used": False,
        },
    }


def _contains_key(value: Any, key: str) -> bool:
    if isinstance(value, Mapping):
        return key in value or any(_contains_key(item, key) for item in value.values())
    if isinstance(value, list):
        return any(_contains_key(item, key) for item in value)
    return False


def _is_sha256(value: Any) -> bool:
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdefABCDEF" for c in value)


def _string_list(value: Any, *, allow_empty: bool = True) -> bool:
    return (
        isinstance(value, list)
        and (allow_empty or bool(value))
        and all(isinstance(item, str) and item.strip() for item in value)
    )


def validate_report(report: Mapping[str, Any]) -> list[str]:
    """Validate the report contract without an external schema dependency.

    Legacy 1.0, 1.1, and 1.2 reports keep their original contract.
    Schema 1.3 additionally requires evidence integrity, checkpoint
    compatibility, report quality, identities, timestamp, framework
    version, and machine reason codes, and forbids a PASS that conceals
    an UNKNOWN critical gate, invalid or missing evidence, or a
    checkpoint that is not COMPATIBLE.
    """
    errors: list[str] = []
    if not isinstance(report, Mapping):
        return ["report must be an object"]
    version = report.get("schema_version")
    legacy_required = {"schema_version", "run_id", "operation", "inputs", "gates", "overall_disposition", "warnings", "missing_information", "reproducibility"}
    current_required = legacy_required | {
        "generated_at", "framework", "identities", "evidence_integrity",
        "checkpoint_compatibility", "report_quality", "reason_codes",
    }
    if version == SCHEMA_VERSION:
        if set(report) != current_required:
            errors.append("report keys do not match version 1.3 contract")
    elif version in LEGACY_SCHEMA_VERSIONS:
        if set(report) != legacy_required:
            errors.append("report keys do not match legacy version contract")
    else:
        errors.append("schema_version must be 1.3 or legacy 1.2, 1.1, or 1.0")
    run_id = report.get("run_id")
    if not isinstance(run_id, str) or len(run_id) != 64 or any(c not in "0123456789abcdef" for c in run_id):
        errors.append("run_id must be a sha256 hex string")
    if report.get("operation") not in OPERATIONS:
        errors.append("operation is not recognised")
    if report.get("overall_disposition") not in RESULTS:
        errors.append("overall_disposition must be PASS, FAIL, or UNKNOWN")
    if _contains_key(report, "trust_score"):
        errors.append("trust score is forbidden")
    inputs = report.get("inputs")
    if not isinstance(inputs, Mapping) or set(inputs) != {"reference_artifact_id", "candidate_artifact_id", "input_hashes"}:
        errors.append("inputs do not match version 1 contract")
    elif not isinstance(inputs.get("input_hashes"), Mapping) or not all(isinstance(k, str) and k.strip() and _is_sha256(v) for k, v in inputs["input_hashes"].items()):
        errors.append("input hashes must be sha256 hex strings")
    if isinstance(inputs, Mapping):
        for field in ("reference_artifact_id", "candidate_artifact_id"):
            if not isinstance(inputs.get(field), str) or not inputs[field].strip():
                errors.append(f"inputs.{field} must be a non empty string")

    gates = report.get("gates")
    if not isinstance(gates, list) or [gate.get("gate") if isinstance(gate, Mapping) else None for gate in gates] != list(GATE_NAMES):
        errors.append("gates must contain the thirteen gates once each in order")
        gates = gates if isinstance(gates, list) else []
    for gate in gates:
        if not isinstance(gate, Mapping) or gate.get("result") not in RESULTS:
            errors.append("every gate result must be PASS, FAIL or UNKNOWN")
            break
        if not {"gate", "result", "findings", "evidence_refs", "missing_information", "corrective_actions"}.issubset(gate):
            errors.append("every gate must contain findings, evidence, missing information and corrective actions")
            break
    gate_results_valid = bool(gates) and all(
        isinstance(gate, Mapping) and gate.get("result") in RESULTS for gate in gates
    )
    if gate_results_valid:
        gate_overall = "FAIL" if any(gate["result"] == "FAIL" for gate in gates) else "UNKNOWN" if any(gate["result"] == "UNKNOWN" for gate in gates) else "PASS"
        if version == SCHEMA_VERSION:
            # PASS may be blocked to UNKNOWN by evidence or checkpoint
            # quality. FAIL and UNKNOWN gates can never be upgraded.
            if gate_overall in ("FAIL", "UNKNOWN") and report.get("overall_disposition") != gate_overall:
                errors.append("overall_disposition does not match gate results")
            if gate_overall == "PASS" and report.get("overall_disposition") not in ("PASS", "UNKNOWN"):
                errors.append("overall_disposition does not match gate results")
        elif report.get("overall_disposition") != gate_overall:
            errors.append("overall_disposition does not match gate results")
    if gates and all(isinstance(gate, Mapping) for gate in gates):
        allowed_gate_fields = {
            "gate", "result", "findings", "evidence_refs", "evidence_refs_by_side",
            "missing_information", "corrective_actions", "details",
        }
        if version == SCHEMA_VERSION:
            allowed_gate_fields |= {"critical", "reason_codes"}
        for gate in gates:
            if set(gate) - allowed_gate_fields:
                errors.append("gate contains unknown fields")
            for field in ("findings", "evidence_refs", "missing_information", "corrective_actions"):
                if not _string_list(gate.get(field)):
                    errors.append(f"gate {field} must be an array of non empty strings")
            if isinstance(gate.get("evidence_refs"), list) and len(gate["evidence_refs"]) != len(set(gate["evidence_refs"])):
                errors.append("gate evidence_refs must not contain duplicates")
            if "details" in gate and not isinstance(gate["details"], Mapping):
                errors.append("gate details must be an object")
            if version in ("1.2", SCHEMA_VERSION) and "evidence_refs_by_side" not in gate:
                errors.append("version 1.2 and later gates must record evidence_refs_by_side")
            if version == SCHEMA_VERSION:
                if gate.get("critical") is not True:
                    errors.append("version 1.3 gates must record critical true")
                codes = gate.get("reason_codes")
                if not _string_list(codes, allow_empty=False) or len(codes) != len(set(codes)) or not all(
                    code == code.upper() and " " not in code for code in codes
                ):
                    errors.append("version 1.3 gates must record unique machine reason codes")
                elif f"{str(gate.get('gate')).upper()}_{gate.get('result')}" not in codes:
                    errors.append("gate reason codes must include the gate result code")
                elif not set(codes).issubset({
                    f"{str(gate.get('gate')).upper()}_{gate.get('result')}",
                    "CRITICAL_INFORMATION_MISSING",
                    "GATE_EVIDENCE_MISSING_FROM_ONE_OR_BOTH_ARTIFACTS",
                }):
                    errors.append("gate reason codes contain an unrecognised code")
                elif bool(gate.get("missing_information")) != (
                    "CRITICAL_INFORMATION_MISSING" in codes):
                    errors.append("gate reason codes do not match missing information")
            by_side = gate.get("evidence_refs_by_side")
            if by_side is not None:
                if (not isinstance(by_side, Mapping) or set(by_side) != {"reference", "candidate"}
                        or not all(_string_list(values) for values in by_side.values())):
                    errors.append("gate evidence_refs_by_side must map reference and candidate to arrays of non empty strings")
                elif isinstance(gate.get("evidence_refs"), list):
                    if sorted(set(by_side["reference"]) | set(by_side["candidate"])) != sorted(set(gate["evidence_refs"])):
                        errors.append("gate evidence_refs must equal the union of evidence_refs_by_side")
                    if gate.get("result") == "PASS" and (not by_side["reference"] or not by_side["candidate"]):
                        errors.append("PASS gate must record evidence references from both artifacts")
            if gate.get("result") == "PASS" and gate.get("missing_information"):
                errors.append("PASS gate cannot carry missing information")
            if not gate.get("findings"):
                errors.append("every gate must record findings")
            if version == SCHEMA_VERSION and gate.get("result") != "PASS" and not gate.get("corrective_actions"):
                errors.append("every FAIL or UNKNOWN gate must record corrective actions")
            if gate.get("result") == "PASS" and not gate.get("evidence_refs"):
                errors.append("PASS gate must record evidence references")
        expected_missing = sorted({item for gate in gates for item in gate.get("missing_information", []) if isinstance(item, str)})
        if report.get("missing_information") != expected_missing:
            errors.append("top level missing information does not match gates")

    warnings = report.get("warnings")
    if not _string_list(warnings, allow_empty=False):
        errors.append("warnings must be a non empty array of strings")

    reproducibility = report.get("reproducibility")
    expected_engine = ENGINE_VERSION if version == SCHEMA_VERSION else LEGACY_SCHEMA_VERSIONS.get(version)
    if version == SCHEMA_VERSION:
        expected_repro_keys = {
            "engine", "schema_version", "engine_version", "framework_version",
            "generated_at", "status", "deterministic_run_id",
            "foundation_inference_run", "network_used",
        }
        if (
            not isinstance(reproducibility, Mapping)
            or set(reproducibility) != expected_repro_keys
            or reproducibility.get("engine") != FRAMEWORK_NAME
            or reproducibility.get("schema_version") != SCHEMA_VERSION
            or reproducibility.get("engine_version") != ENGINE_VERSION
            or reproducibility.get("framework_version") != FRAMEWORK_VERSION
            or reproducibility.get("generated_at") != report.get("generated_at")
            or reproducibility.get("status") not in ("REPRODUCIBLE", "PARTIALLY_REPRODUCIBLE", "UNKNOWN")
            or not isinstance(reproducibility.get("deterministic_run_id"), str)
            or not reproducibility["deterministic_run_id"].strip()
            or reproducibility.get("foundation_inference_run") is not False
            or reproducibility.get("network_used") is not False
        ):
            errors.append("reproducibility must record engine, framework version, timestamp, status, run id method and no inference or network use")
    else:
        if not isinstance(reproducibility, Mapping) or set(reproducibility) != {"engine", "schema_version", "engine_version", "deterministic_run_id", "foundation_inference_run", "network_used"} or reproducibility.get("engine") != "cellboundary.transfer_preflight" or reproducibility.get("schema_version") != version or reproducibility.get("engine_version") != expected_engine or not isinstance(reproducibility.get("deterministic_run_id"), str) or not reproducibility["deterministic_run_id"].strip() or reproducibility.get("foundation_inference_run") is not False or reproducibility.get("network_used") is not False:
            errors.append("reproducibility must record engine, versions, run id method and no inference or network use")
        return errors

    # Schema 1.3 quality sections.
    framework = report.get("framework")
    if framework != {"name": FRAMEWORK_NAME, "version": FRAMEWORK_VERSION}:
        errors.append("framework must record name and version")
    quality = report.get("report_quality")
    migration = quality.get("migration") if isinstance(quality, Mapping) else None
    migrated_from = migration.get("migrated_from") if isinstance(migration, Mapping) else None
    generated_at = report.get("generated_at")
    if generated_at is None:
        if migrated_from not in LEGACY_SCHEMA_VERSIONS:
            errors.append("generated_at may be null only for an explicitly migrated legacy report")
    elif not _valid_timestamp(generated_at):
        errors.append("generated_at must be an ISO 8601 timestamp with timezone")
    identities = report.get("identities")
    identity_fields = {
        "artifact_id", "dataset_id", "dataset_version", "organism",
        "checkpoint_id", "checkpoint_version", "checkpoint_sha256",
        "manifest_schema_version",
    }
    if not isinstance(identities, Mapping) or set(identities) != {"reference", "candidate"} or not all(
        isinstance(identity, Mapping) and set(identity) == identity_fields
        for identity in identities.values()
    ):
        errors.append("identities must record reference and candidate dataset and checkpoint identities")
        identities = {}
    elif isinstance(inputs, Mapping):
        if identities["reference"].get("artifact_id") != inputs.get("reference_artifact_id") or identities["candidate"].get("artifact_id") != inputs.get("candidate_artifact_id"):
            errors.append("identities artifact ids must match inputs")
        for identity in identities.values():
            digest = identity.get("checkpoint_sha256")
            if digest is not None and not _is_sha256(digest):
                errors.append("identity checkpoint_sha256 must be null or sha256")

    evidence = report.get("evidence_integrity")
    evidence_status = evidence.get("status") if isinstance(evidence, Mapping) else None
    if not isinstance(evidence, Mapping) or evidence_status not in ("VERIFIED", "UNVERIFIED", "MISSING", "INVALID"):
        errors.append("evidence_integrity must record a VERIFIED, UNVERIFIED, MISSING, or INVALID status")
        evidence = {}
    else:
        items = evidence.get("items")
        counts = evidence.get("counts")
        if not isinstance(items, list) or not items or not all(isinstance(item, Mapping) for item in items):
            errors.append("evidence_integrity items must be a non empty array")
            items = []
        if not isinstance(counts, Mapping) or set(counts) != {"VERIFIED", "UNVERIFIED", "MISSING", "INVALID"} or any(
            counts.get(state) != sum(item.get("status") == state for item in items)
            for state in counts
        ):
            errors.append("evidence_integrity counts must match items")
        expected_status = (
            "INVALID" if any(item.get("status") == "INVALID" for item in items)
            else "MISSING" if any(item.get("status") == "MISSING" for item in items)
            else "UNVERIFIED" if any(item.get("status") == "UNVERIFIED" for item in items)
            else "VERIFIED" if items else None
        )
        if evidence_status != expected_status:
            errors.append("evidence_integrity status does not match items")
        if evidence.get("independently_verified") is not (evidence_status == "VERIFIED"):
            errors.append("evidence independently_verified must match status")
        item_bases = {item.get("verification_basis") for item in items}
        expected_basis = (
            "independent_recomputation"
            if item_bases == {"independent_recomputation"}
            else "self_reported" if "self_reported" in item_bases else "none")
        if evidence.get("verification_basis") != expected_basis:
            errors.append("evidence verification basis does not match items")
        if evidence.get("self_reported") is not (expected_basis == "self_reported"):
            errors.append("evidence self_reported must match verification basis")
        if evidence.get("schema_version") != "1.0":
            errors.append("evidence_integrity schema_version must be 1.0")
        if evidence.get("reason_codes") != sorted(
            {code for item in items for code in item.get("reason_codes", [])
             if isinstance(code, str)}):
            errors.append("evidence reason codes do not match items")
        if not _string_list(evidence.get("corrective_actions")):
            errors.append("evidence corrective actions must be an array of strings")
        for item in items:
            if item.get("ref") is not None and not (
                isinstance(item.get("ref"), str) and item["ref"].strip()):
                errors.append("evidence item ref must be null or a non empty string")
            for digest_field in ("expected_sha256", "observed_sha256"):
                if item.get(digest_field) is not None and not _is_sha256(item.get(digest_field)):
                    errors.append("evidence item digests must be null or sha256")
            provenance = item.get("provenance")
            if provenance is not None and not isinstance(provenance, Mapping):
                errors.append("evidence item provenance must be null or an object")
            elif isinstance(provenance, Mapping) and provenance:
                if item.get("ref") is not None and provenance.get("ref") != item.get("ref"):
                    errors.append("evidence item ref does not match provenance ref")
                recorded = provenance.get("sha256")
                if isinstance(recorded, str) and recorded.strip() and (
                    item.get("expected_sha256") != recorded.strip().lower()):
                    errors.append("evidence expected digest does not match provenance")
                if item.get("missing_provenance_fields") != provenance_missing_fields(provenance):
                    errors.append("evidence missing provenance fields do not match provenance")
            if item.get("status") not in ("VERIFIED", "UNVERIFIED", "MISSING", "INVALID"):
                errors.append("evidence item status is not recognised")
            if item.get("verification_basis") not in ("independent_recomputation", "self_reported", "none"):
                errors.append("evidence item verification basis is not recognised")
            if not _string_list(item.get("reason_codes"), allow_empty=False):
                errors.append("evidence item must record machine reason codes")
            if item.get("status") == "VERIFIED":
                provenance = item.get("provenance")
                if (
                    item.get("verification_basis") != "independent_recomputation"
                    or not _is_sha256(item.get("expected_sha256"))
                    or item.get("observed_sha256") != item.get("expected_sha256")
                    or item.get("missing_provenance_fields")
                    or not isinstance(provenance, Mapping)
                    or validate_provenance_record(provenance)
                ):
                    errors.append("VERIFIED evidence requires complete provenance and independently recomputed matching digest")

    checkpoint = report.get("checkpoint_compatibility")
    checkpoint_status = checkpoint.get("status") if isinstance(checkpoint, Mapping) else None
    if not isinstance(checkpoint, Mapping) or checkpoint_status not in ("COMPATIBLE", "INCOMPATIBLE", "UNKNOWN"):
        errors.append("checkpoint_compatibility must record COMPATIBLE, INCOMPATIBLE, or UNKNOWN")
        checkpoint = {}
    else:
        checks = checkpoint.get("checks")
        if not isinstance(checks, list) or not checks or not all(
            isinstance(check, Mapping)
            and check.get("outcome") in ("COMPATIBLE", "INCOMPATIBLE", "UNKNOWN")
            and check.get("critical") is True
            and _string_list(check.get("reason_codes"), allow_empty=False)
            and _string_list(check.get("findings"), allow_empty=False)
            for check in checks
        ):
            errors.append("checkpoint compatibility checks must be critical with outcomes, findings, and reason codes")
            checks = []
        expected_checkpoint = (
            "INCOMPATIBLE" if any(check.get("outcome") == "INCOMPATIBLE" for check in checks)
            else "UNKNOWN" if any(check.get("outcome") == "UNKNOWN" for check in checks)
            else "COMPATIBLE" if checks else None
        )
        if checkpoint_status != expected_checkpoint:
            errors.append("checkpoint compatibility status does not match checks")
        if checkpoint.get("downloads_used") is not False or checkpoint.get("untrusted_code_executed") is not False or checkpoint.get("weights_loaded") is not False:
            errors.append("checkpoint verification must record no downloads, untrusted code, or weights loaded")
        if checkpoint.get("outcome", checkpoint_status) != checkpoint_status:
            errors.append("checkpoint outcome does not match status")
        if checkpoint.get("schema_version") != "1.0" or checkpoint.get("metadata_only") is not True:
            errors.append("checkpoint verification must record schema 1.0 metadata only")
        if checkpoint.get("comparison_basis") not in (
            "observed_checkpoint_metadata", "recorded_manifest_comparison"):
            errors.append("checkpoint comparison basis is not recognised")
        if checkpoint.get("reason_codes") != sorted(
            {code for check in checks for code in check.get("reason_codes", [])}):
            errors.append("checkpoint reason codes do not match checks")
        if sorted(checkpoint.get("missing_information") or []) != sorted(
            {item for check in checks for item in check.get("missing_information", [])}):
            errors.append("checkpoint missing information does not match checks")
        if set(checkpoint.get("corrective_actions") or []) != {
            action for check in checks for action in check.get("corrective_actions", [])}:
            errors.append("checkpoint corrective actions do not match checks")

    if report.get("overall_disposition") == "PASS":
        if any(gate.get("result") != "PASS" for gate in gates if isinstance(gate, Mapping)):
            errors.append("PASS cannot conceal a FAIL or UNKNOWN critical gate")
        if checkpoint_status != "COMPATIBLE":
            errors.append("PASS cannot conceal checkpoint compatibility that is not COMPATIBLE")
        if evidence_status in ("INVALID", "MISSING"):
            errors.append("PASS cannot conceal INVALID or MISSING evidence")
        if evidence_status == "UNVERIFIED":
            errors.append("PASS cannot conceal UNVERIFIED evidence. Legacy manifests report UNKNOWN until verified evidence is supplied")

    quality_fields = {
        "schema_version", "overall_disposition", "gate_counts", "critical_gates",
        "critical_failed_gates", "critical_unknown_gates", "evidence_status",
        "evidence_verification_basis", "checkpoint_compatibility_status",
        "missing_critical_information", "warnings", "reproducibility_status",
        "corrective_actions", "reason_codes", "framework_name",
        "framework_version", "report_schema_version", "generated_at",
        "dataset_identities", "checkpoint_identities", "migration",
    }
    if not isinstance(quality, Mapping) or set(quality) != quality_fields:
        errors.append("report_quality keys do not match version 1 contract")
    else:
        counts = Counter(gate["result"] for gate in gates if isinstance(gate, Mapping) and gate.get("result") in RESULTS)
        if quality.get("schema_version") != "1.0" or quality.get("overall_disposition") != report.get("overall_disposition"):
            errors.append("report_quality disposition must match report")
        if quality.get("gate_counts") != {result: counts.get(result, 0) for result in RESULTS}:
            errors.append("report_quality gate counts must match gates")
        if quality.get("critical_gates") != list(GATE_NAMES):
            errors.append("report_quality must list all critical gates")
        if quality.get("critical_failed_gates") != [gate["gate"] for gate in gates if isinstance(gate, Mapping) and gate.get("result") == "FAIL"]:
            errors.append("report_quality critical failed gates must match gates")
        if quality.get("critical_unknown_gates") != [gate["gate"] for gate in gates if isinstance(gate, Mapping) and gate.get("result") == "UNKNOWN"]:
            errors.append("report_quality critical unknown gates must match gates")
        if quality.get("evidence_status") != evidence_status or quality.get("checkpoint_compatibility_status") != checkpoint_status:
            errors.append("report_quality evidence and checkpoint status must match sections")
        if isinstance(evidence, Mapping) and quality.get(
            "evidence_verification_basis") != evidence.get("verification_basis"):
            errors.append("report_quality evidence basis must match evidence section")
        if isinstance(identities, Mapping) and identities:
            if quality.get("dataset_identities") != {
                side: {field: identity.get(field) for field in (
                    "dataset_id", "dataset_version", "organism")}
                for side, identity in identities.items()
            }:
                errors.append("report_quality dataset identities must match identities")
            if quality.get("checkpoint_identities") != {
                side: {field: identity.get(field) for field in (
                    "checkpoint_id", "checkpoint_version", "checkpoint_sha256")}
                for side, identity in identities.items()
            }:
                errors.append("report_quality checkpoint identities must match identities")
        expected_reproducibility = (
            "UNKNOWN" if evidence_status in ("INVALID", "MISSING")
            or checkpoint_status == "INCOMPATIBLE"
            else "REPRODUCIBLE" if evidence_status == "VERIFIED"
            and checkpoint_status == "COMPATIBLE"
            else "PARTIALLY_REPRODUCIBLE")
        if quality.get("reproducibility_status") != expected_reproducibility:
            errors.append("report_quality reproducibility status does not match evidence and checkpoint status")
        if quality.get("warnings") != warnings:
            errors.append("report_quality warnings must match report warnings")
        if quality.get("framework_name") != FRAMEWORK_NAME or quality.get("framework_version") != FRAMEWORK_VERSION or quality.get("report_schema_version") != SCHEMA_VERSION or quality.get("generated_at") != generated_at:
            errors.append("report_quality framework, schema, and timestamp must match report")
        if isinstance(reproducibility, Mapping) and quality.get("reproducibility_status") != reproducibility.get("status"):
            errors.append("report_quality reproducibility status must match reproducibility")
        gate_missing = {item for gate in gates if isinstance(gate, Mapping) for item in gate.get("missing_information", [])}
        if not _string_list(quality.get("missing_critical_information")) or not gate_missing.issubset(set(quality["missing_critical_information"])):
            errors.append("report_quality missing critical information must include gate missing information")
        gate_actions = {action for gate in gates if isinstance(gate, Mapping) for action in gate.get("corrective_actions", [])}
        if not _string_list(quality.get("corrective_actions")) or not gate_actions.issubset(set(quality["corrective_actions"])):
            errors.append("report_quality corrective actions must include gate corrective actions")
        if not isinstance(migration, Mapping) or migration.get("current_report_schema_version") != SCHEMA_VERSION or migrated_from not in (None, *LEGACY_SCHEMA_VERSIONS):
            errors.append("report_quality migration must record current schema and migrated_from")
    reason_codes = report.get("reason_codes")
    if not _string_list(reason_codes, allow_empty=False) or len(reason_codes) != len(set(reason_codes)):
        errors.append("reason_codes must be unique machine reason codes")
    elif isinstance(quality, Mapping) and quality.get("reason_codes") != reason_codes:
        errors.append("top level reason codes must match report_quality")
    elif f"OVERALL_{report.get('overall_disposition')}" not in reason_codes:
        errors.append("reason codes must include overall disposition code")
    if version == SCHEMA_VERSION and _string_list(reason_codes, allow_empty=False):
        derived_codes = (
            {code for gate in gates if isinstance(gate, Mapping)
             for code in gate.get("reason_codes", [])}
            | set(evidence.get("reason_codes", []) if isinstance(evidence, Mapping) else [])
            | set(checkpoint.get("reason_codes", []) if isinstance(checkpoint, Mapping) else [])
            | {f"OVERALL_{report.get('overall_disposition')}"}
        )
        allowed_extra = {
            "PASS_BLOCKED_BY_CHECKPOINT_COMPATIBILITY_NOT_COMPATIBLE",
            "PASS_BLOCKED_BY_EVIDENCE_INVALID_OR_MISSING",
            "PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED",
            "LEGACY_REPORT_MIGRATED",
            "LEGACY_TIMESTAMP_MISSING",
        }
        if not derived_codes.issubset(set(reason_codes)) or not (
            set(reason_codes) - derived_codes).issubset(allowed_extra):
            errors.append("reason codes do not match gates, evidence and checkpoint sections")
    return errors


def migrate_report(report: Mapping[str, Any]) -> dict[str, Any]:
    """Explicitly migrate a legacy report to schema 1.3.

    Migration never invents evidence provenance, checkpoint
    compatibility, identities, or a timestamp. Those stay UNVERIFIED,
    UNKNOWN, null, or null. A legacy PASS is downgraded to UNKNOWN
    because the new critical quality dimensions cannot be established
    from the legacy report. The original run identifier is preserved
    and labelled as migrated rather than recomputed.
    """
    errors = validate_report(report)
    if errors:
        raise ValueError("invalid report: " + "; ".join(errors))
    if report.get("schema_version") == SCHEMA_VERSION:
        return copy.deepcopy(dict(report))
    migrated = copy.deepcopy(dict(report))
    gates = migrated["gates"]
    for gate in gates:
        gate.setdefault("evidence_refs_by_side", {"reference": [], "candidate": []})
        if gate.get("result") != "PASS" and not gate.get("corrective_actions"):
            gate["corrective_actions"] = [GATE_CORRECTIVE_ACTIONS.get(
                str(gate.get("gate")),
                "Supply the missing evidence from source records before claiming compatibility.")]
        gate["critical"] = True
        gate["reason_codes"] = _gate_reason_codes(gate)
    refs = sorted({ref for gate in gates for ref in gate.get("evidence_refs", [])})
    evidence = assess_evidence((), refs=refs)
    checkpoint = verify_checkpoint_compatibility({}, {})
    identities = {
        side: {
            "artifact_id": migrated["inputs"][f"{side}_artifact_id"],
            "dataset_id": None,
            "dataset_version": None,
            "organism": None,
            "checkpoint_id": None,
            "checkpoint_version": None,
            "checkpoint_sha256": None,
            "manifest_schema_version": None,
        }
        for side in ("reference", "candidate")
    }
    original_overall = migrated["overall_disposition"]
    overall = "UNKNOWN" if original_overall == "PASS" else original_overall
    disposition_codes = ["LEGACY_REPORT_MIGRATED", "LEGACY_TIMESTAMP_MISSING"]
    if original_overall == "PASS":
        disposition_codes.append("PASS_BLOCKED_BY_CHECKPOINT_COMPATIBILITY_NOT_COMPATIBLE")
        if evidence["status"] in ("INVALID", "MISSING"):
            disposition_codes.append("PASS_BLOCKED_BY_EVIDENCE_INVALID_OR_MISSING")
        elif evidence["status"] == "UNVERIFIED":
            disposition_codes.append("PASS_BLOCKED_BY_EVIDENCE_UNVERIFIED")
    warnings = list(migrated["warnings"]) + [
        "Legacy report migrated to schema 1.3 without inventing evidence provenance, checkpoint compatibility, identities, or timestamp.",
        f"Evidence integrity is {evidence['status']} on a {evidence['verification_basis']} basis.",
        f"Checkpoint compatibility is {checkpoint['status']}.",
    ]
    reproducibility_status = "UNKNOWN" if evidence["status"] in ("INVALID", "MISSING") else "PARTIALLY_REPRODUCIBLE"
    migration = {
        "current_report_schema_version": SCHEMA_VERSION,
        "legacy_report_schema_versions_supported": sorted(LEGACY_SCHEMA_VERSIONS),
        "manifest_schema_versions_supported": list(SUPPORTED_MANIFEST_SCHEMA_VERSIONS),
        "migrated_from": report["schema_version"],
        "original_overall_disposition": original_overall,
        "disposition_changed": overall != original_overall,
    }
    quality = _report_quality(
        overall=overall,
        gates=gates,
        evidence=evidence,
        checkpoint=checkpoint,
        identities=identities,
        generated_at=None,
        warnings=warnings,
        reproducibility_status=reproducibility_status,
        disposition_reason_codes=disposition_codes,
        migration=migration,
    )
    migrated.update({
        "schema_version": SCHEMA_VERSION,
        "generated_at": None,
        "framework": {"name": FRAMEWORK_NAME, "version": FRAMEWORK_VERSION},
        "identities": identities,
        "overall_disposition": overall,
        "evidence_integrity": evidence,
        "checkpoint_compatibility": checkpoint,
        "report_quality": quality,
        "reason_codes": quality["reason_codes"],
        "warnings": warnings,
        "reproducibility": {
            "engine": FRAMEWORK_NAME,
            "schema_version": SCHEMA_VERSION,
            "engine_version": ENGINE_VERSION,
            "framework_version": FRAMEWORK_VERSION,
            "generated_at": None,
            "status": reproducibility_status,
            "deterministic_run_id": "Legacy run identifier preserved during explicit migration. It was not recomputed under schema 1.3.",
            "foundation_inference_run": False,
            "network_used": False,
        },
    })
    errors = validate_report(migrated)
    if errors:
        raise ValueError("invalid migrated report: " + "; ".join(errors))
    return migrated


def _markdown_text(value: Any) -> str:
    """Render an untrusted string as plain Markdown text on one line."""
    text = " ".join(str(value).split())
    for char in ("\\", "`", "*", "_", "[", "]", "<", ">", "|"):
        text = text.replace(char, "\\" + char)
    return text


def render_markdown(report: Mapping[str, Any]) -> str:
    errors = validate_report(report)
    if errors:
        raise ValueError("invalid report: " + "; ".join(errors))
    gates = report["gates"]
    failed = [gate for gate in gates if gate["result"] == "FAIL"]
    unknown = [gate for gate in gates if gate["result"] == "UNKNOWN"]
    lines = [
        "# CellBoundary Transfer Preflight report",
        "",
        render_immediate_decision(report, "markdown").rstrip(),
        "",
        "## Executive summary",
        "",
        f"Operation {report['operation']}. Overall disposition {report['overall_disposition']}.",
        f"Gates PASS {sum(g['result'] == 'PASS' for g in gates)}. FAIL {len(failed)}. UNKNOWN {len(unknown)}.",
        "No numerical trust score is produced. Individual failures and unknowns remain visible.",
    ]
    quality = report.get("report_quality") if isinstance(report.get("report_quality"), Mapping) else None
    if quality is not None:
        lines.extend([
            f"Evidence integrity {quality['evidence_status']} on a {quality['evidence_verification_basis']} basis.",
            f"Checkpoint compatibility {quality['checkpoint_compatibility_status']}.",
            f"Reproducibility status {quality['reproducibility_status']}.",
            f"Framework {_markdown_text(quality['framework_name'])} version {_markdown_text(quality['framework_version'])}. Generated at {_markdown_text(quality['generated_at'] or 'UNKNOWN legacy timestamp')}.",
            "Reason codes " + ", ".join(quality["reason_codes"]) + ".",
        ])
    lines.extend([
        "",
        "## Inputs inspected",
        "",
        f"Reference artifact {_markdown_text(report['inputs']['reference_artifact_id'])}.",
        f"Candidate artifact {_markdown_text(report['inputs']['candidate_artifact_id'])}.",
    ])
    for path, digest in sorted(report["inputs"].get("input_hashes", {}).items()):
        lines.append(f"Input hash {_markdown_text(path)} {digest}.")
    identities = report.get("identities") if isinstance(report.get("identities"), Mapping) else None
    if identities is not None:
        for side in ("reference", "candidate"):
            identity = identities[side]
            lines.append(
                f"{side} dataset {_markdown_text(identity.get('dataset_id') or 'UNKNOWN')} "
                f"version {_markdown_text(identity.get('dataset_version') or 'UNKNOWN')}. "
                f"Checkpoint {_markdown_text(identity.get('checkpoint_id') or 'UNKNOWN')} "
                f"version {_markdown_text(identity.get('checkpoint_version') or 'UNKNOWN')}."
            )
    lines.extend([
        "", "## Why this is more than gene overlap", "",
        "The thirteen gates also check cell identity, input scale, checkpoint contract, truncation exposure, label meaning and rejection, donor leakage, pretraining overlap evidence, batch confounding, stability, and artifact shape. Each gate carries findings, missing proof, and corrective actions. CI exit codes are PASS 0, FAIL 10, and UNKNOWN 11.",
        "", "## Compatibility findings", "",
    ])
    for gate in gates:
        lines.append(f"### {gate['gate']} {gate['result']}")
        lines.append("")
        for finding in gate["findings"]:
            lines.append(f"- {_markdown_text(finding)}")
        by_side = gate.get("evidence_refs_by_side")
        if isinstance(by_side, Mapping):
            for side in ("reference", "candidate"):
                for ref in by_side.get(side, []):
                    lines.append(f"- Evidence {side} {_markdown_text(ref)}")
        else:
            for ref in gate["evidence_refs"]:
                lines.append(f"- Evidence {_markdown_text(ref)}")
        for missing in gate["missing_information"]:
            lines.append(f"- Missing {_markdown_text(missing)}")
        if gate.get("reason_codes"):
            lines.append("- Reason codes " + ", ".join(gate["reason_codes"]))
        if "details" in gate:
            lines.append(f"- Details {_markdown_text(json.dumps(gate['details'], sort_keys=True, default=str))}")
        lines.append("")
    lines.extend(["## Failed checks", ""])
    lines.extend([f"- {gate['gate']}" for gate in failed] or ["- None."])
    lines.extend(["", "## Unknown checks", ""])
    lines.extend([f"- {gate['gate']}" for gate in unknown] or ["- None."])
    lines.extend(["", "## Evidence supporting findings", ""])
    refs = sorted({ref for gate in gates for ref in gate["evidence_refs"]})
    lines.extend([f"- {_markdown_text(ref)}" for ref in refs] or ["- No evidence references recorded."])
    evidence = report.get("evidence_integrity") if isinstance(report.get("evidence_integrity"), Mapping) else None
    if evidence is not None:
        lines.extend(["", "## Evidence integrity", ""])
        lines.append(f"Status {evidence['status']}. Verification basis {evidence['verification_basis']}.")
        lines.append("SHA-256 proves integrity against the recorded digest, not truth of the contents.")
        for item in evidence.get("items", []):
            lines.append(
                f"- {_markdown_text(item.get('ref') or 'UNKNOWN')} {item['status']} "
                f"{item['verification_basis']} " + ", ".join(item["reason_codes"])
            )
    checkpoint = report.get("checkpoint_compatibility") if isinstance(report.get("checkpoint_compatibility"), Mapping) else None
    if checkpoint is not None:
        lines.extend(["", "## Checkpoint compatibility", ""])
        lines.append(f"Status {checkpoint['status']}. Comparison basis {_markdown_text(checkpoint.get('comparison_basis') or 'UNKNOWN')}.")
        lines.append("Metadata existing alone is UNKNOWN. No downloads, untrusted code, or weights were used.")
        for check in checkpoint.get("checks", []):
            lines.append(f"- {check['check']} {check['outcome']} " + ", ".join(check["reason_codes"]))
            for finding in check["findings"]:
                lines.append(f"  - {_markdown_text(finding)}")
    if quality is not None:
        lines.extend(["", "## Report quality", ""])
        lines.append(f"Critical failed gates {', '.join(quality['critical_failed_gates']) or 'none'}.")
        lines.append(f"Critical unknown gates {', '.join(quality['critical_unknown_gates']) or 'none'}.")
        lines.append("Missing critical information " + (", ".join(_markdown_text(item) for item in quality["missing_critical_information"]) or "none") + ".")
        for warning in quality["warnings"]:
            lines.append(f"- Warning {_markdown_text(warning)}")
    if unknown:
        lines.extend(["", render_remediation(report, "markdown", include_immediate=False).rstrip(), ""])
    lines.extend([
        "", "## Confounders and limitations", "",
        "- Recorded compatibility is not proof of biological validity.",
        "- Missing evidence remains UNKNOWN and blocks a PASS disposition.",
        "- Batch association does not prove causation.",
        "- Label names do not prove identical biological meanings.",
        "", "## Recommended corrective actions", "",
    ])
    actions = list(quality["corrective_actions"]) if quality is not None else []
    if quality is None:
        for gate in gates:
            actions.extend(gate["corrective_actions"])
    lines.extend([f"- {_markdown_text(action)}" for action in dict.fromkeys(actions)] or ["- None recorded."])
    lines.extend([
        "", "## Reproducibility information", "",
        f"Run identifier {report['run_id']}.",
        f"Schema version {report['schema_version']}.",
        f"Reproducibility status {_markdown_text(report['reproducibility'].get('status') or 'legacy not recorded')}.",
        "No foundation model inference was run and no network was used.",
        "", "## Final disposition", "",
        f"{report['overall_disposition']}.",
        "",
    ])
    return "\n".join(lines)
