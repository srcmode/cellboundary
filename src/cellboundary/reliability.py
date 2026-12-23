"""Small reliability checks for reused biological model outputs.

These functions inspect manifests and saved outputs only. They do not run
foundation models and they do not turn a compatibility warning into a
biological conclusion.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np


REQUIRED_MANIFEST_FIELDS = (
    "dataset_id",
    "dataset_version",
    "licence",
    "donor_id_field",
    "label_field",
    "label_map_version",
    "assay",
    "tissue",
    "gene_identifier_type",
    "gene_vocabulary_version",
    "input_scale",
    "preprocessing",
    "model_id",
    "model_version",
    "checkpoint_sha256",
    "embedding_dimension",
    "pooling",
    "sequence_limit",
    "truncation_rule",
    "seed",
    "software_versions",
)


def assess_manifest(manifest: Mapping[str, Any]) -> dict[str, Any]:
    """Return missing provenance fields and a conservative verdict."""
    missing = []
    invalid = []
    for field in REQUIRED_MANIFEST_FIELDS:
        value = manifest.get(field)
        if value is None or value == [] or value == {}:
            missing.append(field)
        elif isinstance(value, str) and not value.strip():
            missing.append(field)
        elif field in ("embedding_dimension", "sequence_limit") and (
            isinstance(value, bool) or not isinstance(value, int) or value <= 0
        ):
            invalid.append(field)
        elif field == "seed" and (
            isinstance(value, bool) or not isinstance(value, int)
        ):
            invalid.append(field)
        elif field == "checkpoint_sha256" and (
            not isinstance(value, str)
            or len(value) != 64
            or any(char not in "0123456789abcdefABCDEF" for char in value)
        ):
            invalid.append(field)
    return {
        "required_fields": list(REQUIRED_MANIFEST_FIELDS),
        "missing_fields": missing,
        "invalid_fields": invalid,
        "complete": not missing and not invalid,
        "verdict": "PASS" if not missing and not invalid else "REQUIRES_REVISION",
        "scope": "manifest completeness only, not biological validity",
    }


def compare_manifests(
    reference: Mapping[str, Any], candidate: Mapping[str, Any]
) -> dict[str, Any]:
    """Flag fields that make two saved embedding sets non comparable."""
    fields = (
        "model_id",
        "model_version",
        "checkpoint_sha256",
        "embedding_dimension",
        "pooling",
        "gene_identifier_type",
        "gene_vocabulary_version",
        "input_scale",
        "preprocessing",
        "sequence_limit",
        "truncation_rule",
        "label_map_version",
    )
    differences = {}
    unknown = []
    for field in fields:
        left = reference.get(field)
        right = candidate.get(field)
        if left in (None, "") or right in (None, ""):
            unknown.append(field)
        elif left != right:
            differences[field] = {"reference": left, "candidate": right}
    if differences:
        verdict = "NOT_DIRECTLY_COMPARABLE"
    elif unknown:
        verdict = "UNKNOWN"
    else:
        verdict = "COMPARABLE_ON_RECORDED_FIELDS"
    return {
        "verdict": verdict,
        "differences": differences,
        "unknown_fields": unknown,
        "scope": "recorded compatibility only, not proof of equal biology",
    }


def _probabilities(values: np.ndarray, name: str) -> np.ndarray:
    array = np.asarray(values, dtype=np.float64)
    if array.ndim != 2 or array.shape[0] == 0 or array.shape[1] == 0:
        raise ValueError(f"{name} must be a non empty two dimensional array")
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must contain finite values")
    if array.min() < -1e-9 or array.max() > 1 + 1e-9:
        raise ValueError(f"{name} values must lie between zero and one")
    if not np.allclose(array.sum(axis=1), 1.0, atol=1e-6):
        raise ValueError(f"{name} rows must sum to one")
    return array


def probability_stability(
    reference: np.ndarray, replicates: Sequence[np.ndarray]
) -> dict[str, Any]:
    """Measure label flips and confidence movement across saved replicates."""
    ref = _probabilities(reference, "reference")
    if not replicates:
        raise ValueError("at least one replicate is required")
    ref_label = ref.argmax(axis=1)
    ref_confidence = ref.max(axis=1)
    rows = []
    any_flip = np.zeros(ref.shape[0], dtype=bool)
    for index, values in enumerate(replicates):
        rep = _probabilities(values, f"replicate {index}")
        if rep.shape != ref.shape:
            raise ValueError("replicate shape must match reference shape")
        flips = rep.argmax(axis=1) != ref_label
        any_flip |= flips
        rows.append(
            {
                "replicate": index,
                "label_flips": int(flips.sum()),
                "label_flip_rate": float(flips.mean()),
                "mean_absolute_confidence_change": float(
                    np.mean(np.abs(rep.max(axis=1) - ref_confidence))
                ),
                "maximum_absolute_probability_change": float(
                    np.max(np.abs(rep - ref))
                ),
            }
        )
    return {
        "cells": int(ref.shape[0]),
        "classes": int(ref.shape[1]),
        "replicates": rows,
        "cells_flipping_in_any_replicate": int(any_flip.sum()),
        "any_replicate_flip_rate": float(any_flip.mean()),
        "scope": "saved probability stability only",
    }


def embedding_repeatability(
    reference: np.ndarray, candidate: np.ndarray
) -> dict[str, Any]:
    """Measure exact and cosine repeatability for paired saved embeddings."""
    ref = np.asarray(reference, dtype=np.float64)
    cand = np.asarray(candidate, dtype=np.float64)
    if ref.ndim != 2 or cand.ndim != 2 or ref.shape != cand.shape:
        raise ValueError("embeddings must be paired two dimensional arrays")
    if ref.shape[0] == 0 or ref.shape[1] == 0:
        raise ValueError("embeddings must not be empty")
    if not np.isfinite(ref).all() or not np.isfinite(cand).all():
        raise ValueError("embeddings must contain finite values")
    ref_norm = np.linalg.norm(ref, axis=1)
    cand_norm = np.linalg.norm(cand, axis=1)
    if np.any(ref_norm == 0) or np.any(cand_norm == 0):
        raise ValueError("embeddings must not contain zero rows")
    cosine = np.sum(ref * cand, axis=1) / (ref_norm * cand_norm)
    return {
        "rows": int(ref.shape[0]),
        "dimensions": int(ref.shape[1]),
        "exact_equal": bool(np.array_equal(ref, cand)),
        "maximum_absolute_difference": float(np.max(np.abs(ref - cand))),
        "median_cosine": float(np.median(cosine)),
        "minimum_cosine": float(np.min(cosine)),
        "scope": "paired saved embedding repeatability only",
    }
