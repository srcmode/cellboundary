"""Reusable validation gates for biological machine learning experiments.

The module contains deterministic checks only. It does not run models,
download data, or turn incomplete evidence into a scientific claim.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np


class EvidenceLevel(str, Enum):
    CONFIRMED = "confirmed"
    PROBABLE = "probable"
    WEAK = "weak"
    UNKNOWN = "unknown"


class GateVerdict(str, Enum):
    PASS = "PASS"
    PASS_WITH_LIMITATIONS = "PASS_WITH_LIMITATIONS"
    REQUIRES_REVISION = "REQUIRES_REVISION"
    FAIL = "FAIL"


REQUIRED_EXPERIMENT_ARTIFACTS = (
    "experiment_metadata.json",
    "dataset_manifest.json",
    "model_manifest.json",
    "metrics.json",
    "environment.txt",
    "run.log",
    "analysis_report.md",
)


@dataclass(frozen=True)
class ArtifactGate:
    present: tuple[str, ...]
    missing: tuple[str, ...]

    @property
    def verdict(self) -> GateVerdict:
        return GateVerdict.PASS if not self.missing else GateVerdict.FAIL


def check_experiment_artifacts(folder: str | Path) -> ArtifactGate:
    root = Path(folder)
    present = tuple(
        name
        for name in REQUIRED_EXPERIMENT_ARTIFACTS
        if (root / name).is_file() and (root / name).stat().st_size > 0
    )
    missing = tuple(name for name in REQUIRED_EXPERIMENT_ARTIFACTS if name not in present)
    return ArtifactGate(present=present, missing=missing)


def classify_overlap(evidence: Mapping[str, bool]) -> EvidenceLevel:
    """Classify pretraining overlap without treating missing records as proof.

    Required keys are explicit and boolean. Confirmed requires a direct
    dataset or cell manifest match. Probable requires source presence before
    the training access date plus matching published filters. Weak means
    only broad biological similarity is known. Everything else is unknown.
    """

    required = {
        "direct_manifest_match",
        "source_present_before_access",
        "matches_published_filters",
        "broad_similarity_only",
    }
    missing = required.difference(evidence)
    if missing:
        raise ValueError(f"missing overlap evidence keys: {sorted(missing)}")
    if any(not isinstance(evidence[key], bool) for key in required):
        raise TypeError("overlap evidence values must be boolean")
    if evidence["direct_manifest_match"]:
        return EvidenceLevel.CONFIRMED
    if evidence["source_present_before_access"] and evidence["matches_published_filters"]:
        return EvidenceLevel.PROBABLE
    if evidence["broad_similarity_only"]:
        return EvidenceLevel.WEAK
    return EvidenceLevel.UNKNOWN


def _validated_names(names: Iterable[str], label: str) -> set[str]:
    if isinstance(names, (str, bytes)):
        raise TypeError(f"{label} names must be an iterable of names, not a string")
    collected = list(names)
    for name in collected:
        if not isinstance(name, str) or not name.strip():
            raise ValueError(f"{label} names must be non blank strings")
    if len(set(collected)) != len(collected):
        raise ValueError(f"{label} names must not contain duplicates")
    return set(collected)


def tensor_loading_accounting(expected: Iterable[str], loaded: Iterable[str]) -> dict[str, object]:
    """Account for expected tensors without claiming numerical parity.

    Tensor loading accounting only proves named tensors were present and
    loaded. It does not prove activation semantics, preprocessing parity,
    embedding parity, or prediction parity.
    """

    expected_set = _validated_names(expected, "expected")
    loaded_set = _validated_names(loaded, "loaded")
    if not expected_set:
        raise ValueError("expected tensor names must not be empty")
    missing = sorted(expected_set.difference(loaded_set))
    unexpected = sorted(loaded_set.difference(expected_set))
    return {
        "expected": len(expected_set),
        "loaded": len(expected_set.intersection(loaded_set)),
        "missing": missing,
        "unexpected": unexpected,
        "complete": not missing and not unexpected,
        "scope": "tensor presence only, not numerical parity",
    }


def embedding_parity(reference: np.ndarray, candidate: np.ndarray) -> dict[str, float | int]:
    """Compare paired embeddings after row wise L2 normalization."""

    for label, values in (("reference", reference), ("candidate", candidate)):
        raw = np.asarray(values)
        if raw.dtype.kind not in "fiu":
            raise ValueError(f"{label} embeddings must be real numeric values")
    ref = np.asarray(reference, dtype=np.float64)
    cand = np.asarray(candidate, dtype=np.float64)
    if ref.ndim != 2 or cand.ndim != 2:
        raise ValueError("embeddings must be two dimensional")
    if ref.shape != cand.shape:
        raise ValueError(f"embedding shapes differ: {ref.shape} versus {cand.shape}")
    if ref.shape[0] == 0 or ref.shape[1] == 0:
        raise ValueError("embeddings must not be empty")
    if not np.isfinite(ref).all() or not np.isfinite(cand).all():
        raise ValueError("embeddings must be finite")
    ref_norm = np.linalg.norm(ref, axis=1, keepdims=True)
    cand_norm = np.linalg.norm(cand, axis=1, keepdims=True)
    if np.any(ref_norm == 0) or np.any(cand_norm == 0):
        raise ValueError("embeddings must not contain zero rows")
    ref_unit = ref / ref_norm
    cand_unit = cand / cand_norm
    cosine = np.sum(ref_unit * cand_unit, axis=1)
    diff = np.abs(ref_unit - cand_unit)
    relative_l2 = np.linalg.norm(ref_unit - cand_unit, axis=1) / np.linalg.norm(
        ref_unit, axis=1
    )
    raw_diff = np.abs(ref - cand)
    return {
        "maximum_raw_absolute_difference": float(np.max(raw_diff)),
        "maximum_reference_norm": float(np.max(ref_norm)),
        "maximum_candidate_norm": float(np.max(cand_norm)),
        "maximum_norm_ratio": float(np.max(cand_norm / ref_norm)),
        "minimum_norm_ratio": float(np.min(cand_norm / ref_norm)),
        "rows": int(ref.shape[0]),
        "dimensions": int(ref.shape[1]),
        "median_cosine": float(np.median(cosine)),
        "minimum_cosine": float(np.min(cosine)),
        "maximum_absolute_difference": float(np.max(diff)),
        "maximum_relative_l2": float(np.max(relative_l2)),
    }


def release_decision(
    gate_verdicts: Mapping[str, GateVerdict],
    required_gates: Iterable[str],
) -> GateVerdict:
    """Combine named gates conservatively.

    Missing required gates require revision. Any fail fails the release.
    Any revision requirement blocks a pass. Limitations remain visible.
    """

    required = tuple(_validated_names(required_gates, "required gate"))
    if not required:
        raise ValueError("at least one required gate is needed")
    if any(gate not in gate_verdicts for gate in required):
        return GateVerdict.REQUIRES_REVISION
    verdicts = [gate_verdicts[gate] for gate in required]
    if any(not isinstance(verdict, GateVerdict) for verdict in verdicts):
        raise TypeError("gate verdicts must be GateVerdict values")
    if GateVerdict.FAIL in verdicts:
        return GateVerdict.FAIL
    if GateVerdict.REQUIRES_REVISION in verdicts:
        return GateVerdict.REQUIRES_REVISION
    if GateVerdict.PASS_WITH_LIMITATIONS in verdicts:
        return GateVerdict.PASS_WITH_LIMITATIONS
    return GateVerdict.PASS


def classify_exclusion(evidence: Mapping[str, bool]) -> EvidenceLevel:
    """Classify probable exclusion separately from probable inclusion.

    Confirmed exclusion requires a complete training manifest with no match.
    Probable exclusion requires a published filter that excludes the cohort
    and absence from the source portal search. Missing documentation alone
    remains unknown.
    """

    required = {
        "complete_manifest_no_match",
        "published_filter_excludes",
        "absent_from_source_portal",
        "broad_similarity_only",
    }
    missing = required.difference(evidence)
    if missing:
        raise ValueError(f"missing exclusion evidence keys: {sorted(missing)}")
    if any(not isinstance(evidence[key], bool) for key in required):
        raise TypeError("exclusion evidence values must be boolean")
    if evidence["complete_manifest_no_match"]:
        return EvidenceLevel.CONFIRMED
    if evidence["published_filter_excludes"] and evidence["absent_from_source_portal"]:
        return EvidenceLevel.PROBABLE
    if evidence["broad_similarity_only"]:
        return EvidenceLevel.WEAK
    return EvidenceLevel.UNKNOWN
