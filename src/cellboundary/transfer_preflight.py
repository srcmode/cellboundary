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
import os
import re
import stat
import unicodedata
from collections import Counter
from datetime import date, datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

from .checkpoint_verification import verify_checkpoint_compatibility
from .remediation import render_immediate_decision, render_remediation
from .evidence_integrity import (
    COMPATIBLE_SCOPE,
    PASS_SCOPE,
    VERIFIED_SCOPE,
    assess_evidence,
    json_element_cap_exceeded,
    manifest_measured_values,
    provenance_missing_fields,
    sha256_file,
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
OPERATIONS = (
    "same_cells", "checkpoint_to_cohort", "cohort_to_cohort",
    # Legacy names keep their original meaning. Direct embedding and
    # saved probability reuse compare artifacts on the same cells.
    # Bounded pipeline comparison is a cohort to cohort comparison.
    "direct_embedding_comparison", "saved_probability_reuse",
    "bounded_pipeline_comparison",
)
OPERATION_KINDS = {
    "same_cells": "same_cells",
    "direct_embedding_comparison": "same_cells",
    "saved_probability_reuse": "same_cells",
    "checkpoint_to_cohort": "checkpoint_to_cohort",
    "cohort_to_cohort": "cohort_to_cohort",
    "bounded_pipeline_comparison": "cohort_to_cohort",
}
# Materiality floors. A recorded bound weaker than these cannot
# support PASS. It is UNKNOWN, not silently accepted. A measured value
# beyond a hard cap FAILs however weak the recorded bound is. The
# timing of a recorded bound is not verified, so findings call it a
# recorded bound, not a prespecified one. These floors are judgement
# calls, not validated biological constants. No cohort outcome data in
# this project establishes them. They exist so that a bound of 1.0 or
# 0.0 cannot ratify total harm or total loss, and they should be
# revised when gate validity evidence exists.
BATCH_CONFOUNDING_FAIL_CRAMERS_V = 0.9
# Cohen convention puts a medium association near 0.3 and a large one
# near 0.5. The UNKNOWN band starts at 0.3. For a balanced two by two
# table that value is an odds ratio near 3.5, which is already a
# material association to leave unexamined.
BATCH_CONFOUNDING_UNKNOWN_CRAMERS_V = 0.3
# A group with nine tenths of its cells in one batch is not
# identifiable as a cross batch contrast in any practical sense,
# however much balanced mass elsewhere dilutes aggregate association.
# The earlier 0.95 share let 94.9 percent confounding pass.
BATCH_GROUP_EXCLUSIVITY_UNKNOWN_SHARE = 0.9
BATCH_GROUP_EXCLUSIVITY_FAIL_SHARE = 0.99
STABILITY_MIN_COSINE_THRESHOLD = 0.9
MAX_TRUNCATED_FRACTION_CAP = 0.05
MAX_TRUNCATION_LABEL_FLIP_FRACTION_CAP = 0.01
MAX_COUNT_MASS_LOST_FRACTION_CAP = 0.05
MAX_MARKER_GENES_LOST_FRACTION_CAP = 0.05
MAX_STABILITY_FLIP_RATE_CAP = 0.05
MAX_REJECTION_ERROR_RATE_CAP = 0.05
MIN_REJECTION_COVERAGE_FLOOR = 0.8
# Reference coverage floor for cohort_to_cohort only, where both
# sides are comparable measured panels and a candidate covering a
# small share of the reference panel has lost reference biology.
# The floor is 0.8, in line with the marker and expressed floors.
# It is an operational judgement, not a validated constant.
MIN_REFERENCE_COVERAGE_FLOOR = 0.8
MIN_CANDIDATE_COVERAGE_FLOOR = 0.9
# Checkpoint vocabulary coverage thresholds. A checkpoint
# vocabulary is a dictionary of genes the model can tokenise, not
# an input panel a cohort is expected to reproduce. Downstream
# use keeps the genes common to cohort and vocabulary, then
# usually subsets further, so reference coverage is descriptive
# only for checkpoint_to_cohort and never fails or blocks PASS on
# its own. What governs is how much of the candidate panel the
# vocabulary covers, how many genes match in absolute terms, a
# verified namespace, and a declared policy that unmatched genes
# are dropped. Candidate coverage at or above 0.90 with at least
# 1000 matched genes can pass. Candidate coverage from 0.50 to
# 0.90, fewer than 1000 matched genes, or no declared dropping
# policy is UNKNOWN. No matched genes, or candidate coverage
# below 0.50 on a declared panel, FAILs. These thresholds are
# operational judgement. No cohort outcome data in this project
# validates them.
CHECKPOINT_CANDIDATE_COVERAGE_PASS = 0.9
CHECKPOINT_CANDIDATE_COVERAGE_FAIL = 0.5
CHECKPOINT_MIN_MATCHED_GENES = 1000
MIN_MARKER_COVERAGE_FLOOR = 0.8
MIN_EXPRESSED_COVERAGE_FLOOR = 0.8
MAX_UNRESOLVED_MAPPING_FRACTION_CAP = 0.05
# Padding the resolved panel cannot make a large absolute number of
# unresolved mappings immaterial. Above this count the gate caps at
# UNKNOWN whatever the fraction is. Judgement call, unvalidated.
MAX_UNRESOLVED_MAPPINGS_FOR_PASS = 500
MAX_PREVALENCE_SHIFT_FOR_PASS = 0.25
# Relative prevalence movement matters as well as absolute movement.
# A label falling from 20 percent to 1 percent is a twenty fold
# collapse with total variation only 0.19. For a label with at
# least 2 percent reference prevalence, a candidate prevalence at
# most half or at least twice the reference caps at UNKNOWN.
# Judgement calls, unvalidated, like every threshold in this file.
MIN_PREVALENCE_FOR_RELATIVE_SHIFT = 0.02
MAX_PREVALENCE_RELATIVE_RATIO_FOR_PASS = 2.0
# Total variation distance sums the whole prevalence movement. Above
# 0.25 it caps at UNKNOWN and above 0.5 it FAILs, because half the
# cohort mass has moved between labels. Judgement calls, unvalidated.
MAX_PREVALENCE_TOTAL_VARIATION_FOR_PASS = 0.25
MAX_PREVALENCE_TOTAL_VARIATION_FAIL = 0.5
# One donor per partition cannot show donor level variation at all.
# Three per partition is a floor for identifiability, not a power
# calculation, and it is not validated against cohort outcomes.
MIN_DONORS_PER_PARTITION = 3
MIN_DONORS_TOTAL = 6
# A partition of a few cells cannot support a held out claim however
# many donors it names. Train and test each need at least this many
# cells for PASS. Judgement call, unvalidated.
MIN_CELLS_PER_PARTITION = 50
# Donor names are not donor support. A donor with a handful of cells
# and a partition carried by one donor among nominal donors cannot
# show donor level variation. PASS needs at least this many cells
# per recorded donor, an effective donor count (one over the sum of
# squared donor shares) of at least half the named donor count, and
# an effective count of at least 2.5 in each of train and test.
# Judgement calls, unvalidated.
MIN_CELLS_PER_DONOR = 10
MIN_EFFECTIVE_DONOR_SHARE = 0.5
MIN_EFFECTIVE_DONORS_PER_PARTITION = 2.5
# Sample size floors for measured rates. A rate measured on a handful
# of cells or markers cannot certify a cap, so PASS needs these
# denominators and a Wilson interval that stays inside the cap or
# floor. The numbers are judgement calls with no cohort outcome data
# behind them. They stop a 12 cell fixture earning the same PASS as a
# cohort of thousands.
MIN_RATE_DENOMINATOR = 100
MIN_MARKER_DENOMINATOR = 20
MIN_EXPRESSED_DENOMINATOR = 100
MIN_COUNT_MASS_DENOMINATOR = 1000
# Conditional harm inside one label. A label with at least 5 cells
# and more than a quarter of them harmed caps at UNKNOWN, and more
# than half harmed FAILs. The older stability rule is stricter for
# labels with at least 10 cells, where more than a quarter flipped
# already FAILs, and that stricter rule is kept. Judgement calls.
SUBGROUP_MIN_SUPPORT = 5
SUBGROUP_HARM_UNKNOWN_SHARE = 0.25
SUBGROUP_HARM_FAIL_SHARE = 0.5
# Joint harm budget. Three or more harm fractions each above 80
# percent of their cap at once cap the overall result at UNKNOWN,
# even when every gate passes alone. The budget also sums each
# harm share of its cap, capped at one per axis, across harm,
# coverage loss, batch association and prevalence movement. A sum
# of 3.0 caps at UNKNOWN, so sitting at the cap on two axes and
# near it on several more cannot pass by staying just under the
# three fraction trigger. Judgement calls, unvalidated.
JOINT_HARM_FRACTION_OF_CAP = 0.8
JOINT_HARM_MIN_FRACTIONS = 3
JOINT_HARM_MAX_SUM_OF_CAP_SHARES = 3.0
# Harm summed across truncation, stability and accepted error
# inside one label. The axes may overlap on the same cells, so the
# sum is an upper bound and caps at UNKNOWN rather than FAIL. At
# 25 percent on each of three axes the sum is 0.75. Judgement call.
JOINT_SUBGROUP_HARM_UNKNOWN_SUM = 0.5
# A stability perturbation below this magnitude is not material
# evidence. Dropping one gene in a thousand cannot carry the same
# weight as dropping a tenth of the genes. Judgement call.
MIN_PERTURBATION_MAGNITUDE = 0.05
# A recorded tolerance above this share of the recorded embedding
# scale is not a tight tolerance, whatever bound was recorded
# beside it. Judgement call, unvalidated.
MAX_TOLERANCE_SHARE_OF_EMBEDDING_SCALE = 0.05
# Median excess genes per truncated cell above a quarter of the
# sequence limit caps at UNKNOWN. Severity per truncated cell is
# then material however small the truncated fraction is. Judgement
# call, unvalidated.
MAX_EXCESS_GENES_MEDIAN_FRACTION_OF_LIMIT = 0.25
# Exact vocabularies. Matching is trim and casefold, then exact
# membership. A string that merely contains a recognised word is not
# a recognised method or rule.
REJECTION_METHODS = {
    "threshold", "probability_threshold", "probability threshold",
    "max_probability_threshold", "confidence_threshold",
    "conformal", "conformal_prediction", "conformal prediction",
    "abstention", "energy_score", "energy score",
    "mahalanobis", "mahalanobis_distance", "mahalanobis distance",
    "out_of_distribution", "out of distribution",
    "novelty", "novelty_detection", "novelty detection",
}
# Thresholds for these methods are probabilities, so they must lie
# between 0 and 1. Energy, distance and novelty scores have no such
# scale and only need to be finite.
REJECTION_PROBABILITY_METHODS = {
    "threshold", "probability_threshold", "probability threshold",
    "max_probability_threshold", "confidence_threshold", "abstention",
}
TRUNCATION_RULES = {
    "none",
    "top_expressed_by_rank", "top expressed genes by rank",
    "highest_expressed_first", "rank_based_truncation",
    "first_n_genes", "vocabulary_order", "marker_priority",
    "random_sampling", "random_gene_sampling",
    "seeded_random_sampling",
    "detected genes per cell above sequence limit from selected metadata column",
}
TRUNCATION_RANDOM_RULES = {
    "random_sampling", "random_gene_sampling", "seeded_random_sampling",
}
PANEL_SELECTION_SCOPES_CLEAN = {"train_only", "reference_only", "frozen_external"}
BATCH_CLAIM_SCOPES = {"cross_batch", "within_cohort"}
DONOR_IDENTITY_BASES = {
    "recorded_donor_identifier_column",
    "study_donor_registry",
    "biobank_donor_identifier",
    "genotype_verified_donor_identity",
    "site_donor_registry_with_shared_namespace",
}
FIT_SCOPE_NOT_APPLICABLE_WITHOUT_REASON = {"integration", "clustering", "calibration"}
PRETRAINING_METHODS = {
    "accession_list_comparison",
    "corpus_manifest_search",
    "donor_identifier_comparison",
    "study_accession_comparison",
    "corpus_release_diff",
}
STABILITY_PERTURBATIONS = {
    "gene_dropout_resampling",
    "count_downsampling",
    "sequencing_depth_downsampling",
    "cell_order_permutation",
    "gene_order_permutation",
    "ambient_rna_addition",
    "batch_subsampling",
    "donor_subsampling",
    "seed_variation",
    "parameter_initialisation_variation",
}
# Exact equality is only plausible when the perturbation should not
# change the result at all. Exact equality after gene dropout is a
# contradiction to explain, not stability evidence.
STABILITY_EXACT_PERTURBATIONS = {"cell_order_permutation", "gene_order_permutation"}
# Exact vocabularies for provenance and field identity. Substring
# recognition passed on negation, so a string that merely contains
# a recognised word is not recognised. Matching is trim, casefold
# and separator normalisation, then exact membership.
ANNOTATION_PROVENANCES = {
    "marker_gating", "marker_based_annotation", "manual_annotation",
    "manual_review", "reference_mapping", "pathologist_review",
    "curated_annotation", "expert_annotation",
    "marker_gating_with_manual_review",
}
BATCH_FIELDS = {
    "batch", "batch_id", "library", "library_id", "run",
    "sequencing_run", "plate", "plate_id", "site", "site_id",
    "centre", "center", "capture", "capture_channel", "channel",
    "lane", "sequencing_lane",
}
GROUP_FIELDS = {
    "group", "label", "cell_type", "celltype", "disease",
    "disease_status", "condition", "diagnosis", "donor", "sex",
    "treatment", "phenotype", "state", "cluster", "cohort",
    "case", "case_control",
}
MEDIAN_GENES_BASES = {
    "panel_detected_genes", "transcriptome_detected_genes",
}
EMBEDDING_SCALE_BASES = {
    "measured_embedding_norm", "measured_coordinate_range",
    "probability_scale",
}
FIT_SCOPE_COMPONENTS = (
    "preprocessing", "feature_selection", "integration", "clustering",
    "labels", "head", "calibration", "thresholds",
)
FIT_SCOPES_CLEAN = {"train_only", "reference_only", "frozen_external", "not_applicable"}
FIT_SCOPES_LEAKY = {"all_cells", "train_and_test", "candidate_cohort", "evaluation_donors"}


def operation_kind(operation: str) -> str:
    """Map a named operation to its gate semantics."""
    return OPERATION_KINDS[operation]

# Manifests and reports carry identifier lists, so the cap is generous.
MAX_MANIFEST_BYTES = 128 * 1024 * 1024
MAX_REPORT_BYTES = 128 * 1024 * 1024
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


def _norm_token(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(value).strip().casefold()).strip("_")


def _wilson_interval(numerator: float, denominator: float) -> tuple[float, float]:
    """Wilson score interval for a proportion at 95 percent."""
    if denominator <= 0:
        return (0.0, 1.0)
    z = 1.959964
    proportion = numerator / denominator
    scale = 1 + z * z / denominator
    centre = (proportion + z * z / (2 * denominator)) / scale
    half = z * ((proportion * (1 - proportion) / denominator
                 + z * z / (4 * denominator * denominator)) ** 0.5) / scale
    return (max(0.0, centre - half), min(1.0, centre + half))


def _fraction_counts(side: str, label: str, measured: float | None,
                     numerator: Any, denominator: Any, path: str,
                     findings: list[str], missing: list[str],
                     *, min_denominator: int | None = None,
                     ) -> tuple[float, float] | None:
    """Reconcile a recorded fraction with its numerator and denominator.

    Absent counts cap the gate at UNKNOWN. They are not a validation
    error, so older manifests stay readable. Counts that contradict
    the recorded fraction are a FAIL finding. The return value is the
    counts as floats when both are usable.
    """
    if measured is None:
        return None
    if not _is_number(numerator) or not _is_number(denominator):
        missing.append(path + "_numerator_denominator")
        return None
    if denominator <= 0 or numerator < 0 or numerator > denominator:
        findings.append(
            f"{side} {label} numerator and denominator do not form a "
            "valid fraction.")
        return None
    if abs(measured - numerator / denominator) > 0.5 / denominator + 1e-9:
        findings.append(
            f"{side} measured {label} {measured:.4f} contradicts its "
            f"recorded counts {numerator} of {denominator}.")
    if min_denominator is not None and denominator < min_denominator:
        missing.append(f"{path}_denominator_at_least_{min_denominator}")
    return (float(numerator), float(denominator))


def _check_max_bound(side: str, label: str, measured: float | None,
                     bound: Any, cap: float, bound_path: str,
                     findings: list[str], missing: list[str],
                     *, counts: tuple[float, float] | None = None,
                     uncertainty: bool = False) -> None:
    """Judge a measured harm fraction against bound and hard cap.

    Beyond the cap is FAIL whatever bound was recorded. A recorded
    bound weaker than the cap cannot support PASS, so it is UNKNOWN
    even when the measured value happens to be small. Omitting the
    bound is UNKNOWN too, including at a measured value of zero.
    Saying nothing about the standard is not better than recording a
    weak one. When counts are supplied and uncertainty is asked for,
    the Wilson upper bound must also stay inside the binding limit.
    A point estimate inside the cap with an upper bound above it is
    UNKNOWN, not FAIL, because the sample is too small to certify
    the rate.
    """
    if measured is None:
        return
    if measured > cap:
        findings.append(
            f"{side} measured {label} {measured:.4f} exceeds the materiality "
            f"cap {cap}. A weaker recorded bound cannot ratify it.")
        return
    limit = cap
    if _missing(bound):
        missing.append(bound_path)
    elif bound > cap:
        missing.append(bound_path + "_material")
    elif measured > bound:
        findings.append(
            f"{side} measured {label} {measured:.4f} exceeds the recorded bound {bound}.")
        return
    else:
        limit = min(cap, float(bound))
    if uncertainty and counts is not None:
        upper = _wilson_interval(counts[0], counts[1])[1]
        if upper > limit:
            missing.append(bound_path + "_sample_uncertainty")


def _check_min_bound(side: str, label: str, measured: float | None,
                     bound: Any, floor: float, bound_path: str,
                     findings: list[str], missing: list[str],
                     *, bound_required: bool = True,
                     counts: tuple[float, float] | None = None,
                     uncertainty: bool = False) -> None:
    """Judge a measured coverage fraction against bound and floor.

    The mirror of the harm rule. A missing bound is UNKNOWN, and a
    Wilson lower bound below the binding limit is UNKNOWN because
    the sample is too small to certify the coverage.
    """
    if measured is None:
        return
    if measured < floor:
        findings.append(
            f"{side} measured {label} {measured:.4f} is below the materiality "
            f"floor {floor}. A weaker recorded bound cannot ratify it.")
        return
    limit = floor
    if _missing(bound):
        if bound_required:
            missing.append(bound_path)
    elif bound < floor:
        missing.append(bound_path + "_material")
    elif measured < bound:
        findings.append(
            f"{side} measured {label} {measured:.4f} is below the recorded bound {bound}.")
        return
    else:
        limit = max(floor, float(bound))
    if uncertainty and counts is not None:
        lower = _wilson_interval(counts[0], counts[1])[0]
        if lower < limit:
            missing.append(bound_path + "_sample_uncertainty")


def _unmatched_declared_dropped(policy: Any) -> bool:
    """True when the recorded unmatched policy declares dropping.

    Plain wording only. A policy that keeps, zero fills or imputes
    unmatched genes is declared handling, but it is not the
    dropping behaviour checkpoint vocabularies apply to genes
    they cannot tokenise, so it does not support PASS here.
    """
    if not isinstance(policy, str):
        return False
    text = " ".join(policy.casefold().split())
    if any(phrase in text for phrase in (
            "do not drop", "not dropped", "never drop", "keep",
            "zero fill", "zero-fill", "imput")):
        return False
    return any(word in text for word in (
        "drop", "exclud", "remov", "ignor", "not tokenis",
        "not tokeniz", "discard"))


def _subgroup_harm(side: str, label: str, breakdown: Mapping[str, Any],
                   support: Mapping[str, Any] | None, path: str,
                   findings: list[str], missing: list[str],
                   *, strict_large_support: bool = False) -> None:
    """Judge harm concentrated inside one subgroup.

    Marginal caps hide conditional harm. A subgroup with at least 5
    cells and more than half of them harmed FAILs. A quarter or
    more harmed caps at UNKNOWN, except where the older stricter
    stability rule applies and that already FAILs above a quarter
    at support 10. The boundary itself is not a pass. Exactly 25
    percent harmed on several axes at once is the case the joint
    subgroup budget exists for. A subgroup below support 5 with at
    least half its cells harmed, including a wiped out rare label,
    caps at UNKNOWN rather than passing silently. The record shows
    the harm and cannot show it is noise.
    """
    if not isinstance(support, Mapping):
        missing.append(path + "_label_support")
        return
    for name, harmed in breakdown.items():
        cells = support.get(name)
        if not _is_int(cells):
            continue
        if _is_int(harmed) and harmed > cells:
            findings.append(
                f"{side} {label} count for {name} exceeds its "
                f"recorded support of {cells} cells.")
            continue
        if not _is_int(harmed) or cells <= 0:
            continue
        share = harmed / cells
        if cells < SUBGROUP_MIN_SUPPORT:
            if share >= SUBGROUP_HARM_FAIL_SHARE:
                missing.append(f"{path}_rare_subgroup_harm_compatibility")
            continue
        if share > SUBGROUP_HARM_FAIL_SHARE or (
                strict_large_support and cells >= 10
                and share > SUBGROUP_HARM_UNKNOWN_SHARE):
            findings.append(
                f"{side} {label} concentrates in {name} with "
                f"{harmed} of {cells} cells harmed.")
        elif share >= SUBGROUP_HARM_UNKNOWN_SHARE:
            missing.append(f"{path}_subgroup_harm_compatibility")


def _breakdown_check(side: str, label: str, breakdown: Any, total: int,
                     vocabulary: Any, path: str,
                     findings: list[str], missing: list[str]) -> bool:
    """Require a per label breakdown that sums to the recorded total.

    Keys outside the label vocabulary are a contradiction and FAIL.
    An absent breakdown caps at UNKNOWN. Returns True when a usable
    breakdown was recorded.
    """
    if not isinstance(breakdown, Mapping) or not breakdown:
        missing.append(path)
        return False
    if isinstance(vocabulary, list) and vocabulary:
        unknown_keys = sorted(set(map(str, breakdown)) - set(map(str, vocabulary)))
        if unknown_keys:
            findings.append(
                f"{side} {label} breakdown names labels outside the "
                f"recorded vocabulary. {', '.join(unknown_keys)}.")
            return False
    if sum(value for value in breakdown.values() if _is_int(value)) != total:
        findings.append(
            f"{side} {label} breakdown does not sum to the recorded "
            f"total of {total}.")
        return False
    return True


def _donor_support(manifest: Mapping[str, Any]) -> dict[str, int] | None:
    donor_ids = _get(manifest, "cells.donor_ids")
    if not isinstance(donor_ids, list) or not donor_ids:
        return None
    return dict(Counter(map(str, donor_ids)))


def _batch_support(manifest: Mapping[str, Any]) -> dict[str, int] | None:
    table = _get(manifest, "batch.batch_by_label")
    if not isinstance(table, Mapping) or not table:
        table = _get(manifest, "batch.batch_by_group")
    if not isinstance(table, Mapping) or not table:
        return None
    support = {}
    for batch_id, groups in table.items():
        if isinstance(groups, Mapping):
            support[str(batch_id)] = sum(
                count for count in groups.values() if _is_int(count))
    return support or None


def _harm_breakdowns_by_donor_and_batch(
        side: str, label: str, record: Mapping[str, Any],
        manifest: Mapping[str, Any], total: int, path: str,
        findings: list[str], missing: list[str],
        *, strict_large_support: bool = False) -> None:
    """Require donor and batch breakdowns of a recorded harm total.

    A per label breakdown cannot show harm concentrated in one
    donor or one batch inside a label. Absent breakdowns cap at
    UNKNOWN. Keys outside the recorded donors or batches, and
    counts above that donor or batch support, contradict the
    record and FAIL through the subgroup check.
    """
    for suffix, support in (
            ("donor", _donor_support(manifest)),
            ("batch", _batch_support(manifest))):
        breakdown = record.get(f"{path.rsplit('.', 1)[-1]}_by_{suffix}")
        full_path = f"{side}.{path}_by_{suffix}"
        vocabulary = sorted(support) if support else None
        if _breakdown_check(
                side, f"{label} by {suffix}", breakdown, total,
                vocabulary, full_path, findings, missing):
            _subgroup_harm(
                side, f"{label} by {suffix}", breakdown, support,
                full_path, findings, missing,
                strict_large_support=strict_large_support)


def _effective_count(counts: Mapping[str, int]) -> float:
    """Effective number of equally weighted groups in a count table."""
    total = sum(counts.values())
    if total <= 0:
        return 0.0
    return 1.0 / sum((count / total) ** 2 for count in counts.values())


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
        "dataset": {"id", "version", "organism", "provenance", "assay", "chemistry", "tissue", "accession", "study_accession", "taxon_id", "genome_build", "median_genes_per_cell", "median_genes_per_cell_basis", "release_date"},
        "cells": {"ids", "donor_ids", "partitions", "fit_scope", "fit_scope_reasons", "donor_identity_basis", "donor_identity_namespace", "partition_by_label"},
        "genes": {"namespace", "vocabulary_version", "ids", "unresolved_mappings", "panel_provenance", "panel_selection_scope", "marker_coverage_fraction", "expressed_coverage_fraction", "min_candidate_coverage_fraction", "min_reference_coverage_fraction", "min_marker_coverage_fraction", "min_expressed_coverage_fraction", "unmatched_policy", "marker_coverage_numerator", "marker_coverage_denominator", "expressed_coverage_numerator", "expressed_coverage_denominator", "marker_universe_size", "expressed_universe_size"},
        "labels": {"vocabulary", "definitions", "mapping_version", "excluded", "unlisted", "rejection", "ontology_ids", "annotation_provenance", "counts", "excluded_scope", "label_mapping"},
        "preprocessing": {"input_scale", "scale_detail", "steps", "parameters"},
        "model": {"id", "version", "architecture", "checkpoint_sha256", "training_vocabulary", "input_dimension", "label_vocabulary"},
        "truncation": {"sequence_limit", "rule", "truncated_cells", "total_cells", "label_flip_cells", "measurement_basis", "prespecified_max_truncated_fraction", "prespecified_max_label_flip_fraction", "excess_genes_median", "excess_genes_p95", "total_counts", "count_mass_lost_fraction", "marker_genes_lost_fraction", "count_mass_lost_numerator", "count_mass_lost_denominator", "marker_genes_lost_numerator", "marker_genes_lost_denominator", "prespecified_max_count_mass_lost_fraction", "prespecified_max_marker_genes_lost_fraction", "flip_counts_by_label", "truncated_counts_by_label", "flip_counts_by_donor", "truncated_counts_by_donor", "flip_counts_by_batch", "truncated_counts_by_batch", "truncated_cells_lower_bound", "unmatched_panel_genes"},
        "pretraining_overlap": {"status", "evidence_refs", "corpus_name", "corpus_version", "corpus_release_id", "corpus_release_date", "accessions_checked", "cutoff_date", "checked_by", "method", "overlap_level", "donor_comparison"},
        "batch": {"batch_by_group", "batch_by_label", "batch_by_donor", "batch_by_label_by_group", "batch_field", "group_field", "claim_scope"},
        "stability": {"exact_equal", "maximum_absolute_difference", "tolerance", "tolerance_basis", "cosine_threshold", "label_flip_cells", "replicates", "median_cosine", "minimum_cosine", "any_replicate_flip_rate", "perturbation", "perturbation_magnitude", "prespecified_max_flip_rate", "prespecified_max_tolerance", "flip_counts_by_label", "flip_counts_by_donor", "flip_counts_by_batch", "embedding_scale", "embedding_scale_basis"},
        "artifact": {"kind", "shape"},
    }
    for section, allowed in allowed_sections.items():
        value = manifest.get(section)
        if isinstance(value, Mapping) and set(value) - allowed:
            errors.append(f"{section} contains unknown fields")
    string_paths = ("dataset.id", "dataset.version", "dataset.organism", "dataset.provenance", "genes.namespace", "genes.vocabulary_version", "labels.mapping_version", "preprocessing.scale_detail", "model.id", "model.version", "model.architecture", "model.checkpoint_sha256", "model.training_vocabulary", "truncation.rule", "truncation.measurement_basis", "dataset.assay", "dataset.chemistry", "dataset.tissue", "dataset.accession", "dataset.study_accession", "dataset.taxon_id", "dataset.genome_build", "dataset.median_genes_per_cell_basis", "dataset.release_date", "cells.donor_identity_basis", "cells.donor_identity_namespace", "genes.panel_provenance", "genes.panel_selection_scope", "genes.unmatched_policy", "labels.annotation_provenance", "labels.excluded_scope", "pretraining_overlap.corpus_name", "pretraining_overlap.corpus_version", "pretraining_overlap.corpus_release_id", "pretraining_overlap.corpus_release_date", "pretraining_overlap.cutoff_date", "pretraining_overlap.checked_by", "pretraining_overlap.method", "pretraining_overlap.overlap_level", "batch.claim_scope", "stability.perturbation", "stability.embedding_scale_basis", "batch.batch_field", "batch.group_field", "artifact.kind")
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
    # Empty identifiers and empty label definitions carry no identity
    # or meaning. genes.ids is the one exception. A blank var name in
    # a real cohort file is recorded as found, and the gene
    # vocabulary gate fails on it by name. Rejecting the manifest
    # here would leave that user with no report at all, the same
    # reason duplicate gene identifiers are a gate finding rather
    # than a structural error.
    for path, values in (("cells.ids", cells.get("ids")), ("cells.donor_ids", cells.get("donor_ids")),
                         ("genes.unresolved_mappings", genes.get("unresolved_mappings")),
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
        if set(rejection) - {"supported", "method", "threshold", "coverage_fraction", "accepted_error_rate", "prespecified_max_error_rate", "prespecified_min_coverage_fraction", "coverage_numerator", "coverage_denominator", "accepted_error_numerator", "accepted_error_denominator", "accepted_error_counts_by_label", "accepted_counts_by_label", "accepted_error_counts_by_donor", "accepted_counts_by_donor", "accepted_error_counts_by_batch", "accepted_counts_by_batch"}:
            errors.append("labels.rejection contains unknown fields")
        if "method" in rejection and (not isinstance(rejection["method"], str) or not rejection["method"].strip()):
            errors.append("labels.rejection.method must be a non empty string")
    if isinstance(manifest.get("pretraining_overlap"), Mapping):
        status = manifest["pretraining_overlap"].get("status")
        if status is not None and status not in ("confirmed_overlap", "evidence_no_overlap", "no_pretraining", "potential_overlap", "unknown"):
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
    # Tractable evidence fields. Absence is UNKNOWN at gate time, not a
    # structural error. A present but malformed value is an error so it
    # cannot masquerade as evidence.
    for section, fields in (
        ("genes", ("marker_coverage_fraction", "expressed_coverage_fraction",
                   "min_candidate_coverage_fraction", "min_reference_coverage_fraction",
                   "min_marker_coverage_fraction", "min_expressed_coverage_fraction")),
        ("truncation", ("prespecified_max_truncated_fraction",
                        "prespecified_max_label_flip_fraction",
                        "count_mass_lost_fraction", "marker_genes_lost_fraction",
                        "prespecified_max_count_mass_lost_fraction",
                        "prespecified_max_marker_genes_lost_fraction")),
        ("stability", ("prespecified_max_flip_rate",)),
    ):
        values = manifest.get(section) if isinstance(manifest.get(section), Mapping) else {}
        for field in fields:
            if field in values and (not _is_number(values[field]) or not 0 <= values[field] <= 1):
                errors.append(f"{section}.{field} must be a fraction between 0 and 1")
    if "prespecified_max_tolerance" in stability and (
            not _is_number(stability["prespecified_max_tolerance"])
            or stability["prespecified_max_tolerance"] < 0):
        errors.append("stability.prespecified_max_tolerance must be a finite non negative number")
    if "excess_genes_median" in truncation and (
            not _is_number(truncation["excess_genes_median"])
            or truncation["excess_genes_median"] < 0):
        errors.append("truncation.excess_genes_median must be a finite non negative number")
    basis = truncation.get("measurement_basis")
    if basis is not None and basis not in (
            "measured_after_vocabulary_mapping", "upper_bound_pre_vocabulary",
            "exposure_only", "no_truncation_possible"):
        errors.append("truncation.measurement_basis is not recognised")
    fit_scope = cells.get("fit_scope")
    if fit_scope is not None:
        if not isinstance(fit_scope, Mapping) or set(fit_scope) - set(FIT_SCOPE_COMPONENTS) or not all(
                isinstance(v, str) and v in FIT_SCOPES_CLEAN | FIT_SCOPES_LEAKY | {"unknown"}
                for v in fit_scope.values()):
            errors.append("cells.fit_scope must map known components to recognised fit scopes")
    for field in ("ontology_ids",):
        value = labels.get(field)
        if value is not None and (not isinstance(value, Mapping) or not all(
                isinstance(k, str) and k.strip() and isinstance(v, str) and v.strip()
                for k, v in value.items())):
            errors.append(f"labels.{field} must map labels to non empty ontology identifiers")
    counts = labels.get("counts")
    if counts is not None and (not isinstance(counts, Mapping) or not all(
            isinstance(k, str) and k.strip() and _is_int(v) and v >= 0
            for k, v in counts.items())):
        errors.append("labels.counts must map labels to non negative integers")
    if isinstance(rejection, Mapping):
        for field in ("coverage_fraction", "accepted_error_rate",
                      "prespecified_max_error_rate", "prespecified_min_coverage_fraction"):
            if field in rejection and (not _is_number(rejection[field])
                                       or not 0 <= rejection[field] <= 1):
                errors.append(f"labels.rejection.{field} must be a fraction between 0 and 1")
        if "threshold" in rejection and not _is_number(rejection["threshold"]):
            errors.append("labels.rejection.threshold must be a finite number")
    pretraining_item = manifest.get("pretraining_overlap") if isinstance(
        manifest.get("pretraining_overlap"), Mapping) else {}
    accessions = pretraining_item.get("accessions_checked")
    if accessions is not None and (not isinstance(accessions, list) or not all(
            isinstance(x, str) and x.strip() for x in accessions)):
        errors.append("pretraining_overlap.accessions_checked must be an array of non empty strings")
    level = pretraining_item.get("overlap_level")
    if level is not None and level not in (
            "none", "same_cells", "same_donor", "same_study",
            "same_consortium_tissue", "near_duplicate_library", "unknown"):
        errors.append("pretraining_overlap.overlap_level is not recognised")
    dataset = manifest.get("dataset") if isinstance(manifest.get("dataset"), Mapping) else {}
    if "median_genes_per_cell" in dataset and (
            not _is_number(dataset["median_genes_per_cell"])
            or dataset["median_genes_per_cell"] <= 0):
        errors.append("dataset.median_genes_per_cell must be a positive number")
    reasons = cells.get("fit_scope_reasons")
    if reasons is not None and (not isinstance(reasons, Mapping) or not all(
            isinstance(k, str) and k in FIT_SCOPE_COMPONENTS
            and isinstance(v, str) and v.strip() for k, v in reasons.items())):
        errors.append("cells.fit_scope_reasons must map known components to non empty reasons")
    label_mapping = labels.get("label_mapping")
    if label_mapping is not None and (not isinstance(label_mapping, Mapping) or not all(
            isinstance(k, str) and k.strip() and isinstance(v, str) and v.strip()
            for k, v in label_mapping.items())):
        errors.append("labels.label_mapping must map labels to non empty labels")
    parameters = preprocessing.get("parameters")
    if parameters is not None and (not isinstance(parameters, Mapping) or not all(
            isinstance(k, str) and k.strip()
            and (isinstance(v, str) and bool(v.strip()) or _is_number(v) or isinstance(v, bool))
            for k, v in parameters.items())):
        errors.append("preprocessing.parameters must map names to strings, numbers or booleans")
    model_labels = model.get("label_vocabulary")
    if model_labels is not None and (not isinstance(model_labels, list) or not all(
            isinstance(x, str) and x.strip() for x in model_labels)):
        errors.append("model.label_vocabulary must be an array of non empty strings")
    for field in ("batch_by_label", "batch_by_donor"):
        table = batch.get(field)
        if table is not None and (not isinstance(table, Mapping) or not all(
                isinstance(groups, Mapping)
                and all(_is_int(count) and count >= 0 for count in groups.values())
                for groups in table.values())):
            errors.append(f"batch.{field} counts must be non negative integers")
    flip_counts = stability.get("flip_counts_by_label")
    if flip_counts is not None and (not isinstance(flip_counts, Mapping) or not all(
            isinstance(k, str) and k.strip() and _is_int(v) and v >= 0
            for k, v in flip_counts.items())):
        errors.append("stability.flip_counts_by_label must map labels to non negative integers")
    # Numerator and denominator fields are optional so older manifests
    # stay readable. Absence caps the gate at UNKNOWN. A present but
    # malformed count is a structural error.
    for section_name, values, int_fields, number_fields in (
        ("genes", genes,
         ("marker_coverage_numerator", "marker_coverage_denominator",
          "expressed_coverage_numerator", "expressed_coverage_denominator"),
         ()),
        ("truncation", truncation,
         ("marker_genes_lost_numerator", "marker_genes_lost_denominator"),
         ("count_mass_lost_numerator", "count_mass_lost_denominator")),
    ):
        for field in int_fields:
            if field in values and (not _is_int(values[field]) or values[field] < 0):
                errors.append(f"{section_name}.{field} must be a non negative integer")
        for field in number_fields:
            if field in values and (not _is_number(values[field]) or values[field] < 0):
                errors.append(f"{section_name}.{field} must be a finite non negative number")
    if isinstance(rejection, Mapping):
        for field in ("coverage_numerator", "coverage_denominator",
                      "accepted_error_numerator", "accepted_error_denominator"):
            if field in rejection and (not _is_int(rejection[field])
                                       or rejection[field] < 0):
                errors.append(f"labels.rejection.{field} must be a non negative integer")
        for field in ("accepted_error_counts_by_label", "accepted_counts_by_label"):
            value = rejection.get(field)
            if value is not None and (not isinstance(value, Mapping) or not all(
                    isinstance(k, str) and k.strip() and _is_int(v) and v >= 0
                    for k, v in value.items())):
                errors.append(f"labels.rejection.{field} must map labels to non negative integers")
    for field in ("flip_counts_by_label", "truncated_counts_by_label"):
        value = truncation.get(field)
        if value is not None and (not isinstance(value, Mapping) or not all(
                isinstance(k, str) and k.strip() and _is_int(v) and v >= 0
                for k, v in value.items())):
            errors.append(f"truncation.{field} must map labels to non negative integers")
    if "tolerance_basis" in stability and (
            not isinstance(stability["tolerance_basis"], str)
            or not stability["tolerance_basis"].strip()):
        errors.append("stability.tolerance_basis must be a non empty string")
    if "embedding_scale" in stability and (
            not _is_number(stability["embedding_scale"])
            or stability["embedding_scale"] <= 0):
        errors.append("stability.embedding_scale must be a positive number")
    if "perturbation_magnitude" in stability and (
            not _is_number(stability["perturbation_magnitude"])
            or not 0 <= stability["perturbation_magnitude"] <= 1):
        errors.append(
            "stability.perturbation_magnitude must be a fraction between 0 and 1")
    for field in ("marker_universe_size", "expressed_universe_size"):
        if field in genes and (not _is_int(genes[field]) or genes[field] <= 0):
            errors.append(f"genes.{field} must be a positive integer")
    if "excess_genes_p95" in truncation and (
            not _is_number(truncation["excess_genes_p95"])
            or truncation["excess_genes_p95"] < 0):
        errors.append(
            "truncation.excess_genes_p95 must be a finite non negative number")
    if "total_counts" in truncation and (
            not _is_number(truncation["total_counts"])
            or truncation["total_counts"] <= 0):
        errors.append("truncation.total_counts must be a positive number")
    def _count_map(value: Any) -> bool:
        return isinstance(value, Mapping) and all(
            isinstance(k, str) and k.strip() and _is_int(v) and v >= 0
            for k, v in value.items())
    for section_name, values, fields in (
        ("truncation", truncation,
         ("flip_counts_by_donor", "truncated_counts_by_donor",
          "flip_counts_by_batch", "truncated_counts_by_batch")),
        ("stability", stability,
         ("flip_counts_by_donor", "flip_counts_by_batch")),
    ):
        for field in fields:
            if field in values and not _count_map(values[field]):
                errors.append(
                    f"{section_name}.{field} must map names to non negative integers")
    if isinstance(rejection, Mapping):
        for field in ("accepted_error_counts_by_donor",
                      "accepted_counts_by_donor",
                      "accepted_error_counts_by_batch",
                      "accepted_counts_by_batch"):
            if field in rejection and not _count_map(rejection[field]):
                errors.append(
                    f"labels.rejection.{field} must map names to non negative integers")
    partition_by_label = cells.get("partition_by_label")
    if partition_by_label is not None and (
            not isinstance(partition_by_label, Mapping)
            or not all(isinstance(k, str) and k.strip()
                       and _count_map(v)
                       for k, v in partition_by_label.items())):
        errors.append(
            "cells.partition_by_label must map partitions to label counts")
    three_way = batch.get("batch_by_label_by_group")
    if three_way is not None and (
            not isinstance(three_way, Mapping)
            or not all(isinstance(k, str) and k.strip()
                       and isinstance(v, Mapping)
                       and all(isinstance(label, str) and label.strip()
                               and _count_map(groups)
                               for label, groups in v.items())
                       for k, v in three_way.items())):
        errors.append(
            "batch.batch_by_label_by_group must map batches to label and group counts")
    donor_comparison = pretraining_item.get("donor_comparison")
    if donor_comparison is not None:
        if not isinstance(donor_comparison, Mapping) or set(
                donor_comparison) - {
                    "candidate_donors_checked", "corpus_donors_checked",
                    "overlapping_donors", "donor_identity_namespace"}:
            errors.append(
                "pretraining_overlap.donor_comparison contains unknown fields")
        else:
            for field in ("candidate_donors_checked",
                          "corpus_donors_checked", "overlapping_donors"):
                if field in donor_comparison and (
                        not _is_int(donor_comparison[field])
                        or donor_comparison[field] < 0):
                    errors.append(
                        f"pretraining_overlap.donor_comparison.{field} "
                        "must be a non negative integer")
            namespace = donor_comparison.get("donor_identity_namespace")
            if namespace is not None and (
                    not isinstance(namespace, str) or not namespace.strip()):
                errors.append(
                    "pretraining_overlap.donor_comparison."
                    "donor_identity_namespace must be a non empty string")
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


def _parse_json_object(raw: bytes, *, max_bytes: int, kind: str) -> dict[str, Any]:
    if len(raw) > max_bytes:
        raise ValueError(f"{kind} file exceeds the {max_bytes} byte size cap")
    if json_element_cap_exceeded(raw):
        raise ValueError(
            f"{kind} JSON exceeds the element cap. A manifest or "
            "report made of millions of tiny values is refused "
            "before it is parsed into memory.")
    try:
        data = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_json_constant,
        )
    except RecursionError as error:
        raise ValueError(f"{kind} JSON is nested too deeply") from error
    except (ValueError, UnicodeDecodeError) as error:
        raise ValueError(f"{kind} JSON could not be parsed") from error
    if not isinstance(data, dict):
        raise ValueError(f"{kind} must be a JSON object")
    return data


def _read_capped_regular_file(path: str | Path, *, max_bytes: int, kind: str) -> bytes:
    """Read at most max_bytes from a regular file, without blocking.

    Opening without blocking and checking the descriptor means a
    FIFO swapped in after a path check cannot hang the loader, and
    reading one byte past the cap means an oversized file is refused
    without being loaded whole first.
    """
    source = Path(path)
    try:
        fd = os.open(source, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except FileNotFoundError as error:
        raise FileNotFoundError(f"{kind} file not found") from error
    except OSError as error:
        raise OSError(f"{kind} file could not be read") from error
    # Check the descriptor before fdopen. fdopen on a directory
    # raises an OSError whose text carries the descriptor number
    # instead of a path, which reads as nonsense to a user.
    if not stat.S_ISREG(os.fstat(fd).st_mode):
        os.close(fd)
        raise ValueError(f"{kind} path is not a regular file")
    with os.fdopen(fd, "rb") as handle:
        return handle.read(max_bytes + 1)


def _load_json_object(path: str | Path, *, max_bytes: int, kind: str) -> dict[str, Any]:
    raw = _read_capped_regular_file(path, max_bytes=max_bytes, kind=kind)
    return _parse_json_object(raw, max_bytes=max_bytes, kind=kind)


def load_manifest_bytes(raw: bytes) -> dict[str, Any]:
    """Parse manifest bytes already read under the size cap.

    Lets a caller hash and parse the same bytes, so the recorded
    input hash always covers the manifest that was judged.
    """
    data = _parse_json_object(raw, max_bytes=MAX_MANIFEST_BYTES, kind="manifest")
    errors = validate_manifest(data)
    if errors:
        raise ValueError("invalid manifest: " + "; ".join(errors))
    return data


def read_manifest_bytes(path: str | Path) -> bytes:
    return _read_capped_regular_file(
        path, max_bytes=MAX_MANIFEST_BYTES, kind="manifest")


def load_manifest(path: str | Path) -> dict[str, Any]:
    return load_manifest_bytes(read_manifest_bytes(path))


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


def load_report_bytes(raw: bytes) -> dict[str, Any]:
    """Parse report bytes already read under the size cap."""
    data = _parse_json_object(raw, max_bytes=MAX_REPORT_BYTES, kind="report")
    errors = validate_report(data)
    if errors:
        raise ValueError("invalid report: " + "; ".join(errors))
    return data


def read_report_bytes(path: str | Path) -> bytes:
    return _read_capped_regular_file(
        path, max_bytes=MAX_REPORT_BYTES, kind="report")


def load_report(path: str | Path) -> dict[str, Any]:
    """Load a saved report with strict JSON parsing."""
    return load_report_bytes(read_report_bytes(path))


def _normalise_organism(value: Any) -> str:
    return " ".join(str(value).strip().casefold().split())


def _sides(kind: str) -> tuple[str, ...]:
    """Sides whose own evidence a gate needs.

    For checkpoint_to_cohort the reference is a checkpoint contract, not
    a measured cohort. It has no cells, donors, labels, batches or
    replicates of its own, so cohort evidence gates judge the candidate
    against the contract instead of demanding invented contract facts.
    """
    return ("candidate",) if kind == "checkpoint_to_cohort" else ("reference", "candidate")


def _joint_harm_fractions(ref: Mapping[str, Any], cand: Mapping[str, Any],
                          kind: str) -> list[str]:
    """Harm fractions sitting above 80 percent of their cap.

    Each harm type counts once, at its worst recorded side. Three
    or more at once describe an artifact at the edge on every axis,
    which independent caps cannot say. The joint budget caps the
    overall result at UNKNOWN. It is a judgement call with no cohort
    outcome data behind it.
    """
    manifests = {"reference": ref, "candidate": cand}
    worst: dict[str, float] = {}

    def record(name: str, value: Any, cap: float) -> None:
        if _is_number(value):
            worst[name] = max(worst.get(name, 0.0), float(value) / cap)

    for side in _sides(kind):
        manifest = manifests[side]
        trunc = manifest.get("truncation") if isinstance(
            manifest.get("truncation"), Mapping) else {}
        truncated = trunc.get("truncated_cells")
        total = trunc.get("total_cells")
        if trunc.get("measurement_basis") == "measured_after_vocabulary_mapping":
            if _is_int(truncated) and _is_int(total) and total > 0:
                record("truncated fraction", truncated / total,
                       MAX_TRUNCATED_FRACTION_CAP)
        # Flips are measured harm under every basis.
        flips = trunc.get("label_flip_cells")
        if _is_int(flips) and _is_int(total) and total > 0:
            record("truncation label flip fraction", flips / total,
                   MAX_TRUNCATION_LABEL_FLIP_FRACTION_CAP)
        record("count mass lost fraction",
               trunc.get("count_mass_lost_fraction"),
               MAX_COUNT_MASS_LOST_FRACTION_CAP)
        record("marker genes lost fraction",
               trunc.get("marker_genes_lost_fraction"),
               MAX_MARKER_GENES_LOST_FRACTION_CAP)
        stability = manifest.get("stability") if isinstance(
            manifest.get("stability"), Mapping) else {}
        flip_rate = stability.get("any_replicate_flip_rate")
        if not _is_number(flip_rate):
            flips = stability.get("label_flip_cells")
            cell_ids = _get(manifest, "cells.ids")
            if _is_int(flips) and isinstance(cell_ids, list) and cell_ids:
                flip_rate = flips / len(cell_ids)
        record("stability flip rate", flip_rate,
               MAX_STABILITY_FLIP_RATE_CAP)
        rejection = _get(manifest, "labels.rejection")
        if isinstance(rejection, Mapping):
            record("accepted error rate",
                   rejection.get("accepted_error_rate"),
                   MAX_REJECTION_ERROR_RATE_CAP)
            coverage = rejection.get("coverage_fraction")
            if _is_number(coverage):
                record("rejection coverage loss", 1 - float(coverage),
                       1 - MIN_REJECTION_COVERAGE_FLOOR)
        for field, floor, name in (
                ("marker_coverage_fraction", MIN_MARKER_COVERAGE_FLOOR,
                 "marker coverage loss"),
                ("expressed_coverage_fraction",
                 MIN_EXPRESSED_COVERAGE_FLOOR,
                 "expressed coverage loss")):
            coverage = _get(manifest, f"genes.{field}")
            if _is_number(coverage):
                record(name, 1 - float(coverage), 1 - floor)
        for field, name in (
                ("batch_by_group", "batch group association"),
                ("batch_by_label", "batch label association")):
            table = _get(manifest, f"batch.{field}")
            if isinstance(table, Mapping) and table:
                value = _cramers_v_bias_corrected(table)
                if value is not None:
                    record(name, value, BATCH_CONFOUNDING_UNKNOWN_CRAMERS_V)
        unresolved = _get(manifest, "genes.unresolved_mappings")
        gene_ids = _get(manifest, "genes.ids")
        if isinstance(unresolved, list) and unresolved:
            entries = set(map(str, unresolved))
            if kind == "checkpoint_to_cohort" and side == "candidate":
                # In panel unresolved entries are the unmatched
                # panel genes, governed by candidate coverage.
                # Counting them again here would judge the same
                # dropped genes twice.
                panel = (set(map(str, gene_ids))
                         if isinstance(gene_ids, list) else set())
                entries = entries - panel
            unique = len(entries)
            denominator = unique + (
                len(set(gene_ids)) if isinstance(gene_ids, list) else 0)
            if denominator:
                record("unresolved mapping fraction",
                       unique / denominator,
                       MAX_UNRESOLVED_MAPPING_FRACTION_CAP)
    if kind != "checkpoint_to_cohort":
        ref_counts = _get(ref, "labels.counts")
        cand_counts = _get(cand, "labels.counts")
        mapping = _get(cand, "labels.label_mapping")
        if isinstance(cand_counts, Mapping) and isinstance(
                mapping, Mapping) and mapping:
            aggregated: dict[str, int] = {}
            for label, count in cand_counts.items():
                if _is_int(count):
                    target = str(mapping.get(label, label))
                    aggregated[target] = aggregated.get(target, 0) + count
            cand_counts = aggregated
        if (isinstance(ref_counts, Mapping)
                and isinstance(cand_counts, Mapping)
                and set(ref_counts) == set(cand_counts)
                and sum(ref_counts.values()) > 0
                and sum(cand_counts.values()) > 0):
            ref_total = sum(ref_counts.values())
            cand_total = sum(cand_counts.values())
            total_variation = 0.5 * sum(
                abs(ref_counts[key] / ref_total
                    - cand_counts[key] / cand_total)
                for key in ref_counts)
            record("prevalence total variation", total_variation,
                   MAX_PREVALENCE_TOTAL_VARIATION_FOR_PASS)
    above = sorted(
        name for name, share in worst.items()
        if share > JOINT_HARM_FRACTION_OF_CAP)
    total_share = sum(min(share, 1.0) for share in worst.values())
    if len(above) >= JOINT_HARM_MIN_FRACTIONS:
        return above
    if total_share >= JOINT_HARM_MAX_SUM_OF_CAP_SHARES:
        return sorted(
            name for name, share in worst.items() if share > 0.5)
    return []


def _manifest_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    missing: list[str] = []
    invalid: list[str] = []
    contract_paths = (
        "dataset.organism", "genes.namespace", "genes.vocabulary_version",
        "genes.ids", "preprocessing.input_scale", "preprocessing.steps",
        "model.id", "model.version", "model.architecture",
        "model.checkpoint_sha256", "model.training_vocabulary",
        "model.input_dimension",
    )
    candidate_paths = tuple(
        path for path in REQUIRED_PATHS if not path.startswith("model.")
    ) if kind == "checkpoint_to_cohort" else REQUIRED_PATHS
    required = {
        "reference": contract_paths if kind == "checkpoint_to_cohort" else REQUIRED_PATHS,
        "candidate": candidate_paths,
    }
    for side, manifest in (("reference", ref), ("candidate", cand)):
        for path in required[side]:
            if _missing(_get(manifest, path)):
                missing.append(f"{side}.{path}")
        # Tractable context fields. Absent assay, chemistry, tissue,
        # taxon, genome build or depth is UNKNOWN. None of it is
        # inferred from a checkpoint or dataset name. The checkpoint
        # contract side records taxon and genome build. It has no
        # cohort assay, tissue or depth of its own.
        for field in ("assay", "chemistry", "tissue", "taxon_id",
                      "genome_build", "median_genes_per_cell"):
            if (side == "reference" and kind == "checkpoint_to_cohort"
                    and field not in ("taxon_id", "genome_build")):
                continue
            if _missing(_get(manifest, f"dataset.{field}")):
                missing.append(f"{side}.dataset.{field}")
        taxon = _get(manifest, "dataset.taxon_id")
        if not _missing(taxon) and not re.fullmatch(
                r"[A-Za-z][A-Za-z0-9_]*:\d+", str(taxon).strip()):
            missing.append(f"{side}.dataset.taxon_id_format")
        if not (side == "reference" and kind == "checkpoint_to_cohort"):
            # A median detected genes value means different things
            # inside the recorded panel and across the transcriptome.
            # Without the basis, a value far above the panel and the
            # sequence limit cannot be reconciled with the record.
            basis = _get(manifest, "dataset.median_genes_per_cell_basis")
            median_genes = _get(manifest, "dataset.median_genes_per_cell")
            if _missing(basis):
                missing.append(
                    f"{side}.dataset.median_genes_per_cell_basis")
            elif _norm_token(basis) not in MEDIAN_GENES_BASES:
                missing.append(
                    f"{side}.dataset.median_genes_per_cell_basis_recognised")
            elif _norm_token(basis) == "panel_detected_genes" and (
                    _is_number(median_genes)):
                panel = _get(manifest, "genes.ids")
                if isinstance(panel, list) and panel and (
                        median_genes > len(set(panel))):
                    invalid.append(
                        f"{side}.dataset.median_genes_per_cell exceeds "
                        "its recorded panel")
        checkpoint = _get(manifest, "model.checkpoint_sha256")
        if not _missing(checkpoint) and (
            not isinstance(checkpoint, str)
            or len(checkpoint) != 64
            or any(char not in "0123456789abcdefABCDEF" for char in checkpoint)
        ):
            invalid.append(f"{side}.model.checkpoint_sha256")
    if kind == "same_cells":
        # Same cells under two dataset identities needs a documented
        # identity mapping. A new cohort has a new dataset identity by
        # definition, so difference is normal there and not missing.
        for field in ("id", "version"):
            values = [_get(ref, f"dataset.{field}"), _get(cand, f"dataset.{field}")]
            if all(isinstance(x, str) and x.strip() for x in values) and values[0].strip() != values[1].strip():
                missing.append(f"dataset.{field}_compatibility")
    context_differences = []
    for field in ("assay", "chemistry", "tissue"):
        values = [_get(ref, f"dataset.{field}"), _get(cand, f"dataset.{field}")]
        if all(isinstance(x, str) and x.strip() for x in values) and values[0].strip().casefold() != values[1].strip().casefold():
            context_differences.append(field)
            if kind == "same_cells":
                # The same cells do not change tissue or assay between
                # artifacts. A recorded difference contradicts the
                # operation as stated.
                invalid.append(f"dataset.{field} mismatch for same cells")
            else:
                missing.append(f"dataset.{field}_compatibility")
    builds = [_get(ref, "dataset.genome_build"), _get(cand, "dataset.genome_build")]
    if all(isinstance(x, str) and x.strip() for x in builds) and builds[0].strip().casefold() != builds[1].strip().casefold():
        context_differences.append("genome_build")
        if kind in ("same_cells", "checkpoint_to_cohort"):
            invalid.append("dataset.genome_build mismatch")
        else:
            missing.append("dataset.genome_build_compatibility")
    depths = [_get(ref, "dataset.median_genes_per_cell"),
              _get(cand, "dataset.median_genes_per_cell")]
    if kind != "checkpoint_to_cohort" and all(_is_number(x) and x > 0 for x in depths):
        if max(depths) / min(depths) >= 2:
            # Depth drives detected genes per cell, which drives
            # truncation exposure. A twofold gap, boundary included,
            # is a measured difference to explain, not missing
            # paperwork.
            context_differences.append("median_genes_per_cell")
            missing.append("dataset.median_genes_per_cell_compatibility")
    organisms = [_get(ref, "dataset.organism"), _get(cand, "dataset.organism")]
    taxa = [_get(ref, "dataset.taxon_id"), _get(cand, "dataset.taxon_id")]
    organism_alias_unresolved = False
    known_taxa = {
        "human": "ncbitaxon:9606", "homo sapiens": "ncbitaxon:9606",
        "mouse": "ncbitaxon:10090", "mus musculus": "ncbitaxon:10090",
    }
    for organism, taxon in zip(organisms, taxa):
        if (isinstance(organism, str) and isinstance(taxon, str)
                and _normalise_organism(organism) in known_taxa
                and taxon.strip().casefold() != known_taxa[_normalise_organism(organism)]):
            invalid.append("dataset.organism taxon_id mismatch")
    if all(isinstance(x, str) and x.strip() for x in taxa):
        if taxa[0].strip().casefold() != taxa[1].strip().casefold():
            invalid.append("dataset.taxon_id mismatch")
    elif all(isinstance(x, str) and x.strip() for x in organisms):
        normalised = [_normalise_organism(x) for x in organisms]
        if normalised[0] != normalised[1]:
            if set(normalised) == {"human", "homo sapiens"}:
                organism_alias_unresolved = True
                missing.append("dataset.organism_alias_compatibility")
            else:
                invalid.append("dataset.organism mismatch")
    if invalid:
        return _gate(
            "manifest_completeness", "FAIL",
            ["Recorded manifest fields are structurally invalid or record a measured organism mismatch."],
            _refs(ref, cand), missing,
            ["Correct invalid manifest fields from source evidence."],
            {"invalid_fields": invalid, "operation_kind": kind},
        )
    if missing:
        findings = []
        actions = []
        if organism_alias_unresolved:
            findings.append("Recorded organism names may be aliases for the same species, but no shared taxon identifier or ontology reference establishes equivalence.")
            actions.append("Record the same organism name on both artifacts or a shared taxon identifier from source evidence.")
        if any(item.endswith("_compatibility") and item != "dataset.organism_alias_compatibility" for item in missing):
            findings.append(
                "Recorded context differs in " + ", ".join(context_differences or ["dataset identity"])
                + ". That is a measured biological or technical difference, not missing "
                "paperwork. Compatibility for the named operation is not established "
                "until the difference is bounded by evidence.")
            actions.append("Record a documented compatibility mapping or bound the claim to the recorded assay, chemistry and tissue.")
        if any(not item.endswith("_compatibility") for item in missing):
            findings.append("Required provenance fields are missing and remain UNKNOWN.")
            actions.append("Supply the missing fields from source evidence before claiming compatibility.")
        return _gate(
            "manifest_completeness", "UNKNOWN", findings,
            _refs(ref, cand), missing, actions,
            {"organism_values": organisms, "operation_kind": kind} if organism_alias_unresolved else {"operation_kind": kind},
        )
    return _gate(
        "manifest_completeness", "PASS",
        ["All required manifest fields for the named operation are recorded. This is completeness only, not biological validity."],
        _refs(ref, cand), details={"operation_kind": kind},
    )


def _as_list(value: Any) -> list[Any] | None:
    return list(value) if isinstance(value, list) else None


def _identity_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    manifests = {"reference": ref, "candidate": cand}
    missing = []
    for side in _sides(kind):
        if not _as_list(_get(manifests[side], "cells.ids")):
            missing.append(f"{side}.cells.ids")
        if _as_list(_get(manifests[side], "cells.donor_ids")) is None:
            missing.append(f"{side}.cells.donor_ids")
    # Duplicate identifiers fail on whichever side carries them,
    # even when donor identifiers are missing, as in inspect of a
    # cohort whose barcodes were duplicated. A measured defect is
    # not hidden behind missing evidence.
    duplicate_findings = []
    duplicate_details: dict[str, Any] = {"operation_kind": kind}
    for side in _sides(kind):
        ids = _as_list(_get(manifests[side], "cells.ids"))
        if not ids:
            continue
        duplicates = len(ids) - len(set(map(str, ids)))
        duplicate_details[f"{side}_cells"] = len(ids)
        duplicate_details[f"{side}_duplicate_ids"] = duplicates
        if duplicates:
            duplicate_findings.append(
                f"Duplicate {side} cell identifiers are present.")
    if duplicate_findings:
        return _gate("cell_identity", "FAIL", duplicate_findings,
                     _refs(ref, cand), missing, details=duplicate_details,
                     actions=["Align artifacts by verified cell identity before reuse."])
    if missing:
        return _gate("cell_identity", "UNKNOWN", ["Cell identity cannot be established."], _refs(ref, cand), missing)
    ref_ids = _as_list(_get(ref, "cells.ids")) or []
    cand_ids = _as_list(_get(cand, "cells.ids")) or []
    findings = []
    details: dict[str, Any] = {
        "operation_kind": kind,
        "reference_cells": len(ref_ids),
        "candidate_cells": len(cand_ids),
        "reference_duplicate_ids": len(ref_ids) - len(set(map(str, ref_ids))),
        "candidate_duplicate_ids": len(cand_ids) - len(set(map(str, cand_ids))),
        "same_order": ref_ids == cand_ids,
        "same_set": set(map(str, ref_ids)) == set(map(str, cand_ids)),
        "shared_cells": len(set(map(str, ref_ids)) & set(map(str, cand_ids))),
    }
    ref_donors = _as_list(_get(ref, "cells.donor_ids"))
    cand_donors = _as_list(_get(cand, "cells.donor_ids"))
    if ref_donors is not None:
        details["reference_donors"] = len(set(map(str, ref_donors)))
    if cand_donors is not None:
        details["candidate_donors"] = len(set(map(str, cand_donors)))
    if (ref_donors is not None and cand_donors is not None
            and len(ref_donors) == len(ref_ids) and len(cand_donors) == len(cand_ids)
            and ref_ids and cand_ids):
        ref_map = {str(cell): str(donor) for cell, donor in zip(ref_ids, ref_donors)}
        cand_map = {str(cell): str(donor) for cell, donor in zip(cand_ids, cand_donors)}
        shared = set(ref_map) & set(cand_map)
        details["donor_mapping_mismatches"] = sum(ref_map[cell] != cand_map[cell] for cell in shared)
        if details["donor_mapping_mismatches"]:
            findings.append("Same cells carry different donor identifiers across artifacts.")
    if kind == "checkpoint_to_cohort":
        if details["candidate_duplicate_ids"]:
            findings.append("Duplicate candidate cell identifiers are present.")
    elif details["reference_duplicate_ids"] or details["candidate_duplicate_ids"]:
        findings.append("Duplicate cell identifiers are present.")
    if kind == "same_cells":
        if not details["same_set"]:
            findings.append("Cell identifier sets differ for a same cells comparison.")
        elif not details["same_order"]:
            findings.append("Cell identifiers match as a set but row order differs for a same cells comparison.")
    # For a new cohort, different cells are the point. Identity PASS
    # means each side is uniquely identified and shared cells, if any,
    # carry one donor mapping. Donor overlap itself is judged by the
    # donor leakage gate.
    if findings:
        return _gate("cell_identity", "FAIL", findings, _refs(ref, cand), details=details,
                     actions=["Align artifacts by verified cell identity before reuse."])
    finding = (
        "Cell identifiers are unique and identical in order."
        if kind == "same_cells" else
        "Recorded cell identifiers are unique on each measured side. Different cells are normal for the named operation."
    )
    return _gate("cell_identity", "PASS", [finding], _refs(ref, cand), details=details)


def _gene_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    fields = ("genes.namespace", "genes.vocabulary_version", "genes.ids")
    missing = [f"{side}.{path}" for side, m in (("reference", ref), ("candidate", cand)) for path in fields if _missing(_get(m, path))]
    findings: list[str] = []
    if not _missing(_get(ref, "genes.namespace")) and not _missing(_get(cand, "genes.namespace")) and _get(ref, "genes.namespace") != _get(cand, "genes.namespace"):
        findings.append("Gene identifier namespaces differ. Similar names are not assumed equivalent.")
    if not _missing(_get(ref, "genes.vocabulary_version")) and not _missing(_get(cand, "genes.vocabulary_version")) and _get(ref, "genes.vocabulary_version") != _get(cand, "genes.vocabulary_version"):
        findings.append("Gene vocabulary versions differ.")
    ref_ids = _get(ref, "genes.ids") if isinstance(_get(ref, "genes.ids"), list) else None
    cand_ids = _get(cand, "genes.ids") if isinstance(_get(cand, "genes.ids"), list) else None
    details: dict[str, Any] = {"operation_kind": kind}
    # Blank identifiers fail on whichever side carries them, even
    # when the other side has no gene list to compare against, as
    # in inspect without a supplied checkpoint vocabulary.
    for side, ids in (("reference", ref_ids), ("candidate", cand_ids)):
        if ids is None:
            continue
        blank = sum(1 for gene in ids
                    if not isinstance(gene, str) or not gene.strip())
        details[f"{side}_blank_ids"] = blank
        if blank:
            findings.append(
                f"{side} gene identifiers contain {blank} blank "
                "entries. A blank identifier names no gene, so "
                "that feature cannot be matched to any "
                "vocabulary. Fix the var names in the source "
                "file and rebuild.")
    if ref_ids is not None and cand_ids is not None:
        matched = set(ref_ids) & set(cand_ids)
        details.update({
            "reference_genes": len(ref_ids), "candidate_genes": len(cand_ids),
            "reference_duplicate_ids": len(ref_ids) - len(set(ref_ids)),
            "candidate_duplicate_ids": len(cand_ids) - len(set(cand_ids)),
            "missing_from_candidate": len(set(ref_ids) - set(cand_ids)),
            "missing_from_reference": len(set(cand_ids) - set(ref_ids)),
            "matched_genes": len(matched),
            "candidate_coverage_fraction": len(matched) / len(set(cand_ids)) if cand_ids else None,
            "reference_coverage_fraction": len(matched) / len(set(ref_ids)) if ref_ids else None,
            "same_order": ref_ids == cand_ids,
        })
        if details["reference_duplicate_ids"] or details["candidate_duplicate_ids"]:
            findings.append("Duplicate gene identifiers are present.")
        if kind == "same_cells":
            if details["missing_from_candidate"] or details["missing_from_reference"]:
                findings.append("Gene identifier sets differ for a same cells comparison.")
            elif not details["same_order"]:
                findings.append("Gene identifiers match as a set but feature order differs for a same cells comparison.")
        else:
            # A subset panel is normal. What must be measured is
            # coverage, panel provenance, and what happens to
            # unmatched genes. The two cohort operations differ.
            # For cohort_to_cohort both sides are comparable
            # measured panels, so reference coverage and candidate
            # coverage both govern against recorded bounds with
            # materiality floors. For checkpoint_to_cohort the
            # reference is a checkpoint vocabulary, a dictionary
            # rather than an input panel, so reference coverage
            # is descriptive only. Candidate coverage, absolute
            # matched gene count, namespace and the unmatched
            # policy govern instead. Candidate coverage alone
            # would reward a smaller panel, which is why the
            # absolute matched count is also required.
            if not matched:
                findings.append("No candidate genes are present in the reference vocabulary.")
            for side in _sides(kind):
                manifest = ref if side == "reference" else cand
                if _missing(_get(manifest, "genes.panel_provenance")):
                    missing.append(f"{side}.genes.panel_provenance")
            scope = _get(cand, "genes.panel_selection_scope")
            if _missing(scope):
                missing.append("candidate.genes.panel_selection_scope")
            elif scope in FIT_SCOPES_LEAKY:
                findings.append("Candidate gene panel was selected on the evaluation cells, which is feature selection leakage.")
            elif scope not in PANEL_SELECTION_SCOPES_CLEAN:
                missing.append("candidate.genes.panel_selection_scope_recognised")
            for field, bound_field, floor, label, min_denominator in (
                ("marker_coverage_fraction", "min_marker_coverage_fraction",
                 MIN_MARKER_COVERAGE_FLOOR, "marker coverage",
                 MIN_MARKER_DENOMINATOR),
                ("expressed_coverage_fraction", "min_expressed_coverage_fraction",
                 MIN_EXPRESSED_COVERAGE_FLOOR, "expressed gene coverage",
                 MIN_EXPRESSED_DENOMINATOR),
            ):
                measured = _get(cand, f"genes.{field}")
                if _missing(measured):
                    missing.append(f"candidate.genes.{field}")
                else:
                    details[field] = measured
                    stem = field.removesuffix("_fraction")
                    counts = _fraction_counts(
                        "candidate", label, measured,
                        _get(cand, f"genes.{stem}_numerator"),
                        _get(cand, f"genes.{stem}_denominator"),
                        f"candidate.genes.{stem}",
                        findings, missing,
                        min_denominator=min_denominator)
                    universe_field = (
                        "marker_universe_size" if stem == "marker_coverage"
                        else "expressed_universe_size")
                    if _missing(_get(cand, f"genes.{universe_field}")):
                        missing.append(f"candidate.genes.{universe_field}")
                    # Marker and expressed coverage need a recorded
                    # bound like every other coverage fraction. The
                    # floor alone cannot pass them.
                    _check_min_bound(
                        "candidate", label, measured,
                        _get(cand, f"genes.{bound_field}"), floor,
                        f"candidate.genes.{bound_field}",
                        findings, missing, counts=counts,
                        uncertainty=True)
            if kind == "checkpoint_to_cohort":
                details["reference_coverage_role"] = "descriptive_only"
                # An explicitly recorded reference coverage bound
                # is a user requirement and is honoured as one.
                # Inspect does not set it by default, because a
                # normal panel cannot cover a full checkpoint
                # vocabulary and a default floor would fail
                # ordinary reuse by construction.
                user_reference_bound = _get(
                    cand, "genes.min_reference_coverage_fraction")
                if _is_number(user_reference_bound):
                    details["reference_coverage_user_requirement"] = (
                        user_reference_bound)
                    if (details["reference_coverage_fraction"] is not None
                            and details["reference_coverage_fraction"]
                            < user_reference_bound):
                        findings.append(
                            "candidate measured reference vocabulary "
                            f"coverage {details['reference_coverage_fraction']:.4f} "
                            "is below the recorded user requirement "
                            f"{user_reference_bound}. Reference coverage "
                            "is descriptive for a checkpoint vocabulary "
                            "unless a requirement like this is recorded.")
                candidate_coverage = details["candidate_coverage_fraction"]
                if candidate_coverage is not None and matched:
                    if candidate_coverage < CHECKPOINT_CANDIDATE_COVERAGE_FAIL:
                        findings.append(
                            "candidate measured candidate panel coverage "
                            f"{candidate_coverage:.4f} is below "
                            f"{CHECKPOINT_CANDIDATE_COVERAGE_FAIL}. Most of "
                            "the declared panel is outside the checkpoint "
                            "vocabulary.")
                    elif candidate_coverage < CHECKPOINT_CANDIDATE_COVERAGE_PASS:
                        missing.append(
                            "candidate.genes.candidate_coverage_at_least_0.90")
                user_candidate_bound = _get(
                    cand, "genes.min_candidate_coverage_fraction")
                if (_is_number(user_candidate_bound)
                        and candidate_coverage is not None
                        and candidate_coverage < user_candidate_bound):
                    findings.append(
                        "candidate measured candidate panel coverage "
                        f"{candidate_coverage:.4f} is below the recorded "
                        f"bound {user_candidate_bound}.")
                if 0 < len(matched) < CHECKPOINT_MIN_MATCHED_GENES:
                    missing.append(
                        "candidate.genes.matched_genes_at_least_1000")
                if details["missing_from_reference"]:
                    policy = _get(cand, "genes.unmatched_policy")
                    if _missing(policy):
                        missing.append("candidate.genes.unmatched_policy")
                    elif not _unmatched_declared_dropped(policy):
                        missing.append(
                            "candidate.genes.unmatched_policy_declared_dropped")
            else:
                details["reference_coverage_role"] = "governing"
                _check_min_bound(
                    "candidate", "reference vocabulary coverage",
                    details["reference_coverage_fraction"],
                    _get(cand, "genes.min_reference_coverage_fraction"),
                    MIN_REFERENCE_COVERAGE_FLOOR,
                    "candidate.genes.min_reference_coverage_fraction",
                    findings, missing)
                _check_min_bound(
                    "candidate", "candidate panel coverage",
                    details["candidate_coverage_fraction"],
                    _get(cand, "genes.min_candidate_coverage_fraction"),
                    MIN_CANDIDATE_COVERAGE_FLOOR,
                    "candidate.genes.min_candidate_coverage_fraction",
                    findings, missing)
                if details["missing_from_reference"] and _missing(_get(cand, "genes.unmatched_policy")):
                    missing.append("candidate.genes.unmatched_policy")
    # Denominators are bound to their recorded universes on every
    # side and operation. A coverage numerator counts genes present
    # in the recorded panel, so it cannot exceed the panel. A
    # denominator cannot exceed the marker or expressed universe it
    # was assessed against. Excess contradicts the record and FAILs,
    # because an inflated denominator certifies precision the panel
    # cannot support.
    for side, manifest in (("reference", ref), ("candidate", cand)):
        if side == "reference" and kind == "checkpoint_to_cohort":
            continue
        panel_ids = _get(manifest, "genes.ids")
        panel_size = len(set(panel_ids)) if isinstance(panel_ids, list) else None
        for stem, universe_field, label in (
                ("marker_coverage", "marker_universe_size", "marker coverage"),
                ("expressed_coverage", "expressed_universe_size",
                 "expressed gene coverage")):
            numerator = _get(manifest, f"genes.{stem}_numerator")
            denominator = _get(manifest, f"genes.{stem}_denominator")
            universe = _get(manifest, f"genes.{universe_field}")
            if _is_int(denominator) and denominator > 0:
                if _missing(universe):
                    missing.append(f"{side}.genes.{universe_field}")
                elif _is_int(universe) and denominator > universe:
                    findings.append(
                        f"{side} {label} denominator {denominator} exceeds "
                        f"its recorded universe of {universe}. The counts "
                        "cannot describe the same artifact.")
            if (_is_int(numerator) and panel_size is not None
                    and numerator > panel_size):
                findings.append(
                    f"{side} {label} numerator {numerator} exceeds its "
                    f"recorded panel of {panel_size} genes. The counts "
                    "cannot describe the same artifact.")
    for side, manifest in (("reference", ref), ("candidate", cand)):
        # The checkpoint was trained on a named vocabulary. Applying
        # it to a different recorded vocabulary is a contradiction,
        # not a detail to leave unchecked.
        training = _get(manifest, "model.training_vocabulary")
        vocabulary = _get(manifest, "genes.vocabulary_version")
        if not _missing(training) and not _missing(vocabulary) and training != vocabulary:
            findings.append(
                f"{side} model training vocabulary {training} does not match "
                f"its recorded gene vocabulary {vocabulary}.")
        value = _get(manifest, "genes.unresolved_mappings")
        if value is None and not (kind == "checkpoint_to_cohort" and side == "reference"):
            missing.append(f"{side}.genes.unresolved_mappings")
        if isinstance(value, list) and value and kind == "same_cells":
            findings.append(f"{side} records unresolved gene mappings.")
        elif isinstance(value, list) and value:
            # A policy string is not a measurement of how much
            # biology was dropped. The unresolved fraction is.
            # Duplicate entries are one attempted mapping, not many,
            # so the list is deduplicated before counting.
            unresolved_entries = set(map(str, value))
            gene_ids = _get(manifest, "genes.ids")
            panel = set(map(str, gene_ids)) if isinstance(gene_ids, list) else set()
            if kind == "checkpoint_to_cohort" and side == "candidate":
                # Unresolved entries that sit in the candidate
                # panel are the unmatched panel genes. Candidate
                # coverage, absolute matched count and the
                # declared dropping policy govern those, so they
                # are not counted again here. That double count
                # failed a panel at 0.9173 candidate coverage on
                # an unresolved cap written for a different
                # operation. Unresolved entries outside the panel
                # are attempted mappings beyond the declared
                # panel and keep the cap and absolute count.
                in_panel = unresolved_entries & panel
                details["candidate_unresolved_in_panel"] = len(in_panel)
                unresolved_entries = unresolved_entries - panel
            unresolved = len(unresolved_entries)
            denominator = unresolved + len(panel)
            fraction = unresolved / denominator if denominator else 1.0
            details[f"{side}_unresolved_mapping_fraction"] = fraction
            details[f"{side}_unresolved_mappings"] = unresolved
            if fraction > MAX_UNRESOLVED_MAPPING_FRACTION_CAP:
                findings.append(
                    f"{side} unresolved gene mappings are {unresolved} of "
                    f"{denominator} attempted mappings, fraction {fraction:.4f}, "
                    f"above the materiality cap {MAX_UNRESOLVED_MAPPING_FRACTION_CAP}.")
            else:
                if unresolved > MAX_UNRESOLVED_MAPPINGS_FOR_PASS:
                    # Padding the resolved panel does not make this
                    # many dropped mappings immaterial.
                    missing.append(
                        f"{side}.genes.unresolved_mappings_absolute_count")
                if side == "candidate" and _missing(_get(cand, "genes.unmatched_policy")):
                    missing.append("candidate.genes.unmatched_policy")
    if findings:
        return _gate("gene_vocabulary", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Resolve identifiers through explicit versioned mapping provenance or restrict the claim."])
    if missing:
        return _gate("gene_vocabulary", "UNKNOWN", ["Gene identity, panel provenance or measured coverage evidence is incomplete. A subset panel alone is not a failure."], _refs(ref, cand), missing,
                     ["Record namespace, vocabulary version, panel provenance and recorded coverage bound from source evidence."], details)
    if kind == "same_cells":
        finding = ("Gene namespace, vocabulary version, identifiers and "
                   "order match on recorded evidence.")
    elif kind == "checkpoint_to_cohort":
        finding = ("Candidate panel coverage, absolute matched gene "
                   "count, namespace and declared unmatched dropping "
                   "meet the checkpoint thresholds, and marker and "
                   "expressed coverage meet their recorded bounds. "
                   "Reference vocabulary coverage is reported as a "
                   "descriptive value only, because the checkpoint "
                   "vocabulary is a dictionary, not an input panel.")
    else:
        finding = ("Measured gene, marker and expressed coverage meet "
                   "the recorded bounds and materiality floors. A "
                   "subset panel and feature order difference are "
                   "normal for the named operation.")
    return _gate("gene_vocabulary", "PASS", [finding], _refs(ref, cand), details=details)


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


def _checkpoint_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], operation: str,
                     checkpoint_status: str | None = None) -> dict[str, Any]:
    kind = operation_kind(operation)
    fields = ("model.id", "model.version", "model.architecture", "model.checkpoint_sha256", "model.training_vocabulary", "model.input_dimension", "model.label_vocabulary", "preprocessing.steps", "preprocessing.parameters")
    missing = []
    differences = {}
    for field in fields:
        left, right = _get(ref, field), _get(cand, field)
        if _missing(left):
            missing.append(f"reference.{field}")
        # Candidate preprocessing is the candidate's own record even
        # under checkpoint_to_cohort. Candidate model fields are not.
        if _missing(right) and (kind != "checkpoint_to_cohort"
                                or field.startswith("preprocessing.")):
            missing.append(f"candidate.{field}")
        comparable = (str(left).casefold(), str(right).casefold()) if field == "model.checkpoint_sha256" else (left, right)
        if not _missing(left) and not _missing(right) and comparable[0] != comparable[1]:
            differences[field] = {"reference": left, "candidate": right}
    if kind == "checkpoint_to_cohort":
        # The candidate cohort does not carry a checkpoint of its own.
        # PASS needs a complete contract, candidate preprocessing that
        # matches it, and either independently compatible checkpoint
        # metadata or a candidate record naming the same checkpoint.
        model_differences = {k: v for k, v in differences.items() if k.startswith("model.")}
        if model_differences:
            return _gate("checkpoint", "FAIL",
                         ["Candidate records a different checkpoint than the contract it is checked against."],
                         _refs(ref, cand), missing,
                         ["Check the cohort against the checkpoint that will actually be used."],
                         {"differences": model_differences, "operation_kind": kind})
        if "preprocessing.parameters" in differences:
            # Structured parameters that change the input distribution
            # differ under a frozen checkpoint. That is a measured
            # contradiction, not missing equivalence paperwork.
            return _gate("checkpoint", "FAIL",
                         ["Candidate preprocessing parameters differ from the checkpoint contract, so the frozen checkpoint would not see the input distribution it was recorded for."],
                         _refs(ref, cand), missing,
                         ["Reprocess under the checkpoint preprocessing contract or bound the claim to a pipeline comparison."],
                         {"differences": differences, "operation_kind": kind})
        if "preprocessing.steps" in differences:
            return _gate("checkpoint", "UNKNOWN",
                         ["Candidate preprocessing steps differ from the checkpoint contract. Equivalence is not assumed."],
                         _refs(ref, cand), missing + ["preprocessing_equivalence_evidence"],
                         ["Record the exact checkpoint preprocessing steps or evidence that the differing steps are equivalent."],
                         {"differences": differences, "operation_kind": kind})
        candidate_names_checkpoint = all(
            not _missing(_get(cand, field)) for field in fields if field.startswith("model."))
        if missing:
            return _gate("checkpoint", "UNKNOWN", ["Checkpoint contract identity cannot be established from model names alone."], _refs(ref, cand), missing, details={"operation_kind": kind})
        if checkpoint_status == "COMPATIBLE" or candidate_names_checkpoint:
            return _gate("checkpoint", "PASS",
                         ["Candidate preprocessing matches the recorded checkpoint contract and checkpoint identity is established for the named operation."],
                         _refs(ref, cand), details={"operation_kind": kind, "checkpoint_compatibility_status": checkpoint_status})
        return _gate("checkpoint", "UNKNOWN",
                     ["Checkpoint identity is not independently established. Contract fields alone do not prove the checkpoint that will be used."],
                     _refs(ref, cand), ["checkpoint_identity_evidence"],
                     ["Supply checkpoint config, vocabulary or file evidence from your own copy of the model."],
                     {"operation_kind": kind, "checkpoint_compatibility_status": checkpoint_status})
    if differences:
        result = "FAIL" if operation in ("direct_embedding_comparison", "same_cells") else "UNKNOWN"
        finding = (
            "Checkpoint or preprocessing contract differs, so direct embedding comparison is invalid."
            if result == "FAIL" else
            "Checkpoint or preprocessing contract differs. Compatibility for the named operation cannot be assumed."
        )
        return _gate("checkpoint", result, [finding], _refs(ref, cand), missing,
                     ["Use the same verified checkpoint contract for direct comparison or state a bounded pipeline comparison."],
                     {"differences": differences, "operation_kind": kind})
    if missing:
        return _gate("checkpoint", "UNKNOWN", ["Checkpoint identity cannot be established from model names alone."], _refs(ref, cand), missing, details={"operation_kind": kind})
    return _gate("checkpoint", "PASS", ["Recorded checkpoint and preprocessing contract fields match."], _refs(ref, cand), details={"operation_kind": kind})


def _truncation_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    """Truncation FAIL requires measured material burden.

    An upper bound count taken before vocabulary mapping is exposure.
    It caps at UNKNOWN however large it is, because genes outside the
    vocabulary never enter the sequence. A recorded label flip count
    is not an upper bound. It is measured downstream harm and is
    judged whatever the basis field says. Measured burden FAILs above
    a recorded bound or above the materiality caps, whichever binds.
    Flips are a subset of truncated cells, so more flips than
    truncated cells contradicts the record. Per label breakdowns are
    required when truncated cells or flips are recorded, because a
    marginal fraction can hide one label being wiped out. A missing
    bound caps at UNKNOWN even at a measured value of zero.
    """
    missing = []
    findings = []
    exposure = []
    details: dict[str, Any] = {"operation_kind": kind}
    manifests = {"reference": ref, "candidate": cand}
    limits = {}
    for side in ("reference", "candidate"):
        trunc = manifests[side].get("truncation") if isinstance(manifests[side].get("truncation"), Mapping) else {}
        details[side] = dict(trunc)
        limits[side] = trunc.get("sequence_limit")
    if (kind != "checkpoint_to_cohort" and _is_int(limits["reference"])
            and _is_int(limits["candidate"]) and limits["reference"] != limits["candidate"]):
        missing.append("truncation.sequence_limit_compatibility")
        exposure.append("Recorded sequence limits differ across artifacts, so truncation burden is not comparable as recorded.")
    for side in _sides(kind):
        trunc = details[side]
        for field in ("sequence_limit", "rule", "truncated_cells", "total_cells", "label_flip_cells", "measurement_basis"):
            if _missing(trunc.get(field)):
                missing.append(f"{side}.truncation.{field}")
        truncated = trunc.get("truncated_cells")
        flips = trunc.get("label_flip_cells")
        total = trunc.get("total_cells")
        basis = trunc.get("measurement_basis")
        rule = str(trunc.get("rule") or "").strip().casefold()
        panel = _get(manifests[side], "genes.ids")
        panel_size = len(set(panel)) if isinstance(panel, list) else None
        vocabulary = _get(manifests[side], "labels.vocabulary")
        label_counts = _get(manifests[side], "labels.counts")
        if rule and rule not in TRUNCATION_RULES:
            missing.append(f"{side}.truncation.rule_recognised")
        if basis == "no_truncation_possible":
            # The basis is a claim about the limit and the panel.
            # Cross check it instead of taking the string on trust.
            if _is_int(truncated) and truncated > 0:
                findings.append(f"{side} records truncated cells under a no truncation possible basis, which contradicts itself.")
            if (_is_int(limits[side]) and panel_size is not None
                    and limits[side] < panel_size):
                findings.append(
                    f"{side} records no truncation possible with sequence limit "
                    f"{limits[side]} below its panel of {panel_size} genes, "
                    "which contradicts the basis.")
        if _is_int(truncated) and truncated > 0 and rule == "none":
            findings.append(f"{side} records truncated cells under a rule of none, which contradicts itself.")
        if (_is_int(truncated) and truncated > 0
                and basis == "measured_after_vocabulary_mapping"
                and _is_int(limits[side]) and panel_size is not None
                and limits[side] >= panel_size):
            # After vocabulary mapping a cell holds at most the
            # panel genes. A limit at or above the panel cannot
            # truncate any of them.
            findings.append(
                f"{side} records {truncated} truncated cells measured "
                f"after vocabulary mapping with sequence limit "
                f"{limits[side]} at or above its panel of {panel_size} "
                "genes, which contradicts itself.")
        if _is_int(truncated) and _is_int(flips) and flips > truncated:
            findings.append(
                f"{side} records {flips} label flip cells but only "
                f"{truncated} truncated cells. Flips are a subset of "
                "truncated cells, so the record contradicts itself.")
        if _is_int(total) and total == 0:
            # Zero over zero is not a measured zero rate.
            missing.append(f"{side}.truncation.total_cells_nonzero")
            exposure.append(f"{side} records a total of zero cells, so no truncation rate can be established.")
            continue
        if not _is_int(truncated) or not _is_int(total):
            continue
        truncated_fraction = truncated / total
        details[side]["truncated_fraction"] = truncated_fraction
        flip_fraction = flips / total if _is_int(flips) else None
        if flip_fraction is not None:
            details[side]["label_flip_fraction"] = flip_fraction
        # Severity per truncated cell is judged, not just prevalence.
        # The median alone leaves the tail unbounded, so a 95th
        # percentile excess is required beside it. Excess genes are
        # panel genes beyond the limit, so neither statistic can
        # exceed the panel minus the limit, and the percentile
        # cannot sit below the median.
        excess = trunc.get("excess_genes_median")
        excess_p95 = trunc.get("excess_genes_p95")
        max_excess = (
            panel_size - limits[side]
            if panel_size is not None and _is_int(limits[side])
            and panel_size > limits[side] else None)
        for field, value in (("excess_genes_median", excess),
                             ("excess_genes_p95", excess_p95)):
            if (_is_number(value) and value > 0 and max_excess is not None
                    and value > max_excess):
                findings.append(
                    f"{side} {field} {value} exceeds the largest "
                    f"possible excess of {max_excess} genes for a panel "
                    f"of {panel_size} genes and a sequence limit of "
                    f"{limits[side]}, which contradicts itself.")
            elif (_is_number(value) and panel_size is not None
                    and value > panel_size):
                findings.append(
                    f"{side} {field} {value} exceeds its recorded "
                    f"panel of {panel_size} genes, which contradicts "
                    "itself.")
        if (_is_number(excess) and _is_number(excess_p95)
                and excess_p95 < excess):
            findings.append(
                f"{side} excess genes 95th percentile {excess_p95} is "
                f"below its median {excess}, which contradicts itself.")
        if truncated > 0:
            if not _is_number(excess):
                missing.append(f"{side}.truncation.excess_genes_median")
            elif _is_int(limits[side]) and excess > (
                    MAX_EXCESS_GENES_MEDIAN_FRACTION_OF_LIMIT * limits[side]):
                missing.append(f"{side}.truncation.excess_genes_median_material")
                exposure.append(
                    f"{side} median excess is {excess} genes per truncated "
                    f"cell against a sequence limit of {limits[side]}. "
                    "Severity per truncated cell is material, so the "
                    "gate caps at UNKNOWN.")
            if not _is_number(excess_p95):
                missing.append(f"{side}.truncation.excess_genes_p95")
            elif _is_int(limits[side]) and excess_p95 > (
                    MAX_EXCESS_GENES_MEDIAN_FRACTION_OF_LIMIT * limits[side]):
                missing.append(f"{side}.truncation.excess_genes_p95_material")
                exposure.append(
                    f"{side} 95th percentile excess is {excess_p95} genes "
                    f"per truncated cell against a sequence limit of "
                    f"{limits[side]}. Severity in the tail is material, "
                    "so the gate caps at UNKNOWN.")
        elif _is_number(excess) and excess > 0:
            missing.append(f"{side}.truncation.excess_genes_median_consistency")
            exposure.append(
                f"{side} records a median excess of {excess} genes with "
                "zero truncated cells. The measurements do not reconcile.")
        # Recorded loss fractions are measurements with denominators.
        # Absent fractions, counts or bounds cap at UNKNOWN.
        for field, bound_field, cap, label, min_denominator in (
            ("count_mass_lost_fraction",
             "prespecified_max_count_mass_lost_fraction",
             MAX_COUNT_MASS_LOST_FRACTION_CAP,
             "count mass lost fraction", MIN_COUNT_MASS_DENOMINATOR),
            ("marker_genes_lost_fraction",
             "prespecified_max_marker_genes_lost_fraction",
             MAX_MARKER_GENES_LOST_FRACTION_CAP,
             "marker genes lost fraction", MIN_MARKER_DENOMINATOR),
        ):
            loss = trunc.get(field)
            if not _is_number(loss):
                missing.append(f"{side}.truncation.{field}")
                continue
            stem = field.removesuffix("_fraction")
            counts = _fraction_counts(
                side, label, loss,
                trunc.get(stem + "_numerator"),
                trunc.get(stem + "_denominator"),
                f"{side}.truncation.{stem}",
                findings, missing, min_denominator=min_denominator)
            # Denominators are bound to their universes. Count mass
            # lost is assessed against recorded total counts. Marker
            # genes lost is assessed against the recorded marker
            # universe, and lost markers cannot exceed the panel
            # they were lost from. Excess FAILs.
            numerator = trunc.get(stem + "_numerator")
            denominator = trunc.get(stem + "_denominator")
            if stem == "count_mass_lost":
                total_counts = trunc.get("total_counts")
                if _missing(total_counts):
                    missing.append(f"{side}.truncation.total_counts")
                elif _is_number(total_counts):
                    if total_counts < total:
                        findings.append(
                            f"{side} recorded total counts {total_counts} "
                            f"is below its {total} cells, which "
                            "contradicts itself.")
                    if (_is_number(denominator)
                            and denominator > total_counts):
                        findings.append(
                            f"{side} count mass lost denominator "
                            f"{denominator} exceeds recorded total "
                            f"counts {total_counts}. The counts cannot "
                            "describe the same artifact.")
            else:
                universe = _get(manifests[side], "genes.marker_universe_size")
                if _missing(universe):
                    missing.append(f"{side}.genes.marker_universe_size")
                elif (_is_int(universe) and _is_int(denominator)
                        and denominator > universe):
                    findings.append(
                        f"{side} marker genes lost denominator "
                        f"{denominator} exceeds its recorded marker "
                        f"universe of {universe}. The counts cannot "
                        "describe the same artifact.")
                if (_is_int(numerator) and panel_size is not None
                        and numerator > panel_size):
                    findings.append(
                        f"{side} marker genes lost numerator {numerator} "
                        f"exceeds its recorded panel of {panel_size} "
                        "genes. The counts cannot describe the same "
                        "artifact.")
            # Loss fractions carry the same Wilson uncertainty rule
            # as every other harm fraction. A point estimate at the
            # cap on a small denominator cannot certify the cap.
            _check_max_bound(
                side, label, loss, trunc.get(bound_field), cap,
                f"{side}.truncation.{bound_field}", findings, missing,
                counts=counts, uncertainty=True)
            if loss > 0 and truncated == 0:
                missing.append(f"{side}.truncation.{field}_consistency")
                exposure.append(
                    f"{side} records {label} {loss:.4f} with zero truncated "
                    "cells. The measurements do not reconcile.")
        # Flips are measured harm under every basis. The flip rate
        # needs a denominator large enough to certify the cap, and
        # the Wilson upper bound must stay inside it.
        if _is_int(flips) and total < MIN_RATE_DENOMINATOR:
            missing.append(
                f"{side}.truncation.label_flip_denominator_at_least_{MIN_RATE_DENOMINATOR}")
        _check_max_bound(
            side, "label flip fraction", flip_fraction,
            trunc.get("prespecified_max_label_flip_fraction"),
            MAX_TRUNCATION_LABEL_FLIP_FRACTION_CAP,
            f"{side}.truncation.prespecified_max_label_flip_fraction",
            findings, missing,
            counts=(float(flips), float(total)) if _is_int(flips) else None,
            uncertainty=True)
        if _is_int(flips) and flips > 0:
            breakdown = trunc.get("flip_counts_by_label")
            if _breakdown_check(
                    side, "truncation label flip", breakdown, flips,
                    vocabulary, f"{side}.truncation.flip_counts_by_label",
                    findings, missing):
                _subgroup_harm(
                    side, "truncation label flips", breakdown,
                    label_counts, f"{side}.truncation.flip_counts_by_label",
                    findings, missing)
                # Flips are a subset of truncated cells inside each
                # label too, not only in total.
                truncated_breakdown = trunc.get("truncated_counts_by_label")
                if isinstance(truncated_breakdown, Mapping):
                    for label_name, label_flips in breakdown.items():
                        label_truncated = truncated_breakdown.get(label_name, 0)
                        if (_is_int(label_flips)
                                and _is_int(label_truncated)
                                and label_flips > label_truncated):
                            findings.append(
                                f"{side} records {label_flips} truncation "
                                f"label flips for label {label_name} but "
                                f"only {label_truncated} truncated cells "
                                "of that label. Flips are a subset of "
                                "truncated cells, so the record "
                                "contradicts itself.")
            _harm_breakdowns_by_donor_and_batch(
                side, "truncation label flips", trunc, manifests[side],
                flips, "truncation.flip_counts", findings, missing)
        if truncated > 0:
            breakdown = trunc.get("truncated_counts_by_label")
            if _breakdown_check(
                    side, "truncated cells", breakdown, truncated,
                    vocabulary,
                    f"{side}.truncation.truncated_counts_by_label",
                    findings, missing):
                _subgroup_harm(
                    side, "truncation", breakdown, label_counts,
                    f"{side}.truncation.truncated_counts_by_label",
                    findings, missing)
            _harm_breakdowns_by_donor_and_batch(
                side, "truncation", trunc, manifests[side],
                truncated, "truncation.truncated_counts",
                findings, missing)
        if truncated == 0 and flips == 0:
            bound = trunc.get("prespecified_max_truncated_fraction")
            if _missing(bound):
                missing.append(f"{side}.truncation.prespecified_max_truncated_fraction")
            elif _is_number(bound) and bound > MAX_TRUNCATED_FRACTION_CAP:
                missing.append(f"{side}.truncation.prespecified_max_truncated_fraction_material")
            elif _is_number(bound) and _wilson_interval(0, total)[1] > bound:
                missing.append(
                    f"{side}.truncation.prespecified_max_truncated_fraction_sample_uncertainty")
            if basis not in ("measured_after_vocabulary_mapping", "no_truncation_possible"):
                missing.append(f"{side}.truncation.measurement_basis_measured")
                exposure.append(f"{side} records no truncation, but the count was not measured after vocabulary mapping.")
            continue
        if basis != "measured_after_vocabulary_mapping":
            # Exposure, not measured loss. This is the PBMC3k case.
            # A recorded lower bound is different: cells still above
            # the limit after removing every unmatched panel gene
            # must be truncated, so a lower bound above the
            # materiality cap is measured burden and FAILs.
            lower = trunc.get("truncated_cells_lower_bound")
            if _is_int(lower):
                details[side]["truncated_cells_lower_bound"] = lower
                if lower > truncated:
                    findings.append(
                        f"{side} records a truncation lower bound of "
                        f"{lower} cells above its upper bound of "
                        f"{truncated} cells, which contradicts itself.")
                elif lower / total > MAX_TRUNCATED_FRACTION_CAP:
                    findings.append(
                        f"{side} truncation lower bound is {lower} of "
                        f"{total} cells ({lower / total:.1%}) still "
                        "above the sequence limit after removing every "
                        "unmatched panel gene. That minimum burden "
                        "exceeds the materiality cap.")
            missing.append(f"{side}.truncation.measured_after_vocabulary_mapping")
            exposure.append(
                f"{side} truncation exposure is {truncated} of {total} cells above the sequence limit "
                "before vocabulary mapping. That is an upper bound on exposure, not measured truncation, "
                "so it caps at UNKNOWN. Recorded label flips, if any, are judged as measured harm.")
            continue
        if rule in TRUNCATION_RANDOM_RULES and not _is_int(flips):
            missing.append(f"{side}.truncation.label_flip_cells")
            exposure.append(f"{side} truncation rule samples genes at random, so label flip evidence is required before burden can be judged.")
        _check_max_bound(
            side, "truncated fraction", truncated_fraction,
            trunc.get("prespecified_max_truncated_fraction"),
            MAX_TRUNCATED_FRACTION_CAP,
            f"{side}.truncation.prespecified_max_truncated_fraction",
            findings, missing,
            counts=(float(truncated), float(total)), uncertainty=True)
    if findings:
        return _gate("truncation", "FAIL", findings + exposure, _refs(ref, cand), missing,
                     ["Report truncation burden and stability, use a validated longer context route, or restrict conclusions."],
                     details)
    if missing or exposure:
        return _gate("truncation", "UNKNOWN",
                     exposure or ["Truncation burden cannot be established."],
                     _refs(ref, cand), missing, details=details)
    return _gate("truncation", "PASS",
                 ["Measured truncation burden and recorded loss are within the recorded bounds and materiality caps under the stated limit and rule."],
                 _refs(ref, cand), details=details)


def _label_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    missing = []
    findings = []
    bounded = []
    details: dict[str, Any] = {"operation_kind": kind}
    manifests = {"reference": ref, "candidate": cand}
    for side in _sides(kind):
        labels = manifests[side].get("labels") if isinstance(manifests[side].get("labels"), Mapping) else {}
        details[side] = {
            "vocabulary_size": len(labels.get("vocabulary", [])) if isinstance(labels.get("vocabulary"), list) else None,
            "excluded_labels": labels.get("excluded", []),
            "unlisted_labels": labels.get("unlisted", []),
            "counts": labels.get("counts"),
        }
        for field in ("vocabulary", "definitions", "mapping_version", "ontology_ids",
                      "annotation_provenance", "counts"):
            if _missing(labels.get(field)):
                missing.append(f"{side}.labels.{field}")
        for field in ("excluded", "unlisted"):
            if labels.get(field) is None:
                missing.append(f"{side}.labels.{field}")
        if labels.get("excluded"):
            if _missing(labels.get("excluded_scope")):
                missing.append(f"{side}.labels.excluded_scope")
            # An excluded state does not travel into a PASS. The
            # disposition cannot carry the bound, so excluded labels
            # cap the gate at UNKNOWN however the scope is worded.
            missing.append(f"{side}.labels.excluded_claim_compatibility")
            bounded.append(f"{side} excludes recorded source labels. Reuse is bounded to the remaining labels and cannot PASS as a whole cohort claim.")
        if labels.get("unlisted"):
            findings.append(f"{side} contains unlisted source labels.")
        vocab = labels.get("vocabulary")
        definitions = labels.get("definitions")
        ontology = labels.get("ontology_ids")
        counts = labels.get("counts")
        if isinstance(vocab, list) and len(vocab) != len(set(vocab)):
            findings.append(f"{side} label vocabulary contains duplicates.")
        if isinstance(vocab, list) and isinstance(definitions, Mapping) and set(definitions) != set(vocab):
            findings.append(f"{side} label definition keys do not match its vocabulary.")
        if isinstance(vocab, list) and isinstance(ontology, Mapping) and set(ontology) != set(vocab):
            findings.append(f"{side} label ontology keys do not match its vocabulary.")
        if isinstance(ontology, Mapping) and ontology:
            values = [str(value).strip() for value in ontology.values()]
            if len(values) != len(set(values)):
                findings.append(f"{side} assigns the same ontology identifier to distinct labels, so the identifiers do not identify the labels.")
            if any(not re.fullmatch(r"[A-Z][A-Z0-9_]*:\d+", value) for value in values):
                missing.append(f"{side}.labels.ontology_ids_format")
        if isinstance(definitions, Mapping) and len(definitions) > 1:
            texts = [" ".join(str(value).strip().casefold().split())
                     for value in definitions.values()]
            if len(texts) != len(set(texts)):
                findings.append(f"{side} gives distinct labels the same definition, so the definitions do not distinguish the labels.")
        provenance = labels.get("annotation_provenance")
        if not _missing(provenance) and (
                _norm_token(provenance) not in ANNOTATION_PROVENANCES):
            # Exact vocabulary only. A negated or free text string
            # that contains a recognised word is not recognised.
            missing.append(f"{side}.labels.annotation_provenance_recognised")
        # A saved classifier head has fixed classes. Candidate labels
        # are checked against the contract head under
        # checkpoint_to_cohort, and against a side's own recorded head
        # vocabulary where one is recorded.
        head_vocab = None
        if side == "candidate" and kind == "checkpoint_to_cohort":
            head_vocab = _get(ref, "model.label_vocabulary")
            if _missing(head_vocab):
                missing.append("reference.model.label_vocabulary")
        elif not _missing(_get(manifests[side], "model.label_vocabulary")):
            head_vocab = _get(manifests[side], "model.label_vocabulary")
        if isinstance(head_vocab, list) and isinstance(vocab, list):
            details[side]["head_label_vocabulary"] = list(head_vocab)
            label_mapping = labels.get("label_mapping")
            effective = (
                set(map(str, label_mapping.values()))
                if isinstance(label_mapping, Mapping) and label_mapping
                and set(label_mapping) == set(map(str, vocab))
                else set(map(str, vocab)))
            if set(map(str, head_vocab)) != effective:
                findings.append(
                    f"{side} label vocabulary does not match the recorded "
                    "classifier head label vocabulary.")
            elif (isinstance(label_mapping, Mapping) and label_mapping
                    and len(set(map(str, label_mapping.values())))
                    < len(label_mapping)):
                # Folding distinct recorded labels into one head
                # class is a bounded granularity claim. The bound
                # does not travel into a PASS disposition.
                missing.append(
                    f"{side}.labels.label_mapping_collapse_compatibility")
                bounded.append(
                    f"{side} label mapping folds distinct labels into "
                    "one classifier head class. Reuse is bounded to "
                    "the collapsed granularity and cannot PASS as a "
                    "whole label claim.")
        if isinstance(vocab, list) and isinstance(counts, Mapping):
            if set(counts) != set(vocab):
                findings.append(f"{side} label count keys do not match its vocabulary.")
            cell_ids = _get(manifests[side], "cells.ids")
            if isinstance(cell_ids, list) and sum(counts.values()) != len(cell_ids):
                findings.append(f"{side} label counts do not reconcile with recorded cell count.")
            if any(count == 0 for count in counts.values()):
                missing.append(f"{side}.labels.counts_nonzero_support")
    if kind != "checkpoint_to_cohort":
        ref_vocab, cand_vocab = _get(ref, "labels.vocabulary"), _get(cand, "labels.vocabulary")
        ref_defs, cand_defs = _get(ref, "labels.definitions"), _get(cand, "labels.definitions")
        ref_ontology, cand_ontology = _get(ref, "labels.ontology_ids"), _get(cand, "labels.ontology_ids")
        # A recorded granularity mapping is a route for parent and
        # child annotation, for example candidate CD4 T cell mapped to
        # reference T cell. It must cover the candidate vocabulary
        # and land inside the reference vocabulary. Without it,
        # string equality is the only route and difference FAILs.
        mapping = _get(cand, "labels.label_mapping")
        granularity_mapped = (
            kind == "cohort_to_cohort"
            and isinstance(mapping, Mapping) and bool(mapping)
            and isinstance(ref_vocab, list) and isinstance(cand_vocab, list)
            and set(mapping) == set(map(str, cand_vocab))
            and set(map(str, mapping.values())) <= set(map(str, ref_vocab)))
        if granularity_mapped:
            details["label_mapping"] = dict(mapping)
            bounded.append("Candidate labels reach the reference vocabulary through a recorded granularity mapping. Claims are bounded to the mapped granularity.")
            # The mapping is judged, not merely present. A mapping
            # edge whose ontology identifier or definition differs
            # from its target may be a legitimate parent and child
            # pair, a semantic swap, or a malignant population
            # folded into a healthy label. Without an ontology
            # graph the record cannot tell those apart, so the gate
            # caps at UNKNOWN the way excluded labels already do.
            # Only an edge that preserves ontology identifier and
            # definition is a rename the record can verify.
            incompatible_edges = []
            for source, target in mapping.items():
                source, target = str(source), str(target)
                source_ontology = (
                    cand_ontology.get(source)
                    if isinstance(cand_ontology, Mapping) else None)
                target_ontology = (
                    ref_ontology.get(target)
                    if isinstance(ref_ontology, Mapping) else None)
                source_definition = (
                    cand_defs.get(source)
                    if isinstance(cand_defs, Mapping) else None)
                target_definition = (
                    ref_defs.get(target)
                    if isinstance(ref_defs, Mapping) else None)
                if (source_ontology is None or target_ontology is None
                        or str(source_ontology).strip()
                        != str(target_ontology).strip()
                        or source_definition is None
                        or target_definition is None
                        or " ".join(str(source_definition).casefold().split())
                        != " ".join(str(target_definition).casefold().split())):
                    incompatible_edges.append(f"{source} to {target}")
            targets = list(map(str, mapping.values()))
            collapsed = sorted(
                target for target in set(targets)
                if targets.count(target) > 1)
            if incompatible_edges or collapsed:
                missing.append(
                    "candidate.labels.label_mapping_semantics_compatibility")
                bounded.append(
                    "Recorded label mapping edges do not preserve "
                    "ontology identifier and definition"
                    + (f" for {', '.join(incompatible_edges)}"
                       if incompatible_edges else "")
                    + (f", and collapse distinct labels into "
                       f"{', '.join(collapsed)}" if collapsed else "")
                    + ". The bounded granularity cannot PASS as a "
                    "whole label claim.")
        elif isinstance(mapping, Mapping) and mapping and kind == "cohort_to_cohort":
            findings.append("Recorded label mapping does not cover the candidate vocabulary into the reference vocabulary.")
        if isinstance(ref_vocab, list) and isinstance(cand_vocab, list) and set(map(str, ref_vocab)) != set(map(str, cand_vocab)) and not granularity_mapped:
            findings.append("Label vocabularies differ.")
        elif kind == "same_cells" and isinstance(ref_vocab, list) and isinstance(cand_vocab, list) and ref_vocab != cand_vocab:
            findings.append("Label vocabulary order differs, so probability columns do not align for a same cells comparison.")
        if not granularity_mapped:
            if isinstance(ref_defs, Mapping) and isinstance(cand_defs, Mapping) and dict(ref_defs) != dict(cand_defs):
                findings.append("Label definitions differ. Identical names are not assumed to have identical meanings.")
            if isinstance(ref_ontology, Mapping) and isinstance(cand_ontology, Mapping) and dict(ref_ontology) != dict(cand_ontology):
                findings.append("Label ontology identifiers differ.")
        if _get(ref, "labels.mapping_version") != _get(cand, "labels.mapping_version") and not _missing(_get(ref, "labels.mapping_version")) and not _missing(_get(cand, "labels.mapping_version")):
            findings.append("Label mapping versions differ.")
        # Prevalence shift is recorded, not hidden. A large shift is
        # UNKNOWN for calibration claims, not proof of incompatibility.
        ref_counts, cand_counts = _get(ref, "labels.counts"), _get(cand, "labels.counts")
        if granularity_mapped and isinstance(cand_counts, Mapping):
            aggregated: dict[str, int] = {}
            for label, count in cand_counts.items():
                target = str(mapping.get(label, label))
                aggregated[target] = aggregated.get(target, 0) + count
            cand_counts = aggregated
        if isinstance(ref_counts, Mapping) and isinstance(cand_counts, Mapping) and set(ref_counts) == set(cand_counts):
            ref_total, cand_total = sum(ref_counts.values()), sum(cand_counts.values())
            if ref_total and cand_total:
                shift = max(abs(ref_counts[k] / ref_total - cand_counts[k] / cand_total) for k in ref_counts)
                details["max_prevalence_shift"] = shift
                # The largest single shift hides movement spread
                # across labels. Total variation distance sums it.
                total_variation = 0.5 * sum(
                    abs(ref_counts[k] / ref_total - cand_counts[k] / cand_total)
                    for k in ref_counts)
                details["prevalence_total_variation_distance"] = total_variation
                if total_variation > MAX_PREVALENCE_TOTAL_VARIATION_FAIL:
                    findings.append(
                        f"Label prevalence total variation distance is "
                        f"{total_variation:.4f}. Half the cohort mass has "
                        "moved between labels, so the label distributions "
                        "do not support the same claim.")
                elif shift > MAX_PREVALENCE_SHIFT_FOR_PASS or (
                        total_variation
                        > MAX_PREVALENCE_TOTAL_VARIATION_FOR_PASS):
                    # Calibration and threshold claims do not survive a
                    # large prevalence shift unexamined. The threshold
                    # is a judgement call, not a validated constant.
                    missing.append("labels.prevalence_shift_compatibility")
                # Relative movement is judged beside absolute
                # movement. A twenty fold collapse of a label can
                # sit inside the total variation bound.
                relative = []
                for key in ref_counts:
                    ref_prevalence = ref_counts[key] / ref_total
                    cand_prevalence = cand_counts[key] / cand_total
                    if ref_prevalence >= MIN_PREVALENCE_FOR_RELATIVE_SHIFT:
                        ratio = (
                            cand_prevalence / ref_prevalence
                            if ref_prevalence else 0.0)
                        if (ratio <= 1 / MAX_PREVALENCE_RELATIVE_RATIO_FOR_PASS
                                or ratio
                                >= MAX_PREVALENCE_RELATIVE_RATIO_FOR_PASS):
                            relative.append(key)
                if relative:
                    details["prevalence_relative_shift_labels"] = sorted(relative)
                    missing.append(
                        "labels.prevalence_relative_shift_compatibility")
                    bounded.append(
                        "Label prevalence at least halves or doubles "
                        f"for {', '.join(sorted(relative))}. Calibration "
                        "claims do not survive that relative movement "
                        "unexamined.")
    # Joint subgroup budget. Harm inside one label is summed across
    # truncation, stability flips and accepted error. Each axis can
    # sit at its own subgroup boundary while the label carries
    # harm on every axis at once. The axes may overlap on the same
    # cells, so the sum is an upper bound and caps at UNKNOWN.
    for side in _sides(kind):
        manifest = manifests[side]
        support = _get(manifest, "labels.counts")
        if not isinstance(support, Mapping):
            continue
        harm: dict[str, float] = {}
        for breakdown in (
                _get(manifest, "truncation.truncated_counts_by_label"),
                _get(manifest, "truncation.flip_counts_by_label"),
                _get(manifest, "stability.flip_counts_by_label"),
                _get(manifest,
                     "labels.rejection.accepted_error_counts_by_label")):
            if not isinstance(breakdown, Mapping):
                continue
            for label_name, harmed in breakdown.items():
                cells = support.get(label_name)
                if _is_int(harmed) and _is_int(cells) and cells > 0:
                    harm[str(label_name)] = (
                        harm.get(str(label_name), 0.0) + harmed / cells)
        joint = sorted(
            label_name for label_name, total_harm in harm.items()
            if total_harm >= JOINT_SUBGROUP_HARM_UNKNOWN_SUM)
        if joint:
            details[side]["joint_subgroup_harm"] = {
                label_name: harm[label_name] for label_name in joint}
            missing.append(
                f"{side}.labels.joint_subgroup_harm_compatibility")
            bounded.append(
                f"{side} harm summed across truncation, stability "
                f"and accepted error reaches at least half the cells "
                f"of label {', '.join(joint)} on an upper bound that "
                "counts overlapping harm more than once. The label "
                "cannot PASS unexamined.")
    if findings:
        return _gate("label_compatibility", "FAIL", findings + bounded, _refs(ref, cand), missing, details=details,
                     actions=["Use a versioned complete label map and state excluded or unsupported states."])
    if missing:
        return _gate("label_compatibility", "UNKNOWN",
                     ["Label semantics cannot be established from names alone. Ontology identifiers, annotation provenance and per label counts are required."] + bounded,
                     _refs(ref, cand), missing, details=details)
    return _gate("label_compatibility", "PASS",
                 ["Recorded label vocabulary, definitions, ontology identifiers, provenance, counts and mapping version support the named operation."] + bounded,
                 _refs(ref, cand), details=details)


def _rejection_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    """Rejection PASS needs measured coverage and error with counts.

    The method vocabulary is exact after trim and casefold. A string
    that contains a recognised word is not a recognised method.
    Probability like thresholds must lie between 0 and 1. Coverage
    and accepted error need numerators and denominators large enough
    to certify their bounds, and accepted error above zero needs a
    per label breakdown so one label cannot carry all the error.
    """
    missing = []
    findings = []
    details: dict[str, Any] = {"operation_kind": kind}
    manifests = {"reference": ref, "candidate": cand}
    for side in _sides(kind):
        labels = manifests[side].get("labels") if isinstance(manifests[side].get("labels"), Mapping) else {}
        rejection = labels.get("rejection") if isinstance(labels.get("rejection"), Mapping) else None
        if rejection is None or _missing(rejection.get("supported")):
            missing.append(f"{side}.labels.rejection.supported")
            continue
        details[side] = dict(rejection)
        if rejection.get("supported") is False:
            findings.append(f"{side} forces classification without a recorded rejection or abstention path.")
            continue
        method = rejection.get("method")
        method_token = method.strip().casefold() if isinstance(method, str) else ""
        if _missing(method):
            missing.append(f"{side}.labels.rejection.method")
        elif method_token not in REJECTION_METHODS:
            missing.append(f"{side}.labels.rejection.method_recognised")
        threshold = rejection.get("threshold")
        if _missing(threshold):
            missing.append(f"{side}.labels.rejection.threshold")
        elif method_token in REJECTION_PROBABILITY_METHODS and _is_number(threshold) and not 0 <= threshold <= 1:
            findings.append(
                f"{side} rejection threshold {threshold} is outside the "
                "probability range for its recorded method.")
        for field in ("coverage_fraction", "accepted_error_rate",
                      "prespecified_max_error_rate", "prespecified_min_coverage_fraction"):
            if _missing(rejection.get(field)):
                missing.append(f"{side}.labels.rejection.{field}")
        error = rejection.get("accepted_error_rate")
        error_counts = _fraction_counts(
            side, "accepted error rate",
            error if _is_number(error) else None,
            rejection.get("accepted_error_numerator"),
            rejection.get("accepted_error_denominator"),
            f"{side}.labels.rejection.accepted_error",
            findings, missing, min_denominator=MIN_RATE_DENOMINATOR)
        _check_max_bound(
            side, "accepted error rate",
            error if _is_number(error) else None,
            rejection.get("prespecified_max_error_rate"),
            MAX_REJECTION_ERROR_RATE_CAP,
            f"{side}.labels.rejection.prespecified_max_error_rate",
            findings, missing, counts=error_counts, uncertainty=True)
        coverage = rejection.get("coverage_fraction")
        coverage_counts = _fraction_counts(
            side, "rejection coverage",
            coverage if _is_number(coverage) else None,
            rejection.get("coverage_numerator"),
            rejection.get("coverage_denominator"),
            f"{side}.labels.rejection.coverage",
            findings, missing, min_denominator=MIN_RATE_DENOMINATOR)
        _check_min_bound(
            side, "rejection coverage",
            coverage if _is_number(coverage) else None,
            rejection.get("prespecified_min_coverage_fraction"),
            MIN_REJECTION_COVERAGE_FLOOR,
            f"{side}.labels.rejection.prespecified_min_coverage_fraction",
            findings, missing, counts=coverage_counts, uncertainty=True)
        # Accepted cells are the coverage numerator and the accepted
        # error denominator. The two records must agree.
        if coverage_counts is not None and error_counts is not None:
            if coverage_counts[0] != error_counts[1]:
                findings.append(
                    f"{side} rejection coverage numerator "
                    f"{rejection.get('coverage_numerator')} contradicts "
                    f"accepted error denominator "
                    f"{rejection.get('accepted_error_denominator')}. "
                    "Both count the accepted cells.")
        # Denominators are bound to the recorded cohort. Coverage
        # is assessed on recorded cells, accepted cells are a
        # subset of them, and accepted cells of one label cannot
        # exceed that label count. Excess FAILs, because the
        # counts cannot describe the same artifact and an inflated
        # denominator certifies precision the cohort cannot support.
        cell_ids = _get(manifests[side], "cells.ids")
        cell_count = len(cell_ids) if isinstance(cell_ids, list) else None
        label_counts = labels.get("counts")
        for field, label in (
                ("coverage_denominator", "rejection coverage denominator"),
                ("coverage_numerator", "rejection coverage numerator"),
                ("accepted_error_denominator",
                 "accepted error denominator"),
                ("accepted_error_numerator", "accepted error numerator")):
            value = rejection.get(field)
            if (_is_int(value) and cell_count is not None
                    and value > cell_count):
                findings.append(
                    f"{side} {label} {value} exceeds its recorded "
                    f"cohort of {cell_count} cells. The counts cannot "
                    "describe the same artifact.")
        vocabulary = labels.get("vocabulary")
        accepted_breakdown = rejection.get("accepted_counts_by_label")
        accepted_total = rejection.get("accepted_error_denominator")
        accepted_ok = False
        if _is_int(accepted_total):
            # Per label accepted counts are required whether or not
            # accepted error is above zero, because per label
            # coverage cannot be judged from the marginal rate. A
            # known label that is never accepted hides inside it.
            accepted_ok = _breakdown_check(
                side, "accepted cells", accepted_breakdown,
                accepted_total, vocabulary,
                f"{side}.labels.rejection.accepted_counts_by_label",
                findings, missing)
        if accepted_ok and isinstance(label_counts, Mapping):
            bound = rejection.get("prespecified_min_coverage_fraction")
            for label_name, accepted in accepted_breakdown.items():
                support = label_counts.get(label_name)
                if not _is_int(accepted) or not _is_int(support):
                    continue
                if accepted > support:
                    findings.append(
                        f"{side} accepted count for label {label_name} "
                        f"is {accepted}, above its recorded label "
                        f"count of {support}. The counts cannot "
                        "describe the same artifact.")
                    continue
                if support <= 0:
                    continue
                share = accepted / support
                if support >= 20 and share < MIN_REJECTION_COVERAGE_FLOOR:
                    findings.append(
                        f"{side} rejection coverage for label "
                        f"{label_name} is {accepted} of {support} "
                        f"cells, below the materiality floor "
                        f"{MIN_REJECTION_COVERAGE_FLOOR}. The marginal "
                        "coverage rate does not cover this label.")
                elif support >= 20 and _is_number(bound) and share < bound:
                    missing.append(
                        f"{side}.labels.rejection."
                        "per_label_coverage_compatibility")
                elif support < 20 and (
                        accepted == 0 or share < SUBGROUP_HARM_FAIL_SHARE):
                    # A rare label that is never or rarely accepted
                    # caps at UNKNOWN. The record shows it and
                    # cannot show it is noise.
                    missing.append(
                        f"{side}.labels.rejection."
                        "rare_label_coverage_compatibility")
            # Labels absent from the accepted breakdown were
            # accepted zero times. The breakdown check sums the
            # total, so absence is a recorded zero, not missing
            # paperwork, when the label has support.
            for label_name, support in label_counts.items():
                if label_name in accepted_breakdown:
                    continue
                if _is_int(support) and support >= 20:
                    findings.append(
                        f"{side} rejection coverage for label "
                        f"{label_name} is 0 of {support} cells. A "
                        "known label that is never accepted does not "
                        "pass on marginal coverage.")
                elif _is_int(support) and support > 0:
                    missing.append(
                        f"{side}.labels.rejection."
                        "rare_label_coverage_compatibility")
        if _is_number(error) and error > 0:
            error_breakdown = rejection.get("accepted_error_counts_by_label")
            error_total = rejection.get("accepted_error_numerator")
            if not _is_int(error_total):
                missing.append(
                    f"{side}.labels.rejection.accepted_error_counts_by_label")
            elif _breakdown_check(
                    side, "accepted error", error_breakdown, error_total,
                    vocabulary,
                    f"{side}.labels.rejection.accepted_error_counts_by_label",
                    findings, missing):
                if accepted_ok:
                    # Conditional error inside one label, judged on
                    # the accepted cells of that label. A rare label
                    # whose accepted cells are all errors caps at
                    # UNKNOWN through the subgroup rule.
                    _subgroup_harm(
                        side, "accepted error", error_breakdown,
                        accepted_breakdown,
                        f"{side}.labels.rejection.accepted_error_counts_by_label",
                        findings, missing)
                    if isinstance(label_counts, Mapping):
                        for label_name, errors in error_breakdown.items():
                            support = label_counts.get(label_name)
                            if (_is_int(errors) and _is_int(support)
                                    and errors > support):
                                findings.append(
                                    f"{side} accepted error count for "
                                    f"label {label_name} exceeds its "
                                    f"recorded label count of {support}.")
                # Donor and batch breakdowns of accepted error, with
                # accepted counts as their support, so error
                # concentrated in one donor or batch is visible.
                for suffix, support in (
                        ("donor", _donor_support(manifests[side])),
                        ("batch", _batch_support(manifests[side]))):
                    error_by = rejection.get(
                        f"accepted_error_counts_by_{suffix}")
                    accepted_by = rejection.get(
                        f"accepted_counts_by_{suffix}")
                    path = (
                        f"{side}.labels.rejection."
                        f"accepted_error_counts_by_{suffix}")
                    if not _breakdown_check(
                            side, f"accepted error by {suffix}", error_by,
                            error_total,
                            sorted(support) if support else None,
                            path, findings, missing):
                        continue
                    if _is_int(accepted_total) and _breakdown_check(
                            side, f"accepted cells by {suffix}",
                            accepted_by, accepted_total,
                            sorted(support) if support else None,
                            f"{side}.labels.rejection."
                            f"accepted_counts_by_{suffix}",
                            findings, missing):
                        if support:
                            for name, accepted in accepted_by.items():
                                if (_is_int(accepted)
                                        and name in support
                                        and accepted > support[name]):
                                    findings.append(
                                        f"{side} accepted count for "
                                        f"{suffix} {name} exceeds its "
                                        f"recorded support of "
                                        f"{support[name]} cells.")
                        _subgroup_harm(
                            side, f"accepted error by {suffix}",
                            error_by, accepted_by, path,
                            findings, missing)
    if findings:
        return _gate("label_rejection", "FAIL", findings, _refs(ref, cand), missing,
                     ["Add a validated rejection path or state that novel and unsupported states are forced into known classes."],
                     details)
    if missing:
        return _gate("label_rejection", "UNKNOWN",
                     ["Rejection behaviour cannot be established from a method name. Measured coverage and accepted error with denominators against recorded bounds with materiality floors are required."],
                     _refs(ref, cand), missing, details=details)
    return _gate("label_rejection", "PASS",
                 ["Measured rejection coverage and accepted error are within recorded bounds and materiality floors on denominators large enough to certify them."],
                 _refs(ref, cand), details=details)


def _fit_scope_check(side: str, manifest: Mapping[str, Any],
                     missing: list[str], findings: list[str]) -> None:
    scope = _get(manifest, "cells.fit_scope")
    if not isinstance(scope, Mapping):
        missing.append(f"{side}.cells.fit_scope")
        return
    reasons = _get(manifest, "cells.fit_scope_reasons")
    reasons = reasons if isinstance(reasons, Mapping) else {}
    for component in FIT_SCOPE_COMPONENTS:
        value = scope.get(component)
        if value is None or value == "unknown":
            missing.append(f"{side}.cells.fit_scope.{component}")
        elif value in FIT_SCOPES_LEAKY:
            findings.append(
                f"{side} {component} was fit on {value}, so donor separation of partitions does not establish held out evaluation.")
        elif value == "not_applicable" and component not in FIT_SCOPE_NOT_APPLICABLE_WITHOUT_REASON:
            # A pipeline with a head, labels and thresholds cannot
            # have every component not applicable. Integration,
            # clustering and calibration can genuinely be absent.
            # Anything else needs a recorded reason.
            if _missing(reasons.get(component)):
                missing.append(f"{side}.cells.fit_scope_reasons.{component}")


def _donor_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    missing = []
    findings = []
    details: dict[str, Any] = {"operation_kind": kind}
    parsed: dict[str, dict[str, dict[str, set[str]]]] = {}
    manifests = {"reference": ref, "candidate": cand}
    for side in _sides(kind):
        _fit_scope_check(side, manifests[side], missing, findings)
        basis = _get(manifests[side], "cells.donor_identity_basis")
        if _missing(basis):
            missing.append(f"{side}.cells.donor_identity_basis")
        elif _norm_token(basis) not in DONOR_IDENTITY_BASES:
            missing.append(f"{side}.cells.donor_identity_basis_recognised")
        if _missing(_get(manifests[side], "cells.donor_identity_namespace")):
            missing.append(f"{side}.cells.donor_identity_namespace")
        donor_ids = _get(manifests[side], "cells.donor_ids")
        if isinstance(donor_ids, list) and donor_ids:
            support = Counter(map(str, donor_ids))
            unique_donors = len(support)
            details[f"{side}_donors"] = unique_donors
            if unique_donors < MIN_DONORS_TOTAL:
                missing.append(f"{side}.cells.donor_support_at_least_{MIN_DONORS_TOTAL}")
            # Donor support counts cells, not names. Nominal donors
            # with a cell each and one donor carrying nearly every
            # cell do not show donor level variation.
            effective = _effective_count(dict(support))
            details[f"{side}_effective_donors"] = effective
            details[f"{side}_min_cells_per_donor"] = min(support.values())
            details[f"{side}_max_donor_share"] = (
                max(support.values()) / len(donor_ids))
            if min(support.values()) < MIN_CELLS_PER_DONOR:
                missing.append(
                    f"{side}.cells.donor_cell_support_at_least_"
                    f"{MIN_CELLS_PER_DONOR}")
            if effective < MIN_EFFECTIVE_DONOR_SHARE * unique_donors:
                missing.append(
                    f"{side}.cells.effective_donor_support_compatibility")
    if kind != "checkpoint_to_cohort":
        namespaces = [_get(ref, "cells.donor_identity_namespace"),
                      _get(cand, "cells.donor_identity_namespace")]
        if all(isinstance(x, str) and x.strip() for x in namespaces) and namespaces[0].strip() != namespaces[1].strip():
            # String disjointness across different identity namespaces
            # is disjoint by construction. It establishes nothing.
            missing.append("cells.donor_identity_namespace_compatibility")
    for side in _sides(kind):
        manifest = manifests[side]
        cells = manifest.get("cells") if isinstance(manifest.get("cells"), Mapping) else {}
        ids = cells.get("ids") if isinstance(cells.get("ids"), list) else None
        donors = cells.get("donor_ids") if isinstance(cells.get("donor_ids"), list) else None
        partitions = cells.get("partitions") if isinstance(cells.get("partitions"), Mapping) else None
        if ids is None:
            missing.append(f"{side}.cells.ids")
        if donors is None:
            missing.append(f"{side}.cells.donor_ids")
        if not partitions or not {"train", "test"}.issubset(partitions):
            # Embedding a new cohort with a frozen checkpoint trains
            # nothing, so partitions are not demanded there. Fit scope
            # and pretraining overlap carry that claim instead.
            if kind != "checkpoint_to_cohort":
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
            if (str(name) in ("train", "test")
                    and isinstance(part.get("cell_ids"), list)
                    and isinstance(part.get("donor_ids"), list)
                    and (not part_cells or not part_donors)):
                missing.append(f"{side}.cells.partitions.{name}.non_empty_cell_and_donor_ids")
            parsed[side][str(name)] = {"cells": part_cells, "donors": part_donors}
            if str(name) in ("train", "test") and 0 < len(part_donors) < MIN_DONORS_PER_PARTITION:
                missing.append(
                    f"{side}.cells.partitions.{name}.donor_support_at_least_{MIN_DONORS_PER_PARTITION}")
            if str(name) in ("train", "test") and 0 < len(part_cells) < MIN_CELLS_PER_PARTITION:
                # Donor count alone does not show a partition can
                # support a held out claim. Three donors with one
                # cell each is three cells of evidence.
                missing.append(
                    f"{side}.cells.partitions.{name}.cell_support_at_least_{MIN_CELLS_PER_PARTITION}")
            if str(name) in ("train", "test") and part_cells:
                part_support = Counter(
                    cell_to_donor[cell] for cell in part_cells
                    if cell in cell_to_donor)
                if part_support and _effective_count(
                        dict(part_support)) < (
                        MIN_EFFECTIVE_DONORS_PER_PARTITION):
                    # A partition of 498, 1 and 1 cells across three
                    # donors is one donor of evidence with two
                    # nominal donors beside it.
                    missing.append(
                        f"{side}.cells.partitions.{name}."
                        "effective_donor_support_compatibility")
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
        # Partition by label counts make partition and label
        # confounding expressible. Without the table, a record is
        # equally consistent with a crossed design and with train
        # carrying only one label and test only another. Absence
        # caps at UNKNOWN. Margins that contradict partition sizes
        # or label counts FAIL. A label with real support absent
        # from train or test FAILs, because that label contrast is
        # not held out at all.
        table = cells.get("partition_by_label")
        if not isinstance(table, Mapping) or not table:
            missing.append(f"{side}.cells.partition_by_label")
        else:
            label_counts = _get(manifest, "labels.counts")
            column_totals: dict[str, int] = {}
            for name, label_row in table.items():
                if not isinstance(label_row, Mapping):
                    continue
                row_total = sum(
                    count for count in label_row.values()
                    if _is_int(count))
                if str(name) in parsed[side] and row_total != len(
                        parsed[side][str(name)]["cells"]):
                    findings.append(
                        f"{side} partition_by_label row {name} totals "
                        f"{row_total}, contradicting its recorded "
                        f"partition of "
                        f"{len(parsed[side][str(name)]['cells'])} cells.")
                for label_name, count in label_row.items():
                    if _is_int(count):
                        column_totals[str(label_name)] = (
                            column_totals.get(str(label_name), 0) + count)
            if set(map(str, table)) != set(parsed[side]):
                findings.append(
                    f"{side} partition_by_label partitions do not "
                    "match its recorded partitions.")
            if isinstance(label_counts, Mapping):
                expected = {
                    str(key): value for key, value in label_counts.items()
                    if _is_int(value) and value > 0}
                observed = {
                    key: value for key, value in column_totals.items()
                    if value > 0}
                if observed != expected:
                    findings.append(
                        f"{side} partition_by_label column totals "
                        "contradict the recorded label counts.")
                for label_name, support in expected.items():
                    for partition_name in ("train", "test"):
                        row = table.get(partition_name)
                        count = (
                            row.get(label_name, 0)
                            if isinstance(row, Mapping) else 0)
                        if _is_int(count) and count == 0:
                            if not parsed[side].get(
                                    partition_name, {}).get("cells"):
                                # An empty partition is already
                                # UNKNOWN. Every label is absent from
                                # it by construction.
                                continue
                            if support >= 20:
                                findings.append(
                                    f"{side} label {label_name} has "
                                    f"{support} cells and none in the "
                                    f"{partition_name} partition, so "
                                    "that label is not held out.")
                            elif support > 0:
                                missing.append(
                                    f"{side}.cells.partition_by_label_"
                                    "rare_label_crossedness")
                        elif _is_int(count) and support >= 20 and (
                                count / support
                                >= BATCH_GROUP_EXCLUSIVITY_UNKNOWN_SHARE):
                            missing.append(
                                f"{side}.cells.partition_by_label_"
                                "exclusivity_compatibility")
    if kind == "cohort_to_cohort":
        ref_donors = set(map(str, _get(ref, "cells.donor_ids") or []))
        cand_donors = set(map(str, _get(cand, "cells.donor_ids") or []))
        ref_cells = set(map(str, _get(ref, "cells.ids") or []))
        cand_cells = set(map(str, _get(cand, "cells.ids") or []))
        details["shared_donors"] = len(ref_donors & cand_donors)
        details["shared_cells"] = len(ref_cells & cand_cells)
        if ref_donors & cand_donors:
            findings.append("Candidate cohort shares donors with the reference cohort, so it is not a donor disjoint transfer cohort.")
        if ref_cells & cand_cells:
            findings.append("Candidate cohort shares cells with the reference cohort, so it is not a new cohort.")
    elif "reference" in parsed and "candidate" in parsed:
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
        findings = ["Donor separation and fit scope are unverified, not confirmed absent leakage."]
        if any(item.endswith(".non_empty_cell_and_donor_ids") for item in missing):
            findings.append("A required train or test partition is empty, so there is no held out donor separation to verify for that partition.")
        return _gate("donor_leakage", "UNKNOWN", findings, _refs(ref, cand), missing, details=details)
    return _gate("donor_leakage", "PASS",
                 ["Recorded partitions are donor disjoint, fit scope for preprocessing, feature selection, integration, clustering, labels, head, calibration and thresholds is clean, and donor identity basis is recorded."],
                 _refs(ref, cand), details=details)


def _pretraining_gate(ref: Mapping[str, Any], cand: Mapping[str, Any],
                      evidence_base: str | Path | None = None,
                      kind: str = "same_cells") -> dict[str, Any]:
    """PASS needs structured corpus evidence, not any hashed file."""
    findings = []
    missing = []
    details: dict[str, Any] = {"operation_kind": kind}
    manifests = {"reference": ref, "candidate": cand}
    for side in _sides(kind):
        manifest = manifests[side]
        item = manifest.get("pretraining_overlap") if isinstance(manifest.get("pretraining_overlap"), Mapping) else {}
        status = item.get("status")
        evidence = item.get("evidence_refs", [])
        details[side] = {"status": status, "evidence_refs": [
                {**entry, "ref": _display_ref(str(entry.get("ref")))}
                if isinstance(entry, Mapping) and entry.get("ref")
                else entry for entry in evidence] if isinstance(evidence, list) else evidence,
                         "overlap_level": item.get("overlap_level"),
                         "corpus_name": item.get("corpus_name"),
                         "corpus_version": item.get("corpus_version")}
        level = item.get("overlap_level")
        if status == "confirmed_overlap" or level in (
                "same_cells", "same_donor", "same_study", "near_duplicate_library"):
            findings.append(f"{side} has confirmed pretraining overlap at level {level or status}.")
            continue
        if level == "same_consortium_tissue":
            missing.append(f"{side}.pretraining_overlap.overlap_level_bounded_claim")
            continue
        if status not in ("evidence_no_overlap", "no_pretraining"):
            missing.append(f"{side}.pretraining_overlap.status")
            continue
        # A model trained from scratch has no pretraining corpus to
        # name. no_pretraining records that declaration directly
        # instead of forcing a fabricated corpus identity. It still
        # needs the checked accession list, a donor comparison
        # against an empty corpus, and hashed evidence. Training
        # donor overlap is judged by the donor leakage gate, not
        # here.
        required_fields = (
            ("accessions_checked", "cutoff_date", "checked_by",
             "method", "overlap_level", "donor_comparison")
            if status == "no_pretraining" else
            ("corpus_name", "corpus_version",
             "corpus_release_id", "corpus_release_date",
             "accessions_checked",
             "cutoff_date", "checked_by", "method", "overlap_level",
             "donor_comparison"))
        for field in required_fields:
            if _missing(item.get(field)):
                missing.append(f"{side}.pretraining_overlap.{field}")
        if level is not None and level != "none":
            missing.append(f"{side}.pretraining_overlap.overlap_level_none")
        # The checked list must cover every recorded accession for
        # this dataset. Covering the study accession while the
        # dataset accession sits unchecked clears nothing, and a
        # list of other accessions clears nothing either.
        dataset_accessions = {
            str(_get(manifest, f"dataset.{field}")).strip().casefold()
            for field in ("accession", "study_accession")
            if not _missing(_get(manifest, f"dataset.{field}"))}
        if not dataset_accessions:
            missing.append(f"{side}.dataset.accession")
        checked = item.get("accessions_checked")
        if isinstance(checked, list) and checked and dataset_accessions:
            checked_set = {str(value).strip().casefold() for value in checked}
            details[side]["dataset_accession_checked"] = (
                dataset_accessions <= checked_set)
            if not dataset_accessions <= checked_set:
                missing.append(
                    f"{side}.pretraining_overlap.accessions_checked_covers_dataset")
        # The cutoff is the date through which the corpus was
        # checked. A cutoff before the corpus release, or before
        # the dataset release where that is recorded, cannot have
        # checked either one.
        parsed_dates: dict[str, date] = {}
        for field, value in (
                ("cutoff_date", item.get("cutoff_date")),
                ("corpus_release_date", item.get("corpus_release_date")),
                ("dataset_release_date",
                 _get(manifest, "dataset.release_date"))):
            if _missing(value):
                continue
            try:
                parsed_dates[field] = date.fromisoformat(
                    str(value).strip())
            except ValueError:
                missing.append(
                    f"{side}.pretraining_overlap.{field}_valid"
                    if field != "dataset_release_date"
                    else f"{side}.dataset.release_date_valid")
        cutoff = parsed_dates.get("cutoff_date")
        if cutoff is not None:
            if cutoff > datetime.now(timezone.utc).date():
                missing.append(f"{side}.pretraining_overlap.cutoff_date_not_future")
            release = parsed_dates.get("corpus_release_date")
            if release is not None and cutoff < release:
                missing.append(
                    f"{side}.pretraining_overlap.cutoff_date_after_corpus_release")
            dataset_release = parsed_dates.get("dataset_release_date")
            if dataset_release is not None and cutoff < dataset_release:
                missing.append(
                    f"{side}.pretraining_overlap.cutoff_date_after_dataset_release")
        method = item.get("method")
        if not _missing(method) and _norm_token(method) not in PRETRAINING_METHODS:
            missing.append(f"{side}.pretraining_overlap.method_recognised")
        # Corpus identity must resolve to a named release, not a
        # short placeholder string. These specificity floors are
        # judgement calls. They do not prove the corpus is real.
        for field in (("checked_by",) if status == "no_pretraining"
                      else ("corpus_name", "checked_by")):
            value = item.get(field)
            if not _missing(value) and len(str(value).strip()) < 4:
                missing.append(f"{side}.pretraining_overlap.{field}_identified")
        for field in (() if status == "no_pretraining"
                      else ("corpus_version", "corpus_release_id")):
            value = item.get(field)
            if not _missing(value) and not any(
                    char.isdigit() for char in str(value)):
                missing.append(f"{side}.pretraining_overlap.{field}_identified")
        # Accession comparison cannot detect the same donors
        # redeposited under a different accession, which is the
        # realistic leakage route for public corpora. PASS needs a
        # recorded donor level comparison covering every recorded
        # donor in the recorded donor identity namespace, with no
        # overlapping donors. Without it the gate caps at UNKNOWN
        # however complete the accession declaration is.
        comparison = item.get("donor_comparison")
        if isinstance(comparison, Mapping) and comparison:
            donor_ids = _get(manifest, "cells.donor_ids")
            unique_donors = (
                len(set(map(str, donor_ids)))
                if isinstance(donor_ids, list) and donor_ids else None)
            checked_donors = comparison.get("candidate_donors_checked")
            corpus_donors = comparison.get("corpus_donors_checked")
            overlapping = comparison.get("overlapping_donors")
            namespace = comparison.get("donor_identity_namespace")
            details[side]["donor_comparison"] = dict(comparison)
            if _is_int(overlapping) and overlapping > 0:
                findings.append(
                    f"{side} donor comparison records {overlapping} "
                    "donors shared with the pretraining corpus, so "
                    "the cohort is not unseen at donor level.")
            if not _is_int(checked_donors) or (
                    unique_donors is not None
                    and checked_donors < unique_donors):
                missing.append(
                    f"{side}.pretraining_overlap.donor_comparison."
                    "candidate_donors_checked_covers_cohort")
            if status == "no_pretraining":
                if not _is_int(corpus_donors) or corpus_donors != 0:
                    missing.append(
                        f"{side}.pretraining_overlap.donor_comparison."
                        "corpus_donors_checked_zero")
            elif not _is_int(corpus_donors) or corpus_donors <= 0:
                missing.append(
                    f"{side}.pretraining_overlap.donor_comparison."
                    "corpus_donors_checked")
            if not _is_int(overlapping):
                missing.append(
                    f"{side}.pretraining_overlap.donor_comparison."
                    "overlapping_donors")
            recorded_namespace = _get(
                manifest, "cells.donor_identity_namespace")
            if _missing(namespace) or (
                    not _missing(recorded_namespace)
                    and str(namespace).strip()
                    != str(recorded_namespace).strip()):
                missing.append(
                    f"{side}.pretraining_overlap.donor_comparison."
                    "donor_identity_namespace_compatibility")
        if not evidence:
            missing.append(f"{side}.pretraining_overlap.evidence_refs")
            continue
        resolved = []
        for entry in evidence:
            if isinstance(entry, Mapping):
                raw_ref = str(entry.get("ref", ""))
                if evidence_base is None:
                    missing.append(f"{side}.pretraining_overlap.evidence_base")
                    resolved.append({"ref": _display_ref(raw_ref), "state": "missing_evidence_base"})
                    continue
                bases = [evidence_base] if isinstance(evidence_base, (str, Path)) else list(evidence_base)
                candidates = []
                for base in bases:
                    try:
                        resolved_base = Path(base).resolve()
                        candidate = Path(raw_ref).resolve() if Path(raw_ref).is_absolute() else (resolved_base / raw_ref).resolve()
                    except (OSError, RuntimeError):
                        continue
                    if (candidate == resolved_base or resolved_base in candidate.parents) and candidate not in candidates:
                        candidates.append(candidate)
                if not candidates:
                    missing.append(f"{side}.pretraining_overlap.evidence_refs.inside_evidence_base")
                    resolved.append({"ref": _display_ref(raw_ref), "state": "outside_evidence_base"})
                    continue
                existing = [path for path in candidates if path.is_file()]
                if not existing:
                    missing.append(f"{side}.pretraining_overlap.evidence_refs.local_file")
                    resolved.append({"ref": _display_ref(raw_ref), "state": "missing_file"})
                else:
                    # The same name in two bases with different bytes
                    # is ambiguous. It must not silently verify
                    # against whichever base happened to be first.
                    try:
                        seen_inodes = set()
                        digests = set()
                        for path in existing:
                            info = path.stat()
                            inode = (info.st_dev, info.st_ino)
                            if inode in seen_inodes:
                                continue
                            seen_inodes.add(inode)
                            digests.add(sha256_file(
                                path, max_bytes=64 * 1024 * 1024))
                    except (OSError, ValueError):
                        digests = set()
                    expected_digest = str(entry.get("sha256", "")).lower()
                    matched = digests == {expected_digest}
                    state = (
                        "hash_match" if matched
                        else "ambiguous_evidence_base" if len(digests) > 1
                        else "hash_mismatch")
                    entry_out = {"ref": _display_ref(raw_ref), "state": state}
                    if matched:
                        entry_out["sha256"] = expected_digest
                    resolved.append(entry_out)
                    if not matched:
                        findings.append(f"{side} pretraining evidence hash does not match the referenced local file.")
        details[side]["resolved_evidence"] = resolved
    if findings:
        return _gate("pretraining_overlap", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Do not present the result as clean unseen cohort generalisation."])
    if missing:
        return _gate("pretraining_overlap", "UNKNOWN",
                     ["Pretraining overlap is potential or UNKNOWN. A hashed file alone is not structured corpus evidence, and missing documentation is not evidence of absence."],
                     _refs(ref, cand), missing, details=details)
    return _gate("pretraining_overlap", "PASS",
                 ["A structured declaration records no overlap, the checked accession list covers every recorded dataset accession, a donor level comparison covers the recorded donors with no overlap, and the evidence digest matches. That records the declaration and the comparison. It does not by itself establish absence from the corpus."],
                 _refs(ref, cand), details=details)


def _table_margins(counts: Mapping[str, Any]) -> tuple[dict[str, int], dict[str, int]]:
    """Row and column totals of a batch table, zero entries dropped."""
    rows: dict[str, int] = {}
    columns: dict[str, int] = {}
    for batch_id, groups in counts.items():
        if not isinstance(groups, Mapping):
            continue
        row_total = 0
        for group, count in groups.items():
            if _is_int(count) and count > 0:
                row_total += count
                columns[str(group)] = columns.get(str(group), 0) + count
        if row_total > 0:
            rows[str(batch_id)] = row_total
    return rows, columns


def _cramers_v(counts: Mapping[str, Any]) -> float | None:
    # All zero rows and columns are dropped first. Empty batches or
    # phantom groups contribute nothing to chi squared, and counting
    # them in the dimension term would dilute the association until
    # a confounded table passed.
    rows, columns = _table_margins(counts)
    batches = [groups for batch_id, groups in counts.items()
               if isinstance(groups, Mapping) and str(batch_id) in rows]
    groups = sorted(columns)
    total = sum(rows.values())
    if total == 0 or len(batches) < 2 or len(groups) < 2:
        return None
    chi2 = 0.0
    for batch in batches:
        row_total = sum(c for c in batch.values() if _is_int(c))
        for group in groups:
            expected = row_total * columns[group] / total if total else 0
            if expected > 0:
                observed = batch.get(group, 0)
                if not _is_int(observed):
                    observed = 0
                chi2 += (observed - expected) ** 2 / expected
    return (chi2 / (total * min(len(batches) - 1, len(groups) - 1))) ** 0.5


def _cramers_v_bias_corrected(counts: Mapping[str, Any]) -> float | None:
    """Bergsma bias corrected Cramer's V.

    Uncorrected V is inflated in large sparse tables. Under
    independence its expected value is about 0.308 for a 20 by 20
    table with 200 cells, inside the UNKNOWN band for no
    association at all. The correction removes the expected chi
    squared under independence and shrinks the table dimensions,
    so the same thresholds mean closer to the same thing across
    table shapes. Gate thresholds judge the corrected value. The
    raw value stays in details for comparison.
    """
    rows, columns = _table_margins(counts)
    batches = [groups for batch_id, groups in counts.items()
               if isinstance(groups, Mapping) and str(batch_id) in rows]
    groups = sorted(columns)
    total = sum(rows.values())
    if total <= 1 or len(batches) < 2 or len(groups) < 2:
        return None
    chi2 = 0.0
    for batch in batches:
        row_total = sum(c for c in batch.values() if _is_int(c))
        for group in groups:
            expected = row_total * columns[group] / total
            if expected > 0:
                observed = batch.get(group, 0)
                if not _is_int(observed):
                    observed = 0
                chi2 += (observed - expected) ** 2 / expected
    row_count, column_count = len(batches), len(groups)
    phi2_corrected = max(
        0.0,
        chi2 / total
        - (row_count - 1) * (column_count - 1) / (total - 1))
    rows_corrected = row_count - (row_count - 1) ** 2 / (total - 1)
    columns_corrected = (
        column_count - (column_count - 1) ** 2 / (total - 1))
    denominator = min(rows_corrected - 1, columns_corrected - 1)
    if denominator <= 0:
        return None
    return (phi2_corrected / denominator) ** 0.5


def _table_exclusivity(counts: Mapping[str, Any]) -> tuple[float, int] | None:
    """Worst group concentration in one batch, with its group total.

    Aggregate association dilutes one confounded group among many
    crossed groups. The per group share does not. All zero groups
    carry no cells and are ignored.
    """
    group_totals: dict[str, int] = {}
    group_max: dict[str, int] = {}
    for groups in counts.values():
        if not isinstance(groups, Mapping):
            continue
        for group, count in groups.items():
            if _is_int(count) and count > 0:
                key = str(group)
                group_totals[key] = group_totals.get(key, 0) + count
                group_max[key] = max(group_max.get(key, 0), count)
    worst = None
    for group, total in group_totals.items():
        share = group_max[group] / total
        if worst is None or share > worst[0]:
            worst = (share, total)
    return worst


def _judge_exclusivity(side: str, noun: str, counts: Mapping[str, Any],
                       path: str, findings: list[str],
                       missing: list[str]) -> None:
    """Judge every group concentration in one batch, not just the worst.

    A group of at least 50 cells with at least 99 percent in one
    batch FAILs. A group of at least 5 cells with at least 90
    percent in one batch caps at UNKNOWN, so 94.9 percent batch
    confounding cannot pass on dilution by balanced mass elsewhere.
    A small group with at most one cell outside its dominant batch
    also caps at UNKNOWN, so 8 of 9 cells in one batch cannot pass.
    A rare group of 3 or 4 cells entirely or mostly in one batch
    caps at UNKNOWN rather than passing below support 5.
    Judgement calls, unvalidated.
    """
    group_totals: dict[str, int] = {}
    group_max: dict[str, int] = {}
    nonempty_batches = 0
    for groups in counts.values():
        if not isinstance(groups, Mapping):
            continue
        if any(_is_int(count) and count > 0 for count in groups.values()):
            nonempty_batches += 1
        for group, count in groups.items():
            if _is_int(count) and count > 0:
                key = str(group)
                group_totals[key] = group_totals.get(key, 0) + count
                group_max[key] = max(group_max.get(key, 0), count)
    if nonempty_batches < 2:
        # With one batch every group sits in that batch by
        # construction. Crossedness and claim scope judge that case.
        return
    for group, total in sorted(group_totals.items()):
        share = group_max[group] / total
        if share >= BATCH_GROUP_EXCLUSIVITY_FAIL_SHARE and total >= 50:
            findings.append(
                f"{side} has a {noun} {group} with {share:.4f} of its "
                f"{total} cells in one batch. Token crossed cells do "
                f"not make that {noun} contrast identifiable, whatever "
                "the aggregate association is.")
        elif total >= 5 and (
                share >= BATCH_GROUP_EXCLUSIVITY_UNKNOWN_SHARE
                or (total - group_max[group] <= 1 and share >= 0.8)):
            missing.append(path)
        elif 3 <= total < 5 and share >= 0.75:
            missing.append(path)


def _batch_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    """Confounding is measured in proportions, not crossed or not."""
    missing = []
    findings = []
    details: dict[str, Any] = {"operation_kind": kind}
    manifests = {"reference": ref, "candidate": cand}
    group_vocabulary: dict[str, set[str] | None] = {}
    batch_vocabulary: dict[str, set[str] | None] = {}
    crossed_all = True
    for side in _sides(kind):
        manifest = manifests[side]
        batch = manifest.get("batch") if isinstance(manifest.get("batch"), Mapping) else {}
        counts = batch.get("batch_by_group") if isinstance(batch.get("batch_by_group"), Mapping) else None
        details[side] = dict(batch)
        if counts:
            group_rows, group_columns = _table_margins(counts)
            group_vocabulary[side] = set(group_columns)
            batch_vocabulary[side] = set(group_rows)
        else:
            group_vocabulary[side] = None
            batch_vocabulary[side] = None
        if _missing(batch.get("batch_field")):
            missing.append(f"{side}.batch.batch_field")
        elif _norm_token(batch.get("batch_field")) not in BATCH_FIELDS:
            # Exact vocabulary only. A negated string containing a
            # recognised word is not a batch field.
            missing.append(f"{side}.batch.batch_field_recognised")
        if _missing(batch.get("group_field")):
            missing.append(f"{side}.batch.group_field")
        elif _norm_token(batch.get("group_field")) not in GROUP_FIELDS:
            # Crossing batch against a trivial covariate leaves the
            # claim grouping unexamined.
            missing.append(f"{side}.batch.group_field_recognised")
        claim_scope = batch.get("claim_scope")
        if _missing(claim_scope):
            missing.append(f"{side}.batch.claim_scope")
        elif claim_scope not in BATCH_CLAIM_SCOPES:
            missing.append(f"{side}.batch.claim_scope_recognised")
        elif claim_scope == "within_cohort" and kind != "same_cells":
            # A within cohort scope cannot certify a cross cohort
            # operation. Cohort and batch confounding across the
            # comparison is the classic transfer failure.
            missing.append(f"{side}.batch.claim_scope_cross_cohort")
        elif claim_scope == "within_cohort":
            # A bounded scope does not travel into a PASS
            # disposition, the same rule as excluded labels and
            # granularity mapping. A single batch cohort under a
            # within cohort scope is bounded evidence, not a cross
            # batch pass.
            missing.append(f"{side}.batch.claim_scope_bounded_claim")
        # Batch by label and batch by donor composition are recorded
        # evidence, not optional decoration. Donors nested inside
        # batches is a normal design, so the donor table is checked
        # for reconciliation, not crossedness.
        cell_ids_for_tables = _get(manifest, "cells.ids")
        for field in ("batch_by_label", "batch_by_donor"):
            table = batch.get(field)
            if not isinstance(table, Mapping) or not table:
                missing.append(f"{side}.batch.{field}")
                continue
            table_total = sum(
                count for groups in table.values() if isinstance(groups, Mapping)
                for count in groups.values() if _is_int(count))
            details[side][field + "_total"] = table_total
            if isinstance(cell_ids_for_tables, list) and table_total != len(cell_ids_for_tables):
                findings.append(f"{side} {field} counts do not reconcile with recorded cell count.")
            if field == "batch_by_label":
                label_v = _cramers_v(table)
                label_v_corrected = _cramers_v_bias_corrected(table)
                details[side]["batch_by_label_cramers_v"] = label_v
                details[side]["batch_by_label_cramers_v_bias_corrected"] = (
                    label_v_corrected)
                if (label_v_corrected is not None
                        and label_v_corrected
                        >= BATCH_CONFOUNDING_FAIL_CRAMERS_V):
                    findings.append(f"{side} batch and label are near totally confounded, bias corrected Cramers V {label_v_corrected:.4f}.")
                elif (label_v_corrected is not None
                        and label_v_corrected
                        >= BATCH_CONFOUNDING_UNKNOWN_CRAMERS_V):
                    missing.append(f"{side}.batch.batch_by_label_confounding_compatibility")
                exclusivity = _table_exclusivity(table)
                if exclusivity is not None:
                    details[side]["batch_by_label_max_group_share"] = exclusivity[0]
                    details[side]["batch_by_label_max_group_share_group_total"] = exclusivity[1]
                # Batch by label exclusivity is judged, not only
                # recorded in details.
                _judge_exclusivity(
                    side, "label", table,
                    f"{side}.batch.batch_by_label_exclusivity_compatibility",
                    findings, missing)
        # Margins must reconcile across the three batch tables and
        # against label counts and donor identifiers. A contradiction
        # is a FAIL, because the tables cannot all describe the same
        # cells.
        tables = {
            field: batch.get(field)
            for field in ("batch_by_group", "batch_by_label", "batch_by_donor")
            if isinstance(batch.get(field), Mapping) and batch.get(field)
        }
        row_margins = {
            field: _table_margins(table)[0]
            for field, table in tables.items()
        }
        margin_fields = sorted(row_margins)
        for index, left in enumerate(margin_fields):
            for right in margin_fields[index + 1:]:
                if row_margins[left] != row_margins[right]:
                    findings.append(
                        f"{side} batch row totals in {left} contradict "
                        f"batch row totals in {right}. The tables cannot "
                        "describe the same cells.")
        label_table = tables.get("batch_by_label")
        label_counts = _get(manifest, "labels.counts")
        if label_table is not None and isinstance(label_counts, Mapping):
            label_columns = _table_margins(label_table)[1]
            expected = {str(k): v for k, v in label_counts.items()
                        if _is_int(v) and v > 0}
            if label_columns != expected:
                findings.append(
                    f"{side} batch_by_label column totals contradict "
                    "the recorded label counts.")
        donor_table = tables.get("batch_by_donor")
        donor_ids = _get(manifest, "cells.donor_ids")
        if donor_table is not None and isinstance(donor_ids, list) and donor_ids:
            donor_columns = _table_margins(donor_table)[1]
            expected_donors = dict(Counter(map(str, donor_ids)))
            if donor_columns != expected_donors:
                findings.append(
                    f"{side} batch_by_donor column totals contradict "
                    "the recorded donor identifiers.")
        # The three way batch by label by group table makes batch
        # confounding inside a label and group stratum expressible.
        # Both two way tables can look balanced while batch is
        # confounded with label inside each group. Absence caps at
        # UNKNOWN. Margins contradicting the two way tables FAIL.
        # A stratum with real support sitting in one batch caps at
        # UNKNOWN, or FAILs at near total exclusivity.
        three_way = batch.get("batch_by_label_by_group")
        if not isinstance(three_way, Mapping) or not three_way:
            missing.append(f"{side}.batch.batch_by_label_by_group")
        else:
            derived_label: dict[str, dict[str, int]] = {}
            derived_group: dict[str, dict[str, int]] = {}
            strata: dict[tuple[str, str], dict[str, int]] = {}
            for batch_id, label_rows in three_way.items():
                if not isinstance(label_rows, Mapping):
                    continue
                for label_name, group_row in label_rows.items():
                    if not isinstance(group_row, Mapping):
                        continue
                    for group_name, count in group_row.items():
                        if not _is_int(count) or count <= 0:
                            continue
                        derived_label.setdefault(str(batch_id), {})
                        derived_label[str(batch_id)][str(label_name)] = (
                            derived_label[str(batch_id)].get(
                                str(label_name), 0) + count)
                        derived_group.setdefault(str(batch_id), {})
                        derived_group[str(batch_id)][str(group_name)] = (
                            derived_group[str(batch_id)].get(
                                str(group_name), 0) + count)
                        stratum = strata.setdefault(
                            (str(label_name), str(group_name)), {})
                        stratum[str(batch_id)] = (
                            stratum.get(str(batch_id), 0) + count)
            for derived, field in (
                    (derived_label, "batch_by_label"),
                    (derived_group, "batch_by_group")):
                table = tables.get(field)
                if table is not None:
                    expected_table = {
                        str(batch_id): {
                            str(name): count
                            for name, count in row.items()
                            if _is_int(count) and count > 0}
                        for batch_id, row in table.items()
                        if isinstance(row, Mapping)}
                    expected_table = {
                        batch_id: row for batch_id, row
                        in expected_table.items() if row}
                    if derived != expected_table:
                        findings.append(
                            f"{side} batch_by_label_by_group margins "
                            f"contradict {field}. The tables cannot "
                            "describe the same cells.")
            nonempty = {
                str(batch_id) for batch_id, row in derived_label.items()
                if row}
            if len(nonempty) >= 2:
                for (label_name, group_name), stratum in sorted(
                        strata.items()):
                    stratum_total = sum(stratum.values())
                    share = max(stratum.values()) / stratum_total
                    if (stratum_total >= 50 and share
                            >= BATCH_GROUP_EXCLUSIVITY_FAIL_SHARE):
                        findings.append(
                            f"{side} label {label_name} in group "
                            f"{group_name} has {share:.4f} of its "
                            f"{stratum_total} cells in one batch. "
                            "Batch is confounded inside that stratum "
                            "whatever the two way tables show.")
                    elif stratum_total >= 20 and share >= (
                            BATCH_GROUP_EXCLUSIVITY_UNKNOWN_SHARE):
                        missing.append(
                            f"{side}.batch.batch_by_label_by_group_"
                            "exclusivity_compatibility")
        if not counts:
            missing.append(f"{side}.batch.batch_by_group")
            crossed_all = False
            continue
        group_batches: dict[str, set[str]] = {}
        batch_groups: dict[str, set[str]] = {}
        for batch_id, groups in counts.items():
            if isinstance(groups, Mapping):
                for group, count in groups.items():
                    if _is_int(count) and count > 0:
                        group_batches.setdefault(str(group), set()).add(str(batch_id))
                        batch_groups.setdefault(str(batch_id), set()).add(str(group))
        total = sum(count for groups in counts.values() if isinstance(groups, Mapping) for count in groups.values() if _is_int(count))
        details[side]["total_count"] = total
        details[side]["groups"] = len(group_batches)
        details[side]["batches"] = len(batch_groups)
        cramers_v = _cramers_v(counts)
        cramers_v_corrected = _cramers_v_bias_corrected(counts)
        details[side]["cramers_v"] = cramers_v
        details[side]["cramers_v_bias_corrected"] = cramers_v_corrected
        cell_ids = _get(manifest, "cells.ids")
        if isinstance(cell_ids, list) and total != len(cell_ids):
            findings.append(f"{side} batch counts do not reconcile with recorded cell count.")
        if (cramers_v_corrected is not None
                and cramers_v_corrected >= BATCH_CONFOUNDING_FAIL_CRAMERS_V):
            findings.append(
                f"{side} batch and group are near totally confounded in recorded proportions, "
                f"bias corrected Cramers V {cramers_v_corrected:.4f}. Token crossed cells do not make the group contrast identifiable.")
        elif (cramers_v_corrected is not None
                and cramers_v_corrected
                >= BATCH_CONFOUNDING_UNKNOWN_CRAMERS_V):
            missing.append(f"{side}.batch.proportion_confounding_compatibility")
        exclusivity = _table_exclusivity(counts)
        if exclusivity is not None:
            share, group_total = exclusivity
            details[side]["max_group_batch_share"] = share
            details[side]["max_group_batch_share_group_total"] = group_total
        _judge_exclusivity(
            side, "group", counts,
            f"{side}.batch.group_exclusivity_compatibility",
            findings, missing)
        crossed = (
            len(group_batches) >= 2 and len(batch_groups) >= 2
            and all(len(values) >= 2 for values in group_batches.values())
            and all(len(values) >= 2 for values in batch_groups.values()))
        within_cohort = batch.get("claim_scope") == "within_cohort" and kind == "same_cells"
        if not crossed and not (within_cohort and len(batch_groups) == 1 and len(group_batches) >= 2):
            crossed_all = False
    incompatible: list[str] = []
    if kind != "checkpoint_to_cohort":
        for field in ("batch_field", "group_field"):
            left, right = _get(ref, f"batch.{field}"), _get(cand, f"batch.{field}")
            if not _missing(left) and not _missing(right) and left != right:
                incompatible.append(f"Recorded batch.{field} differs across artifacts ({left} versus {right}), so a shared batch definition cannot be established.")
                missing.append(f"batch.{field}_compatibility")
        if (group_vocabulary.get("reference") is not None and group_vocabulary.get("candidate") is not None
                and group_vocabulary["reference"] != group_vocabulary["candidate"]):
            incompatible.append("Recorded batch group vocabulary differs across artifacts, so a shared group definition cannot be established.")
            missing.append("batch.group_vocabulary_compatibility")
        # New batches are normal for a new cohort. Identical batch
        # vocabulary is only demanded for a same cells comparison.
        if (kind == "same_cells"
                and batch_vocabulary.get("reference") is not None
                and batch_vocabulary.get("candidate") is not None
                and batch_vocabulary["reference"] != batch_vocabulary["candidate"]):
            incompatible.append("Recorded batch vocabulary differs across artifacts, so a shared batch definition cannot be established.")
            missing.append("batch.batch_vocabulary_compatibility")
    if findings:
        return _gate("batch_confounders", "FAIL", findings + incompatible, _refs(ref, cand), missing, details=details,
                     actions=["Use crossed batches or restrict claims to descriptive association."])
    if missing or not crossed_all:
        unknown_findings = list(incompatible)
        if not crossed_all:
            unknown_findings.append("Batch and confounder structure is not fully crossed in recorded counts for the stated claim scope.")
        if any("proportion_confounding" in item for item in missing):
            unknown_findings.append("Batch and group proportions show material association, so group claims are not established as unconfounded.")
        if not unknown_findings:
            unknown_findings.append("Batch structure evidence is incomplete.")
        return _gate("batch_confounders", "UNKNOWN", unknown_findings, _refs(ref, cand), missing, details=details)
    return _gate("batch_confounders", "PASS",
                 ["Recorded batch by group proportions do not show material confounding for the stated claim scope. This does not prove absence of batch effects."],
                 _refs(ref, cand), details=details)


def _stability_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], kind: str = "same_cells") -> dict[str, Any]:
    """Stability PASS needs a named perturbation and bounded flips."""
    missing = []
    findings = []
    details: dict[str, Any] = {"operation_kind": kind}
    manifests = {"reference": ref, "candidate": cand}
    for side in _sides(kind):
        manifest = manifests[side]
        stability = manifest.get("stability") if isinstance(manifest.get("stability"), Mapping) else {}
        details[side] = dict(stability)
        if not stability:
            missing.append(f"{side}.stability")
            continue
        perturbation = stability.get("perturbation")
        perturbation_token = _norm_token(perturbation) if not _missing(perturbation) else ""
        if _missing(perturbation):
            missing.append(f"{side}.stability.perturbation")
        elif perturbation_token in ("deterministic_rerun", "exact_rerun", "none"):
            missing.append(f"{side}.stability.biologically_relevant_perturbation")
        elif perturbation_token not in STABILITY_PERTURBATIONS:
            missing.append(f"{side}.stability.perturbation_recognised")
        # Perturbation magnitude is recorded evidence, not a detail.
        # Gene dropout at an unstated rate, possibly one gene, cannot
        # carry the same weight as a severe perturbation. Magnitude
        # is the fraction dropped, downsampled, added or varied.
        # Order permutations change no values, so their magnitude
        # is zero. A material perturbation below the floor caps at
        # UNKNOWN. The floor is a judgement call, unvalidated.
        magnitude = stability.get("perturbation_magnitude")
        if perturbation_token in STABILITY_EXACT_PERTURBATIONS:
            if not _is_number(magnitude):
                missing.append(f"{side}.stability.perturbation_magnitude")
            elif magnitude != 0:
                missing.append(
                    f"{side}.stability.perturbation_magnitude_consistency")
        elif perturbation_token in STABILITY_PERTURBATIONS:
            if not _is_number(magnitude):
                missing.append(f"{side}.stability.perturbation_magnitude")
            elif magnitude < MIN_PERTURBATION_MAGNITUDE:
                missing.append(
                    f"{side}.stability.perturbation_magnitude_material")
        max_flip = stability.get("prespecified_max_flip_rate")
        if _missing(max_flip):
            missing.append(f"{side}.stability.prespecified_max_flip_rate")
        flips = stability.get("label_flip_cells")
        flip_rate = stability.get("any_replicate_flip_rate")
        cell_ids = _get(manifest, "cells.ids")
        cell_count = len(cell_ids) if isinstance(cell_ids, list) and cell_ids else None
        if _is_int(flips) and cell_count:
            derived_rate = flips / cell_count
            details[side]["derived_flip_rate"] = derived_rate
            if _is_number(flip_rate):
                # Count and rate must reconcile arithmetically, not
                # only agree on being zero. A small rounding allowance
                # covers a rate recorded to fewer digits.
                if abs(flip_rate - derived_rate) > 0.5 / cell_count + 1e-9:
                    findings.append(
                        f"{side} stability flip count {flips} of {cell_count} cells "
                        f"is a rate of {derived_rate:.4f}, which contradicts the "
                        f"recorded flip rate {flip_rate}.")
                flip_rate = max(flip_rate, derived_rate)
            else:
                flip_rate = derived_rate
        if flips is None and flip_rate is None:
            missing.append(f"{side}.stability.label_flip_cells")
        elif flips is None and _is_number(flip_rate) and flip_rate > 0:
            # A rate above zero without a flip count hides where the
            # flips concentrate. The breakdown rules key on the
            # count, so rate only recording cannot pass.
            missing.append(f"{side}.stability.label_flip_cells")
        if stability.get("exact_equal") is True and (
                (_is_int(flips) and flips > 0)
                or (_is_number(flip_rate) and flip_rate > 0)):
            findings.append(
                f"{side} records exact equality with recorded label "
                "flips, which contradicts itself.")
        flip_counts = None
        if cell_count:
            if cell_count < MIN_RATE_DENOMINATOR:
                missing.append(
                    f"{side}.stability.flip_denominator_at_least_{MIN_RATE_DENOMINATOR}")
            if _is_int(flips):
                flip_counts = (float(flips), float(cell_count))
            elif _is_number(flip_rate):
                flip_counts = (flip_rate * cell_count, float(cell_count))
        elif _is_number(flip_rate) or _is_int(flips):
            missing.append(f"{side}.stability.flip_denominator")
        _check_max_bound(
            side, "stability flip rate",
            flip_rate if _is_number(flip_rate) else None,
            max_flip, MAX_STABILITY_FLIP_RATE_CAP,
            f"{side}.stability.prespecified_max_flip_rate",
            findings, missing, counts=flip_counts, uncertainty=True)
        if _is_int(flips) and flips > 0:
            # Aggregate flips hide concentration in one rare label.
            breakdown = stability.get("flip_counts_by_label")
            if _breakdown_check(
                    side, "stability label flip", breakdown, flips,
                    _get(manifest, "labels.vocabulary"),
                    f"{side}.stability.flip_counts_by_label",
                    findings, missing):
                _subgroup_harm(
                    side, "stability flips", breakdown,
                    _get(manifest, "labels.counts"),
                    f"{side}.stability.flip_counts_by_label",
                    findings, missing, strict_large_support=True)
            _harm_breakdowns_by_donor_and_batch(
                side, "stability flips", stability, manifest,
                flips, "stability.flip_counts", findings, missing,
                strict_large_support=True)
        replicates = stability.get("replicates")
        if not _is_int(replicates) or replicates < 2:
            missing.append(f"{side}.stability.replicates_at_least_2")
            continue
        exact = stability.get("exact_equal")
        max_diff = stability.get("maximum_absolute_difference")
        tolerance = stability.get("tolerance")
        cosines = [stability.get(field) for field in ("median_cosine", "minimum_cosine") if _is_number(stability.get(field))]
        if _is_number(stability.get("median_cosine")) and not _is_number(
                stability.get("minimum_cosine")):
            # A median alone leaves the worst cell unbounded.
            missing.append(f"{side}.stability.minimum_cosine")
        if exact is False and max_diff == 0:
            findings.append(f"{side} records exact_equal false with maximum difference zero.")
        if exact is True and _is_number(max_diff) and max_diff != 0:
            findings.append(f"{side} records exact_equal true with nonzero maximum difference.")
        if (exact is True or max_diff == 0) and any(value < 0.999999999 for value in cosines):
            findings.append(f"{side} records exact repeat evidence with cosine below one.")
        if any(value <= 0 for value in cosines):
            findings.append(f"{side} records cosine at or below zero, which is severe repeat dissimilarity.")
        if cosines and any(value < 0.999999999 for value in cosines):
            threshold = stability.get("cosine_threshold")
            if not _is_number(threshold):
                missing.append(f"{side}.stability.cosine_threshold")
            elif threshold < STABILITY_MIN_COSINE_THRESHOLD:
                missing.append(f"{side}.stability.cosine_threshold_material")
            elif any(value < threshold for value in cosines):
                findings.append(f"{side} repeat cosine is below its recorded threshold.")
        if exact is True or max_diff == 0:
            if perturbation_token and perturbation_token not in STABILITY_EXACT_PERTURBATIONS:
                # Exact equality after a real perturbation such as
                # gene dropout is implausible as recorded. It caps at
                # UNKNOWN until the measurement is explained.
                missing.append(f"{side}.stability.exact_equality_under_perturbation")
            continue
        if _is_number(max_diff) and _is_number(tolerance):
            if max_diff > tolerance:
                findings.append(f"{side} repeat difference exceeds its recorded tolerance.")
            else:
                basis = stability.get("tolerance_basis")
                if _missing(basis):
                    missing.append(f"{side}.stability.tolerance_basis")
                elif len(str(basis).strip()) < 12:
                    # A one word basis records no basis. The length
                    # floor is a specificity judgement call.
                    missing.append(f"{side}.stability.tolerance_basis_identified")
                bound = stability.get("prespecified_max_tolerance")
                if _missing(bound):
                    missing.append(f"{side}.stability.prespecified_max_tolerance")
                elif tolerance > bound:
                    missing.append(f"{side}.stability.tolerance_within_prespecified_bound")
                scale = stability.get("embedding_scale")
                if not _is_number(scale):
                    # A tolerance with no recorded embedding scale
                    # cannot be judged. A self set tolerance of 1000
                    # against a self set bound of 1000 proves nothing.
                    missing.append(f"{side}.stability.embedding_scale")
                elif tolerance > (
                        MAX_TOLERANCE_SHARE_OF_EMBEDDING_SCALE * scale):
                    # The tolerance is judged against the scale, not
                    # merely inside it. A tolerance of 999 against a
                    # self recorded scale of 1000 is not tight, and
                    # recorded cosines do not rescue it.
                    missing.append(f"{side}.stability.tolerance_within_embedding_scale")
                scale_basis = stability.get("embedding_scale_basis")
                if _missing(scale_basis):
                    missing.append(f"{side}.stability.embedding_scale_basis")
                elif _norm_token(scale_basis) not in EMBEDDING_SCALE_BASES:
                    missing.append(
                        f"{side}.stability.embedding_scale_basis_recognised")
                elif (_norm_token(scale_basis) == "probability_scale"
                        and _is_number(scale) and scale != 1):
                    missing.append(
                        f"{side}.stability.embedding_scale_consistency")
                if tolerance > 1 and not cosines:
                    missing.append(f"{side}.stability.tolerance_scale_evidence")
                if _get(manifest, "artifact.kind") == "probabilities" and tolerance > 0.05:
                    missing.append(f"{side}.stability.tolerance_material_for_probabilities")
            continue
        if cosines:
            continue
        missing.append(f"{side}.stability.exact_equal_or_recorded_tolerance")
    if findings:
        return _gate("stability", "FAIL", findings, _refs(ref, cand), missing, details=details,
                     actions=["Report instability and test whether donor level conclusions change."])
    if missing:
        return _gate("stability", "UNKNOWN",
                     ["Prediction or embedding stability cannot be established. A recognised perturbation, recorded flip bound with a materiality cap and bounded tolerance are required. Exact determinism alone is a software check."],
                     _refs(ref, cand), missing, details=details)
    return _gate("stability", "PASS",
                 ["Measured flips under the named perturbation are within the recorded bound and materiality cap across at least two replicates."],
                 _refs(ref, cand), details=details)


def _artifact_gate(ref: Mapping[str, Any], cand: Mapping[str, Any], operation: str) -> dict[str, Any]:
    kind = operation_kind(operation)
    missing = []
    findings = []
    details: dict[str, Any] = {"operation_kind": kind}
    for side, manifest in (("reference", ref), ("candidate", cand)):
        artifact = manifest.get("artifact") if isinstance(manifest.get("artifact"), Mapping) else {}
        details[side] = dict(artifact)
        if side == "reference" and kind == "checkpoint_to_cohort":
            continue
        for field in ("kind", "shape"):
            if _missing(artifact.get(field)):
                missing.append(f"{side}.artifact.{field}")
    ref_shape, cand_shape = _get(ref, "artifact.shape"), _get(cand, "artifact.shape")
    ref_kind, cand_kind = _get(ref, "artifact.kind"), _get(cand, "artifact.kind")
    ref_dimension = _get(ref, "model.input_dimension")
    cand_dimension = _get(cand, "model.input_dimension")
    shared_dimension = ref_dimension if _is_int(ref_dimension) and ref_dimension == cand_dimension else None
    if kind == "checkpoint_to_cohort" and _is_int(ref_dimension):
        shared_dimension = ref_dimension
    if shared_dimension is not None:
        for side, manifest in (("reference", ref), ("candidate", cand)):
            shape = _get(manifest, "artifact.shape")
            if (_get(manifest, "artifact.kind") == "embedding"
                    and isinstance(shape, list) and len(shape) == 2
                    and _is_int(shape[1]) and shape[1] != shared_dimension):
                findings.append(
                    f"{side} embedding width {shape[1]} contradicts recorded model input dimension {shared_dimension}.")
                details[side] = {**details[side], "model_input_dimension": shared_dimension}
    for side, artifact_kind in (("reference", ref_kind), ("candidate", cand_kind)):
        if artifact_kind and artifact_kind not in ("embedding", "probabilities", "expression_matrix"):
            findings.append(f"{side} artifact kind {artifact_kind} is not recognised.")
        if artifact_kind == "expression_matrix":
            # Matrix width is the gene panel size. A width that
            # contradicts the recorded panel means the artifact and
            # the manifest describe different inputs.
            shape = _get(ref if side == "reference" else cand, "artifact.shape")
            gene_ids = _get(ref if side == "reference" else cand, "genes.ids")
            if (isinstance(shape, list) and len(shape) == 2
                    and isinstance(gene_ids, list) and gene_ids
                    and shape[1] != len(gene_ids)):
                findings.append(
                    f"{side} expression matrix width {shape[1]} contradicts "
                    f"its recorded gene panel of {len(gene_ids)} genes.")
    if kind == "checkpoint_to_cohort":
        if cand_kind and cand_kind not in ("expression_matrix", "embedding"):
            findings.append("Checkpoint to cohort checking requires a candidate expression matrix or embedding artifact.")
        if isinstance(cand_shape, list) and isinstance(_get(cand, "cells.ids"), list) and cand_shape[0] != len(_get(cand, "cells.ids")):
            findings.append("Candidate artifact rows do not match recorded candidate cells.")
    elif kind == "cohort_to_cohort":
        if ref_kind and cand_kind and ref_kind != cand_kind:
            findings.append("Artifact kinds differ across cohorts for the named operation.")
        # Expression width is each cohort's own gene panel, checked
        # against that panel above. Different panels are a gene
        # vocabulary question, not an artifact defect. Fixed width
        # representations must match to be comparable.
        if (ref_kind in ("embedding", "probabilities")
                and isinstance(ref_shape, list)
                and isinstance(cand_shape, list)
                and len(ref_shape) == 2 and len(cand_shape) == 2
                and ref_shape[1] != cand_shape[1]):
            findings.append("Artifact widths differ across cohorts, so the recorded representation is not comparable.")
    elif operation == "saved_probability_reuse":
        if ref_kind and cand_kind and (ref_kind != "probabilities" or cand_kind != "probabilities"):
            findings.append("Saved probability reuse requires probability artifacts on both sides.")
        if isinstance(ref_shape, list) and isinstance(cand_shape, list) and ref_shape != cand_shape:
            findings.append("Probability shapes differ, so saved probability reuse is invalid.")
    else:
        if ref_kind and cand_kind and (ref_kind != "embedding" or cand_kind != "embedding"):
            findings.append("Direct embedding comparison requires embedding artifacts on both sides.")
        if isinstance(ref_shape, list) and isinstance(cand_shape, list) and ref_shape != cand_shape:
            findings.append("Embedding shapes differ, so direct geometry comparison is invalid.")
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


# Measured fields that can support each gate when the evidence is
# a structured gate or pretraining record. Manifest and build
# record evidence carry the recorded fields themselves and are
# bound against the manifest values instead.
GATE_EVIDENCE_FIELDS = {
    "manifest_completeness": {"cell_count", "donor_count",
                              "vocabulary_size", "accession_ids"},
    "cell_identity": {"cell_count", "donor_count"},
    "gene_vocabulary": {"vocabulary_size", "gene_set"},
    "input_scale": {"cell_count", "vocabulary_size"},
    "checkpoint": {"checkpoint_sha256", "checkpoint_id",
                   "embedding_dimension", "vocabulary_size"},
    "truncation": {"truncated_cells", "total_cells",
                   "label_flip_cells", "sequence_limit", "cell_count"},
    "label_compatibility": {"label_set", "label_count"},
    "label_rejection": {"label_set", "label_count", "cell_count"},
    "donor_leakage": {"donor_count", "cell_count"},
    "pretraining_overlap": {"accession_ids", "overlap_level",
                            "checkpoint_sha256"},
    "batch_confounders": {"donor_count", "cell_count", "label_set"},
    "stability": {"replicates", "label_flip_cells", "cell_count"},
    "artifact_compatibility": {"cell_count", "vocabulary_size",
                               "embedding_dimension"},
}


def _display_ref(ref: str) -> str:
    return Path(ref).name if Path(ref).is_absolute() else ref


def _evidence_for_manifests(
    reference: Mapping[str, Any],
    candidate: Mapping[str, Any],
    *,
    evidence_base: str | Path | Sequence[str | Path] | None,
    extra_records: Sequence[Mapping[str, Any]] = (),
    trust_framework_computed_digests: bool = False,
    now: str | None = None,
    bound_claims: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    refs: list[str] = []
    manifests = {"reference": reference, "candidate": candidate}
    measured_by_side = {
        side: manifest_measured_values(manifest)
        for side, manifest in manifests.items()}
    # Which sides claim each reference. Evidence claimed by both
    # sides must measure values matching both manifests. Evidence
    # claimed by one side is bound to that side only.
    claimed_sides: dict[str, set[str]] = {}
    for side, manifest in manifests.items():
        claimed: set[str] = set()
        for ref in manifest.get("evidence_refs", []) if isinstance(manifest.get("evidence_refs"), list) else []:
            claimed.add(str(ref))
        gate_evidence = manifest.get("gate_evidence")
        if isinstance(gate_evidence, Mapping):
            for values in gate_evidence.values():
                if isinstance(values, list):
                    claimed.update(str(ref) for ref in values)
        pretraining = manifest.get("pretraining_overlap")
        if isinstance(pretraining, Mapping) and isinstance(pretraining.get("evidence_refs"), list):
            for item in pretraining["evidence_refs"]:
                if isinstance(item, Mapping) and isinstance(item.get("ref"), str):
                    claimed.add(item["ref"])
        for record in manifest.get("evidence_provenance", []) if isinstance(manifest.get("evidence_provenance"), list) else []:
            if isinstance(record, Mapping) and isinstance(record.get("ref"), str):
                claimed.add(record["ref"])
        for ref in claimed:
            claimed_sides.setdefault(ref.strip(), set()).add(side)
    for side, manifest in manifests.items():
        provenance_refs = {
            str(record.get("ref")).strip()
            for record in manifest.get("evidence_provenance", [])
            if isinstance(manifest.get("evidence_provenance"), list)
            and isinstance(record, Mapping)
            and isinstance(record.get("ref"), str)}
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
                if isinstance(item, Mapping) and isinstance(item.get("ref"), str) and item["ref"].strip() not in provenance_refs:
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
                        "kind": "pretraining_overlap",
                    })
    for record in extra_records:
        if isinstance(record, Mapping):
            records.append(dict(record))
    bound: dict[str, Any] = {
        ref: [measured_by_side[side] for side in sorted(sides)]
        for ref, sides in claimed_sides.items()}
    # Extra records are bound by the caller where their side is
    # known, for example inspect manifests and supplied files.
    # Without a caller binding they are bound to both manifests,
    # so a supplied config or vocabulary still has to measure
    # values these manifests record.
    for record in extra_records:
        if isinstance(record, Mapping) and isinstance(record.get("ref"), str):
            ref = record["ref"].strip()
            if bound_claims and ref in bound_claims:
                bound[ref] = bound_claims[ref]
            elif ref not in bound:
                bound[ref] = [measured_by_side["reference"],
                              measured_by_side["candidate"]]
    return assess_evidence(
        records,
        refs=refs,
        evidence_base=evidence_base,
        trust_framework_computed_digests=trust_framework_computed_digests,
        now=now,
        bound_claims=bound,
    )

def _checkpoint_for_manifests(
    reference: Mapping[str, Any],
    candidate: Mapping[str, Any],
    kind: str = "same_cells",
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
                # A subset panel is not the checkpoint vocabulary.
                # Observed vocab size is the reference vocabulary for
                # cohort operations, not the candidate panel size.
                "vocab_size": (
                    len(reference_genes) if kind != "same_cells"
                    and isinstance(reference_genes, list) and reference_genes
                    else len(candidate_genes)
                    if isinstance(candidate_genes, list) and candidate_genes else None),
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
        allow_unmatched_genes=bool(_get(candidate, "genes.unmatched_policy")),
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
    evidence_base: str | Path | Sequence[str | Path] | None = None,
    *,
    generated_at: str | None = None,
    evidence_records: Sequence[Mapping[str, Any]] = (),
    evidence_bound_claims: Mapping[str, Any] | None = None,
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
    kind = operation_kind(operation)
    declared_checkpoint_status = (
        checkpoint_verification.get("status")
        if isinstance(checkpoint_verification, Mapping) else None)
    gates = [
        _manifest_gate(reference, candidate, kind),
        _identity_gate(reference, candidate, kind),
        _gene_gate(reference, candidate, kind),
        _input_scale_gate(reference, candidate),
        _checkpoint_gate(reference, candidate, operation, declared_checkpoint_status),
        _truncation_gate(reference, candidate, kind),
        _label_gate(reference, candidate, kind),
        _rejection_gate(reference, candidate, kind),
        _donor_gate(reference, candidate, kind),
        _pretraining_gate(reference, candidate, evidence_base, kind),
        _batch_gate(reference, candidate, kind),
        _stability_gate(reference, candidate, kind),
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
            by_side[side] = sorted(
                {_display_ref(str(value)) for value in values}) if isinstance(values, list) else []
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
        bound_claims=evidence_bound_claims,
    )
    # Structured gate evidence must measure a field the gate it
    # supports actually needs, on each side claiming it. A donor
    # count alone does not support the gene vocabulary gate.
    items_by_ref = {
        item.get("ref"): item for item in evidence.get("items", [])
        if isinstance(item, Mapping)}
    for gate in gates:
        if gate["result"] != "PASS":
            continue
        relevant = GATE_EVIDENCE_FIELDS.get(gate["gate"], set())
        lacking_binding = []
        for side in ("reference", "candidate"):
            # Unverified evidence already caps the overall result
            # at UNKNOWN. Downgrading the gate itself is for
            # verified evidence that measures the wrong fields.
            supported = True
            verified_structured = False
            for ref in gate["evidence_refs_by_side"].get(side, []):
                item = items_by_ref.get(_display_ref(ref))
                if not item or item.get("status") != "VERIFIED":
                    continue
                content = item.get("content_check") or {}
                kind = content.get("kind") or (
                    (item.get("provenance") or {}).get("kind"))
                if kind in ("manifest", "build_record",
                            "checkpoint_config", "vocabulary",
                            "checkpoint_vocabulary",
                            "label_definitions", "gene_mapping",
                            "checkpoint_file"):
                    verified_structured = False
                    supported = True
                    break
                verified_structured = True
                if relevant & set(content.get("cross_checked_fields", [])):
                    supported = True
                    break
                supported = False
            if verified_structured and not supported:
                lacking_binding.append(side)
        if lacking_binding:
            gate["result"] = "UNKNOWN"
            gate["findings"] = gate["findings"] + [
                "Gate evidence does not measure a field this gate "
                "needs on both sides, so PASS is blocked. Evidence "
                "measuring unrelated values cannot support a gate."]
            gate["missing_information"] = sorted(set(
                gate["missing_information"]
                + [f"{side}.gate_evidence.{gate['gate']}.measured_fields"
                   for side in lacking_binding]))
            if not gate["corrective_actions"]:
                gate["corrective_actions"] = [
                    "Supply structured evidence measuring the fields "
                    "this gate judges, with claims matching the "
                    "manifest on each side."]
            gate["reason_codes"] = _gate_reason_codes(gate)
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
        else _checkpoint_for_manifests(reference, candidate, kind)
    )
    results = Counter(gate["result"] for gate in gates)
    gate_overall = "FAIL" if results["FAIL"] else "UNKNOWN" if results["UNKNOWN"] else "PASS"
    overall = gate_overall
    disposition_codes: list[str] = []
    joint_harm = _joint_harm_fractions(reference, candidate, kind)
    joint_budget_exceeded = bool(joint_harm)
    if overall == "PASS" and joint_budget_exceeded:
        # Every gate passes alone, but the artifact sits near the
        # cap on several harm axes at once. That conjunction caps
        # the overall result at UNKNOWN.
        overall = "UNKNOWN"
        disposition_codes.append("PASS_BLOCKED_BY_JOINT_HARM_BUDGET")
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
    if joint_budget_exceeded:
        warnings.append(
            "Joint harm budget exceeded. These harm, coverage loss, "
            "association or prevalence terms sit near their "
            "materiality caps at once. "
            + ", ".join(joint_harm)
            + ". Overall PASS is blocked until the combined burden "
            "is reduced or bounded by evidence.")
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
    # Iterative. A deeply nested untrusted report must not exhaust
    # the Python call stack during validation.
    stack = [value]
    while stack:
        item = stack.pop()
        if isinstance(item, Mapping):
            if key in item:
                return True
            stack.extend(item.values())
        elif isinstance(item, list):
            stack.extend(item)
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
            else "framework_generated"
            if item_bases == {"framework_generated"}
            else "self_reported" if "self_reported" in item_bases
            else "framework_generated" if "framework_generated" in item_bases
            else "none")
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
            if item.get("verification_basis") not in ("independent_recomputation", "framework_generated", "self_reported", "none"):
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
            "PASS_BLOCKED_BY_JOINT_HARM_BUDGET",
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
    """Render an untrusted string as plain Markdown text on one line.

    Control, format and surrogate characters are stripped, so a
    recorded string cannot carry a terminal escape sequence or a
    bidi override into a rendered report. Newlines collapse and
    Markdown punctuation is escaped.
    """
    text = unicodedata.normalize("NFKC", str(value))
    text = "".join(
        char for char in text
        if unicodedata.category(char) not in {"Cc", "Cf", "Cs"}
        or char in "\n\t")
    text = " ".join(text.split())
    for char in ("\\", "`", "*", "_", "[", "]", "<", ">", "|", "#"):
        text = text.replace(char, "\\" + char)
    return text


def _markdown_code(value: Any) -> str:
    """Machine code rendered plainly, anything else escaped as text."""
    text = str(value)
    if re.fullmatch(r"[A-Za-z0-9_]+", text):
        return text
    return _markdown_text(text)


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
            "Reason codes " + ", ".join(
                _markdown_code(code) for code in quality["reason_codes"]) + ".",
        ])
    # The top level report keys are a fixed schema contract, so
    # there is no top level pass_scope field. It rides inside
    # evidence_integrity in the JSON, and every rendered report
    # prints the qualifier section here so a PASS token never
    # travels without its scope.
    # The scope text is a fixed qualifier, never report supplied
    # text. Rendering a recorded pass_scope would let a crafted
    # report inject its own heading or markup into the export.
    lines.extend([
        "",
        "## Scope of PASS, VERIFIED, and COMPATIBLE",
        "",
        f"- {PASS_SCOPE}",
        f"- {VERIFIED_SCOPE}",
        f"- {COMPATIBLE_SCOPE}",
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
            lines.append("- Reason codes " + ", ".join(
                _markdown_code(code) for code in gate["reason_codes"]))
        if gate.get("details"):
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
                f"{item['verification_basis']} " + ", ".join(
                    _markdown_code(code) for code in item["reason_codes"])
            )
    checkpoint = report.get("checkpoint_compatibility") if isinstance(report.get("checkpoint_compatibility"), Mapping) else None
    if checkpoint is not None:
        lines.extend(["", "## Checkpoint compatibility", ""])
        lines.append(f"Status {checkpoint['status']}. Comparison basis {_markdown_text(checkpoint.get('comparison_basis') or 'UNKNOWN')}.")
        lines.append("Metadata existing alone is UNKNOWN. No downloads, untrusted code, or weights were used.")
        for check in checkpoint.get("checks", []):
            lines.append(
                f"- {_markdown_code(check['check'])} {check['outcome']} "
                + ", ".join(
                    _markdown_code(code) for code in check["reason_codes"]))
            for finding in check["findings"]:
                lines.append(f"  - {_markdown_text(finding)}")
    if quality is not None:
        lines.extend(["", "## Report quality", ""])
        lines.append("Critical failed gates " + (
            ", ".join(_markdown_code(gate)
                      for gate in quality['critical_failed_gates'])
            or 'none') + ".")
        lines.append("Critical unknown gates " + (
            ", ".join(_markdown_code(gate)
                      for gate in quality['critical_unknown_gates'])
            or 'none') + ".")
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
