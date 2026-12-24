"""Baseline and calibration evidence gate for saved probability artifacts.

This companion gate does not change the thirteen gate Transfer Preflight
report. It answers a narrower question. Do saved candidate probabilities,
a saved baseline on identical rows, labels, donor identifiers and a decision
rule recorded before results support reuse under that rule.

PASS requires recorded evidence and bounded tolerances. Missing baseline evidence, missing donor
identifiers or missing calibration tolerances produce UNKNOWN. A post hoc
rule blocks PASS but does not hide descriptive FAIL. A materially worse donor mean with an interval below zero produces
FAIL. Calibration values are reported with exact definitions because Brier
and ECE variants are not interchangeable.

The implementation lives in private sibling modules, split by concern
without behaviour change: constants, identifiers, metrics, gates,
evaluate and validate. This module is the public surface and
re-exports every name it defined before the split, including the
private helpers the test suite imports, so existing imports keep
working unchanged.
"""

from __future__ import annotations

from cellboundary._performance_evidence_constants import (
    BOOTSTRAP_RESAMPLES,
    BOOTSTRAP_SEED,
    COMPARISON_EPSILON,
    DEFINITIONS,
    DISTINCTNESS_FLOOR,
    ENGINE_VERSION,
    HIGH_CONFIDENCE_BANDS,
    INPUT_IDENTITY_FIELDS,
    MAXIMUM_CLASSES,
    MAXIMUM_DONORS,
    MAXIMUM_IDENTIFIER_LENGTH,
    MAXIMUM_MARGIN_OR_ECE_TOLERANCE,
    MAXIMUM_PROBABILITY_ENTRIES,
    MAXIMUM_RATIO_TOLERANCE,
    MAXIMUM_ROWS,
    MINIMUM_CELLS_PER_DONOR_FOR_PASS,
    MINIMUM_DONORS_FOR_PASS,
    RATIO_ABSOLUTE_FLOOR,
    REQUIRED_RULE_FIELDS,
    RESULTS,
    ROW_SUM_TOLERANCE,
    RULE_CONTEXT_FIELDS,
    SCHEMA_VERSION,
    UNAUTHENTICATED_FIELDS,
    WARNINGS,
)
from cellboundary._performance_evidence_identifiers import (
    _HOMOGLYPH_FOLD,
    _clean_identifier,
    _fold_identifier,
    _folded_unique,
    _is_number,
    _materialize,
    _validate_probabilities,
)
from cellboundary._performance_evidence_metrics import (
    _classwise_ece_equal_width,
    _distribution,
    _method_metrics,
    _paired_donor_difference,
    _quantile,
    _subgroup_loss_bounds,
    _top_label_ece_equal_count,
    _top_label_ece_equal_width,
)
from cellboundary._performance_evidence_gates import (
    _expected_gates,
    _gate,
    _validate_rule_contents,
)
from cellboundary._performance_evidence_evaluate import (
    _report,
    evaluate_performance_evidence,
)
from cellboundary._performance_evidence_validate import (
    validate_report,
)
