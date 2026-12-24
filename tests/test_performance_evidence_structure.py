"""Structural guard for the performance evidence split.

performance_evidence.py is the public surface. The implementation
lives in private sibling modules split by concern. These tests keep
the facade complete, so existing imports keep working, and stop the
split modules from quietly growing back into one large file. The
validate module is the documented exception: validate_report is one
function with shared local state, and decomposing it by report
section is a separate change.
"""

import unittest
from pathlib import Path

from cellboundary import performance_evidence
from cellboundary import _performance_evidence_evaluate as evaluate_module
from cellboundary import _performance_evidence_validate as validate_module

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "src" / "cellboundary"

PRIVATE_MODULES = (
    "_performance_evidence_constants",
    "_performance_evidence_identifiers",
    "_performance_evidence_metrics",
    "_performance_evidence_gates",
    "_performance_evidence_evaluate",
    "_performance_evidence_validate",
)

# Every name the module defined before the split, public and private.
EXPECTED_NAMES = {
    "BOOTSTRAP_RESAMPLES", "BOOTSTRAP_SEED", "COMPARISON_EPSILON",
    "DEFINITIONS", "DISTINCTNESS_FLOOR", "ENGINE_VERSION",
    "HIGH_CONFIDENCE_BANDS", "INPUT_IDENTITY_FIELDS", "MAXIMUM_CLASSES",
    "MAXIMUM_DONORS", "MAXIMUM_IDENTIFIER_LENGTH",
    "MAXIMUM_MARGIN_OR_ECE_TOLERANCE", "MAXIMUM_PROBABILITY_ENTRIES",
    "MAXIMUM_RATIO_TOLERANCE", "MAXIMUM_ROWS",
    "MINIMUM_CELLS_PER_DONOR_FOR_PASS", "MINIMUM_DONORS_FOR_PASS",
    "RATIO_ABSOLUTE_FLOOR", "REQUIRED_RULE_FIELDS", "RESULTS",
    "ROW_SUM_TOLERANCE", "RULE_CONTEXT_FIELDS", "SCHEMA_VERSION",
    "UNAUTHENTICATED_FIELDS", "WARNINGS",
    "_HOMOGLYPH_FOLD", "_classwise_ece_equal_width", "_clean_identifier",
    "_distribution", "_expected_gates", "_fold_identifier",
    "_folded_unique", "_gate", "_is_number", "_materialize",
    "_method_metrics", "_paired_donor_difference", "_quantile",
    "_report", "_subgroup_loss_bounds", "_top_label_ece_equal_count",
    "_top_label_ece_equal_width", "_validate_probabilities",
    "_validate_rule_contents",
    "evaluate_performance_evidence", "validate_report",
}


class PerformanceEvidenceStructureTest(unittest.TestCase):
    def test_facade_reexports_every_pre_split_name(self):
        for name in EXPECTED_NAMES:
            self.assertTrue(hasattr(performance_evidence, name), name)

    def test_facade_entry_points_are_the_implementation(self):
        self.assertIs(
            performance_evidence.evaluate_performance_evidence,
            evaluate_module.evaluate_performance_evidence,
        )
        self.assertIs(
            performance_evidence.validate_report,
            validate_module.validate_report,
        )

    def test_facade_stays_a_facade(self):
        lines = (PACKAGE / "performance_evidence.py").read_text().splitlines()
        self.assertLess(len(lines), 120)

    def test_split_modules_stay_bounded(self):
        for name in PRIVATE_MODULES:
            lines = (PACKAGE / f"{name}.py").read_text().splitlines()
            if name.endswith("_validate"):
                # Documented exception, see module docstring. The cap
                # still stops unbounded growth before decomposition.
                self.assertLess(len(lines), 2300, name)
            else:
                self.assertLess(len(lines), 700, name)


if __name__ == "__main__":
    unittest.main()
