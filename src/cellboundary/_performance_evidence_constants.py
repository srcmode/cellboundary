"""Constants and recorded definitions for the performance evidence gate.

Split out of performance_evidence.py without behaviour change. The
public module re-exports every name defined here."""

from __future__ import annotations


SCHEMA_VERSION = "1.0"
ENGINE_VERSION = "1.0"
RESULTS = ("PASS", "FAIL", "UNKNOWN")
ROW_SUM_TOLERANCE = 1e-6
BOOTSTRAP_RESAMPLES = 20000
BOOTSTRAP_SEED = 20261223
MINIMUM_DONORS_FOR_PASS = 10
MINIMUM_CELLS_PER_DONOR_FOR_PASS = 20
MAXIMUM_RATIO_TOLERANCE = 2.0
MAXIMUM_MARGIN_OR_ECE_TOLERANCE = 0.1
COMPARISON_EPSILON = 1e-12
# Absolute floor for log loss and Brier ratio checks. A candidate worse
# than baseline by at most this absolute amount does not fail on ratio
# alone under a tolerance at or above one, however large the ratio of
# two near zero values looks. A recorded improvement ratio below one
# still binds whenever candidate loss exceeds this floor.
RATIO_ABSOLUTE_FLOOR = 1e-4
HIGH_CONFIDENCE_BANDS = (0.8, 0.9, 0.95, 0.99)
UNAUTHENTICATED_FIELDS = ["warnings", "reproducibility"]
MAXIMUM_ROWS = 500000
MAXIMUM_DONORS = 2000
MAXIMUM_CLASSES = 200
MAXIMUM_PROBABILITY_ENTRIES = 1000000
MAXIMUM_IDENTIFIER_LENGTH = 256
# Mean absolute candidate minus baseline probability difference at or
# below this floor is a self comparison with numerical dust, not
# distinct baseline evidence.
DISTINCTNESS_FLOOR = 1e-4
WARNINGS = [
    "PASS is limited to the recorded decision rule and asserted identical cell identifiers.",
    "Calibration metrics do not prove biological validity.",
    "Scope is one candidate against one baseline. Familywise error across multiple candidates needs a separate recorded multiplicity rule.",
    "Recorded rule authenticity and evidence reference contents are not proved by this gate.",
    "No numerical trust score is produced.",
    "Reproducibility flags describe this gate function only and do not prove how caller probabilities were produced.",
    "The warnings and reproducibility fields are unauthenticated and are not covered by run_id.",
]
REQUIRED_RULE_FIELDS = (
    "material_accuracy_margin",
    "maximum_top_label_ece_equal_width_10",
    "maximum_classwise_ece_equal_width_10_macro",
    "maximum_log_loss_ratio_vs_baseline",
    "maximum_brier_ratio_vs_baseline",
    "maximum_confidence_exact_1_error_rate",
    "maximum_top_label_ece_equal_count_10",
    "maximum_classwise_ece_per_class",
    "maximum_donor_top_label_ece_q90",
    "maximum_donor_top_label_ece",
    "maximum_confidence_at_least_0_999_error_rate",
    "minimum_balanced_accuracy",
    "minimum_per_class_recall",
    "minimum_class_support",
    "rule_recorded_before_results",
    "candidate_id",
    "candidate_kind",
    "candidate_checkpoint_sha256",
    "baseline_id",
    "baseline_kind",
    "baseline_fairness_basis",
    "evaluation_design",
    "calibration_state",
    "claim_scope",
    "candidate_fit_excludes_evaluation_donor",
    "baseline_fit_excludes_evaluation_donor",
    "calibration_fit_excludes_evaluation_donor",
    "comparison_family_size",
    "multiplicity_rule",
)
RULE_CONTEXT_FIELDS = (
    "candidate_id",
    "candidate_kind",
    "baseline_id",
    "baseline_kind",
    "baseline_fairness_basis",
    "evaluation_design",
    "calibration_state",
    "claim_scope",
    "multiplicity_rule",
)
INPUT_IDENTITY_FIELDS = (
    "candidate_probabilities_sha256",
    "baseline_probabilities_sha256",
    "labels_sha256",
    "donor_ids_sha256",
    "cell_ids_sha256",
    "classes",
    "cells",
    "donors",
)

DEFINITIONS = {
    "log_loss_natural": "negative mean natural logarithm of true class probability",
    "brier_mean_sum_over_classes": "mean over cells of summed squared error over classes",
    "brier_mean_average_over_classes": "brier_mean_sum_over_classes divided by class count",
    "top_label_ece_equal_width_10": "ten equal width confidence bins from zero to one weighted by cell share with last bin including one and predicted label ties resolved to earliest class index",
    "top_label_ece_equal_count_10": "up to ten confidence groups targeting equal counts without splitting tied confidence",
    "classwise_ece_equal_width_10_macro": "macro mean over supported classes of ten equal width probability bins weighted by cell share with last bin including one",
    "donor_bootstrap": "percentile bootstrap over donors with recorded seed and resample count",
    "donor_top_label_ece_q90": "linear interpolation quantile at probability 0.9 over donor ECE values",
    "confidence_exact_1_error_rate": "errors divided by cells with maximum probability exactly one or zero when no such cells",
    "confidence_at_least_0_999_error_rate": "errors divided by cells with maximum probability at least 0.999 or zero when no such cells",
    "balanced_accuracy": "mean per class recall over supported classes", "donor_mean_accuracy": "unweighted mean of per donor accuracy", "pooled_cell_accuracy": "correct cells divided by all cells", "paired_donor_difference": "candidate minus baseline per donor accuracy then unweighted donor mean", "equal_count_grouping": "ascending confidence groups targeting total divided by ten cells without splitting tied confidence so groups can overshoot and fewer than ten groups can result", "equal_width_bin_edges": "bins are left closed right open at multiples of 0.1 except last bin includes 1.0",
    "per_class_recall": "correct cells divided by support for each class",
    "graded_high_confidence_bands": "for thresholds 0.8 0.9 0.95 0.99 the band error rate must not exceed one minus mean band confidence plus maximum_confidence_at_least_0_999_error_rate when that tolerance is recorded",
    "ratio_absolute_floor": "log loss and Brier ratio checks ignore absolute worsening at most 0.0001",
    "bootstrap_mc_margin_clearance": "baseline PASS requires bootstrap lower bound minus negative material margin to exceed twice the lower bound Monte Carlo standard error batch estimate",
    "donor_difference_q10": "linear interpolation quantile at probability 0.1 over per donor candidate minus baseline accuracy differences",
    "candidate_worse_than_margin_donor_share": "share of donors with difference at or below negative recorded material margin",
    "size_caps": "rows at most 500000 and donors at most 2000 and classes at most 200 and probability entries per array at most 1000000 and identifier length at most 256",
    "candidate_baseline_mean_absolute_probability_difference": "mean absolute candidate minus baseline probability over all cells and classes and baseline PASS requires it above the distinctness floor 0.0001",
    "candidate_baseline_mean_squared_probability_difference": "mean squared candidate minus baseline probability over all cells and classes",
    "per_donor_mean_absolute_probability_difference": "mean absolute candidate minus baseline probability over cells and classes within each hashed donor and pooled distinctness is the per donor cell weighted mean",
    "usefulness_floor": "balanced accuracy must reach chance plus one quarter of one minus chance",
    "detailed_calibration_bins": "equal count groups and classwise bins and per donor bins and per donor cells are recorded so donor and equal count and classwise ECE recompute from the report",
    "per_donor_log_loss": "mean natural log loss within each hashed donor or null when a true class probability is zero and pooled log loss is the per donor cell weighted mean when every donor value is finite",
    "donor_harm_guards": "share of donors worse than the margin below 0.05 and worst donor above negative min of 0.1 and max of 0.05 and five times the margin",
}
