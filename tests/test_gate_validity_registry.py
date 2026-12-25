"""Tests for scripts/gate_validity_registry.py and the protocol assets."""

from __future__ import annotations

import copy
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "gate_validity_registry.py"
TEMPLATE = ROOT / "docs" / "gate_validity_pairs_template.json"
FRAME = ROOT / "docs" / "gate_validity_frame_template.json"
PROTOCOL = ROOT / "docs" / "gate_validity_protocol.md"
OUTCOME_SCRIPT = ROOT / "scripts" / "gate_validity_outcome.py"

spec = importlib.util.spec_from_file_location("gate_validity_registry", SCRIPT)
registry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(registry)


def load_template() -> dict:
    return json.loads(TEMPLATE.read_text(encoding="utf-8"))


def valid_registry() -> dict:
    data = load_template()
    del data["_template_notice"]
    return data


def refreeze(data: dict) -> dict:
    for pair in list(data["pairs"]) + list(data.get("external_pairs", [])):
        pair["verdict"]["freeze_hash"] = registry.verdict_freeze_hash(
            pair, data["protocol_hash"], data["frame"]["frame_hash"], data
        )
        outcome = pair.get("outcome")
        if isinstance(outcome, dict):
            outcome["verdict_freeze_hash"] = pair["verdict"]["freeze_hash"]
            outcome["outcome_hash"] = registry.outcome_hash(outcome)
        if isinstance(pair.get("exclusion"), dict):
            pair["exclusion"]["exclusion_hash"] = registry.exclusion_hash(pair)
    return data


def frame_entries() -> list:
    return json.loads(FRAME.read_text(encoding="utf-8"))["frame_entries"]


def registry_with_outcome() -> dict:
    """Template pair GV-0002 with a registered protocol and outcome.

    GV-0002 is degradation PASS, optimism FAIL, documentation PASS.
    It is contaminated for the primary contrast, so it enters the
    exploratory optimism and documentation populations only. The
    diluted clean contrast gap is 0.09 at an overlap fraction of
    0.5, so the undiluted gap is 0.18 and material optimism is
    true even though the reference contrast alone would not
    define it.
    """
    data = valid_registry()
    data["registration"] = {
        "status": "registered",
        "registration_type": "osf_registries",
        "registered_at": "2026-12-20T12:00:00+00:00",
        "registration_proof_hash": "sha256:"
        + hashlib.sha256(b"synthetic registration").hexdigest(),
        "registration_identifier": "10.17605/OSF.IO/SYNTHETIC",
        "registration_url": "https://osf.io/synthetic",
        "deposit_bundle_hash": "sha256:"
        + hashlib.sha256(b"synthetic deposit bundle").hexdigest(),
        "deposited_artifacts": list(registry.DEPOSITED_ARTIFACTS),
    }
    pair = data["pairs"][1]
    outcome = {
        "measured_at": "2026-12-24T00:00:00+00:00",
        "metric": "donor_mean_macro_f1",
        "reference_method": "logistic_regression_cohort_features",
        "reference_feature_route": registry.REFERENCE_FEATURE_ROUTE,
        "reference_feature_count": 50,
        "reference_feature_names_hash": "sha256:" + hashlib.sha256(
            "\n".join(f"x_pc{index:02d}"
                      for index in range(1, 51)).encode()).hexdigest(),
        "embedding_dimension": None,
        "embedding_names_hash": None,
        "outcome_input_hash": "sha256:"
        + hashlib.sha256(b"synthetic outcome input").hexdigest(),
        "numeric_library_version": "numpy-1.26.4+scipy-1.11.4",
        "label_set_rule": "union_true_and_both_predictions_per_donor",
        "majority_label_set_rule": registry.MAJORITY_LABEL_SET_RULE,
        "paired_heldout_donors": True,
        "n_folds": 5,
        "n_donors": 24,
        "n_donors_removed_low_cells": 2,
        "min_cells_per_donor": 80,
        "n_cells_total": 2400,
        "n_classes": 8,
        "within_cohort_reference": 0.82,
        "transfer_performance": 0.89,
        "degradation": -0.07,
        "degradation_ci_low": -0.07,
        "degradation_ci_high": -0.07,
        "donor_reference_macro_f1": [0.82] * 24,
        "donor_transfer_macro_f1": [0.89] * 24,
        "donor_majority_macro_f1": [0.30] * 24,
        "material_failure": False,
        "transfer_advantage": 0.07,
        "clean_transfer_performance": 0.80,
        "clean_n_donors": 12,
        "overlap_donor_fraction": 0.5,
        "overlap_transfer_performance": 0.98,
        "diluted_optimism_gap": 0.09,
        "optimism_gap": 0.18,
        "material_optimism": True,
        "majority_baseline_macro_f1": 0.30,
        "reference_near_chance": False,
        "reference_too_high": False,
        "reproducibility_failure": False,
        "rerun_overall": "FAIL",
        "rerun_gates_match": True,
        "rerun_evidence_hash_match": True,
        "rerun_report_hash": "sha256:"
        + hashlib.sha256(b"synthetic rerun").hexdigest(),
        "rerun_procedure_hash": "sha256:"
        + hashlib.sha256(b"synthetic rerun procedure").hexdigest(),
        "outcome_script_hash": data["outcome_script"]["script_hash"],
        "outcome_script_version": registry.OUTCOME_SCRIPT_VERSION,
        "verdict_freeze_hash": pair["verdict"]["freeze_hash"],
        "analysis_populations": {
            "degradation": False,
            "optimism": True,
            "documentation": True,
            "external_stage2": False,
        },
        "primary_analysis_set": False,
        "primary_overflow_reason": "not_primary_population",
        "outcome_hash": "sha256:" + "0" * 64,
    }
    outcome["outcome_hash"] = registry.outcome_hash(outcome)
    pair["outcome"] = outcome
    return data


def errors_of(data: dict) -> list[str]:
    return registry.validate_registry(
        data, PROTOCOL.read_bytes(), OUTCOME_SCRIPT.read_bytes(),
        frame_entries())


class GateValidityRegistryTests(unittest.TestCase):
    def test_template_is_labelled_and_rejected(self) -> None:
        data = load_template()
        self.assertIn("SYNTHETIC TEMPLATE", data["_template_notice"])
        errors = errors_of(data)
        self.assertTrue(any("Do not submit" in e for e in errors), errors)
        self.assertEqual(errors_of(valid_registry()), [])

    def test_template_protocol_hash_matches_protocol_document(self) -> None:
        data = valid_registry()
        actual = "sha256:" + hashlib.sha256(PROTOCOL.read_bytes()).hexdigest()
        self.assertEqual(data["protocol_hash"], actual)
        self.assertEqual(errors_of(data), [])
        mutated = copy.deepcopy(data)
        mutated["protocol_hash"] = "sha256:" + hashlib.sha256(b"other").hexdigest()
        refreeze(mutated)
        errors = errors_of(mutated)
        self.assertTrue(
            any("does not match the protocol document" in e for e in errors),
            errors,
        )

    def test_cli_validate_exit_codes(self) -> None:
        rejected = subprocess.run(
            [sys.executable, str(SCRIPT), "validate", str(TEMPLATE),
             "--protocol", str(PROTOCOL),
             "--outcome-script", str(OUTCOME_SCRIPT),
             "--frame", str(FRAME)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(rejected.returncode, 10, rejected.stdout + rejected.stderr)
        self.assertIn("Do not submit", rejected.stdout + rejected.stderr)
        missing = subprocess.run(
            [sys.executable, str(SCRIPT), "validate", str(ROOT / "nope.json"),
             "--protocol", str(PROTOCOL),
             "--outcome-script", str(OUTCOME_SCRIPT),
             "--frame", str(FRAME)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(missing.returncode, 2)
        no_provenance = subprocess.run(
            [sys.executable, str(SCRIPT), "validate", str(TEMPLATE)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(no_provenance.returncode, 2)
        self.assertIn("provenance", no_provenance.stderr)

    def test_outcome_registry_is_valid(self) -> None:
        self.assertEqual(errors_of(registry_with_outcome()), [])

    def test_outcome_before_verdict_or_proof_rejected(self) -> None:
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["measured_at"] = "2026-12-22T00:30:00+00:00"
        data["pairs"][1]["outcome"]["outcome_hash"] = registry.outcome_hash(
            data["pairs"][1]["outcome"])
        errors = errors_of(data)
        self.assertTrue(any("after the external freeze proof" in e for e in errors), errors)
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["measured_at"] = "2026-12-21T00:00:00+00:00"
        data["pairs"][1]["outcome"]["outcome_hash"] = registry.outcome_hash(
            data["pairs"][1]["outcome"])
        errors = errors_of(data)
        self.assertTrue(any("strictly after" in e for e in errors), errors)

    def test_edited_verdict_breaks_freeze_hash(self) -> None:
        data = valid_registry()
        data["pairs"][0]["verdict"]["gates"]["stability"] = "PASS"
        errors = errors_of(data)
        self.assertTrue(any("freeze_hash does not match" in e for e in errors), errors)

    def test_pass_cannot_conceal_unknown_gate(self) -> None:
        data = valid_registry()
        pair = data["pairs"][0]
        pair["verdict"]["overall"] = "PASS"
        pair["verdict"]["evidence_integrity"] = "VERIFIED"
        pair["verdict"]["checkpoint_compatibility"] = "COMPATIBLE"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("inconsistent with" in e for e in errors), errors)

    def test_pass_requires_verified_evidence_and_compatible_checkpoint(self) -> None:
        for field, value in (
            ("evidence_integrity", "UNVERIFIED"),
            ("checkpoint_compatibility", "UNKNOWN"),
            ("checkpoint_compatibility", "INCOMPATIBLE"),
        ):
            data = valid_registry()
            pair = data["pairs"][2]
            pair["verdict"]["overall"] = "PASS"
            pair["verdict"][field] = value
            refreeze(data)
            errors = errors_of(data)
            self.assertTrue(
                any("inconsistent with" in e for e in errors), (field, value, errors)
            )

    def test_identity_strings_rejected(self) -> None:
        data = valid_registry()
        data["pairs"][0]["donor_ids"] = ["donor-1"]
        errors = errors_of(data)
        self.assertTrue(any("identity-bearing" in e for e in errors), errors)
        data = valid_registry()
        data["pairs"][0]["checkpoint_contract_id"] = "/home/user/cohort.h5ad"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("hashes and enums only" in e for e in errors), errors)

    def test_missing_gate_and_duplicate_pair_rejected(self) -> None:
        data = valid_registry()
        del data["pairs"][0]["verdict"]["gates"]["stability"]
        data["pairs"][1]["pair_id"] = data["pairs"][0]["pair_id"]
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("exactly the 13" in e for e in errors), errors)
        self.assertTrue(any("duplicate pair_id" in e for e in errors), errors)

    def test_material_flags_must_match_fixed_threshold(self) -> None:
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["material_failure"] = True
        errors = errors_of(data)
        self.assertTrue(any("material_failure inconsistent" in e for e in errors), errors)
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["material_optimism"] = False
        errors = errors_of(data)
        self.assertTrue(any("material_optimism must record" in e for e in errors), errors)

    def test_degradation_arithmetic_checked(self) -> None:
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["degradation"] = 0.01
        errors = errors_of(data)
        self.assertTrue(any("degradation must equal" in e for e in errors), errors)

    def test_cli_hash_verdict_round_trip(self) -> None:
        data = valid_registry()
        data["pairs"][0]["verdict"]["freeze_hash"] = "sha256:" + "0" * 64
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "registry.json"
            path.write_text(json.dumps(data), encoding="utf-8")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "hash-verdict", str(path), "GV-0001"],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(
                result.stdout.strip(),
                registry.verdict_freeze_hash(
                    data["pairs"][0],
                    data["protocol_hash"],
                    data["frame"]["frame_hash"],
                    data,
                ),
            )

    # Mutations the adversarial review showed were accepted before.

    def test_mutated_threshold_rejected(self) -> None:
        data = registry_with_outcome()
        data["materiality_threshold"] = 0.01
        data["pairs"][1]["outcome"]["material_failure"] = False
        errors = errors_of(data)
        self.assertTrue(any("fixed at 0.05" in e for e in errors), errors)

    def test_mutated_metric_and_reference_rejected(self) -> None:
        for field, value, fragment in (
            ("metric", "accuracy", "metric is fixed"),
            ("reference_method", "probe_on_artifact_representation",
             "reference_method is fixed"),
            ("label_set_rule", "full_vocabulary", "label_set_rule is fixed"),
            ("paired_heldout_donors", False, "paired_heldout_donors must be true"),
            ("n_folds", 1, "n_folds is fixed"),
        ):
            data = registry_with_outcome()
            data["pairs"][1]["outcome"][field] = value
            errors = errors_of(data)
            self.assertTrue(
                any(fragment in e for e in errors), (field, errors)
            )

    def test_out_of_range_performances_rejected(self) -> None:
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        outcome["within_cohort_reference"] = 2.0
        outcome["transfer_performance"] = 7.0
        outcome["degradation"] = -5.0
        errors = errors_of(data)
        self.assertTrue(any("must be a number in [0, 1]" in e for e in errors), errors)
        self.assertTrue(any("must be a number in [-1, 1]" in e for e in errors), errors)
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["degradation_ci_low"] = 0.5
        errors = errors_of(data)
        self.assertTrue(any("must not exceed" in e for e in errors), errors)

    def test_minimum_donors_cells_and_classes_enforced(self) -> None:
        for field, value, fragment in (
            ("n_donors", 1, "between 20 and 500"),
            ("n_donors", 19, "between 20 and 500"),
            ("n_donors", 100000, "between 20 and 500"),
            ("min_cells_per_donor", 20, "between 50 and 100000"),
            ("n_classes", 1, "between 2 and 100"),
            ("n_classes", 10000, "between 2 and 100"),
        ):
            data = registry_with_outcome()
            data["pairs"][1]["outcome"][field] = value
            errors = errors_of(data)
            self.assertTrue(any(fragment in e for e in errors), (field, value, errors))

    def test_unknown_fields_rejected_at_every_level(self) -> None:
        mutations = []
        data = valid_registry()
        data["exclusion_note"] = "dropped"
        mutations.append(data)
        data = valid_registry()
        data["pairs"][0]["excluded_because_inconvenient"] = True
        mutations.append(data)
        data = valid_registry()
        data["pairs"][0]["verdict"]["analyst_note"] = "looks_fine"
        mutations.append(data)
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["accuracy"] = 0.9
        mutations.append(data)
        data = valid_registry()
        data["frame"]["notes"] = "none"
        mutations.append(data)
        data = valid_registry()
        data["pairs"][0]["verdict"]["freeze_proof"]["url"] = "example"
        mutations.append(data)
        for mutated in mutations:
            errors = errors_of(mutated)
            self.assertTrue(any("unknown field" in e for e in errors), errors)

    def test_missing_protocol_fields_rejected(self) -> None:
        for path in (
            ("frame",),
            ("registration",),
            ("amendments",),
            ("evidence_policy",),
        ):
            data = valid_registry()
            del data[path[0]]
            errors = errors_of(data)
            self.assertTrue(
                any("missing required field" in e or "is required" in e
                    for e in errors),
                (path, errors),
            )
        for field in (
            "hash_order_rank",
            "tissue",
            "checkpoint_family",
            "as_found_overall",
            "exclusion",
        ):
            data = valid_registry()
            del data["pairs"][0][field]
            refreeze(data)
            errors = errors_of(data)
            self.assertTrue(
                any("missing required field" in e for e in errors), (field, errors)
            )
        for field in ("checkpoint_compatibility", "family_verdicts", "freeze_proof"):
            data = valid_registry()
            del data["pairs"][0]["verdict"][field]
            refreeze(data)
            errors = errors_of(data)
            self.assertTrue(
                any("missing required field" in e or "is required" in e
                    for e in errors),
                (field, errors),
            )

    def test_external_freeze_proof_required_and_checked(self) -> None:
        data = valid_registry()
        data["pairs"][0]["verdict"]["freeze_proof"] = None
        errors = errors_of(data)
        self.assertTrue(any("freeze_proof object is required" in e for e in errors), errors)
        data = valid_registry()
        data["pairs"][0]["verdict"]["freeze_proof"]["proof_hash"] = "not-a-commit"
        errors = errors_of(data)
        self.assertTrue(any("commit hash" in e for e in errors), errors)
        data = valid_registry()
        data["pairs"][0]["verdict"]["freeze_proof"]["proof_type"] = "screenshot"
        errors = errors_of(data)
        self.assertTrue(any("proof_type must be" in e for e in errors), errors)
        data = valid_registry()
        data["pairs"][0]["verdict"]["freeze_proof"]["proof_at"] = (
            "2026-12-20T00:00:00+00:00"
        )
        errors = errors_of(data)
        self.assertTrue(any("predates the verdict" in e for e in errors), errors)

    def test_empty_pairs_and_placeholder_hashes_rejected(self) -> None:
        data = valid_registry()
        data["pairs"] = []
        errors = errors_of(data)
        self.assertTrue(any("must not be empty" in e for e in errors), errors)
        data = valid_registry()
        data["protocol_hash"] = "sha256:" + "0" * 64
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("placeholder" in e for e in errors), errors)

    def test_evidence_completion_must_cover_all_pairs(self) -> None:
        data = valid_registry()
        data["pairs"][0]["evidence_completion"] = False
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("true for every pair" in e for e in errors), errors)
        data = valid_registry()
        data["evidence_policy"] = "complete_half"
        errors = errors_of(data)
        self.assertTrue(any("evidence_policy must be" in e for e in errors), errors)

    def test_family_verdicts_derived_not_asserted(self) -> None:
        data = valid_registry()
        # GV-0002 fails donor_leakage. That is an optimism FAIL, and
        # must not be recorded as a degradation FAIL.
        self.assertEqual(
            data["pairs"][1]["verdict"]["family_verdicts"],
            {"degradation": "PASS", "optimism": "FAIL", "documentation": "PASS"},
        )
        data["pairs"][1]["verdict"]["family_verdicts"]["degradation"] = "FAIL"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("family_verdicts do not match" in e for e in errors), errors)

    def test_gate_families_partition_all_gates(self) -> None:
        members = [g for family in registry.GATE_FAMILIES.values() for g in family]
        self.assertEqual(sorted(members), sorted(registry.GATE_NAMES))
        self.assertEqual(
            set(registry.GATE_FAMILIES["optimism"]),
            {"donor_leakage", "pretraining_overlap"},
        )

    def test_analysis_populations_derived_not_asserted(self) -> None:
        data = registry_with_outcome()
        # Optimism FAIL pair must not enter the degradation population.
        data["pairs"][1]["outcome"]["analysis_populations"]["degradation"] = True
        errors = errors_of(data)
        self.assertTrue(any("analysis_populations do not match" in e for e in errors), errors)

    def test_near_chance_flag_recomputed(self) -> None:
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["reference_near_chance"] = True
        errors = errors_of(data)
        self.assertTrue(any("reference_near_chance inconsistent" in e for e in errors), errors)

    def test_outcome_rejected_while_not_registered(self) -> None:
        data = registry_with_outcome()
        data["registration"] = {
            "status": "prepared_not_registered",
            "registration_type": None,
            "registered_at": None,
            "registration_proof_hash": None,
            "registration_identifier": None,
            "registration_url": None,
            "deposit_bundle_hash": None,
            "deposited_artifacts": None,
        }
        errors = errors_of(data)
        self.assertTrue(any("not registered" in e for e in errors), errors)

    def test_future_timestamps_rejected(self) -> None:
        data = valid_registry()
        data["pairs"][0]["verdict"]["recorded_at"] = "2099-01-01T00:00:00+00:00"
        data["pairs"][0]["verdict"]["freeze_proof"]["proof_at"] = (
            "2099-01-01T01:00:00+00:00"
        )
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("in the future" in e for e in errors), errors)

    def test_rank_and_reuse_caps_checked(self) -> None:
        data = valid_registry()
        data["pairs"][1]["hash_order_rank"] = 1
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("duplicate hash_order_rank" in e for e in errors), errors)
        data = valid_registry()
        data["pairs"][1]["hash_order_rank"] = 999
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("exceeds frame.frame_size" in e for e in errors), errors)
        data = valid_registry()
        for rank in (3, 4, 5):
            extra = copy.deepcopy(data["pairs"][0])
            extra["pair_id"] = f"GV-000{rank}"
            extra["hash_order_rank"] = rank
            data["pairs"].append(extra)
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("caps reuse at 2" in e for e in errors), errors)

    def test_excluded_pair_must_have_no_outcome(self) -> None:
        data = registry_with_outcome()
        data["pairs"][1]["exclusion"] = {
            "reason": "outcome_not_measurable",
            "excluded_at": "2026-12-22T12:00:00+00:00",
            "stage": "after_verdict_before_outcome",
            "exclusion_hash": "sha256:" + "0" * 64,
        }
        data["pairs"][1]["exclusion"]["exclusion_hash"] = (
            registry.exclusion_hash(data["pairs"][1]))
        errors = errors_of(data)
        self.assertTrue(any("must have no outcome" in e for e in errors), errors)

    def test_protocol_states_required_design(self) -> None:
        text = " ".join(PROTOCOL.read_text(encoding="utf-8").split())
        for required in (
            "prepared, not registered, not run",
            "Degradation family",
            "Optimism family",
            "Documentation family",
            "never pools opposite-signed families",
            "complete_all_pairs",
            "Every sampled pair receives the same complete evidence attempt",
            "union of the true labels",
            "identical held-out donors",
            "paired at donor level",
            "At least 20 eligible donors are required",
            "at least 50 cells",
            "One reference estimand",
            "logistic_regression_cohort_features",
            "23 per group",
            "0.74",
            "70 per group",
            "arithmetically backwards",
            "sits above all four numbers",
            "Supported.",
            "Not supported.",
            "Inconclusive.",
            "is none. The report gives",
            "Fisher's exact test" if "Fisher's exact test" in text else "Fisher exact test",
            "no Holm correction",
            "clean overall PASS",
            "first 23 pairs per",
            "overflow",
            "clean contrast",
            "dose band",
            "yield projection",
            "31% of the time",
            "format checked only",
            "PBMC bias",
            "Frozen artifacts only",
            "preprints",
            "claims that CellBoundary gates predict transfer failure",
            "no prospective result",
            "probability-ordering definition",
            "Newcombe method 10",
            "at most about 0.026",
            "design effect of 4.3",
            "cap of 6 pairs per contract per group",
            "scoped to the checkpoint contracts sampled",
            "supported with probability 0.420",
            "inconclusive 0.703",
            "inconclusive 0.470",
            "undiluted",
            "overlap fraction of at least 0.20",
            "selected_inconclusive",
            "unmeasurable FAIL rate",
            "verdict_flip_direction",
            "pass_to_fail",
            "degradation_severity_inputs",
            "2 to 4, 5 to 9, 10 to 19 and 20 or more classes",
            "log1p_hvg2000_pca50_v1",
            "x_pc01",
            "external_pairs",
            "external_stage2",
            "OSF Registries",
            "registration_identifier",
            "deposit_bundle_hash",
            "single_gate_incomplete_dose",
            "Feasibility is not established",
            "majority_label_set_rule",
            "proof_locator",
            "remote-tracking ref",
        ):
            self.assertIn(required, text)
        for banned in (
            "first half of pairs",
            "18–20 pairs per verdict group give about 80%",
            "between, or indistinguishable from, the PASS and FAIL rates",
        ):
            self.assertNotIn(banned, text)


class ReviewTwoDefectTests(unittest.TestCase):
    """Probes from the second statistics review, as regressions."""

    def test_provenance_inputs_required(self) -> None:
        errors = registry.validate_registry(valid_registry())
        self.assertTrue(any("provenance inputs required" in e
                            for e in errors), errors)

    def test_legacy_operations_and_invented_contract_rejected(self) -> None:
        for operation in ("same_cells", "cohort_to_cohort",
                          "checkpoint_to_cohort"):
            data = valid_registry()
            data["pairs"][0]["operation"] = operation
            refreeze(data)
            errors = errors_of(data)
            self.assertTrue(any("unknown operation" in e for e in errors),
                            (operation, errors))
        data = valid_registry()
        data["pairs"][0]["checkpoint_contract_id"] = "scgpt-invented"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("four contracts" in e for e in errors), errors)
        data = valid_registry()
        data["pairs"][0]["checkpoint_contract_id"] = "new-model-v1"
        data["pairs"][0]["checkpoint_family"] = "other_frozen_artifact"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("four contracts" in e for e in errors), errors)

    def test_cherry_picked_ranks_rejected(self) -> None:
        data = valid_registry()
        data["pairs"] = data["pairs"][:1]
        data["pairs"][0]["hash_order_rank"] = 71
        data["pairs"][0]["stratum_rank"] = 4
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("hash-order prefix" in e for e in errors),
                        errors)

    def test_quota_and_frame_tampering_rejected(self) -> None:
        data = valid_registry()
        data["frame"]["quotas"][0]["sample_quota"] = 0
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("sum to" in e for e in errors), errors)
        data = valid_registry()
        data["frame"]["frame_size"] = 999
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("frame_size" in e for e in errors), errors)
        entries = frame_entries()
        entries[0]["artifact_id"] = "synthetic-artifact-swapped"
        errors = registry.validate_registry(
            valid_registry(), PROTOCOL.read_bytes(),
            OUTCOME_SCRIPT.read_bytes(), entries)
        self.assertTrue(any("does not match the frame file" in e
                            for e in errors), errors)

    def test_interval_and_baseline_recomputed_from_donors(self) -> None:
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        outcome["degradation_ci_low"] = -1.0
        outcome["degradation_ci_high"] = -0.9
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        errors = errors_of(data)
        self.assertTrue(any("donor bootstrap recomputed" in e
                            for e in errors), errors)
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        outcome["majority_baseline_macro_f1"] = 0.0
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        errors = errors_of(data)
        self.assertTrue(any("does not equal the mean" in e
                            for e in errors), errors)

    def test_outcome_edit_breaks_outcome_hash(self) -> None:
        data = registry_with_outcome()
        data["pairs"][1]["outcome"]["transfer_performance"] = 0.50
        errors = errors_of(data)
        self.assertTrue(any("outcome_hash does not match" in e
                            for e in errors), errors)

    def test_clean_contrast_defines_material_optimism(self) -> None:
        # Transfer beats the reference, but the clean gap is small.
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        outcome["clean_transfer_performance"] = 0.88
        outcome["overlap_transfer_performance"] = 0.90
        outcome["diluted_optimism_gap"] = 0.01
        outcome["optimism_gap"] = 0.02
        outcome["material_optimism"] = True
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        errors = errors_of(data)
        self.assertTrue(any("material_optimism must record" in e
                            for e in errors), errors)
        # No clean subset means null, never false.
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        for field in ("clean_transfer_performance", "clean_n_donors",
                      "overlap_donor_fraction",
                      "overlap_transfer_performance",
                      "diluted_optimism_gap", "optimism_gap"):
            outcome[field] = None
        outcome["material_optimism"] = False
        outcome["analysis_populations"]["optimism"] = False
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        errors = errors_of(data)
        self.assertTrue(any("must all be null" in e for e in errors),
                        errors)

    def test_contaminated_pass_stays_out_of_primary(self) -> None:
        data = valid_registry()
        pair = data["pairs"][2]
        self.assertEqual(pair["verdict"]["overall"], "PASS")
        pair["verdict"]["gates"]["pretraining_overlap"] = "UNKNOWN"
        pair["verdict"]["family_verdicts"] = registry.family_verdicts(
            pair["verdict"]["gates"])
        pair["verdict"]["overall"] = "UNKNOWN"
        populations = registry.expected_populations(pair, {
            "reference_near_chance": False,
            "reference_too_high": False,
            "material_optimism": None,
        })
        self.assertFalse(populations["degradation"])
        pair["verdict"]["gates"]["pretraining_overlap"] = "PASS"
        pair["verdict"]["checkpoint_compatibility"] = "INCOMPATIBLE"
        pair["verdict"]["overall"] = "FAIL"
        populations = registry.expected_populations(pair, {
            "reference_near_chance": False,
            "reference_too_high": False,
            "material_optimism": None,
        })
        self.assertFalse(populations["degradation"])

    def test_dose_severity_and_band_derived(self) -> None:
        data = valid_registry()
        pair = data["pairs"][2]
        pair["verdict"]["gates"]["gene_vocabulary"] = "FAIL"
        pair["verdict"]["family_verdicts"] = registry.family_verdicts(
            pair["verdict"]["gates"])
        pair["verdict"]["overall"] = "FAIL"
        pair["verdict"]["degradation_severity"]["gene_vocabulary"] = 0.1
        pair["verdict"]["degradation_severity_inputs"][
            "gene_vocabulary"] = {
                "reference_coverage_fraction": 0.9,
                "marker_coverage_fraction": 0.95,
                "unresolved_mapping_fraction": 0.02,
            }
        pair["verdict"]["degradation_dose_band"] = "single_gate_high"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("dose_band does not match" in e
                            for e in errors), errors)
        data["pairs"][2]["verdict"]["degradation_severity"][
            "gene_vocabulary"] = 0
        data["pairs"][2]["verdict"]["degradation_dose_band"] = (
            "single_gate_low")
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any("recorded dose" in e for e in errors), errors)

    def test_as_found_settled_verdict_flip_is_logged_not_forbidden(
            self) -> None:
        # GV-0002 freezes FAIL. An as-found PASS flipping to FAIL
        # under completion is allowed when the direction is logged.
        data = valid_registry()
        data["pairs"][1]["as_found_overall"] = "PASS"
        data["pairs"][1]["verdict_flip_direction"] = "pass_to_fail"
        refreeze(data)
        self.assertEqual(errors_of(data), [])
        data["pairs"][1]["verdict_flip_direction"] = None
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(
            any("verdict_flip_direction must record" in e
                for e in errors), errors)

    def test_exclusion_timing_and_hash(self) -> None:
        data = valid_registry()
        pair = data["pairs"][0]
        pair["exclusion"] = {
            "reason": "privacy_problem",
            "excluded_at": "2026-12-25T00:00:00+00:00",
            "stage": "before_verdict",
            "exclusion_hash": "sha256:" + "0" * 64,
        }
        pair["exclusion"]["exclusion_hash"] = registry.exclusion_hash(pair)
        errors = errors_of(data)
        self.assertTrue(any("before verdict" in e for e in errors), errors)
        pair["exclusion"]["excluded_at"] = "2020-01-01T00:00:00+00:00"
        pair["exclusion"]["exclusion_hash"] = registry.exclusion_hash(pair)
        errors = errors_of(data)
        self.assertTrue(any("predates the frozen frame" in e
                            for e in errors), errors)

    def test_amendment_timing_chain_and_outcomes_seen(self) -> None:
        data = registry_with_outcome()
        data["amendments"] = [{
            "amendment_id": "AMD-0001",
            "recorded_at": "2020-01-01T00:00:00+00:00",
            "summary_hash": "sha256:"
            + hashlib.sha256(b"amendment").hexdigest(),
            "outcomes_seen_before": True,
            "previous_amendment_hash": None,
        }]
        errors = errors_of(data)
        self.assertTrue(any("predates" in e for e in errors), errors)
        data["amendments"][0]["recorded_at"] = "2026-12-25T00:00:00+00:00"
        data["amendments"][0]["outcomes_seen_before"] = False
        errors = errors_of(data)
        self.assertTrue(any("cannot be false" in e for e in errors),
                        errors)

    def test_primary_analysis_set_overflow_derived(self) -> None:
        pairs = []
        for index in range(30):
            pairs.append({
                "pair_id": f"GV-{index + 1:04d}",
                "hash_order_rank": index + 1,
                "checkpoint_contract_id": (
                    "scgpt-blood", "scgpt-human", "geneformer-v1-10m",
                    "geneformer-v2-104m")[index % 4],
                "artifact_hash": f"artifact-{index}",
                "cohort_hash": f"cohort-{index}",
                "verdict": {"overall": "PASS"},
                "outcome": {"analysis_populations": {
                    "degradation": True, "optimism": False,
                    "documentation": True}},
            })
        result = registry.expected_primary_analysis_set(pairs)
        included = [pid for pid, (inside, _reason) in result.items()
                    if inside]
        self.assertEqual(len(included), 23)
        self.assertEqual(result["GV-0024"], (False, "group_full"))
        self.assertEqual(result["GV-0030"], (False, "group_full"))

    def test_duplicate_json_keys_rejected_by_cli(self) -> None:
        text = TEMPLATE.read_text(encoding="utf-8")
        text = text.replace(
            '"materiality_threshold": 0.05',
            '"materiality_threshold": 0.99, "materiality_threshold": 0.05',
            1)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "registry.json"
            path.write_text(text, encoding="utf-8")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "validate", str(path),
                 "--protocol", str(PROTOCOL),
                 "--outcome-script", str(OUTCOME_SCRIPT),
                 "--frame", str(FRAME)],
                capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("duplicate JSON key", result.stderr)

    def test_git_proof_verified_against_repository(self) -> None:
        data = valid_registry()
        pair = data["pairs"][0]
        freeze = pair["verdict"]["freeze_hash"]
        other = data["pairs"][2]["verdict"]["freeze_proof"]
        other["proof_type"] = "timestamped_store"
        other["proof_hash"] = "sha256:" + hashlib.sha256(
            b"synthetic store proof").hexdigest()
        other["proof_locator"] = (
            "https://example.invalid/receipt/synthetic")
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp)
            def git(*args):
                return subprocess.run(
                    ["git", "-C", str(repo), *args],
                    capture_output=True, text=True, check=True)
            git("init", "-q")
            git("config", "user.email", "test@example.invalid")
            git("config", "user.name", "Test")
            (repo / "registry.json").write_text(freeze, encoding="utf-8")
            git("add", "registry.json")
            git("commit", "-q", "-m", "freeze")
            commit = git("rev-parse", "HEAD").stdout.strip()
            committed_at = git("show", "-s", "--format=%cI",
                               "HEAD").stdout.strip()
            pair["verdict"]["freeze_proof"] = {
                "proof_type": "git_commit",
                "proof_hash": commit,
                "proof_at": committed_at,
                "proof_locator":
                    f"https://example.invalid/commit/{commit}",
            }
            # A local commit alone is not public proof, however
            # its committer date is set.
            errors = registry.validate_registry(
                data, PROTOCOL.read_bytes(), OUTCOME_SCRIPT.read_bytes(),
                frame_entries(), str(repo))
            self.assertTrue(
                any("remote-tracking" in e for e in errors), errors)
            git("update-ref", "refs/remotes/origin/main", commit)
            errors = registry.validate_registry(
                data, PROTOCOL.read_bytes(), OUTCOME_SCRIPT.read_bytes(),
                frame_entries(), str(repo))
            self.assertFalse(
                any("git freeze proof" in e for e in errors), errors)
            pair["verdict"]["freeze_proof"]["proof_hash"] = "a" * 40
            pair["verdict"]["freeze_proof"]["proof_locator"] = (
                "https://example.invalid/commit/" + "a" * 40)
            errors = registry.validate_registry(
                data, PROTOCOL.read_bytes(), OUTCOME_SCRIPT.read_bytes(),
                frame_entries(), str(repo))
            self.assertTrue(
                any("does not exist" in e for e in errors), errors)


class ReviewThreeProtocolTests(unittest.TestCase):
    """Protocol holes from the third review, as regressions."""

    def test_contract_cap_is_six_per_group(self) -> None:
        self.assertEqual(registry.CONTRACT_CAP_PER_GROUP, 6)
        data = valid_registry()
        data["sampling_plan"]["contract_cap_per_group"] = 12
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(
            any("contract_cap_per_group is fixed at 6" in e
                for e in errors), errors)
        pairs = []
        for index in range(10):
            pairs.append({
                "pair_id": f"GV-{index + 1:04d}",
                "hash_order_rank": index + 1,
                "checkpoint_contract_id": "scgpt-blood",
                "artifact_hash": f"artifact-{index}",
                "cohort_hash": f"cohort-{index}",
                "verdict": {"overall": "PASS"},
                "outcome": {"analysis_populations": {
                    "degradation": True, "optimism": False,
                    "documentation": True}},
            })
        result = registry.expected_primary_analysis_set(pairs)
        included = [pid for pid, (inside, _r) in result.items() if inside]
        self.assertEqual(len(included), 6)
        self.assertEqual(result["GV-0007"], (False, "contract_cap"))

    def test_severity_recomputed_from_recorded_quantities(self) -> None:
        data = valid_registry()
        pair = data["pairs"][2]
        pair["verdict"]["gates"]["gene_vocabulary"] = "FAIL"
        pair["verdict"]["family_verdicts"] = registry.family_verdicts(
            pair["verdict"]["gates"])
        pair["verdict"]["overall"] = "FAIL"
        pair["verdict_flip_direction"] = "unknown_to_fail"
        pair["verdict"]["degradation_severity"]["gene_vocabulary"] = 0.5
        pair["verdict"]["degradation_severity_inputs"][
            "gene_vocabulary"] = {
                "reference_coverage_fraction": 0.9,
                "marker_coverage_fraction": 0.95,
                "unresolved_mapping_fraction": 0.02,
            }
        pair["verdict"]["degradation_dose_band"] = "single_gate_low"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(
            any("does not match the recorded manifest quantities" in e
                for e in errors), errors)
        pair["verdict"]["degradation_severity"]["gene_vocabulary"] = 0.1
        refreeze(data)
        self.assertEqual(errors_of(data), [])
        # No recorded quantity behind the FAIL means no checkable dose.
        pair["verdict"]["degradation_severity_inputs"][
            "gene_vocabulary"] = {
                "reference_coverage_fraction": None,
                "marker_coverage_fraction": None,
                "unresolved_mapping_fraction": None,
            }
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(
            any("cannot be recomputed" in e for e in errors), errors)

    def test_categorical_severity_inputs(self) -> None:
        self.assertEqual(
            registry.severity_from_inputs(
                "artifact_compatibility",
                {"operation_supported": False}), 1.0)
        self.assertEqual(
            registry.severity_from_inputs(
                "label_rejection",
                {"rejection_supported": False,
                 "accepted_error_rate": None,
                 "coverage_fraction": None}), 1.0)
        self.assertAlmostEqual(
            registry.severity_from_inputs(
                "label_rejection",
                {"rejection_supported": True,
                 "accepted_error_rate": 0.2,
                 "coverage_fraction": 0.9}), 0.2)

    def test_undiluted_gap_and_small_overlap_inconclusive(self) -> None:
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        outcome["optimism_gap"] = outcome["diluted_optimism_gap"]
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        errors = errors_of(data)
        self.assertTrue(
            any("undiluted overlap-minus-clean" in e for e in errors),
            errors)
        # Overlap of 2 of 24 donors is below the estimable floor.
        data = registry_with_outcome()
        outcome = data["pairs"][1]["outcome"]
        outcome["clean_n_donors"] = 22
        outcome["overlap_donor_fraction"] = 2 / 24
        outcome["clean_transfer_performance"] = 0.885
        outcome["diluted_optimism_gap"] = 0.005
        outcome["overlap_transfer_performance"] = 0.945
        outcome["optimism_gap"] = None
        outcome["material_optimism"] = None
        outcome["analysis_populations"]["optimism"] = False
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        self.assertEqual(errors_of(data), [])
        outcome["material_optimism"] = False
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        errors = errors_of(data)
        self.assertTrue(
            any("contrast inconclusive" in e for e in errors), errors)

    def test_unmeasurable_fail_report_derived_and_flagged(self) -> None:
        gates = {name: "PASS" for name in registry.GATE_NAMES}
        gates["truncation"] = "FAIL"

        def fail_pair(outcome=None, exclusion=None):
            return {
                "stratum": "public",
                "exclusion": exclusion,
                "outcome": outcome,
                "verdict": {
                    "overall": "FAIL",
                    "gates": dict(gates),
                    "checkpoint_compatibility": "COMPATIBLE",
                    "evidence_integrity": "VERIFIED",
                },
            }

        pairs = [fail_pair(outcome={}) for _ in range(3)]
        pairs.append(fail_pair(exclusion={
            "reason": "outcome_not_measurable"}))
        report = registry.unmeasurable_fail_report(pairs)
        self.assertEqual(report["sampled_primary_fail_pairs"], 4)
        self.assertEqual(report["unmeasurable_rate"], 0.25)
        self.assertEqual(report["primary_result_flag"], "clear")
        pairs.append(fail_pair(exclusion={
            "reason": "outcome_not_measurable"}))
        report = registry.unmeasurable_fail_report(pairs)
        self.assertEqual(report["primary_result_flag"],
                         "selected_inconclusive")
        data = valid_registry()
        data["unmeasurable_fail_report"][
            "unmeasurable_primary_fail_pairs"] = 3
        errors = errors_of(data)
        self.assertTrue(
            any("unmeasurable_fail_report does not match" in e
                for e in errors), errors)


class ReviewFourRegistryTests(unittest.TestCase):
    """External Stage 2, registration bundle, dose, feasibility."""

    def external_registry(self) -> dict:
        data = registry_with_outcome()
        pair = copy.deepcopy(data["pairs"][2])
        del pair["hash_order_rank"]
        del pair["stratum_rank"]
        pair["pair_id"] = "EXT-0001"
        pair["stratum"] = "external"
        pair["artifact_hash"] = "sha256:" + hashlib.sha256(
            b"synthetic external artifact").hexdigest()
        pair["cohort_hash"] = "sha256:" + hashlib.sha256(
            b"synthetic external cohort").hexdigest()
        outcome = copy.deepcopy(data["pairs"][1]["outcome"])
        outcome["analysis_populations"] = {
            "degradation": False, "optimism": False,
            "documentation": False, "external_stage2": True}
        outcome["primary_analysis_set"] = False
        outcome["primary_overflow_reason"] = "external_stage2"
        outcome["rerun_overall"] = "PASS"
        pair["outcome"] = outcome
        data["external_pairs"] = [pair]
        return refreeze(data)

    def test_external_pair_representable_and_excluded_primary(self):
        data = self.external_registry()
        self.assertEqual(errors_of(data), [])
        pair = data["external_pairs"][0]
        populations = registry.expected_populations(
            pair, pair["outcome"])
        self.assertFalse(populations["degradation"])
        self.assertFalse(populations["optimism"])
        self.assertFalse(populations["documentation"])
        self.assertTrue(populations["external_stage2"])
        primary = registry.expected_primary_analysis_set(
            data["pairs"] + data["external_pairs"])
        self.assertEqual(primary["EXT-0001"],
                         (False, "external_stage2"))
        report = registry.unmeasurable_fail_report(
            data["pairs"] + data["external_pairs"])
        self.assertEqual(report["sampled_primary_fail_pairs"], 0)

    def test_external_pair_in_stage1_list_rejected_and_cap(self):
        data = valid_registry()
        data["pairs"][2]["stratum"] = "external"
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(
            any("external_pairs" in e for e in errors), errors)
        data = self.external_registry()
        data["external_pairs"] = [
            copy.deepcopy(data["external_pairs"][0])
            for _ in range(21)]
        errors = errors_of(data)
        self.assertTrue(
            any("Stage 2 cap of 20" in e for e in errors), errors)

    def test_registration_fields_registrable_not_registered(self):
        data = valid_registry()
        self.assertEqual(
            data["registration"]["status"],
            "prepared_not_registered")
        self.assertIsNone(
            data["registration"]["registration_identifier"])
        self.assertEqual(errors_of(data), [])
        data["registration"]["registration_identifier"] = (
            "10.17605/OSF.IO/SYNTHETIC")
        errors = errors_of(data)
        self.assertTrue(any(
            "prepared_not_registered" in e for e in errors), errors)
        data = registry_with_outcome()
        data["registration"]["registration_type"] = "github"
        data["registration"]["registration_identifier"] = "synthetic"
        data["registration"]["deposited_artifacts"] = ["protocol"]
        errors = errors_of(data)
        self.assertTrue(any(
            "registration_type" in e for e in errors), errors)
        self.assertTrue(any(
            "registration_identifier" in e for e in errors), errors)
        self.assertTrue(any(
            "deposited_artifacts" in e for e in errors), errors)

    def test_dose_omission_cannot_make_low_band(self):
        gates = {gate: "PASS" for gate in registry.GATE_NAMES}
        gates["truncation"] = "FAIL"
        severity = {gate: 0 for gate in
                    registry.GATE_FAMILIES["degradation"]}
        severity["truncation"] = 0.1
        partial = {gate: None for gate in
                   registry.GATE_FAMILIES["degradation"]}
        partial["truncation"] = {
            "truncated_fraction": 0.1, "label_flip_fraction": None,
            "count_mass_lost_fraction": None,
            "marker_genes_lost_fraction": None}
        self.assertEqual(
            registry.dose_band_with_severity(
                gates, severity, partial),
            "single_gate_incomplete_dose")
        complete = copy.deepcopy(partial)
        complete["truncation"].update({
            "label_flip_fraction": 0.05,
            "count_mass_lost_fraction": 0.02,
            "marker_genes_lost_fraction": 0.01})
        self.assertEqual(
            registry.dose_band_with_severity(
                gates, severity, complete),
            "single_gate_low")
        severity["truncation"] = 0.6
        self.assertEqual(
            registry.dose_band_with_severity(
                gates, severity, partial),
            "single_gate_high")

    def test_feasibility_caps_enforced(self):
        data = valid_registry()
        data["sampling_plan"]["max_sampled_pairs"] = 201
        refreeze(data)
        errors = errors_of(data)
        self.assertTrue(any(
            "ceiling of 200" in e for e in errors), errors)
        entries = [entry for entry in frame_entries()
                   if entry["checkpoint_contract_id"]
                   != "geneformer-v2-104m"]
        errors = registry.validate_registry(
            valid_registry(), PROTOCOL.read_bytes(),
            OUTCOME_SCRIPT.read_bytes(), entries)
        self.assertTrue(any(
            "cannot fill the design" in e for e in errors), errors)

    def test_outcome_script_output_passes_validator(self):
        spec_outcome = importlib.util.spec_from_file_location(
            "gate_validity_outcome_roundtrip", OUTCOME_SCRIPT)
        outcome_module = importlib.util.module_from_spec(spec_outcome)
        spec_outcome.loader.exec_module(outcome_module)
        rows = []
        for donor in range(24):
            for cell in range(50):
                label = "A" if cell % 2 == 0 else "B"
                row = {"donor_id": f"donor-{donor:02d}",
                       "label": label,
                       "donor_clean": "1" if donor % 2 == 0 else "0",
                       "transfer_pred": label}
                for index in range(1, 51):
                    row[f"x_pc{index:02d}"] = (
                        "1.0" if index == 1 and label == "A"
                        else "-1.0" if index == 1 else "0.0")
                rows.append(row)
        core = outcome_module.measure(
            rows, "saved_probability_reuse",
            input_bytes=b"synthetic roundtrip input")
        data = registry_with_outcome()
        pair = data["pairs"][1]
        outcome = {
            "measured_at": "2026-12-24T00:00:00+00:00",
            **core,
            "reproducibility_failure": False,
            "rerun_overall": "FAIL",
            "rerun_gates_match": True,
            "rerun_evidence_hash_match": True,
            "rerun_report_hash": "sha256:" + hashlib.sha256(
                b"synthetic rerun").hexdigest(),
            "rerun_procedure_hash": "sha256:" + hashlib.sha256(
                b"synthetic rerun procedure").hexdigest(),
            "outcome_script_hash":
                data["outcome_script"]["script_hash"],
            "outcome_script_version": registry.OUTCOME_SCRIPT_VERSION,
            "verdict_freeze_hash": pair["verdict"]["freeze_hash"],
            "primary_analysis_set": False,
            "primary_overflow_reason": "not_primary_population",
            "outcome_hash": "sha256:" + "0" * 64,
        }
        outcome["analysis_populations"] = \
            registry.expected_populations(pair, outcome)
        outcome["outcome_hash"] = registry.outcome_hash(outcome)
        pair["outcome"] = outcome
        self.assertEqual(errors_of(data), [])


if __name__ == "__main__":
    unittest.main()
