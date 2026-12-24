"""Tests for scripts/gate_validity_registry.py and the protocol assets."""

from __future__ import annotations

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
PROTOCOL = ROOT / "docs" / "gate_validity_protocol.md"

spec = importlib.util.spec_from_file_location("gate_validity_registry", SCRIPT)
registry = importlib.util.module_from_spec(spec)
spec.loader.exec_module(registry)


def load_template() -> dict:
    return json.loads(TEMPLATE.read_text(encoding="utf-8"))


def refreeze(data: dict) -> dict:
    for pair in data["pairs"]:
        pair["verdict"]["freeze_hash"] = registry.verdict_freeze_hash(pair)
    return data


class GateValidityRegistryTests(unittest.TestCase):
    def test_template_is_labelled_and_rejected(self) -> None:
        data = load_template()
        self.assertIn("SYNTHETIC TEMPLATE", data["_template_notice"])
        errors = registry.validate_registry(data)
        self.assertTrue(any("Do not submit" in e for e in errors), errors)
        del data["_template_notice"]
        self.assertEqual(registry.validate_registry(data), [])

    def test_cli_validate_exit_codes(self) -> None:
        ok = subprocess.run(
            [sys.executable, str(SCRIPT), "validate", str(TEMPLATE)],
            capture_output=True,
            text=True,
        )
        self.assertEqual(ok.returncode, 10, ok.stdout + ok.stderr)
        self.assertIn("Do not submit", ok.stdout + ok.stderr)
        missing = subprocess.run(
            [sys.executable, str(SCRIPT), "validate", str(ROOT / "nope.json")],
            capture_output=True,
            text=True,
        )
        self.assertEqual(missing.returncode, 2)

    def test_outcome_before_verdict_rejected(self) -> None:
        data = load_template()
        data["pairs"][1]["outcome"]["measured_at"] = "2027-01-01T00:00:00+00:00"
        errors = registry.validate_registry(data)
        self.assertTrue(any("strictly after" in e for e in errors), errors)

    def test_edited_verdict_breaks_freeze_hash(self) -> None:
        data = load_template()
        data["pairs"][0]["verdict"]["gates"]["stability"] = "PASS"
        errors = registry.validate_registry(data)
        self.assertTrue(any("freeze_hash does not match" in e for e in errors), errors)

    def test_pass_cannot_conceal_unknown_gate(self) -> None:
        data = load_template()
        pair = data["pairs"][0]
        pair["verdict"]["overall"] = "PASS"
        pair["verdict"]["evidence_integrity"] = "VERIFIED"
        refreeze(data)
        errors = registry.validate_registry(data)
        self.assertTrue(any("inconsistent with gates" in e for e in errors), errors)

    def test_pass_requires_verified_evidence(self) -> None:
        data = load_template()
        pair = data["pairs"][1]
        pair["verdict"]["gates"]["donor_leakage"] = "PASS"
        pair["verdict"]["overall"] = "PASS"
        pair["verdict"]["evidence_integrity"] = "UNVERIFIED"
        refreeze(data)
        errors = registry.validate_registry(data)
        self.assertTrue(any("requires evidence_integrity" in e for e in errors), errors)

    def test_identity_strings_rejected(self) -> None:
        data = load_template()
        data["pairs"][0]["donor_ids"] = ["donor-1"]
        errors = registry.validate_registry(data)
        self.assertTrue(any("identity-bearing" in e for e in errors), errors)
        data = load_template()
        data["pairs"][0]["checkpoint_contract_id"] = "/home/user/cohort.h5ad"
        refreeze(data)
        errors = registry.validate_registry(data)
        self.assertTrue(any("hashes and enums only" in e for e in errors), errors)

    def test_missing_gate_and_duplicate_pair_rejected(self) -> None:
        data = load_template()
        del data["pairs"][0]["verdict"]["gates"]["stability"]
        data["pairs"][1]["pair_id"] = data["pairs"][0]["pair_id"]
        refreeze(data)
        errors = registry.validate_registry(data)
        self.assertTrue(any("exactly the 13" in e for e in errors), errors)
        self.assertTrue(any("duplicate pair_id" in e for e in errors), errors)

    def test_material_failure_must_match_threshold(self) -> None:
        data = load_template()
        data["pairs"][1]["outcome"]["material_failure"] = False
        errors = registry.validate_registry(data)
        self.assertTrue(any("material_failure inconsistent" in e for e in errors), errors)

    def test_degradation_arithmetic_checked(self) -> None:
        data = load_template()
        data["pairs"][1]["outcome"]["degradation"] = 0.01
        errors = registry.validate_registry(data)
        self.assertTrue(any("degradation must equal" in e for e in errors), errors)

    def test_cli_hash_verdict_round_trip(self) -> None:
        data = load_template()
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
                registry.verdict_freeze_hash(data["pairs"][0]),
            )

    def test_protocol_states_required_sections(self) -> None:
        text = PROTOCOL.read_text(encoding="utf-8")
        for required in (
            "Null hypothesis",
            "unit is one",
            "Residual bias",
            "freeze hash",
            "Material transfer failure",
            "Fisher's exact test",
            "Holm",
            "Falsification",
            "Stopping rules",
            "PBMC bias",
            "frozen artifacts",
            "preprints",
            "claims that CellBoundary's gates are valid predictors",
        ):
            self.assertIn(required, text)


if __name__ == "__main__":
    unittest.main()
