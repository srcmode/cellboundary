import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from cellboundary.performance_evidence import evaluate_performance_evidence, validate_report
from tests.test_performance_evidence import rule

ROOT = Path(__file__).resolve().parents[1]


class UnknownFieldsTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{i // 20}" for i in range(200)]
        self.cells = [f"cell-{i}" for i in range(200)]
        self.good = [[0.9, 0.1] if y == 0 else [0.1, 0.9] for y in self.labels]
        self.base = [[0.8, 0.2] if y == 0 else [0.2, 0.8] for y in self.labels]

    def ev(self, candidate=None, decision_rule=None, donors=None, labels=None, cells=None):
        return evaluate_performance_evidence(
            self.good if candidate is None else candidate,
            self.base,
            self.labels if labels is None else labels,
            self.donors if donors is None else donors,
            ["a", "b"],
            rule() if decision_rule is None else decision_rule,
            cell_ids=self.cells if cells is None else cells,
        )

    def test_unknown_rule_field_rejected(self):
        with self.assertRaises(ValueError):
            self.ev(decision_rule=rule(extra={"x": 1}))

    def test_vacuous_minimum_rejected(self):
        with self.assertRaises(ValueError):
            self.ev(decision_rule=rule(minimum_balanced_accuracy=0))

    def test_validate_report(self):
        self.assertEqual(validate_report(self.ev()), [])
        bad = self.ev(); bad["overall_disposition"] = "FAIL"
        self.assertTrue(validate_report(bad))

    def test_tiny_donor_material_fail_is_descriptive(self):
        labels = [0, 1] * 10
        bad = [[0.1, 0.9] if y == 0 else [0.9, 0.1] for y in labels]
        report = evaluate_performance_evidence(
            bad, [[0.8, 0.2] if y == 0 else [0.2, 0.8] for y in labels],
            labels, ["d1"] * 10 + ["d2"] * 10, ["a", "b"], rule(),
            cell_ids=[f"c{i}" for i in range(20)],
        )
        self.assertEqual(report["gates"][0]["result"], "FAIL")
        self.assertTrue(any("descriptive only" in f for f in report["gates"][0]["findings"]))

    def test_cli_unknown_and_no_overwrite_and_duplicate_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            inp = tmp / "in.json"; out = tmp / "out.json"
            inp.write_text(json.dumps({"candidate_probabilities": None}))
            cmd = [sys.executable, str(ROOT / "scripts/performance_evidence.py"), "--input", str(inp), "--json-out", str(out)]
            env = {"PYTHONPATH": str(ROOT / "src"), "PATH": "/usr/bin:/bin"}
            run = subprocess.run(cmd, capture_output=True, text=True, env=env)
            self.assertEqual(run.returncode, 11, run.stderr)
            self.assertEqual(json.loads(out.read_text())["overall_disposition"], "UNKNOWN")
            self.assertEqual(validate_report(json.loads(out.read_text())), [])
            run2 = subprocess.run(cmd, capture_output=True, text=True, env=env)
            self.assertEqual(run2.returncode, 2)
            inp.write_text('{"labels": [], "labels": []}')
            run3 = subprocess.run(cmd, capture_output=True, text=True, env=env)
            self.assertEqual(run3.returncode, 2)

    def test_schema_file_matches_report_keys(self):
        schema = json.loads((ROOT / "schemas/performance_evidence_report_v1.schema.json").read_text())
        self.assertEqual(set(schema["required"]), set(self.ev().keys()))


if __name__ == "__main__":
    unittest.main()


class AuditProbeTests(unittest.TestCase):
    def test_missing_ratio_tolerance_cannot_fail(self):
        labels=[0,1]*100; donors=[f"d{i//20}" for i in range(200)]
        cand=[[0.95,0.05] if y==0 else [0.05,0.95] for y in labels]
        base=[[0.99,0.01] if y==0 else [0.01,0.99] for y in labels]
        r=rule(); del r["maximum_log_loss_ratio_vs_baseline"]; del r["maximum_brier_ratio_vs_baseline"]
        # loosen other tolerances so only ratio could fail
        r.update({k:0.1 for k in r if k.startswith("maximum_") and "ece" in k})
        report=evaluate_performance_evidence(cand,base,labels,donors,["a","b"],r,cell_ids=[f"c{i}" for i in range(200)])
        self.assertNotEqual(report["gates"][1]["result"],"FAIL")

    def test_donor_renaming_does_not_change_interval(self):
        labels=[0,1]*100
        cand=[[0.9,0.1] if y==0 else [0.1,0.9] for y in labels]
        base=[[0.8,0.2] if y==0 else [0.2,0.8] for y in labels]
        def run(prefix):
            donors=[f"{prefix}{i//20}" for i in range(200)]
            return evaluate_performance_evidence(cand,base,labels,donors,["a","b"],rule(),cell_ids=[f"c{i}" for i in range(200)])["metrics"]["paired_baseline_comparison"]["donor_bootstrap_95ci"]
        self.assertEqual(run("alpha-"),run("zzzzz-"))

    def test_saturation_cliff_gated(self):
        labels=[0]*180+[1]*20; donors=[f"d{i//20}" for i in range(200)]
        cand=[[0.9989,0.0011]]*200; base=cand
        report=evaluate_performance_evidence(cand,base,labels,donors,["a","b"],rule(maximum_confidence_at_least_0_999_error_rate=0.01),cell_ids=[f"c{i}" for i in range(200)])
        self.assertEqual(report["gates"][1]["result"],"FAIL")
