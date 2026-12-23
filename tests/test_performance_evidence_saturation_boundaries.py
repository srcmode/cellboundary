import copy
import json
import subprocess
import sys
import tempfile
import unicodedata
import unittest
from pathlib import Path

from cellboundary.performance_evidence import evaluate_performance_evidence, validate_report
from tests.test_performance_evidence import rule


class SaturationBoundariesTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{i // 20}" for i in range(200)]
        self.cells = [f"cell-{i}" for i in range(200)]
        self.classes = ["a", "b"]
        self.good = [[0.9, 0.1] if y == 0 else [0.1, 0.9] for y in self.labels]
        self.base = [[0.8, 0.2] if y == 0 else [0.2, 0.8] for y in self.labels]

    def ev(self, cand=None, base=None, r=None, labels=None, donors=None, classes=None, cells=None, refs=("ref",)):
        return evaluate_performance_evidence(
            self.good if cand is None else cand,
            self.base if base is None else base,
            self.labels if labels is None else labels,
            self.donors if donors is None else donors,
            self.classes if classes is None else classes,
            rule() if r is None else r,
            refs,
            cell_ids=self.cells if cells is None else cells,
        )

    def test_saturation_09899_fails(self):
        # 90 percent correct at 0.9899 confidence
        cand = []
        for i, y in enumerate(self.labels):
            pred = y if i % 10 else 1 - y
            row = [0.0101, 0.0101]
            row[pred] = 0.9899
            cand.append(row)
        r = rule(maximum_confidence_at_least_0_999_error_rate=0.01)
        self.assertEqual(self.ev(cand=cand, base=cand, r=r)["gates"][1]["result"], "FAIL")

    def test_useless_20_class_fails_usefulness(self):
        labels, donors, cells, cand = [], [], [], []
        for d in range(10):
            for c in range(20):
                for k in range(10):
                    labels.append(c); donors.append(f"d{d}"); cells.append(f"c{len(labels)}")
                    row = [0.9 / 19] * 20
                    row[c if k == 0 else (c + 1) % 20] = 0.1
                    cand.append(row)
        r = rule(material_accuracy_margin=0.1, maximum_log_loss_ratio_vs_baseline=2.0,
                 maximum_brier_ratio_vs_baseline=2.0, minimum_balanced_accuracy=0.1,
                 minimum_per_class_recall=0.1, minimum_class_support=5)
        rep = self.ev(cand=cand, base=cand, r=r, labels=labels, donors=donors,
                      classes=[f"k{i}" for i in range(20)], cells=cells)
        self.assertEqual(rep["overall_disposition"], "FAIL")

    def test_boundary_stacking_blocked(self):
        labels, donors, cells, cand, base = [], [], [], [], []
        for d in range(10):
            for i in range(20):
                y = i % 2; labels.append(y); donors.append(f"d{d}"); cells.append(f"c{len(labels)}")
                cand_correct = i < 18 if d < 9 else True
                base_correct = True if d < 9 else i < 2
                for arr, ok, conf in ((cand, cand_correct, 0.9), (base, base_correct, 0.8)):
                    pred = y if ok else 1 - y
                    row = [1 - conf, 1 - conf]; row[pred] = conf; arr.append(row)
        rep = self.ev(cand=cand, base=base, r=rule(material_accuracy_margin=0.1),
                      labels=labels, donors=donors, cells=cells)
        self.assertNotEqual(rep["gates"][0]["result"], "PASS")

    def test_ratio_dust_and_both_zero_pass(self):
        cand = [[1 - 2e-9, 2e-9] if y == 0 else [2e-9, 1 - 2e-9] for y in self.labels]
        base = [[1 - 1e-9, 1e-9] if y == 0 else [1e-9, 1 - 1e-9] for y in self.labels]
        self.assertEqual(self.ev(cand=cand, base=base)["gates"][1]["result"], "PASS")

    def test_ece_equality_epsilon(self):
        cand = []
        for i, y in enumerate(self.labels):
            pred = y if i % 10 < 7 else 1 - y
            row = [0.2, 0.2]; row[pred] = 0.8; cand.append(row)
        self.assertNotEqual(self.ev(cand=cand, base=cand)["gates"][1]["result"], "FAIL")

    def test_missing_masks_malformed_raises(self):
        with self.assertRaises(ValueError):
            evaluate_performance_evidence([[2, 2]], None, "bad", None, 123,
                                          {"unknown": 1}, cell_ids=None)

    def test_unicode_donor_rejected(self):
        donors = list(self.donors)
        donors[0] = unicodedata.normalize("NFD", "donor-é")
        with self.assertRaises(ValueError):
            self.ev(donors=donors)

    def test_validator_fabricated_pass_and_alias(self):
        rep = self.ev()
        self.assertEqual(validate_report(rep), [])
        fake = copy.deepcopy(rep); fake["metrics"] = {}; fake["decision_rule"] = {}; fake["input_identity"] = {}
        self.assertTrue(validate_report(fake))
        r = rule(); rep2 = self.ev(r=r); r["evidence_refs"].append("later")
        self.assertNotIn("later", rep2["decision_rule"]["evidence_refs"])
        tampered = copy.deepcopy(rep); tampered["warnings"] = []
        self.assertTrue(validate_report(tampered))

    def test_top_level_refs_satisfy(self):
        r = rule(); del r["evidence_refs"]
        self.assertEqual(self.ev(r=r)["overall_disposition"], "PASS")

    def test_cli_wrong_types_and_huge_int_exit2(self):
        bundle = {"candidate_probabilities": self.good, "baseline_probabilities": self.base,
                  "labels": self.labels, "donor_ids": self.donors, "classes": {"a": 1, "b": 2},
                  "decision_rule": rule(), "evidence_refs": ["x"], "cell_ids": self.cells}
        with tempfile.TemporaryDirectory() as td:
            inp = Path(td) / "in.json"; out = Path(td) / "out.json"
            inp.write_text(json.dumps(bundle))
            proc = subprocess.run([sys.executable, "scripts/performance_evidence.py",
                                   "--input", str(inp), "--json-out", str(out)],
                                  capture_output=True, text=True,
                                  env={"PYTHONPATH": "src", "PATH": "/usr/bin:/bin"})
            self.assertEqual(proc.returncode, 2, proc.stderr)
            bundle["classes"] = self.classes
            bundle["candidate_probabilities"] = [[10**400, 0]] * 200
            inp.write_text(json.dumps(bundle))
            proc = subprocess.run([sys.executable, "scripts/performance_evidence.py",
                                   "--input", str(inp), "--json-out", str(out)],
                                  capture_output=True, text=True,
                                  env={"PYTHONPATH": "src", "PATH": "/usr/bin:/bin"})
            self.assertEqual(proc.returncode, 2, proc.stderr)


if __name__ == "__main__":
    unittest.main()
