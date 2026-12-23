import copy
import json
import math
import unittest
from pathlib import Path

from cellboundary.performance_evidence import (
    evaluate_performance_evidence,
    validate_report,
)
from tests.test_performance_evidence import rule

ROOT = Path(__file__).resolve().parents[1]


class GradedBandsTests(unittest.TestCase):
    def setUp(self):
        self.labels = [0, 1] * 100
        self.donors = [f"donor-{i // 20}" for i in range(200)]
        self.cells = [f"cell-{i}" for i in range(200)]
        self.classes = ["a", "b"]
        self.good = [[0.9, 0.1] if y == 0 else [0.1, 0.9] for y in self.labels]
        self.base = [[0.8, 0.2] if y == 0 else [0.2, 0.8] for y in self.labels]

    def ev(self, cand=None, base=None, r=None, labels=None, donors=None,
           classes=None, cells=None, refs=("ref",)):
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

    def band_candidate(self, confidence, error_every):
        cand = []
        for i, y in enumerate(self.labels):
            pred = y if i % error_every else 1 - y
            row = [1.0 - confidence, 1.0 - confidence]
            row[pred] = confidence
            cand.append(row)
        return cand

    # 1 graded saturation cliff
    def test_graded_band_09499_ten_percent_error_fails(self):
        cand = self.band_candidate(0.9499, 10)
        rep = self.ev(cand=cand, base=cand, r=rule(
            maximum_confidence_at_least_0_999_error_rate=0.01))
        self.assertEqual(rep["gates"][1]["result"], "FAIL")
        self.assertTrue(any(
            "Graded high confidence band at least 0.9" in f
            for f in rep["gates"][1]["findings"]))

    def test_graded_band_well_calibrated_095_passes(self):
        cand = self.band_candidate(0.95, 20)
        rep = self.ev(cand=cand, base=cand, r=rule(
            maximum_confidence_at_least_0_999_error_rate=0.01))
        self.assertEqual(rep["gates"][1]["result"], "PASS")

    def test_graded_bands_080_090_099_each_fail(self):
        cases = [(0.8499, 5), (0.8999, 5), (0.9949, 50)]
        for confidence, error_every in cases:
            with self.subTest(confidence=confidence):
                cand = self.band_candidate(confidence, error_every)
                rep = self.ev(cand=cand, base=cand, r=rule(
                    maximum_confidence_at_least_0_999_error_rate=0.01))
                self.assertEqual(rep["gates"][1]["result"], "FAIL")
                self.assertTrue(any(
                    "Graded high confidence band" in f
                    for f in rep["gates"][1]["findings"]))

    # 2 identifier hygiene
    def test_identifier_unicode_and_whitespace_rejected(self):
        bad_donors = [
            "donor-\u202e1",      # Cf bidi control
            "donor-\u200b1",      # Cf zero width space
            "donor\t1",           # Cc tab
            "donor\u00011",       # Cc
            "donor\u20281",       # Zl
            "donor\u20291",       # Zp
            "donor\u00a01",       # NBSP Zs
            "donor 1",            # internal space in row identifier
            " donor-1",           # padded
            "donor-\u0430",       # Cyrillic a homoglyph mixed with Latin
            "donor-\u03bf",       # Greek omicron mixed with Latin
        ]
        for bad in bad_donors:
            with self.subTest(bad=repr(bad)):
                donors = list(self.donors)
                donors[0] = bad
                with self.assertRaises(ValueError):
                    self.ev(donors=donors)

    def test_context_and_ref_and_candidate_baseline_identity_hygiene(self):
        for changes in (
            {"candidate_id": "fixture  candidate"},
            {"candidate_id": "fixture\u00a0candidate"},
            {"candidate_id": "fixture\tcandidate"},
            {"candidate_id": "fixture \u0430andidate"},
            {"candidate_id": "same", "baseline_id": "same"},
        ):
            with self.subTest(changes=changes):
                with self.assertRaises(ValueError):
                    self.ev(r=rule(**changes))
        with self.assertRaises(ValueError):
            self.ev(refs=(" padded ref",))
        with self.assertRaises(ValueError):
            self.ev(classes=["a\tb", "b"])

    # 3 present values validated before UNKNOWN missing
    def test_present_malformed_not_masked_by_missing(self):
        cases = [
            lambda: evaluate_performance_evidence(
                self.good, None, self.labels, self.donors, self.classes,
                rule(unknown_field=1), cell_ids=self.cells),
            lambda: evaluate_performance_evidence(
                None, self.base, self.labels, self.donors, self.classes,
                rule(material_accuracy_margin="wide"), cell_ids=self.cells),
            lambda: evaluate_performance_evidence(
                self.good, None, [0, 5] * 100, self.donors, self.classes,
                rule(), cell_ids=self.cells),
            lambda: evaluate_performance_evidence(
                None, self.base, self.labels, self.donors, self.classes,
                rule(), cell_ids=["dup"] * 200),
            lambda: evaluate_performance_evidence(
                self.good, None, self.labels, self.donors, ["a", "a"],
                rule(), cell_ids=self.cells),
            lambda: evaluate_performance_evidence(
                self.good, None, self.labels, self.donors[:-1],
                self.classes, rule(), cell_ids=self.cells),
            lambda: evaluate_performance_evidence(
                self.good, None, self.labels, self.donors,
                ["a", "b", "c"], rule(), cell_ids=self.cells),
            lambda: evaluate_performance_evidence(
                self.good, self.base[:-1], None, self.donors,
                self.classes, rule(), cell_ids=self.cells),
        ]
        for index, call in enumerate(cases):
            with self.subTest(case=index):
                with self.assertRaises(ValueError):
                    call()

    # 4 validator strictness and unauthenticated labelling
    def test_validator_pass_rejects_missing_refs_details_and_x_objects(self):
        rep = self.ev()
        self.assertEqual(rep["overall_disposition"], "PASS")
        self.assertEqual(validate_report(rep), [])
        self.assertEqual(rep["unauthenticated_fields"],
                         ["warnings", "reproducibility"])
        mutations = [
            lambda r: r.update(missing_information=["something"]),
            lambda r: r["gates"][0].update(missing_information=["x"]),
            lambda r: r["gates"][1].update(missing_information=["x"]),
            lambda r: r.update(evidence_refs=[]),
            lambda r: r["gates"][0].update(details={}),
            lambda r: r["gates"][1].pop("details"),
            lambda r: r["metrics"].update(candidate={}),
            lambda r: r["metrics"].update(baseline="nope"),
            lambda r: r["metrics"].update(paired_baseline_comparison={}),
            lambda r: r["metrics"].update(definitions={}),
            lambda r: r.update(decision_rule={"x": 1}),
            lambda r: r.update(input_identity={"x": 1}),
            lambda r: r.pop("unauthenticated_fields"),
            lambda r: r.update(unauthenticated_fields=[]),
        ]
        for index, mutate in enumerate(mutations):
            with self.subTest(mutation=index):
                fake = copy.deepcopy(rep)
                mutate(fake)
                self.assertTrue(validate_report(fake))

    def test_validator_reproducibility_constrained_and_labelled(self):
        rep = self.ev()
        for field, value in (
            ("bootstrap_seed", 1),
            ("bootstrap_resamples", 10),
            ("engine", "other"),
            ("foundation_inference_run", True),
            ("network_used", True),
        ):
            with self.subTest(field=field):
                fake = copy.deepcopy(rep)
                fake["reproducibility"][field] = value
                self.assertTrue(any(
                    "reproducibility" in e for e in validate_report(fake)))
        # This test pins warning text exactly. Rewording one fails
        # validation even though warnings stay unauthenticated by label.
        fake = copy.deepcopy(rep)
        fake["warnings"][0] = "A reworded warning."
        self.assertTrue(any(
            "warnings" in e for e in validate_report(fake)))

    # 5 and 6 PASS findings carry actuals
    def test_pass_findings_print_actuals_and_harm_guards(self):
        rep = self.ev()
        baseline_text = " ".join(rep["gates"][0]["findings"])
        for fragment in (
            "worst donor difference", "candidate worse donor share",
            "pooled cell accuracy difference", "bound -0.05",
            "bound 0.9", "Monte Carlo",
        ):
            self.assertIn(fragment, baseline_text)
        calibration_text = " ".join(rep["gates"][1]["findings"])
        for fragment in (
            "Balanced accuracy actual 1.0", "against chance 0.5",
            "minimum per class recall actual 1.0",
            "top label equal width ECE", "against tolerance 0.1",
            "Log loss candidate", "Brier candidate",
            "graded band error rates at least 0.8",
            "minimum class support actual 100",
            "ratio absolute floor 0.0001",
        ):
            self.assertIn(fragment, calibration_text)

    # 7 ratio absolute floor
    def test_ratio_absolute_floor_1e_minus_4(self):
        def rows(loss):
            p = math.exp(-loss)
            return [[p, 1 - p] if y == 0 else [1 - p, p]
                    for y in self.labels]
        rep = self.ev(cand=rows(2e-6), base=rows(1e-9))
        self.assertEqual(rep["gates"][1]["result"], "PASS")
        rep = self.ev(cand=rows(2e-4), base=rows(1e-9))
        self.assertEqual(rep["gates"][1]["result"], "FAIL")

    # 8 bootstrap Monte Carlo margin clearance
    def test_bootstrap_mc_clearance_blocks_pass(self):
        counts = [18, 19, 20, 19, 18, 20, 19, 18, 20, 19,
                  18, 19, 20, 18, 19, 20, 18, 19, 20, 19]
        labels, donors, cells, cand, base = [], [], [], [], []
        for d, count in enumerate(counts):
            for k in range(20):
                y = k % 2
                labels.append(y)
                donors.append(f"d{d}")
                cells.append(f"c{len(labels)}")
                for arr, ok, conf in ((cand, k < count, 0.9),
                                      (base, k < 19, 0.8)):
                    pred = y if ok else 1 - y
                    row = [1 - conf, 1 - conf]
                    row[pred] = conf
                    arr.append(row)
        probe = self.ev(cand=cand, base=base, labels=labels,
                        donors=donors, cells=cells,
                        r=rule(material_accuracy_margin=0.1))
        paired = probe["metrics"]["paired_baseline_comparison"]
        self.assertGreater(
            paired["bootstrap_lower_bound_mc_se_batch_estimate"], 0)
        margin = -paired["donor_bootstrap_95ci"][0] + 0.0002
        rep = self.ev(cand=cand, base=base, labels=labels,
                      donors=donors, cells=cells,
                      r=rule(material_accuracy_margin=margin))
        self.assertEqual(rep["gates"][0]["result"], "UNKNOWN")
        self.assertIn("bootstrap_mc_margin_clearance",
                      rep["gates"][0]["missing_information"])
        self.assertTrue(any(
            "Monte Carlo" in f and "margin" in f
            for f in rep["gates"][0]["findings"]))

    # 9 schemas encode the contract
    def test_schemas_encode_required_bounds_and_pass_rules(self):
        input_schema = json.loads((
            ROOT / "schemas/performance_evidence_input_v1.schema.json"
        ).read_text())
        self.assertEqual(set(input_schema["required"]), {
            "candidate_probabilities", "baseline_probabilities", "labels",
            "donor_ids", "classes", "decision_rule", "evidence_refs",
            "cell_ids"})
        props = input_schema["properties"]
        self.assertEqual(props["labels"]["items"]["minimum"], 0)
        self.assertEqual(props["candidate_probabilities"]["minItems"], 1)
        rule_props = props["decision_rule"]["properties"]
        self.assertEqual(
            rule_props["material_accuracy_margin"]["maximum"], 0.1)
        self.assertEqual(
            rule_props["minimum_class_support"]["minimum"], 5)
        self.assertEqual(
            rule_props["comparison_family_size"]["minimum"], 1)
        report_schema = json.loads((
            ROOT / "schemas/performance_evidence_report_v1.schema.json"
        ).read_text())
        self.assertIn("unauthenticated_fields", report_schema["required"])
        self.assertEqual(
            report_schema["properties"]["unauthenticated_fields"]["const"],
            ["warnings", "reproducibility"])
        self.assertEqual(
            report_schema["properties"]["reproducibility"]
            ["properties"]["bootstrap_seed"]["const"], 20261223)
        then = report_schema["allOf"][0]["then"]["properties"]
        self.assertEqual(then["missing_information"]["maxItems"], 0)
        self.assertEqual(then["evidence_refs"]["minItems"], 1)
        self.assertIn("material_accuracy_margin",
                      then["decision_rule"]["required"])
        self.assertIn("classes", then["input_identity"]["required"])

    # 10 generators materialized once and duplicate refs rejected
    def test_generators_materialized_once(self):
        rep = evaluate_performance_evidence(
            (row for row in self.good),
            (iter(row) for row in self.base),
            (y for y in self.labels),
            (d for d in self.donors),
            (c for c in self.classes),
            rule(),
            (r for r in ["ref"]),
            cell_ids=(c for c in self.cells),
        )
        self.assertEqual(rep["overall_disposition"], "PASS")
        self.assertEqual(validate_report(rep), [])

    def test_duplicate_top_level_refs_rejected(self):
        with self.assertRaises(ValueError):
            self.ev(refs=("ref", "ref"))

    # 11 validate_report non mapping
    def test_validate_report_non_mapping_returns_errors(self):
        for value in (None, [], "report", 1, True):
            with self.subTest(value=repr(value)):
                errors = validate_report(value)
                self.assertTrue(errors)
                self.assertIn("object", errors[0])


if __name__ == "__main__":
    unittest.main()
