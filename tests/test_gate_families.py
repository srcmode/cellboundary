import unittest

from cellboundary.gate_families import FAMILIES, family_verdicts, render_family_view


def report_with(results):
    gates = []
    for _, names in FAMILIES:
        for name in names:
            gates.append({"gate": name, "result": results.get(name, "PASS")})
    return {"gates": gates, "overall_disposition": "UNKNOWN"}


class GateFamiliesTest(unittest.TestCase):
    def test_all_pass_families_pass(self):
        verdicts = family_verdicts(report_with({}))
        self.assertEqual([v["verdict"] for v in verdicts], ["PASS"] * 4)

    def test_fail_beats_unknown_inside_a_family(self):
        verdicts = family_verdicts(report_with({
            "donor_leakage": "FAIL",
            "cell_identity": "UNKNOWN",
        }))
        self.assertEqual(verdicts[0]["family"], "identity_and_leakage")
        self.assertEqual(verdicts[0]["verdict"], "FAIL")
        self.assertEqual(verdicts[1]["verdict"], "PASS")

    def test_unknown_family_without_fail(self):
        verdicts = family_verdicts(report_with({"truncation": "UNKNOWN"}))
        self.assertEqual(verdicts[1]["verdict"], "UNKNOWN")

    def test_missing_gate_is_refused(self):
        report = report_with({})
        report["gates"] = report["gates"][:-1]
        with self.assertRaises(ValueError):
            family_verdicts(report)

    def test_unknown_gate_is_refused(self):
        report = report_with({})
        report["gates"][0] = {"gate": "not_a_gate", "result": "PASS"}
        with self.assertRaises(ValueError):
            family_verdicts(report)

    def test_bad_result_is_refused(self):
        with self.assertRaises(ValueError):
            family_verdicts(report_with({"stability": "MAYBE"}))

    def test_render_names_every_family_and_the_limit(self):
        text = render_family_view(report_with({"gene_vocabulary": "FAIL"}))
        for family, _ in FAMILIES:
            self.assertIn(family, text)
        self.assertIn("vocabulary_and_scale: FAIL", text)
        self.assertIn("gate validity is unproven", text)


if __name__ == "__main__":
    unittest.main()
