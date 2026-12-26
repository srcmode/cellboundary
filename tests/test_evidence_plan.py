"""Software fixture tests only. These are not biological evidence."""

import unittest

from cellboundary.evidence_plan import render_evidence_plan


def report():
    return {
        "overall_disposition": "FAIL",
        "gates": [
            {"gate": "gene_vocabulary", "result": "FAIL",
             "findings": ["Namespaces differ."],
             "corrective_actions": ["Resolve identifiers."],
             "missing_information": []},
            {"gate": "input_scale", "result": "UNKNOWN",
             "findings": [], "corrective_actions": [],
             "missing_information": ["candidate.preprocessing.input_scale"]},
            {"gate": "manifest_completeness", "result": "UNKNOWN",
             "findings": [], "corrective_actions": [],
             "missing_information": [
                 "candidate.preprocessing.input_scale",
                 "reference.genes.ids"]},
            {"gate": "pretraining_overlap", "result": "UNKNOWN",
             "findings": [], "corrective_actions": [],
             "missing_information": ["candidate.pretraining_overlap.status"]},
            {"gate": "cell_identity", "result": "PASS",
             "findings": [], "corrective_actions": [],
             "missing_information": []},
        ],
    }


class EvidencePlanTests(unittest.TestCase):
    def test_plan_orders_failures_owners_and_shortest_path(self):
        plan = render_evidence_plan(report())
        self.assertIn("Overall disposition: FAIL. 1 PASS, 1 FAIL, 3 UNKNOWN", plan)
        self.assertLess(plan.index("Measured failures"),
                        plan.index("Missing evidence"))
        self.assertIn("Owner: you, the candidate cohort or artifact holder", plan)
        self.assertIn("reference side holder", plan)
        self.assertIn("`candidate.preprocessing.input_scale` blocks 2 gates", plan)
        self.assertIn("Already proven", plan)
        self.assertIn("cell_identity", plan)

    def test_plan_shows_no_findings_beyond_failures(self):
        plan = render_evidence_plan(report())
        self.assertNotIn("details", plan)


if __name__ == "__main__":
    unittest.main()
