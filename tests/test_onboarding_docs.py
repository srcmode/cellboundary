"""Onboarding documentation must keep the tool findable.

The repository holds a tool and a research record. These tests guard
the paths that let a new visitor reach the tool without downloading or
reading the experiment archive first, and they keep the indexes
complete as experiments and documents are added.
"""

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def archive_checked_out():
    """False in the light sparse checkout the README recommends.

    The experiment archive and results tree are deliberately absent
    there, so index/link completeness against them can only be
    verified in a full checkout (CI's science job). Skipping here is
    not a pass: the same tests run unskipped when the archive exists.
    """
    experiments = ROOT / "experiments"
    return experiments.is_dir() and any(
        path.is_dir() for path in experiments.iterdir()
    )


def is_archive_target(target):
    """Link into the experiment/results archive, absent when sparse."""
    parts = [part for part in target.split("/") if part not in ("", ".", "..")]
    return bool(parts) and parts[0] in ("experiments", "results")


def read(relative):
    return (ROOT / relative).read_text()


def local_links(markdown):
    """Relative link targets, without anchors or external URLs."""
    targets = []
    for target in re.findall(r"\]\(([^)]+)\)", markdown):
        if "://" in target or target.startswith("#"):
            continue
        targets.append(target.split("#", 1)[0])
    return [target for target in targets if target]


class StartHereTest(unittest.TestCase):
    def test_readme_routes_each_audience(self):
        readme = read("README.md")
        self.assertIn("## Start here", readme)
        for phrase in (
            "Use the tool",
            "Review the evidence",
            "Reproduce the research",
            "experiments/README.md",
            "docs/README.md",
            "CONTRIBUTING.md",
        ):
            self.assertIn(phrase, readme)

    def test_readme_documents_light_checkout(self):
        readme = read("README.md")
        self.assertIn("--filter=blob:none --sparse", readme)
        self.assertIn("git sparse-checkout set", readme)
        self.assertIn("git sparse-checkout disable", readme)

    def test_readme_first_run_is_real_cohort(self):
        readme = read("README.md")
        self.assertIn("## First run on a real cohort", readme)
        self.assertNotIn("Five minute", readme)
        self.assertNotIn("five minute", readme)
        self.assertNotIn("star on GitHub", readme)
        journey = readme.split("## First run on a real cohort", 1)[1]
        journey = journey.split("## Inspect your own cohort", 1)[0]
        for phrase in (
            "python3 -m venv .venv",
            'python3 -m pip install ".[h5ad]"',
            "curl -L -o pbmc3k.h5ad https://raw.githubusercontent.com/"
            "chanzuckerberg/cellxgene/main/example-dataset/"
            "pbmc3k.h5ad",
            "sha256sum pbmc3k.h5ad",
            "0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc"
            "970025fe38",
            "cellboundary inspect pbmc3k.h5ad --checkpoint "
            "scgpt-blood",
            "cellboundary explain inspect-out/report.json",
            "exit\n11",
            "One gate passes, none fail and twelve are UNKNOWN",
            "PASS\nis not reachable from your side alone",
            "secondary mechanics checks",
            "not the first run",
            "No external\ntester has reported a run yet",
        ):
            self.assertIn(phrase, journey)
        # Real inspect comes before any synthetic kit command.
        self.assertLess(
            readme.index("cellboundary inspect pbmc3k.h5ad"),
            readme.index("cellboundary kit"))
        self.assertLess(readme.index("## First run on a real cohort"),
                        readme.index("## Who this is for"))
        self.assertIn(
            "inspect cohort.h5ad --checkpoint scgpt-blood --redacted",
            readme)
        self.assertIn("git sparse-checkout set src docs samples "
                      "schemas .github", readme)
        self.assertNotIn("tests scripts configs", readme)
        self.assertNotIn("few megabytes", readme)
        self.assertIn("#repository-layout-and-reproduce", readme)
        self.assertNotIn("](#reproduce)", readme)

    def test_real_run_verify_exit_and_counts(self):
        text = read("docs/real_cohort_run.md")
        self.assertIn("verify-report 12", text)
        self.assertIn("CONSISTENT_UNAUTHENTICATED", text)
        self.assertNotIn("verify-report exited 0", text)
        self.assertIn("fell from 15 to 14", text)
        self.assertIn("fell from 8 to\n6", text)
        self.assertIn("supports explain only", text)

    def test_sample_explain_only_and_verify_bridge(self):
        text = read("samples/inspect_report.md")
        self.assertIn("supports explain only", text)
        self.assertIn("CONSISTENT_UNAUTHENTICATED with exit 12", text)
        self.assertIn("PASS is not reachable from your side alone",
                      text)
        index = read("docs/README.md")
        self.assertIn("sample supports explain", index)

    def test_external_protocol_centres_real_runs(self):
        text = read("docs/external_validation.md")
        self.assertLess(text.index("Run the real cohort first"),
                        text.index("synthetic kit is a"))
        self.assertIn("pseudonymization, not anonymization", text)
        self.assertNotIn("contains no gene, label, donor", text)
        self.assertIn("Synthetic kit matching is not in the bar",
                      text)

    def test_external_evaluator_package_is_complete(self):
        protocol = read("docs/external_validation.md")
        for heading in ("## Prerequisites and formats",
                        "## Reading the report and UNKNOWN",
                        "## Reproducing your run",
                        "## Limitations of this protocol",
                        "## Contact"):
            self.assertIn(heading, protocol)
        self.assertIn("external_evaluator_feedback.md", protocol)
        feedback = read("docs/external_evaluator_feedback.md")
        template = read(".github/ISSUE_TEMPLATE/external-validation.yml")
        # Every field the success criteria need exists in both the
        # copyable feedback template and the issue template, so a
        # returned report can be scored against the predeclared bar.
        for heading, field_id in (
                ("## Your setup", "id: setup"),
                ("## Install", "id: install"),
                ("## Public PBMC3k run", "id: pbmc3k_run"),
                ("## Your own cohort, if you ran one",
                 "id: own_cohort_interpretation"),
                ("## Reading the result", "id: reading_the_result"),
                ("## Would it change a decision",
                 "id: decision_change"),
                ("## What is missing for real use",
                 "id: missing_for_real_use"),
                ("## Synthetic kit, if you ran it", "id: kit_run"),
                ("## Quoting your report", "id: attribution")):
            self.assertIn(heading, feedback)
            self.assertIn(field_id, template)
        self.assertIn("pseudonymization, not anonymization", template)
        self.assertIn("do not attach raw patient data", template)
        index = read("docs/README.md")
        self.assertIn("external_evaluator_feedback.md", index)
        self.assertIn("ecosystem_readiness.md", index)

    def test_ecosystem_drafts_are_labelled_not_submitted(self):
        text = read("docs/ecosystem_readiness.md")
        self.assertIn("Nothing on this page has been submitted", text)
        self.assertIn("Conda recipe draft, not submitted", text)
        self.assertIn("scverse listing text draft, not submitted", text)
        self.assertIn("no PyPI package yet", text)
        self.assertIn("noarch: python", text)
        # The recipe must not carry an invented source checksum.
        self.assertNotIn("sha256:", text)
        self.assertIn("not endorsement", text)
        self.assertIn("Gate validity is unproven", text)

    def test_synthetic_protocol_templates_label_themselves(self):
        import json
        pairs = json.loads(read("docs/gate_validity_pairs_template.json"))
        self.assertIn("SYNTHETIC TEMPLATE", pairs["_template_notice"])
        self.assertEqual(pairs["registration"]["status"],
                         "prepared_not_registered")
        frame = json.loads(read("docs/gate_validity_frame_template.json"))
        self.assertIn("SYNTHETIC TEMPLATE", frame["_template_notice"])
        for entry in frame["frame_entries"]:
            self.assertTrue(entry["artifact_id"].startswith("synthetic-"))
            self.assertTrue(entry["cohort_id"].startswith("synthetic-"))

    def test_readme_local_links_resolve(self):
        for target in local_links(read("README.md")):
            if not archive_checked_out() and is_archive_target(target):
                continue  # archive absent in light sparse checkout
            self.assertTrue((ROOT / target).exists(), target)


class PositioningTest(unittest.TestCase):
    def test_readme_names_buyer_decision_and_limits(self):
        readme = read("README.md")
        for phrase in (
            "transfer readiness and evidence gate for single",
            "Four checkpoint",
            "contracts are built in, two scGPT and two Geneformer",
            "wider\nbiomedical AI or omics coverage is not claimed",
            "client side\nscientist accepting a contested CRO deliverable",
            "independent reuse audit",
            "docs/reuse_audit.md",
            "2,500 dollars as a\ntest ask",
            "no customers, no revenue and no paid pilot yet",
            "PASS is never sold",
            "not a cryptographic signature, not a certification",
            "adoption and validation audience",
            "Can this saved artifact be reused",
            "UNKNOWN is the work queue",
            "does not prove biological truth",
            "no external users",
            "docs/use_cases.md",
            "no PyPI package yet",
            "cellboundary tutorial",
        ):
            self.assertIn(phrase, readme)
        # The broad headline claim is gone. Coverage is single cell.
        self.assertNotIn("evidence gate for\nbiomedical AI", readme)
        self.assertNotIn("no published price", readme)

    def test_use_cases_one_buyer_no_invented_outcome(self):
        text = read("docs/use_cases.md")
        self.assertIn("one commercial hypothesis", text)
        self.assertIn("client side scientist", text)
        self.assertIn("contested CRO", text)
        self.assertIn("invents no outcome", text)
        self.assertIn("no customers", text)
        self.assertIn("not sold to the CRO", text)
        self.assertIn("PASS is never sold", text)
        self.assertIn("checkpoint_to_cohort", text)
        self.assertNotIn("direct_embedding_comparison", text)
        self.assertNotIn("Example result, synthetic", text)
        self.assertNotIn("Biotech platform promotion", text)
        self.assertIn("not the pilot buyer", text)

    def test_reuse_audit_is_one_buyable_pilot_for_one_buyer(self):
        text = read("docs/reuse_audit.md")
        for phrase in (
            "client side\nscientist who must accept a contested CRO "
            "deliverable",
            "one artifact, one cohort and one named operation",
            "fixed fee is 2,500 dollars",
            "test ask, not\nmarket evidence",
            "no customers, no revenue and no paid\npilot yet",
            "10 working days from complete inputs",
            "clock pauses while waiting for records",
            "The report.",
            "The explain output.",
            "The written disposition.",
            "guynnglen9@gmail.com",
            "public GitHub issue is the wrong place",
            "how the\nfee is invoiced and paid",
            "signatory is not named on\nthis public page",
            "No data moves until written terms are agreed",
            "PASS is never sold",
            "Gate validity is unproven",
            "not a cryptographic signature, not a professional\n"
            "certification",
            "no track record of prior audits",
        ):
            self.assertIn(phrase, text)
        # One buyer only. The other receiving side roles are named
        # as not the pilot buyer, not listed as co-buyers.
        self.assertIn("they are\nnot the pilot buyer", text)
        self.assertNotIn("No price is published", text)

    def test_reuse_audit_waiver_record_and_sidecar_limits(self):
        text = read("docs/reuse_audit.md")
        for phrase in (
            '"requester"',
            '"approver"',
            '"waiver_reason"',
            '"decided_on"',
            '"expiry"',
            '"artifact_id"',
            '"cohort_id"',
            '"operation"',
            '"report_run_id"',
            "Owner, requester and approver must all differ",
            "waiver never turns UNKNOWN into PASS",
            "exit code stays 11",
            "sidecar file, not part of the report schema",
            "not hashed\ninto evidence integrity and it is not signed",
            "names are free\ntext",
        ):
            self.assertIn(phrase, text)

    def test_reuse_audit_beside_platforms_no_integration_claimed(self):
        text = read("docs/reuse_audit.md")
        for phrase in ("Lamin", "CELLxGENE", "MLflow",
                       "sits beside those systems",
                       "No integration with Lamin,\nCELLxGENE or MLflow "
                       "is built or claimed today"):
            self.assertIn(phrase, text)


class IndexCompletenessTest(unittest.TestCase):
    def test_experiment_index_lists_every_experiment(self):
        if not archive_checked_out():
            self.skipTest("experiment archive absent (sparse checkout)")
        index = read("experiments/README.md")
        experiments = sorted(
            path.name
            for path in (ROOT / "experiments").iterdir()
            if path.is_dir()
        )
        self.assertTrue(experiments)
        for name in experiments:
            self.assertIn(f"[{name}]({name}/)", index)

    def test_experiment_index_links_resolve(self):
        if not archive_checked_out():
            self.skipTest("experiment archive absent (sparse checkout)")
        base = ROOT / "experiments"
        for target in local_links(read("experiments/README.md")):
            self.assertTrue((base / target).exists(), target)

    def test_docs_index_links_resolve(self):
        base = ROOT / "docs"
        for target in local_links(read("docs/README.md")):
            if not archive_checked_out() and is_archive_target(target):
                continue
            self.assertTrue((base / target).exists(), target)

    def test_contributing_links_resolve(self):
        for target in local_links(read("CONTRIBUTING.md")):
            if not archive_checked_out() and is_archive_target(target):
                continue
            self.assertTrue((ROOT / target).exists(), target)


class ContributingRulesTest(unittest.TestCase):
    def test_contributing_protects_data_and_record(self):
        text = read("CONTRIBUTING.md")
        self.assertIn("Do not attach raw patient data", text)
        self.assertIn("UNKNOWN is not a soft pass", text)
        self.assertIn("--filter=blob:none --sparse", text)

    def test_issue_template_asks_for_redacted_report(self):
        text = read(".github/ISSUE_TEMPLATE/preflight-report.yml")
        self.assertIn("do not attach raw patient data", text)
        self.assertIn("--redacted", text)


if __name__ == "__main__":
    unittest.main()
