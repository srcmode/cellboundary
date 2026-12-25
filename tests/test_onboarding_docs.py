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

    def test_readme_five_minute_first_run(self):
        readme = read("README.md")
        self.assertIn("## Five minute first run", readme)
        journey = readme.split("## Five minute first run", 1)[1]
        journey = journey.split("## Start here", 1)[0]
        for phrase in (
            "python3 -m venv .venv",
            "python3 -m pip install .",
            "cellboundary kit --out-dir first-run-out",
            "Synthetic planted fixtures matched expected: 18/18",
            "software mechanics only",
            "not biological",
            "no external tester has run the kit yet",
            "docs/tutorial_anndata.md",
            "#inspect-your-own-cohort",
            "exit codes in CI",
        ):
            self.assertIn(phrase, journey)
        # The kit success comes before any own-cohort demand.
        self.assertLess(
            readme.index("cellboundary kit"),
            readme.index("inspect cohort.h5ad"),
        )
        # Buyer positioning sits below the first run, and the
        # shareable inspect example is redacted.
        self.assertLess(readme.index("## Five minute first run"),
                        readme.index("## Who this is for"))
        self.assertIn(
            "inspect cohort.h5ad --checkpoint scgpt-blood --redacted",
            readme)
        # Learn the report installs the h5ad extra before the
        # tutorial, matching the tutorial page journey.
        learn = journey.split("Learn the report", 1)[1]
        self.assertLess(learn.index('pip install ".[h5ad]"'),
                        learn.index("cellboundary tutorial"))
        self.assertIn("configs .github", readme)
        self.assertIn("#repository-layout-and-reproduce", readme)
        self.assertNotIn("](#reproduce)", readme)
        # One plain star mention, never repeated prompts.
        self.assertEqual(readme.lower().count("star on github"), 1)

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

    def test_use_cases_synthetic_and_no_customer_claim(self):
        text = read("docs/use_cases.md")
        self.assertIn("synthetic worked examples of the free tool", text)
        self.assertGreaterEqual(text.lower().count("synthetic example"), 3)
        self.assertIn("No\norganization named by type here has used", text)
        for phrase in ("CRO client deliverable",
                       "Biotech platform promotion",
                       "Research infrastructure or biobank",
                       "exit code 11", "exit code 10"):
            self.assertIn(phrase, text)
        # Producer workflows are free tool examples, not the offer.
        self.assertEqual(
            text.count(
                "Free tool workflow, producer side. "
                "No commercial claim."),
            3)
        self.assertIn("not the commercial offer", text)
        self.assertIn("not sold\nto the CRO as a way to obtain a PASS",
                      text)
        self.assertNotIn("no published price", text)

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
            "Do not put sensitive\ndata in it",
            "No data moves until written terms are agreed",
            "PASS is never sold",
            "Gate validity is unproven",
            "not a\ncryptographic signature, not a professional "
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
            "requester and the approver must differ",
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
