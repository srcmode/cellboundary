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

    def test_readme_local_links_resolve(self):
        for target in local_links(read("README.md")):
            if not archive_checked_out() and is_archive_target(target):
                continue  # archive absent in light sparse checkout
            self.assertTrue((ROOT / target).exists(), target)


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
