"""Release readiness guards.

Version strings must agree everywhere a release reads them, the
changelog must record the current version, and the publish workflow
must stay release-only with OIDC authentication and no stored
token. Standard library only, so this runs in the light core CI job.
"""

import re
import tomllib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def package_version():
    with open(ROOT / "pyproject.toml", "rb") as handle:
        return tomllib.load(handle)["project"]["version"]


class VersionSyncTest(unittest.TestCase):
    def test_version_agrees_everywhere(self):
        version = package_version()
        init = (ROOT / "src" / "cellboundary" / "__init__.py").read_text()
        self.assertIn(f'__version__="{version}"', init.replace(" ", ""))
        citation = (ROOT / "CITATION.cff").read_text()
        self.assertRegex(citation, rf"(?m)^version: {re.escape(version)}$")

    def test_changelog_records_unreleased_and_current_version(self):
        changelog = (ROOT / "CHANGELOG.md").read_text()
        self.assertIn("## [Unreleased]", changelog)
        self.assertIn(f"## [{package_version()}]", changelog)


class WorkflowSafetyTest(unittest.TestCase):
    def test_publish_workflow_is_release_only_oidc(self):
        text = (ROOT / ".github" / "workflows" / "publish.yml").read_text()
        self.assertIn("release:", text)
        self.assertIn("types: [published]", text)
        self.assertIn("id-token: write", text)
        self.assertIn("pypa/gh-action-pypi-publish", text)
        for forbidden in ("workflow_dispatch", "pull_request",
                          "PYPI_API_TOKEN", "password:"):
            self.assertNotIn(forbidden, text)
        # Tag must be verified against the package version.
        self.assertIn("GITHUB_REF_NAME", text)

    def test_ci_matrix_covers_versions_oses_and_parquet(self):
        text = (ROOT / ".github" / "workflows" / "ci.yml").read_text()
        for needle in ("ubuntu-latest", "macos-latest",
                       '"3.11"', '"3.12"', '"3.13"',
                       ".[parquet]", "test_parquet_builder"):
            self.assertIn(needle, text)

    def test_release_checklist_names_owner_setup(self):
        text = (ROOT / "docs" / "release_checklist.md").read_text()
        for needle in ("pending publisher", "publish.yml", "pypi",
                       "Bioconda", "scverse", "D15"):
            self.assertIn(needle, text)


if __name__ == "__main__":
    unittest.main()
