"""Release readiness guards.

Version strings must agree everywhere a release reads them and the
changelog must record the current version.

The wider CI matrix and the PyPI publish workflow are not on main
yet. They still need the repository owner to add the workflow
files, because the app connection used for the publish-ready stack
cannot write workflow files. Until then these tests check that the
docs say so plainly and claim no macOS matrix, no parquet job and
no PyPI publishing as shipped. Once the owner adds the files, the
same tests enforce the full matrix and the release-only OIDC
publish rules. Standard library only.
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
        path = ROOT / ".github" / "workflows" / "publish.yml"
        if not path.exists():
            # Not shipped yet. The docs must say so, and nothing may
            # claim PyPI publishing works today.
            changelog = (ROOT / "CHANGELOG.md").read_text()
            self.assertIn("no CI matrix", changelog)
            self.assertIn("or PyPI publishing is claimed as shipped",
                          changelog)
            checklist = (ROOT / "docs" / "release_checklist.md").read_text()
            self.assertIn("neither is\n`publish.yml`", checklist)
            return
        text = path.read_text()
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
        if "macos-latest" not in text:
            # Current main has one Ubuntu Python 3.12 job only. No
            # macOS matrix and no parquet job are claimed until the
            # owner adds the wider workflow file.
            self.assertIn("ubuntu-latest", text)
            checklist = (ROOT / "docs" / "release_checklist.md").read_text()
            self.assertIn("no macOS matrix", checklist)
            self.assertIn("CI confirmation of D15 is still pending", checklist)
            return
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
