"""Release readiness guards.

Version strings must agree everywhere a release reads them and the
changelog must record the current version.

The wider CI matrix is not on main yet. It still needs the
repository owner to add that workflow file. Until then these tests
check that the docs say so plainly and claim no macOS matrix and
no parquet job as shipped. The PyPI publish workflow is prepared
locally for the owner to add. Once present, these tests enforce
its release-only OIDC
rules, while the docs must still say no PyPI package has been
published yet. Standard library only.
"""

import ast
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
            self.assertIn("No PyPI package has been", changelog)
            checklist = (ROOT / "docs" / "release_checklist.md").read_text()
            self.assertIn("repository owner to copy it to", checklist)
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
        self.assertIn("python -m build", text)
        # Prepared is not published. Docs must say so plainly.
        changelog = (ROOT / "CHANGELOG.md").read_text()
        self.assertIn("No PyPI", changelog)
        checklist = (ROOT / "docs" / "release_checklist.md").read_text()
        self.assertIn("No PyPI package exists yet", checklist)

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

    def test_workflows_ready_for_owner_not_claimed(self):
        ci = (ROOT / "docs" / "workflows"
              / "ci.yml").read_text()
        for needle in ("ubuntu-latest", "macos-latest",
                       '"3.11"', '"3.12"', '"3.13"',
                       ".[parquet", "cellboundary kit",
                       "cellboundary tutorial",
                       "validation_kit.py", "tutorial.py",
                       "clean-venv", "outside the checkout",
                       "Owner copy only",
                       "Not active until the repository owner"):
            self.assertIn(needle, ci)
        publish = (ROOT / "docs" / "workflows"
                   / "publish.yml").read_text()
        for needle in ("release:", "types: [published]",
                       "pypa/gh-action-pypi-publish",
                       "GITHUB_REF_NAME", "python -m build",
                       "No PyPI"):
            self.assertIn(needle, publish)
        for forbidden in ("workflow_dispatch", "pull_request",
                          "PYPI_API_TOKEN", "password:"):
            self.assertNotIn(forbidden, publish)
        checklist = (ROOT / "docs" / "release_checklist.md").read_text()
        self.assertIn("docs/workflows/ci.yml", checklist)
        self.assertIn("docs/workflows/publish.yml", checklist)
        self.assertIn("no CI matrix is claimed", checklist)
        self.assertIn("No PyPI package exists yet", checklist)

    def test_prepared_ci_names_real_tests(self):
        # A renamed test module once left the prepared parquet job
        # pointing at a module that no longer exists. That job
        # would have failed on collection the first time the owner
        # activated it. Every tests.* name in the prepared
        # workflow must resolve to a real module, class and
        # method in this tree. Parsed, not imported, so optional
        # stacks are not needed here.
        ci = (ROOT / "docs" / "workflows" / "ci.yml").read_text()
        names = sorted(set(re.findall(
            r"tests\.([a-z0-9_]+)(?:\.([A-Za-z0-9_]+))?"
            r"(?:\.([a-z0-9_]+))?", ci)))
        self.assertTrue(names)
        for module, class_name, method in names:
            path = ROOT / "tests" / f"{module}.py"
            self.assertTrue(path.exists(), f"tests.{module}")
            if not class_name:
                continue
            tree = ast.parse(path.read_text())
            classes = {node.name: node for node in tree.body
                       if isinstance(node, ast.ClassDef)}
            self.assertIn(class_name, classes,
                          f"tests.{module}.{class_name}")
            if method:
                methods = {node.name for node in classes[class_name].body
                           if isinstance(node, ast.FunctionDef)}
                self.assertIn(method, methods,
                              f"tests.{module}.{class_name}.{method}")
        # Optional jobs must assert their imports, or a missing
        # dependency turns their tests into skips and the job
        # passes with nothing proven.
        for needle in ("import h5py, numpy",
                       "import h5py, numpy, pyarrow",
                       "import h5py, matplotlib, numpy, pandas, "
                       "scipy, setuptools, sklearn"):
            self.assertIn(needle, ci)

    def test_release_checklist_names_owner_setup(self):
        text = (ROOT / "docs" / "release_checklist.md").read_text()
        for needle in ("pending publisher", "publish.yml", "pypi",
                       "Bioconda", "scverse", "D15"):
            self.assertIn(needle, text)


if __name__ == "__main__":
    unittest.main()
