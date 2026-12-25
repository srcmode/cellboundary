"""Packaging contract tests.

Core install stays standard library only. Every third-party dependency
sits in a named optional extra with an explicit constraint, and the
pinned requirements files agree with those extras.
"""

import contextlib
import io
import os
import posixpath
import re
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def load_pyproject():
    with open(ROOT / "pyproject.toml", "rb") as handle:
        return tomllib.load(handle)


def requirement_name(spec):
    match = re.match(r"\s*([A-Za-z0-9_.-]+)", spec)
    assert match, spec
    return match.group(1).lower().replace("_", "-")


def extra_names(extras, name):
    return {requirement_name(spec) for spec in extras[name]}


def requirement_lines(name):
    lines = []
    for line in (ROOT / name).read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            lines.append(line)
    return lines


def pinned(name):
    out = {}
    for line in requirement_lines(name):
        if line.startswith("-"):
            continue
        pkg, sep, version = line.partition("==")
        if sep:
            out[requirement_name(pkg)] = version.strip()
    return out


class PyprojectTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = load_pyproject()
        cls.project = cls.data["project"]
        cls.extras = cls.project["optional-dependencies"]

    def test_core_has_no_dependencies(self):
        self.assertEqual(self.project["dependencies"], [])
        self.assertEqual(self.project["requires-python"], ">=3.11")

    def test_cli_entry_point_preserved(self):
        self.assertEqual(
            self.project["scripts"]["cellboundary"], "cellboundary.cli:main"
        )

    def test_build_system_explicit(self):
        build = self.data["build-system"]
        self.assertEqual(build["build-backend"], "setuptools.build_meta")
        self.assertEqual(
            {requirement_name(spec) for spec in build["requires"]},
            {"setuptools", "wheel"},
        )

    def test_extras_split_by_tier(self):
        self.assertEqual(extra_names(self.extras, "h5ad"), {"h5py"})
        self.assertEqual(extra_names(self.extras, "parquet"), {"pyarrow"})
        self.assertEqual(
            extra_names(self.extras, "science"),
            {"h5py", "numpy", "scipy", "pandas", "scikit-learn", "matplotlib"},
        )
        self.assertEqual(
            extra_names(self.extras, "foundation"),
            {"numpy", "scipy", "torch", "transformers", "safetensors"},
        )
        self.assertEqual(
            extra_names(self.extras, "dev"), {"build", "setuptools", "wheel"}
        )

    def test_every_extra_requirement_is_constrained(self):
        for name, specs in self.extras.items():
            if name == "all":
                continue
            for spec in specs:
                self.assertIn(">=", spec, f"{name} extra is unconstrained: {spec}")

    def test_all_extra_covers_runtime_tiers(self):
        self.assertEqual(
            self.extras["all"],
            ["cellboundary[h5ad,parquet,science,foundation]"],
        )

    def test_heavy_packages_not_in_core_or_light_extras(self):
        heavy = {"torch", "transformers", "pyarrow"}
        for name in ("h5ad", "science"):
            self.assertFalse(heavy & extra_names(self.extras, name))


class RequirementsFilesTest(unittest.TestCase):
    def test_all_tier_files_exist(self):
        for name in (
            "requirements.txt",
            "requirements-preflight.txt",
            "requirements-manifest-builder.txt",
            "requirements-foundation.txt",
            "requirements-parquet.txt",
            "requirements-dev.txt",
        ):
            self.assertTrue((ROOT / name).is_file(), name)

    def test_science_pins_complete(self):
        self.assertEqual(
            set(pinned("requirements.txt")),
            {"numpy", "scipy", "pandas", "scikit-learn", "h5py", "matplotlib"},
        )

    def test_manifest_builder_pins_match_science(self):
        science = pinned("requirements.txt")
        builder = pinned("requirements-manifest-builder.txt")
        self.assertEqual(set(builder), {"h5py", "numpy"})
        for pkg, version in builder.items():
            self.assertEqual(version, science[pkg], pkg)

    def test_foundation_pins_and_cpu_index(self):
        self.assertEqual(
            set(pinned("requirements-foundation.txt")),
            {"torch", "transformers", "safetensors"},
        )
        text = (ROOT / "requirements-foundation.txt").read_text()
        self.assertIn("--extra-index-url https://download.pytorch.org/whl/cpu", text)
        self.assertIn("+cpu", pinned("requirements-foundation.txt")["torch"])

    def test_parquet_range_matches_extra(self):
        self.assertEqual(requirement_lines("requirements-parquet.txt"),
                         ["pyarrow>=14,<28"])
        extras = load_pyproject()["project"]["optional-dependencies"]
        self.assertEqual(extras["parquet"], ["pyarrow>=14,<28"])

    def test_dev_requirements_cover_build_tools(self):
        names = {
            requirement_name(line) for line in requirement_lines("requirements-dev.txt")
        }
        self.assertEqual(names, {"build", "setuptools", "wheel"})


class DistributionContentsTest(unittest.TestCase):
    def test_manifest_includes_docs_and_excludes_bulk(self):
        text = (ROOT / "MANIFEST.in").read_text()
        for needle in (
            "README.md",
            "LICENSE",
            "requirements.txt",
            "docs/installation.md",
            "recursive-include schemas *.json",
            "recursive-include tests *.py",
            "docs/gate_validity_frame_template.json",
            "scripts/gate_validity_outcome.py",
            ".gitignore",
            "prune experiments",
            "prune results",
            "prune data",
        ):
            self.assertIn(needle, text)

    def test_gitignore_covers_build_artifacts(self):
        lines = {
            line.strip()
            for line in (ROOT / ".gitignore").read_text().splitlines()
            if line.strip()
        }
        for needle in ("dist/", "build/", "*.egg-info/", "__pycache__/"):
            self.assertIn(needle, lines)

    def test_installation_docs_name_every_extra(self):
        text = (ROOT / "docs" / "installation.md").read_text()
        for extra in ("h5ad", "parquet", "science", "foundation", "dev"):
            self.assertIn(f"`{extra}`", text)
        readme = (ROOT / "README.md").read_text()
        self.assertIn('pip install ".[h5ad]"', readme)
        self.assertIn("docs/installation.md", readme)


class SchemaCopiesTest(unittest.TestCase):
    def test_repo_and_packaged_schemas_are_identical(self):
        repo = {p.name: p.read_bytes() for p in (ROOT / "schemas").glob("*.json")}
        packaged = {
            p.name: p.read_bytes()
            for p in (ROOT / "src" / "cellboundary" / "schemas").glob("*.json")
        }
        self.assertTrue(repo)
        self.assertEqual(repo, packaged)


class CliHelpTest(unittest.TestCase):
    def run_help(self, argv):
        from cellboundary.cli import main

        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            with self.assertRaises(SystemExit) as caught:
                main(argv)
        self.assertEqual(caught.exception.code, 0)
        return out.getvalue()

    def test_top_level_help(self):
        text = self.run_help(["--help"])
        self.assertIn("inspect", text)

    def test_inspect_help(self):
        text = self.run_help(["inspect", "--help"])
        self.assertIn("--checkpoint", text)
        self.assertIn("cohort", text)

    def test_kit_and_tutorial_are_installed_commands(self):
        text = self.run_help(["--help"])
        self.assertIn("kit", text)
        self.assertIn("tutorial", text)
        self.assertIn("--out-dir", self.run_help(["kit", "--help"]))
        self.assertIn("--cohort",
                      self.run_help(["tutorial", "--help"]))
        # Package modules, not checkout scripts, hold the logic,
        # so setuptools packages.find ships them in the wheel.
        for module in ("validation_kit.py", "tutorial.py"):
            self.assertTrue(
                (ROOT / "src" / "cellboundary" / module).is_file(),
                module)
        for wrapper, target in (
                ("external_validation_kit.py",
                 "cellboundary.validation_kit"),
                ("tutorial_anndata.py", "cellboundary.tutorial")):
            text = (ROOT / "scripts" / wrapper).read_text()
            self.assertIn(f"from {target} import main", text)



class MetadataTests(unittest.TestCase):
    def test_spdx_license_and_no_deprecated_classifier(self):
        with open(ROOT / "pyproject.toml", "rb") as handle:
            project = tomllib.load(handle)["project"]
        self.assertEqual(project["license"], "MIT")
        self.assertFalse(any(c.startswith("License ::")
                             for c in project["classifiers"]))
        self.assertTrue((ROOT / "LICENSE").is_file())

    def test_citation_and_classifiers_do_not_overstate(self):
        citation = (ROOT / "CITATION.cff").read_text()
        self.assertIn("authors:", citation)
        self.assertNotIn("date-released", citation)
        with open(ROOT / "pyproject.toml", "rb") as handle:
            project = tomllib.load(handle)["project"]
        self.assertEqual(project["authors"], [{"name": "srcmode"}])
        # Active CI proves Python 3.12 on Ubuntu only. Classifiers
        # name no other Python and no operating system until the
        # owner activates the prepared matrix and it passes.
        self.assertIn("Programming Language :: Python :: 3.12",
                      project["classifiers"])
        self.assertNotIn("Programming Language :: Python :: 3.11",
                         project["classifiers"])
        self.assertNotIn("Programming Language :: Python :: 3.13",
                         project["classifiers"])
        self.assertFalse(any(c.startswith("Operating System ::")
                             for c in project["classifiers"]))

    def test_wheel_guidance_never_prints_checkout_install(self):
        # The kit and tutorial run from an installed wheel, where
        # a current-directory install fails. Guidance must detect
        # a checkout instead of printing that command blindly.
        for module in ("validation_kit.py", "tutorial.py"):
            text = (ROOT / "src" / "cellboundary" / module).read_text()
            self.assertIn("_h5ad_install_guidance", text)
            self.assertIn("no PyPI", text)
            self.assertNotIn("pip install '.[h5ad]'", text)

    def test_install_docs_do_not_claim_pypi_yet(self):
        for name in ("README.md", "docs/installation.md"):
            text = (ROOT / name).read_text()
            self.assertIn("no PyPI package yet", text, name)


def _ambient_build_tools_ok():
    try:
        import setuptools
        import wheel  # noqa: F401
        return int(setuptools.__version__.split(".")[0]) >= 77
    except Exception:
        return False


def build_python(tmp, env=None):
    """Interpreter with the pinned build tools, never a skip.

    The active CI job installs only requirements.txt, whose ambient
    setuptools can predate the SPDX licence metadata floor in
    pyproject.toml. Skipping there hid the distribution checks in
    the one job that runs today. When the ambient tools are too
    old, build a throwaway venv with the exact setuptools and
    wheel pins from requirements-dev.txt and build with that.
    """
    if _ambient_build_tools_ok():
        return sys.executable
    pins = []
    for line in (ROOT / "requirements-dev.txt").read_text().splitlines():
        line = line.strip()
        if line.startswith(("setuptools==", "wheel==")):
            pins.append(line)
    assert len(pins) == 2, pins
    venv = Path(tmp) / "build-venv"
    result = subprocess.run(
        [sys.executable, "-m", "venv", str(venv)],
        env=env, text=True, capture_output=True, check=False,
        timeout=600)
    assert result.returncode == 0, result.stderr[-2000:]
    python = venv / "bin" / "python"
    if not python.exists():
        python = venv / "Scripts" / "python.exe"
    result = subprocess.run(
        [str(python), "-m", "pip", "install", "--no-deps", *pins],
        env=env, text=True, capture_output=True, check=False,
        timeout=600)
    assert result.returncode == 0, result.stderr[-2000:]
    return str(python)


class DistributionTests(unittest.TestCase):
    def test_wheel_and_sdist_contents(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            builder = build_python(out)
            result = subprocess.run(
                [builder, "-m", "pip", "wheel", str(ROOT),
                 "--no-deps", "--no-build-isolation", "-w", str(out)],
                text=True, capture_output=True, check=False, timeout=600)
            self.assertEqual(result.returncode, 0, result.stderr[-2000:])
            self.assertNotIn("license", result.stderr.lower()
                             .replace("license-files", ""))
            wheel = next(out.glob("*.whl"))
            names = zipfile.ZipFile(wheel).namelist()
            self.assertIn("cellboundary/cli.py", names)
            self.assertIn("cellboundary/remediation.py", names)
            # The wheel carries the whole first run. A pip user
            # with no checkout can run kit and tutorial.
            self.assertIn("cellboundary/validation_kit.py", names)
            self.assertIn("cellboundary/tutorial.py", names)
            self.assertTrue(any(n.startswith("cellboundary/schemas/")
                                and n.endswith(".json") for n in names))
            self.assertFalse(any(n.startswith(("experiments/",
                                               "results/", "data/"))
                                 for n in names))
            result = subprocess.run(
                [builder, "-c",
                 "from setuptools import setup; setup()", "sdist",
                 "--dist-dir", str(out)],
                cwd=ROOT, text=True, capture_output=True, check=False,
                timeout=600)
            self.assertEqual(result.returncode, 0, result.stderr[-2000:])
            sdist = next(out.glob("*.tar.gz"))
            names = tarfile.open(sdist).getnames()
            joined = "\n".join(names)
            for needle in ("docs/installation.md",
                           "docs/tutorial_anndata.md",
                           "docs/reuse_audit.md",
                           "docs/workflows/ci.yml",
                           "docs/workflows/publish.yml",
                           "docs/real_cohort_run.md",
                           "configs/cb001.json",
                           "tests/test_packaging.py",
                           "scripts/tutorial_anndata.py",
                           "scripts/external_validation_kit.py",
                           "scripts/gate_validity_outcome.py",
                           "scripts/gate_validity_registry.py",
                           "docs/gate_validity_protocol.md",
                           "docs/gate_validity_pairs_template.json",
                           "docs/gate_validity_frame_template.json",
                           # Every document the README and the docs
                           # index link to ships in the sdist, so a
                           # reader who unpacks it does not hit a
                           # missing file. The experiment archive
                           # stays out on purpose.
                           "docs/provenance_reconciliation.md",
                           "docs/acceptance_test_report.md",
                           "docs/research_program.md",
                           "docs/scientific_reproducibility_audit.md",
                           "docs/defect_register.md",
                           "docs/foundation_model_feasibility.md",
                           "docs/cb010_pretraining_overlap.md",
                           "docs/unseen_cohort_candidates.md",
                           ".gitignore",
                           "CITATION.cff"):
                self.assertIn(needle, joined)
            if (ROOT / ".github/workflows/publish.yml").exists():
                self.assertIn(".github/workflows/publish.yml", joined)
            self.assertNotIn("/experiments/", joined)
            # Every relative link in a shipped markdown file must
            # resolve inside the sdist. The experiment archive is
            # pruned on purpose, so links to it must be absolute
            # repository links, never relative paths that break
            # for a reader who unpacked the sdist.
            shipped = {name.split("/", 1)[1] for name in names
                       if "/" in name}
            archive = tarfile.open(sdist)
            for name in names:
                if not name.endswith(".md") or "/" not in name:
                    continue
                relative = name.split("/", 1)[1]
                text = archive.extractfile(name).read().decode(
                    "utf-8", "ignore")
                for link in re.findall(r"\]\(([^)]+)\)", text):
                    link = link.split("#", 1)[0].strip("<>")
                    if (not link or "://" in link
                            or link.startswith("mailto:")):
                        continue
                    target = posixpath.normpath(posixpath.join(
                        posixpath.dirname(relative), link))
                    self.assertTrue(
                        target in shipped or any(
                            item.startswith(target + "/")
                            for item in shipped),
                        f"{relative} links to missing {link}")

    def test_wheel_clean_install_runs_kit_and_tutorial(self):
        # Build the wheel, install it alone into a clean venv
        # outside any checkout, and run the first run there. This
        # is the proof behind the wheel readiness claim. It does
        # not prove a published package exists. None does yet.
        # Strip VIRTUAL_ENV and PYTHONPATH from every step. An
        # inherited VIRTUAL_ENV pointing at the outer environment
        # makes pip install into that environment instead of the
        # clean venv, and the clean venv then has no cellboundary.
        env = {k: v for k, v in os.environ.items()
               if k not in ("VIRTUAL_ENV", "PYTHONPATH")}
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            builder = build_python(out)
            result = subprocess.run(
                [builder, "-m", "pip", "wheel", str(ROOT),
                 "--no-deps", "--no-build-isolation", "-w", str(out)],
                env=env, text=True, capture_output=True, check=False,
                timeout=600)
            self.assertEqual(result.returncode, 0,
                             result.stderr[-2000:])
            wheel = next(out.glob("*.whl"))
            venv = out / "venv"
            result = subprocess.run(
                [sys.executable, "-m", "venv", str(venv)],
                env=env, text=True, capture_output=True, check=False,
                timeout=600)
            self.assertEqual(result.returncode, 0,
                             result.stderr[-2000:])
            python = venv / "bin" / "python"
            if not python.exists():
                python = venv / "Scripts" / "python.exe"
            result = subprocess.run(
                [str(python), "-m", "pip", "install", "--no-index",
                 "--no-deps", str(wheel)],
                env=env, text=True, capture_output=True, check=False,
                timeout=600)
            self.assertEqual(result.returncode, 0,
                             result.stderr[-2000:])
            work = out / "work"
            work.mkdir()
            for argv, needle in (
                    (["kit", "--out-dir", "kit-out"],
                     "Synthetic planted fixtures matched "
                     "expected: 18/18"),
                    (["tutorial", "--out-dir", "tutorial-out"],
                     "Tutorial complete")):
                result = subprocess.run(
                    [str(python), "-m", "cellboundary", *argv],
                    cwd=work, env=env, text=True,
                    capture_output=True, check=False, timeout=600)
                self.assertEqual(result.returncode, 0,
                                 result.stderr[-2000:])
                self.assertIn(needle, result.stdout)
            self.assertTrue(
                (work / "kit-out" / "tester_report.md").is_file())
            self.assertTrue(
                (work / "tutorial-out"
                 / "tutorial_summary.md").is_file())


if __name__ == "__main__":
    unittest.main()
