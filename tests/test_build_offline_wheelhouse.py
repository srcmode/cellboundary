import copy
import hashlib
import importlib.util
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "build_offline_wheelhouse", ROOT / "scripts" / "build_offline_wheelhouse.py"
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def make_wheel(path, name="demo", version="1.0", licence_members=("demo-1.0.dist-info/LICENSE",)):
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(
            f"{name}-{version}.dist-info/METADATA",
            f"Metadata-Version: 2.1\nName: {name}\nVersion: {version}\n"
            "License: MIT\nClassifier: License :: OSI Approved :: MIT License\n\nbody\n",
        )
        for member in licence_members:
            archive.writestr(member, "licence text\n")
        archive.writestr(f"{name}/__init__.py", "")
    return path


def manifest_for(req_path, entries):
    return {
        "schema": MODULE.MANIFEST_SCHEMA,
        "target": MODULE.TARGET,
        "requirements_sha256": MODULE.sha256_file(req_path),
        "script_sha256": MODULE.script_sha256(),
        "resolved_lower_bounds": dict(MODULE.RESOLVED_LOWER_BOUNDS),
        "total_size_bytes": sum(item["size_bytes"] for item in entries),
        "wheels": entries,
    }


def entry_for(wheel_path, name="demo", version="1.0", requirement=None):
    sha = MODULE.sha256_file(wheel_path)
    return {
        "name": name,
        "requirement": requirement or f"{name}=={version}",
        "resolved_version": version,
        "filename": wheel_path.name,
        "url": f"https://files.pythonhosted.org/packages/aa/bb/{wheel_path.name}",
        "pypi_json_url": f"https://pypi.org/pypi/{name}/{version}/json",
        "size_bytes": wheel_path.stat().st_size,
        "sha256": sha,
        "pypi_sha256": sha,
        "licence": MODULE.licence_from_wheel(wheel_path),
    }


class ParseRequirementsTest(unittest.TestCase):
    def test_real_requirements_file(self):
        reqs = MODULE.parse_requirements(
            (ROOT / "requirements-preflight.txt").read_text()
        )
        self.assertEqual(
            [item["name"] for item in reqs],
            ["numpy", "pandas", "python-dateutil", "six", "pytz", "tzdata"],
        )
        by_name = {item["name"]: item for item in reqs}
        self.assertEqual(by_name["numpy"]["resolved_version"], "1.26.4")
        self.assertEqual(by_name["pandas"]["resolved_version"], "2.1.4")
        self.assertEqual(by_name["tzdata"]["operator"], ">=")
        self.assertEqual(by_name["tzdata"]["resolved_version"], "2024.1")

    def test_unresolved_lower_bound_fails_loudly(self):
        with self.assertRaises(ValueError):
            MODULE.parse_requirements("requests>=2.0\n")

    def test_unpinned_line_fails_loudly(self):
        with self.assertRaises(ValueError):
            MODULE.parse_requirements("numpy\n")

    def test_tzdata_bound_above_resolution_rejected(self):
        # D5. The recorded 2024.1 resolution must not satisfy >=9999.
        with self.assertRaises(ValueError):
            MODULE.parse_requirements("tzdata>=9999\n")
        with self.assertRaises(ValueError):
            MODULE.parse_requirements("tzdata>=2024.2\n")
        reqs = MODULE.parse_requirements("tzdata>=2022.1\n")
        self.assertEqual(reqs[0]["resolved_version"], "2024.1")

    def test_normalised_duplicate_names_rejected(self):
        # D5. Underscore and hyphen spellings are one distribution.
        with self.assertRaises(ValueError):
            MODULE.parse_requirements(
                "python-dateutil==2.8.2\npython_dateutil==2.8.2\n"
            )
        with self.assertRaises(ValueError):
            MODULE.parse_requirements("Python.Dateutil==2.8.2\npython-dateutil==2.8.2\n")
        reqs = MODULE.parse_requirements("python_dateutil==2.8.2\n")
        self.assertEqual(reqs[0]["name"], "python-dateutil")


class WheelMatchTest(unittest.TestCase):
    def test_platform_wheel_cp312_linux_x86_64(self):
        self.assertTrue(
            MODULE.wheel_matches_target(
                "numpy-1.26.4-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl"
            )
        )
        self.assertTrue(
            MODULE.wheel_matches_target(
                "demo-1.0-cp312-abi3-manylinux_2_28_x86_64.whl"
            )
        )

    def test_universal_wheel(self):
        self.assertTrue(MODULE.wheel_matches_target("six-1.16.0-py2.py3-none-any.whl"))
        self.assertTrue(MODULE.wheel_matches_target("tzdata-2024.1-py2.py3-none-any.whl"))
        self.assertTrue(MODULE.wheel_matches_target("demo-1.0-py3-none-any.whl"))

    def test_wrong_python_or_platform_rejected(self):
        for filename in (
            "numpy-1.26.4-cp311-cp311-manylinux_2_17_x86_64.whl",
            "numpy-1.26.4-cp312-cp312-manylinux_2_17_aarch64.whl",
            "numpy-1.26.4-cp312-cp312-win_amd64.whl",
            "numpy-1.26.4.tar.gz",
        ):
            self.assertFalse(MODULE.wheel_matches_target(filename), filename)

    def test_latent_wrong_picks_rejected(self):
        # D5 probes from the independent review.
        for filename in (
            "demo-1.0-py2-none-any.whl",  # py2 only universal
            "demo-1.0-cp312-cp311-manylinux_2_17_x86_64.whl",  # wrong abi
            "demo-1.0-cp312-none-manylinux_2_17_x86_64.whl",  # no abi
            "demo-1.0-cp312-cp312-manylinux_2_99_x86_64.whl",  # unbounded baseline
            "demo-1.0-cp312-cp312-linux_x86_64.whl",  # plain linux, no baseline
            "demo-1.0-cp312-cp312-musllinux_1_2_x86_64.whl",
            "demo-1.0-cp311-abi3-manylinux_2_17_x86_64.whl",
        ):
            self.assertFalse(MODULE.wheel_matches_target(filename), filename)


class ChooseWheelTest(unittest.TestCase):
    def files(self, *filenames):
        return [
            {"packagetype": "bdist_wheel", "filename": name} for name in filenames
        ]

    def test_platform_wheel_preferred_over_universal(self):
        chosen = MODULE.choose_wheel(
            self.files(
                "demo-1.0-py2.py3-none-any.whl",
                "demo-1.0-cp312-cp312-manylinux_2_17_x86_64.whl",
            ),
            "demo",
            "1.0",
        )
        self.assertEqual(
            chosen["filename"], "demo-1.0-cp312-cp312-manylinux_2_17_x86_64.whl"
        )

    def test_oldest_manylinux_baseline_preferred(self):
        chosen = MODULE.choose_wheel(
            self.files(
                "demo-1.0-cp312-cp312-manylinux_2_28_x86_64.whl",
                "demo-1.0-cp312-cp312-manylinux_2_17_x86_64.whl",
                "demo-1.0-cp312-cp312-linux_x86_64.whl",
            ),
            "demo",
            "1.0",
        )
        self.assertEqual(
            chosen["filename"], "demo-1.0-cp312-cp312-manylinux_2_17_x86_64.whl"
        )

    def test_wrong_distribution_or_version_not_chosen(self):
        with self.assertRaises(ValueError):
            MODULE.choose_wheel(
                self.files("other-1.0-py3-none-any.whl", "demo-2.0-py3-none-any.whl"),
                "demo",
                "1.0",
            )


class LicenceRecordTest(unittest.TestCase):
    def test_actual_members_separate_from_headers(self):
        with tempfile.TemporaryDirectory() as tmp:
            wheel = make_wheel(
                Path(tmp) / "demo-1.0-py3-none-any.whl",
                licence_members=(
                    "demo-1.0.dist-info/LICENSE",
                    "demo/NOTICE.txt",
                    "demo/sub/COPYING.md",
                ),
            )
            record = MODULE.licence_from_wheel(wheel)
        self.assertEqual(record["metadata_name"], "demo")
        self.assertEqual(record["metadata_license"], "MIT")
        self.assertEqual(record["metadata_license_files"], [])
        self.assertEqual(
            record["license_members"],
            ["demo-1.0.dist-info/LICENSE", "demo/NOTICE.txt", "demo/sub/COPYING.md"],
        )
        self.assertEqual(
            record["metadata_license_classifiers"],
            ["License :: OSI Approved :: MIT License"],
        )


class VerifyTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.req = self.dir / "requirements.txt"
        self.req.write_text("demo==1.0\n")
        self.wheel = make_wheel(self.dir / "demo-1.0-py3-none-any.whl")
        self.entry = entry_for(self.wheel)

    def tearDown(self):
        self.tmp.cleanup()

    def verify(self, manifest):
        path = self.dir / "manifest.json"
        path.write_text(json.dumps(manifest))
        return MODULE.verify(self.req, self.dir, path)

    def test_verify_passes_honest_wheelhouse(self):
        self.verify(manifest_for(self.req, [self.entry]))

    def test_verify_fails_when_wheel_missing(self):
        self.wheel.unlink()
        with self.assertRaises(ValueError):
            self.verify(manifest_for(self.req, [self.entry]))

    def test_extra_manifest_entry_and_file_rejected(self):
        evil = make_wheel(
            self.dir / "evil-1.0-py3-none-any.whl", name="evil"
        )
        manifest = manifest_for(
            self.req, [self.entry, entry_for(evil, name="evil")]
        )
        with self.assertRaises(ValueError) as caught:
            self.verify(manifest)
        self.assertIn("extra manifest entries", str(caught.exception))

    def test_extra_wheel_file_rejected(self):
        make_wheel(self.dir / "evil-1.0-py3-none-any.whl", name="evil")
        with self.assertRaises(ValueError):
            self.verify(manifest_for(self.req, [self.entry]))

    def test_duplicate_entries_rejected(self):
        manifest = manifest_for(self.req, [self.entry, copy.deepcopy(self.entry)])
        with self.assertRaises(ValueError) as caught:
            self.verify(manifest)
        self.assertIn("duplicate", str(caught.exception))

    def test_duplicate_normalised_names_rejected(self):
        other = copy.deepcopy(self.entry)
        other["name"] = "Demo"
        manifest = manifest_for(self.req, [self.entry, other])
        with self.assertRaises(ValueError):
            self.verify(manifest)

    def test_fake_file_with_self_consistent_manifest_rejected(self):
        # The audit tamper shape. The manifest records the fake file's
        # own size and hash, so internal consistency alone would pass.
        fake = self.dir / "demo-1.0-py3-none-any.whl"
        fake.write_bytes(b"not a wheel at all")
        entry = copy.deepcopy(self.entry)
        entry["size_bytes"] = fake.stat().st_size
        entry["sha256"] = entry["pypi_sha256"] = MODULE.sha256_file(fake)
        entry.pop("licence", None)
        with self.assertRaises(ValueError) as caught:
            self.verify(manifest_for(self.req, [entry]))
        self.assertIn("not a readable wheel zip", str(caught.exception))

    def test_zero_and_mismatched_hashes_rejected(self):
        for mutate in (
            lambda e: e.update(sha256="0" * 64, pypi_sha256="0" * 64),
            lambda e: e.update(pypi_sha256="0" * 64),
            lambda e: e.update(pypi_sha256="f" * 64),
            lambda e: e.update(sha256="not-a-hash"),
        ):
            entry = copy.deepcopy(self.entry)
            mutate(entry)
            with self.assertRaises(ValueError):
                self.verify(manifest_for(self.req, [entry]))

    def test_wrong_target_and_bounds_rejected(self):
        for key, value in (
            ("target", "cp311 linux x86_64"),
            ("resolved_lower_bounds", {"tzdata": "9999.1"}),
            ("schema", "something-else/9"),
        ):
            manifest = manifest_for(self.req, [self.entry])
            manifest[key] = value
            with self.assertRaises(ValueError):
                self.verify(manifest)

    def test_script_hash_binding(self):
        manifest = manifest_for(self.req, [self.entry])
        manifest["script_sha256"] = "a" * 64
        with self.assertRaises(ValueError) as caught:
            self.verify(manifest)
        self.assertIn("script_sha256", str(caught.exception))

    def test_filename_distribution_and_version_must_match_entry(self):
        other = make_wheel(self.dir / "other-1.0-py3-none-any.whl", name="other")
        entry = entry_for(other, name="demo")
        entry["pypi_json_url"] = "https://pypi.org/pypi/demo/1.0/json"
        with self.assertRaises(ValueError):
            self.verify(manifest_for(self.req, [entry]))
        newer = make_wheel(self.dir / "demo-2.0-py3-none-any.whl", version="2.0")
        entry = entry_for(newer, version="1.0")
        entry["url"] = "https://files.pythonhosted.org/packages/aa/bb/demo-2.0-py3-none-any.whl"
        with self.assertRaises(ValueError):
            self.verify(manifest_for(self.req, [entry]))

    def test_url_host_and_pypi_record_must_match(self):
        for key, value in (
            ("url", "https://evil.example/demo-1.0-py3-none-any.whl"),
            ("url", "http://files.pythonhosted.org/packages/demo-1.0-py3-none-any.whl"),
            ("pypi_json_url", "https://pypi.org/pypi/demo/2.0/json"),
            ("pypi_json_url", "https://evil.example/pypi/demo/1.0/json"),
        ):
            entry = copy.deepcopy(self.entry)
            entry[key] = value
            with self.assertRaises(ValueError):
                self.verify(manifest_for(self.req, [entry]))

    def test_wrong_tags_rejected_in_verify(self):
        for filename in (
            "demo-1.0-py2-none-any.whl",
            "demo-1.0-cp312-cp311-manylinux_2_17_x86_64.whl",
            "demo-1.0-cp312-cp312-manylinux_2_99_x86_64.whl",
            "demo-1.0-cp312-cp312-linux_x86_64.whl",
        ):
            wheel = make_wheel(self.dir / filename)
            entry = entry_for(wheel)
            with self.assertRaises(ValueError, msg=filename):
                self.verify(manifest_for(self.req, [entry]))
            wheel.unlink()

    def test_licence_record_must_match_wheel(self):
        entry = copy.deepcopy(self.entry)
        entry["licence"]["license_members"] = []
        with self.assertRaises(ValueError):
            self.verify(manifest_for(self.req, [entry]))

    def test_dist_info_identity_must_match(self):
        wheel = make_wheel(
            self.dir / "demo-1.0-py3-none-any.whl", name="impostor"
        )
        entry = entry_for(wheel)
        entry.pop("licence", None)
        with self.assertRaises(ValueError):
            self.verify(manifest_for(self.req, [entry]))


class PinnedBundleTamperTest(unittest.TestCase):
    """D1 audit probe against the real pinned set, in tmp only."""

    def build_fake_bundle(self, tmp):
        req = tmp / "requirements.txt"
        req.write_text(
            "numpy==1.26.4\npandas==2.1.4\npython-dateutil==2.8.2\n"
            "six==1.16.0\npytz==2024.1\ntzdata>=2022.1\n"
        )
        entries = []
        for name, pinned in MODULE.EXPECTED_PINNED_WHEELS.items():
            fake = tmp / pinned["filename"]
            fake.write_bytes(b"fake wheel bytes for " + name.encode())
            sha = MODULE.sha256_file(fake)
            operator_version = ">=2022.1" if name == "tzdata" else f"=={pinned['version']}"
            entries.append(
                {
                    "name": name,
                    "requirement": f"{name}{operator_version}",
                    "resolved_version": pinned["version"],
                    "filename": pinned["filename"],
                    "url": f"https://files.pythonhosted.org/packages/aa/{pinned['filename']}",
                    "pypi_json_url": f"https://pypi.org/pypi/{name}/{pinned['version']}/json",
                    "size_bytes": fake.stat().st_size,
                    # Self consistent fake hashes, plus a zero pypi hash
                    # on numpy exactly as in the audit probe.
                    "sha256": sha,
                    "pypi_sha256": "0" * 64 if name == "numpy" else sha,
                }
            )
        evil = tmp / "evil-1.0-py3-none-any.whl"
        evil.write_bytes(b"evil")
        evil_sha = hashlib.sha256(b"evil").hexdigest()
        entries.append(
            {
                "name": "evil",
                "resolved_version": "1.0",
                "filename": evil.name,
                "url": f"https://files.pythonhosted.org/packages/aa/{evil.name}",
                "pypi_json_url": "https://pypi.org/pypi/evil/1.0/json",
                "size_bytes": evil.stat().st_size,
                "sha256": evil_sha,
                "pypi_sha256": evil_sha,
            }
        )
        manifest = manifest_for(req, entries)
        manifest_path = tmp / "manifest.json"
        manifest_path.write_text(json.dumps(manifest))
        return req, manifest_path

    def test_audit_tamper_probe_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            req, manifest_path = self.build_fake_bundle(Path(tmp))
            with self.assertRaises(ValueError) as caught:
                MODULE.verify(req, Path(tmp), manifest_path)
        message = str(caught.exception)
        self.assertIn("extra manifest entries", message)
        self.assertIn("zero hash", message)
        self.assertIn("embedded pinned", message)

    def test_canonical_manifest_requires_script_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            req, manifest_path = self.build_fake_bundle(Path(tmp))
            manifest = json.loads(manifest_path.read_text())
            del manifest["script_sha256"]
            manifest_path.write_text(json.dumps(manifest))
            with self.assertRaises(ValueError) as caught:
                MODULE.verify(req, Path(tmp), manifest_path)
        self.assertIn("no script_sha256", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
