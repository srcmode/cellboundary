"""Build and verify an offline wheelhouse for requirements-preflight.txt.

Stdlib only. Downloads public wheels from PyPI for CPython 3.12 on
linux x86_64 (universal wheels accepted where the project publishes only
those), verifies each file against the sha256 digest PyPI publishes for
that exact file, and writes a hash manifest recording filename, version,
source URL, size, sha256 and licence records taken from the actual
dist-info inside each wheel plus the PyPI record.

Trust model. Verify-only is offline and makes no network call. For the
six pinned distributions below it does not trust the manifest alone:
EXPECTED_PINNED_WHEELS embeds the exact filename, size and sha256 that
PyPI published for each pinned wheel (acquired 2026-12-22 and reproduced
by the independent review), and verify rejects any manifest entry or file
that differs, any extra or duplicate entry, and any fake or zero hash.
For any other requirement set, verify proves internal consistency
against the supplied manifest plus the structural checks in verify();
provenance then still depends on trusting that manifest or checking it
against PyPI through a separate route. The manifest records this
script's own sha256, and verify rejects a manifest whose recorded
script hash differs from the running script. For the canonical
requirements file the script hash record is required, not optional.

Licence records are an inventory for human review, not legal advice and
not a claim that redistribution is lawful. Bundled component licence
members are enumerated by exact member path only; their texts are not
read or summarised here.

The requirements file pins every distribution exactly except tzdata,
which carries a lower bound. A lower bound is not reproducible, so this
script resolves it to one exact version recorded in RESOLVED_LOWER_BOUNDS
below, checks that resolution satisfies the bound, and fails loudly for
any other non-exact requirement. Change that mapping deliberately,
never silently, and re-run to refresh the manifest and the embedded
pinned records together.

Usage:
    python3 scripts/build_offline_wheelhouse.py --wheelhouse build/wheelhouse \
        --manifest build/wheelhouse/manifest.json
    python3 scripts/build_offline_wheelhouse.py --wheelhouse build/wheelhouse \
        --manifest build/wheelhouse/manifest.json --verify-only

Then install with no network (Python, venv and pip are prerequisites):
    pip install --no-index --find-links build/wheelhouse \
        -r requirements-preflight.txt
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REQUIREMENTS = ROOT / "requirements-preflight.txt"
PYPI_JSON = "https://pypi.org/pypi/{name}/{version}/json"
USER_AGENT = "cellboundary-offline-wheelhouse/1.0"
MANIFEST_SCHEMA = "cellboundary-offline-wheelhouse/1"
# hashes.json is a hand assembled proof record carrying the same wheel
# records plus execution results. Verify accepts its schema so the proof
# record itself can be checked, and binds it through script_sha256.
ACCEPTED_SCHEMAS = {MANIFEST_SCHEMA, "cellboundary-offline-bundle-proof/1"}

# Exact resolutions for the only lower-bound requirements allowed.
# tzdata 2024.1 satisfies tzdata>=2022.1 and matches the pytz 2024.1
# companion pin era, keeping the bundle on one tz database vintage.
RESOLVED_LOWER_BOUNDS = {"tzdata": "2024.1"}

TARGET_PYTHON_TAG = "cp312"
TARGET = "cp312 linux x86_64"
# Highest manylinux glibc baseline accepted for a platform wheel. A
# baseline beyond this (for example manylinux_2_99) is not a real target
# this bundle claims to run on and is rejected rather than guessed at.
MAX_MANYLINUX_BASELINE = (2, 28)

# Embedded provenance for the pinned bundle. Filename, size and sha256
# are the values PyPI published for these exact files, verified at
# acquisition on 2026-12-22 and reproduced by the independent review.
# Verify requires an exact match whenever a requirement names one of
# these distributions at this version, so a tampered manifest cannot
# legitimise a fake wheel by recording the fake file's own hash.
EXPECTED_PINNED_WHEELS = {
    "numpy": {
        "version": "1.26.4",
        "filename": "numpy-1.26.4-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl",
        "size_bytes": 17950613,
        "sha256": "675d61ffbfa78604709862923189bad94014bef562cc35cf61d3a07bba02a7ed",
    },
    "pandas": {
        "version": "2.1.4",
        "filename": "pandas-2.1.4-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl",
        "size_bytes": 11673138,
        "sha256": "e9f17f2b6fc076b2a0078862547595d66244db0f41bf79fc5f64a5c4d635bead",
    },
    "python-dateutil": {
        "version": "2.8.2",
        "filename": "python_dateutil-2.8.2-py2.py3-none-any.whl",
        "size_bytes": 247702,
        "sha256": "961d03dc3453ebbc59dbdea9e4e11c5651520a876d0f4db161e8674aae935da9",
    },
    "six": {
        "version": "1.16.0",
        "filename": "six-1.16.0-py2.py3-none-any.whl",
        "size_bytes": 11053,
        "sha256": "8abb2f1d86890a2dfb989f9a77cfcfd3e47c2a354b01111771326f8aa26e0254",
    },
    "pytz": {
        "version": "2024.1",
        "filename": "pytz-2024.1-py2.py3-none-any.whl",
        "size_bytes": 505474,
        "sha256": "328171f4e3623139da4983451950b28e95ac706e13f3f2630a879749e7a8b319",
    },
    "tzdata": {
        "version": "2024.1",
        "filename": "tzdata-2024.1-py2.py3-none-any.whl",
        "size_bytes": 345370,
        "sha256": "9068bc196136463f5245e51efda838afa15aaeca9903f49050dfa2679db4d252",
    },
}

# The canonical requirement set for which a script hash record in the
# manifest is mandatory.
CANONICAL_REQUIREMENTS = {
    "numpy": "1.26.4",
    "pandas": "2.1.4",
    "python-dateutil": "2.8.2",
    "six": "1.16.0",
    "pytz": "2024.1",
    "tzdata": "2024.1",
}

ZERO_SHA256 = "0" * 64
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
LICENCE_MEMBER_RE = re.compile(
    r"(?i)(^|/)(licen[cs]e|copying|notice)([._-].*)?$"
)


def normalize_name(name: str) -> str:
    """PEP 503 normalisation. python_dateutil and python-dateutil agree."""
    return re.sub(r"[-_.]+", "-", str(name)).lower()


def version_key(version: str) -> tuple:
    """Comparable key for the dotted numeric versions used here."""
    parts = []
    for chunk in re.split(r"[.!+_-]", str(version)):
        if chunk.isdigit():
            parts.append((1, int(chunk), ""))
        elif chunk:
            parts.append((0, 0, chunk))
    return tuple(parts)


def parse_requirements(text: str) -> list[dict]:
    """Return [{name, operator, version, resolved_version}] or raise.

    Names are normalised before duplicate checks and PyPI lookup, and a
    recorded lower bound resolution must actually satisfy the bound.
    """
    out = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        match = re.fullmatch(r"([A-Za-z0-9_.-]+)\s*(==|>=)\s*([A-Za-z0-9_.!+-]+)", line)
        if not match:
            raise ValueError(f"unsupported requirement line: {raw!r}")
        raw_name, operator, version = match.groups()
        name = normalize_name(raw_name)
        if operator == "==":
            resolved = version
        elif name in RESOLVED_LOWER_BOUNDS:
            resolved = RESOLVED_LOWER_BOUNDS[name]
            if version_key(resolved) < version_key(version):
                raise ValueError(
                    f"recorded resolution {name}=={resolved} does not satisfy "
                    f"the lower bound {name}>={version}"
                )
        else:
            raise ValueError(
                f"{name}{operator}{version} is not an exact pin and has no "
                "recorded resolution in RESOLVED_LOWER_BOUNDS"
            )
        out.append(
            {
                "name": name,
                "operator": operator,
                "version": version,
                "resolved_version": resolved,
            }
        )
    if not out:
        raise ValueError("no requirements parsed")
    names = [item["name"] for item in out]
    if len(set(names)) != len(names):
        raise ValueError(f"duplicate requirements after name normalisation: {names}")
    return out


def parse_wheel_filename(filename: str) -> dict | None:
    """Split a wheel filename into distribution, version and tag sets."""
    if not isinstance(filename, str) or not filename.endswith(".whl"):
        return None
    if "/" in filename or "\\" in filename:
        return None
    parts = filename[: -len(".whl")].split("-")
    if len(parts) not in (5, 6):
        return None
    distribution, version = parts[0], parts[1]
    python_tags, abi_tags, platform_tags = parts[-3], parts[-2], parts[-1]
    if not distribution or not version:
        return None
    return {
        "distribution": distribution,
        "normalized_distribution": normalize_name(distribution),
        "version": version,
        "python_tags": python_tags.split("."),
        "abi_tags": abi_tags.split("."),
        "platform_tags": platform_tags.split("."),
    }


def _manylinux_baseline(platform_tag: str) -> tuple | None:
    """Glibc baseline of a manylinux x86_64 tag, or None if not one."""
    match = re.fullmatch(r"manylinux_(\d+)_(\d+)_x86_64", platform_tag)
    if match:
        return (int(match.group(1)), int(match.group(2)))
    legacy = {
        "manylinux1_x86_64": (2, 5),
        "manylinux2010_x86_64": (2, 12),
        "manylinux2014_x86_64": (2, 17),
    }
    return legacy.get(platform_tag)


def wheel_matches_target(filename: str) -> bool:
    """True only for a wheel this bundle claims runs on cp312 linux x86_64.

    Universal wheels need platform any, abi none and a py3 or cp312
    python tag, so a py2 only wheel is rejected. Platform wheels need
    the cp312 python tag, an abi tag compatible with cp312 (cp312 or
    abi3, never cp311 or none), and every platform tag a manylinux
    x86_64 tag with a bounded glibc baseline. Plain linux_x86_64 is
    rejected because it carries no glibc baseline promise.
    """
    parsed = parse_wheel_filename(filename)
    if parsed is None:
        return False
    pythons = parsed["python_tags"]
    abis = parsed["abi_tags"]
    platforms = parsed["platform_tags"]
    if platforms == ["any"]:
        return abis == ["none"] and any(
            tag in ("py3", TARGET_PYTHON_TAG) for tag in pythons
        )
    if TARGET_PYTHON_TAG not in pythons:
        return False
    if not abis or any(abi not in (TARGET_PYTHON_TAG, "abi3") for abi in abis):
        return False
    for tag in platforms:
        baseline = _manylinux_baseline(tag)
        if baseline is None or baseline > MAX_MANYLINUX_BASELINE:
            return False
    return True


def choose_wheel(files: list[dict], name: str, version: str) -> dict:
    """Pick the single best wheel file entry from PyPI release files.

    A compatible platform wheel is preferred over a universal wheel, and
    among platform wheels the oldest manylinux baseline wins because it
    runs on the widest set of linux x86_64 hosts.
    """
    wheels = []
    for item in files:
        if item.get("packagetype") != "bdist_wheel":
            continue
        filename = item.get("filename", "")
        parsed = parse_wheel_filename(filename)
        if parsed is None:
            continue
        if parsed["normalized_distribution"] != normalize_name(name):
            continue
        if parsed["version"] != version:
            continue
        if wheel_matches_target(filename):
            wheels.append(item)
    if not wheels:
        raise ValueError(f"no cp312 linux x86_64 or universal wheel for {name} {version}")

    def sort_key(item: dict) -> tuple:
        parsed = parse_wheel_filename(item["filename"])
        platforms = parsed["platform_tags"]
        if platforms == ["any"]:
            return (1, (0, 0), item["filename"])
        baselines = [_manylinux_baseline(tag) for tag in platforms]
        return (0, min(baselines), item["filename"])

    wheels.sort(key=sort_key)
    return wheels[0]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def script_sha256() -> str:
    return sha256_file(Path(__file__).resolve())


def licence_from_wheel(path: Path) -> dict:
    """Licence record from the actual dist-info inside the wheel.

    Metadata header values (License, License-Expression, License-File,
    licence classifiers) are recorded as separate fields from the exact
    licence, copying and notice member paths present in the archive.
    A metadata License value can be a copyright line rather than a
    licence name, so it is recorded verbatim and never renamed. Member
    texts are enumerated by path only and are not read.
    """
    info = {
        "metadata_name": None,
        "metadata_version": None,
        "metadata_license": None,
        "metadata_license_expression": None,
        "metadata_license_files": [],
        "metadata_license_classifiers": [],
        "license_members": [],
        "license_members_note": (
            "licence, copying and notice members enumerated by exact "
            "member path only. Bundled component licence texts were not "
            "read. This inventory is not legal advice and does not claim "
            "lawful redistribution, which needs human licence review of "
            "the bundle as transferred."
        ),
    }
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        info["license_members"] = sorted(
            member for member in names if LICENCE_MEMBER_RE.search(member)
        )
        metadata_members = [
            member for member in names if member.endswith(".dist-info/METADATA")
        ]
        if len(metadata_members) != 1:
            raise ValueError(
                f"{path.name} has {len(metadata_members)} dist-info METADATA "
                "members, expected exactly one"
            )
        text = archive.read(metadata_members[0]).decode("utf-8", "replace")
    for line in text.splitlines():
        if not line.strip():
            break  # end of the header block, body text is not metadata
        if line.startswith((" ", "\t")):
            continue  # folded continuation of the previous header
        key, sep, value = line.partition(":")
        if not sep:
            continue
        value = value.strip()
        if key == "Name":
            info["metadata_name"] = value
        elif key == "Version":
            info["metadata_version"] = value
        elif key == "License-Expression":
            info["metadata_license_expression"] = value or None
        elif key == "License-File":
            if value:
                info["metadata_license_files"].append(value)
        elif key == "License":
            if value and value != "UNKNOWN":
                info["metadata_license"] = value
        elif key == "Classifier" and value.startswith("License ::"):
            info["metadata_license_classifiers"].append(value)
    return info


def fetch_json(url: str) -> dict:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.loads(response.read().decode("utf-8"))


def download(url: str, dest: Path) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(request, timeout=300) as response, tmp.open("wb") as out:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    tmp.replace(dest)


def _base_commit() -> str | None:
    try:
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    commit = result.stdout.strip()
    return commit if result.returncode == 0 and commit else None


def build(requirements_path: Path, wheelhouse: Path, manifest_path: Path) -> dict:
    requirements = parse_requirements(requirements_path.read_text())
    wheelhouse.mkdir(parents=True, exist_ok=True)
    entries = []
    for req in requirements:
        name, version = req["name"], req["resolved_version"]
        payload = fetch_json(PYPI_JSON.format(name=name, version=version))
        info = payload.get("info", {})
        if info.get("version") != version:
            raise ValueError(f"PyPI returned {info.get('version')} for {name} {version}")
        chosen = choose_wheel(payload.get("urls", []), name, version)
        filename = chosen["filename"]
        expected_sha = chosen.get("digests", {}).get("sha256")
        if not expected_sha or not SHA256_RE.match(expected_sha) or expected_sha == ZERO_SHA256:
            raise ValueError(f"PyPI publishes no usable sha256 for {filename}")
        pinned = EXPECTED_PINNED_WHEELS.get(name)
        if pinned and pinned["version"] == version:
            if filename != pinned["filename"] or expected_sha != pinned["sha256"]:
                raise ValueError(
                    f"PyPI now offers {filename} sha256 {expected_sha} for "
                    f"{name} {version}, which differs from the embedded "
                    "pinned record. Update the pinned record deliberately."
                )
        dest = wheelhouse / filename
        if dest.exists() and sha256_file(dest) == expected_sha:
            action = "already_present_verified"
        else:
            download(chosen["url"], dest)
            action = "downloaded"
        actual_sha = sha256_file(dest)
        if actual_sha != expected_sha:
            raise ValueError(
                f"sha256 mismatch for {filename}: got {actual_sha} "
                f"expected {expected_sha} from PyPI"
            )
        size = dest.stat().st_size
        if chosen.get("size") is not None and size != chosen["size"]:
            raise ValueError(f"size mismatch for {filename}: {size} != {chosen['size']}")
        classifiers = [
            item for item in info.get("classifiers", []) if item.startswith("License ::")
        ]
        entries.append(
            {
                "name": name,
                "requirement": f"{name}{req['operator']}{req['version']}",
                "resolved_version": version,
                "filename": filename,
                "url": chosen["url"],
                "pypi_json_url": PYPI_JSON.format(name=name, version=version),
                "size_bytes": size,
                "sha256": actual_sha,
                "pypi_sha256": expected_sha,
                "action": action,
                "licence": {
                    "pypi_license_field_first_line": (info.get("license") or "").splitlines()[0][:300] if info.get("license") else None,
                    "pypi_license_field_note": "PyPI licence field recorded verbatim. It can be a copyright line, not a licence name. Full texts are inside the wheel members listed here.",
                    "pypi_license_classifiers": classifiers,
                    "pypi_home_page": info.get("home_page") or info.get("project_url"),
                    "pypi_project_urls": info.get("project_urls") or {},
                    **licence_from_wheel(dest),
                },
            }
        )
        print(f"{action} {filename} {size} bytes sha256 {actual_sha}")
    manifest = {
        "schema": MANIFEST_SCHEMA,
        "target": TARGET,
        "requirements_file": str(requirements_path),
        "requirements_sha256": sha256_file(requirements_path),
        "script": "scripts/build_offline_wheelhouse.py",
        "script_sha256": script_sha256(),
        "base_commit": _base_commit(),
        "index_source": "PyPI public JSON API and files.pythonhosted.org",
        "resolved_lower_bounds": RESOLVED_LOWER_BOUNDS,
        "total_size_bytes": sum(item["size_bytes"] for item in entries),
        "wheels": entries,
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(f"manifest {manifest_path} wheels {len(entries)} total {manifest['total_size_bytes']} bytes")
    return manifest


def verify(requirements_path: Path, wheelhouse: Path, manifest_path: Path) -> dict:
    """Offline check. No network. Fails loudly on any defect.

    Rejects extra, duplicate and missing manifest entries, filename
    distribution or version that disagrees with the entry, sha256 that
    differs from pypi_sha256, zero or malformed hashes, a wrong target
    or changed resolved lower bounds, a download URL off
    files.pythonhosted.org, a PyPI record URL that does not match the
    name and version, a recorded script hash that differs from this
    script, a fake file that is not a real wheel zip with matching
    dist-info name and version, a licence record that disagrees with
    the wheel itself, and any pinned wheel that differs from the
    embedded EXPECTED_PINNED_WHEELS record.
    """
    requirements = parse_requirements(requirements_path.read_text())
    manifest = json.loads(manifest_path.read_text())
    if not isinstance(manifest, dict):
        raise ValueError("manifest is not a JSON object")
    errors = []

    if manifest.get("schema") not in ACCEPTED_SCHEMAS:
        errors.append(f"manifest schema {manifest.get('schema')!r} is not accepted")
    if manifest.get("target") != TARGET:
        errors.append(f"manifest target {manifest.get('target')!r} != {TARGET!r}")
    if manifest.get("resolved_lower_bounds") != RESOLVED_LOWER_BOUNDS:
        errors.append(
            f"manifest resolved_lower_bounds {manifest.get('resolved_lower_bounds')!r} "
            f"!= script constants {RESOLVED_LOWER_BOUNDS!r}"
        )
    if manifest.get("requirements_sha256") != sha256_file(requirements_path):
        errors.append("manifest was built for a different requirements file")

    canonical = {req["name"]: req["resolved_version"] for req in requirements} == CANONICAL_REQUIREMENTS
    recorded_script_sha = manifest.get("script_sha256")
    if recorded_script_sha is None:
        if canonical:
            errors.append(
                "manifest records no script_sha256, so nothing binds it to "
                "the script that produced the wheel records"
            )
    elif recorded_script_sha != script_sha256():
        errors.append(
            "manifest script_sha256 does not match the running script, so "
            "the wheel records were produced by a different script version"
        )

    wheels = manifest.get("wheels")
    if not isinstance(wheels, list) or not all(isinstance(item, dict) for item in wheels):
        raise ValueError("wheelhouse verification failed\nmanifest wheels is not a list of objects")

    # Exactly one entry per requirement and no others. An extra entry
    # must never legitimise its own extra file.
    entry_names = [normalize_name(item.get("name", "")) for item in wheels]
    if len(set(entry_names)) != len(entry_names):
        errors.append(f"duplicate manifest entries after name normalisation: {entry_names}")
    required_names = [req["name"] for req in requirements]
    extra_entries = sorted(set(entry_names) - set(required_names))
    if extra_entries:
        errors.append(f"extra manifest entries with no requirement: {extra_entries}")
    missing_entries = sorted(set(required_names) - set(entry_names))
    if missing_entries:
        errors.append(f"manifest has no wheel for: {missing_entries}")
    filenames = [item.get("filename") for item in wheels]
    if len(set(filenames)) != len(filenames):
        errors.append(f"duplicate manifest filenames: {filenames}")

    total = manifest.get("total_size_bytes", manifest.get("total_wheel_bytes"))
    sizes = [item.get("size_bytes") for item in wheels]
    if total is not None and all(isinstance(size, int) for size in sizes):
        if total != sum(sizes):
            errors.append(f"manifest total {total} != sum of wheel sizes {sum(sizes)}")

    by_name = {}
    for item in wheels:
        by_name.setdefault(normalize_name(item.get("name", "")), item)

    for req in requirements:
        entry = by_name.get(req["name"])
        if entry is None:
            continue
        name, version = req["name"], req["resolved_version"]
        label = f"{name} {version}"
        if normalize_name(entry.get("name", "")) != name:
            errors.append(f"{label} manifest name {entry.get('name')!r} does not match")
        if entry.get("resolved_version") != version:
            errors.append(
                f"{label} manifest version {entry.get('resolved_version')!r} "
                f"!= resolved {version!r}"
            )
        expected_requirement = f"{name}{req['operator']}{req['version']}"
        if entry.get("requirement") is not None and entry["requirement"] != expected_requirement:
            errors.append(
                f"{label} manifest requirement {entry['requirement']!r} "
                f"!= {expected_requirement!r}"
            )
        filename = entry.get("filename")
        parsed = parse_wheel_filename(filename) if isinstance(filename, str) else None
        if parsed is None:
            errors.append(f"{label} filename {filename!r} is not a wheel filename")
            continue
        if parsed["normalized_distribution"] != name:
            errors.append(
                f"{label} filename distribution {parsed['distribution']!r} "
                "does not match the entry name"
            )
        if parsed["version"] != version:
            errors.append(
                f"{label} filename version {parsed['version']!r} "
                f"!= resolved version {version!r}"
            )
        if not wheel_matches_target(filename):
            errors.append(f"{filename} does not match the {TARGET} target")

        sha = entry.get("sha256")
        pypi_sha = entry.get("pypi_sha256")
        for field, value in (("sha256", sha), ("pypi_sha256", pypi_sha)):
            if not isinstance(value, str) or not SHA256_RE.match(value):
                errors.append(f"{label} {field} {value!r} is not a sha256 hex digest")
            elif value == ZERO_SHA256:
                errors.append(f"{label} {field} is the zero hash")
        if isinstance(sha, str) and isinstance(pypi_sha, str) and sha != pypi_sha:
            errors.append(f"{label} sha256 != pypi_sha256")
        size = entry.get("size_bytes")
        if not isinstance(size, int) or isinstance(size, bool) or size <= 0:
            errors.append(f"{label} size_bytes {size!r} is not a positive integer")

        url = entry.get("url")
        url_parts = urllib.parse.urlsplit(url) if isinstance(url, str) else None
        if (
            url_parts is None
            or url_parts.scheme != "https"
            or url_parts.hostname != "files.pythonhosted.org"
            or Path(url_parts.path).name != filename
        ):
            errors.append(f"{label} url {url!r} is not the files.pythonhosted.org URL for {filename}")
        expected_json_url = PYPI_JSON.format(name=name, version=version)
        if entry.get("pypi_json_url") != expected_json_url:
            errors.append(
                f"{label} pypi_json_url {entry.get('pypi_json_url')!r} "
                f"!= {expected_json_url!r}"
            )

        pinned = EXPECTED_PINNED_WHEELS.get(name)
        if pinned and pinned["version"] == version:
            if filename != pinned["filename"]:
                errors.append(
                    f"{label} filename {filename!r} != embedded pinned "
                    f"filename {pinned['filename']!r}"
                )
            if sha != pinned["sha256"] or pypi_sha != pinned["sha256"]:
                errors.append(f"{label} hash differs from the embedded pinned sha256")
            if size != pinned["size_bytes"]:
                errors.append(f"{label} size differs from the embedded pinned size")

        path = wheelhouse / filename
        if not path.exists():
            errors.append(f"missing wheel file {path}")
            continue
        if isinstance(size, int) and path.stat().st_size != size:
            errors.append(f"size mismatch {path}")
        if isinstance(sha, str) and sha256_file(path) != sha:
            errors.append(f"sha256 mismatch {path}")
        # A fake file carrying a wheel filename fails here even if a
        # tampered manifest records the fake file's own size and hash.
        try:
            actual_licence = licence_from_wheel(path)
        except (OSError, ValueError, zipfile.BadZipFile) as error:
            errors.append(f"{filename} is not a readable wheel zip: {error}")
            continue
        if normalize_name(actual_licence["metadata_name"] or "") != name:
            errors.append(
                f"{filename} dist-info Name {actual_licence['metadata_name']!r} "
                f"does not match {name!r}"
            )
        if actual_licence["metadata_version"] != version:
            errors.append(
                f"{filename} dist-info Version "
                f"{actual_licence['metadata_version']!r} != {version!r}"
            )
        recorded = entry.get("licence")
        if isinstance(recorded, dict):
            checks = [
                ("license_members", actual_licence["license_members"]),
                ("metadata_license_files", actual_licence["metadata_license_files"]),
                # Legacy field name for the License-File headers.
                ("license_files", actual_licence["metadata_license_files"]),
                ("metadata_license", actual_licence["metadata_license"]),
                ("metadata_license_expression", actual_licence["metadata_license_expression"]),
                ("metadata_license_classifiers", actual_licence["metadata_license_classifiers"]),
                ("metadata_name", actual_licence["metadata_name"]),
                ("metadata_version", actual_licence["metadata_version"]),
            ]
            for field, actual in checks:
                if field in recorded and recorded[field] != actual:
                    errors.append(
                        f"{label} recorded licence {field} {recorded[field]!r} "
                        f"!= actual wheel record {actual!r}"
                    )

    extra_files = sorted(
        path.name for path in wheelhouse.glob("*.whl") if path.name not in set(filenames)
    )
    if extra_files:
        errors.append(f"unexpected wheels in wheelhouse: {extra_files}")
    if errors:
        raise ValueError("wheelhouse verification failed\n" + "\n".join(errors))
    print(f"verified {len(requirements)} wheels in {wheelhouse} offline")
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--requirements", type=Path, default=DEFAULT_REQUIREMENTS)
    parser.add_argument("--wheelhouse", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--verify-only", action="store_true",
                        help="check an existing wheelhouse against the manifest and the embedded pinned records, no network")
    args = parser.parse_args()
    try:
        if args.verify_only:
            verify(args.requirements, args.wheelhouse, args.manifest)
        else:
            build(args.requirements, args.wheelhouse, args.manifest)
            verify(args.requirements, args.wheelhouse, args.manifest)
    except (OSError, ValueError) as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
