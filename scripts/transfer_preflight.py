"""Run CellBoundary Transfer Preflight on two saved artifact manifests."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path

from cellboundary.transfer_preflight import OPERATIONS, load_manifest, render_markdown, run_preflight, validate_report


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--operation", default="direct_embedding_comparison", choices=OPERATIONS)
    parser.add_argument("--json-out", required=True, type=Path)
    parser.add_argument("--markdown-out", required=True, type=Path)
    parser.add_argument("--evidence-base", type=Path, default=Path.cwd())
    args = parser.parse_args()
    paths = [args.reference, args.candidate, args.json_out, args.markdown_out]
    resolved = [path.resolve() for path in paths]
    same_file = any(paths[i].exists() and paths[j].exists() and paths[i].samefile(paths[j]) for i in range(len(paths)) for j in range(i + 1, len(paths)))
    if len(set(resolved)) != len(resolved) or same_file:
        raise SystemExit("input and output paths must be distinct")
    input_bytes = {}
    try:
        for path in (args.reference, args.candidate):
            input_bytes[path] = path.read_bytes()
        reference = load_manifest(args.reference)
        candidate = load_manifest(args.candidate)
    except (OSError, ValueError) as error:
        raise SystemExit(f"invalid input: {error}") from None
    report = run_preflight(
        reference,
        candidate,
        operation=args.operation,
        input_hashes={"reference_manifest": hashlib.sha256(input_bytes[args.reference]).hexdigest(), "candidate_manifest": hashlib.sha256(input_bytes[args.candidate]).hexdigest()},
        evidence_base=args.evidence_base,
    )
    errors = validate_report(report)
    if errors:
        raise SystemExit("invalid report: " + "; ".join(errors))
    evidence_paths = set()
    for manifest in (reference, candidate):
        for item in manifest.get("pretraining_overlap", {}).get("evidence_refs", []):
            ref = Path(str(item.get("ref", "")))
            evidence_paths.add((ref if ref.is_absolute() else args.evidence_base / ref).resolve())
    if {args.json_out.resolve(), args.markdown_out.resolve()} & evidence_paths:
        raise SystemExit("output paths must not overwrite pretraining evidence")
    if args.json_out.is_dir() or args.markdown_out.is_dir():
        raise SystemExit("output paths must be files")
    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.markdown_out.parent.mkdir(parents=True, exist_ok=True)
    payloads = [(args.json_out, json.dumps(report, indent=2, sort_keys=True) + "\n"), (args.markdown_out, render_markdown(report))]
    temps = []
    try:
        for target, payload in payloads:
            fd, temp_name = tempfile.mkstemp(dir=target.parent, prefix=".transfer-preflight-")
            temps.append((Path(temp_name), target))
            with os.fdopen(fd, "w") as handle:
                handle.write(payload)
        for temp, target in temps:
            os.replace(temp, target)
    finally:
        for temp, _ in temps:
            if temp.exists():
                temp.unlink()
    print(report["overall_disposition"])
    raise SystemExit({"PASS": 0, "FAIL": 10, "UNKNOWN": 11}[report["overall_disposition"]])


if __name__ == "__main__":
    main()
