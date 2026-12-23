"""Build manifests from local files and run Transfer Preflight in one command.

No hand written manifest is needed. For h5ad input only obs and var
metadata are read. X, raw, layers, obsm values, and obsp values are never
read. Identifiers are hashed with one run key that is never written out,
so the pair remains comparable without exporting raw cell or donor ids.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import secrets
from pathlib import Path

from cellboundary.manifest_builder import (
    ManifestBuildError,
    add_builder_arguments,
    build_manifest,
    gate_summary_lines,
    options_from_args,
    redact_report,
)
from cellboundary.transfer_preflight import OPERATIONS, render_markdown, run_preflight, validate_report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path, help="Reference h5ad csv npz or parquet file.")
    parser.add_argument("--candidate", required=True, type=Path, help="Candidate h5ad csv npz or parquet file.")
    parser.add_argument("--out-dir", type=Path, default=Path("preflight-out"))
    parser.add_argument("--operation", default="bounded_pipeline_comparison", choices=OPERATIONS)
    parser.add_argument("--redacted", action="store_true", help="Also write a redacted report and hash gene and label strings.")
    add_builder_arguments(parser)
    args = parser.parse_args()
    if args.redacted:
        args.redact_genes_and_labels = True
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    record_name = "auto_manifest_build_record.json"
    key = secrets.token_bytes(32)
    try:
        reference, reference_record = build_manifest(
            args.reference, options_from_args(args, evidence_ref=record_name, hash_key=key)
        )
        candidate, candidate_record = build_manifest(
            args.candidate, options_from_args(args, evidence_ref=record_name, hash_key=key)
        )
    except (ManifestBuildError, OSError, ValueError) as error:
        raise SystemExit(f"manifest build failed. {error}") from None
    reference_bytes = (json.dumps(reference, indent=2, sort_keys=True) + "\n").encode()
    candidate_bytes = (json.dumps(candidate, indent=2, sort_keys=True) + "\n").encode()
    (out / "reference_manifest.json").write_bytes(reference_bytes)
    (out / "candidate_manifest.json").write_bytes(candidate_bytes)
    build_record = {
        "local_only": True,
        "network_used": False,
        "telemetry_used": False,
        "raw_counts_read": False,
        "hash_key_exported": False,
        "reference": reference_record,
        "candidate": candidate_record,
    }
    (out / record_name).write_text(json.dumps(build_record, indent=2, sort_keys=True) + "\n")
    report = run_preflight(
        reference,
        candidate,
        operation=args.operation,
        input_hashes={
            "reference_manifest": hashlib.sha256(reference_bytes).hexdigest(),
            "candidate_manifest": hashlib.sha256(candidate_bytes).hexdigest(),
        },
        evidence_base=Path.cwd(),
    )
    errors = validate_report(report)
    if errors:
        raise SystemExit("invalid report. " + "; ".join(errors))
    (out / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    (out / "report.md").write_text(render_markdown(report))
    if args.redacted:
        redacted = redact_report(report)
        (out / "report.redacted.json").write_text(json.dumps(redacted, indent=2, sort_keys=True) + "\n")
        (out / "report.redacted.md").write_text(render_markdown(redacted))
    print("\n".join(gate_summary_lines(report)))
    print(f"Wrote manifests build record and reports to {out}. Raw counts read false. Network used false.")
    raise SystemExit({"PASS": 0, "FAIL": 10, "UNKNOWN": 11}[report["overall_disposition"]])


if __name__ == "__main__":
    main()
