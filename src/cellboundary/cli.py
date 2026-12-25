"""CellBoundary command line interface.

Installed subcommands cover every documented flow without a repository
checkout. inspect, preflight, auto, manifest, verify-report and
migrate-report, with verify and migrate as short aliases, explain
for UNKNOWN remediation, plus schemas to list or export the packaged JSON schemas.

Exit codes. PASS 0, FAIL 10, UNKNOWN 11, invalid input 2.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import secrets
import sys
import tempfile
from importlib import metadata, resources
from pathlib import Path

from . import __version__
from .checkpoint_registry import CHECKPOINTS
from .evidence_integrity import make_provenance_record, utc_now_iso, verify_report_evidence
from .inspect import inspect_cohort, inspect_summary_lines
from .remediation import render_remediation
from .manifest_builder import (
    ManifestBuildError,
    add_builder_arguments,
    build_manifest,
    gate_summary_lines,
    options_from_args,
    redact_report,
)
from .transfer_preflight import (
    OPERATIONS,
    load_manifest,
    load_report,
    migrate_report,
    render_markdown,
    run_preflight,
    validate_report,
)

EXIT_CODES = {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}


def _package_version() -> str:
    try:
        return metadata.version("cellboundary")
    except metadata.PackageNotFoundError:
        return __version__


def _distinct_paths(paths: list[Path]) -> bool:
    resolved = [path.resolve() for path in paths]
    if len(set(resolved)) != len(resolved):
        return False
    return not any(
        paths[i].exists() and paths[j].exists() and paths[i].samefile(paths[j])
        for i in range(len(paths)) for j in range(i + 1, len(paths))
    )


def run_preflight_pair(args: argparse.Namespace) -> int:
    """Two manifest preflight. Invalid input raises ValueError."""
    paths = [args.reference, args.candidate, args.json_out, args.markdown_out]
    if not _distinct_paths(paths):
        raise ValueError("input and output paths must be distinct")
    input_bytes = {}
    for path in (args.reference, args.candidate):
        input_bytes[path] = path.read_bytes()
    reference = load_manifest(args.reference)
    candidate = load_manifest(args.candidate)
    report = run_preflight(
        reference,
        candidate,
        operation=args.operation,
        input_hashes={
            "reference_manifest": hashlib.sha256(input_bytes[args.reference]).hexdigest(),
            "candidate_manifest": hashlib.sha256(input_bytes[args.candidate]).hexdigest(),
        },
        evidence_base=args.evidence_base,
    )
    errors = validate_report(report)
    if errors:
        raise ValueError("invalid report: " + "; ".join(errors))
    evidence_paths = set()
    for manifest in (reference, candidate):
        refs = list(manifest.get("evidence_refs", []))
        gate_evidence = manifest.get("gate_evidence")
        if isinstance(gate_evidence, dict):
            for values in gate_evidence.values():
                if isinstance(values, list):
                    refs.extend(values)
        pretraining = manifest.get("pretraining_overlap", {})
        if isinstance(pretraining, dict):
            for item in pretraining.get("evidence_refs", []):
                if isinstance(item, dict):
                    refs.append(str(item.get("ref", "")))
        for record in manifest.get("evidence_provenance", []):
            if isinstance(record, dict):
                refs.append(str(record.get("ref", "")))
        for ref in refs:
            ref_path = Path(str(ref))
            evidence_paths.add(
                (ref_path if ref_path.is_absolute()
                 else args.evidence_base / ref_path).resolve())
    if {args.json_out.resolve(), args.markdown_out.resolve()} & evidence_paths:
        raise ValueError("output paths must not overwrite evidence")
    if args.json_out.is_dir() or args.markdown_out.is_dir():
        raise ValueError("output paths must be files")
    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.markdown_out.parent.mkdir(parents=True, exist_ok=True)
    payloads = [
        (args.json_out, json.dumps(report, indent=2, sort_keys=True) + "\n"),
        (args.markdown_out, render_markdown(report)),
    ]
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
    return EXIT_CODES[report["overall_disposition"]]


def run_auto_pair(args: argparse.Namespace) -> int:
    """Build manifests from local files and run preflight in one command."""
    if args.redacted:
        args.redact_genes_and_labels = True
        args.redact_source_identity = True
    out = args.out_dir
    record_name = "auto_manifest_build_record.json"
    key = secrets.token_bytes(32)
    # Build before creating outputs so a missing artifact writes no report.
    reference, reference_record = build_manifest(
        args.reference, options_from_args(args, evidence_ref=record_name, hash_key=key))
    candidate, candidate_record = build_manifest(
        args.candidate, options_from_args(args, evidence_ref=record_name, hash_key=key))
    out.mkdir(parents=True, exist_ok=True)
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
    build_record_bytes = (json.dumps(build_record, indent=2, sort_keys=True) + "\n").encode()
    (out / record_name).write_bytes(build_record_bytes)
    provenance = reference.get("provenance", {})
    evidence_record = make_provenance_record(
        record_name,
        data=build_record_bytes,
        created_at=utc_now_iso(),
        source_identity="cellboundary auto manifest builder metadata only",
        software_name="cellboundary.manifest_builder",
        software_version=str(reference_record.get("builder_version", "")) or None,
        dataset_id=provenance.get("dataset_id"),
        checkpoint_id=provenance.get("checkpoint_id"),
    )
    report = run_preflight(
        reference,
        candidate,
        operation=args.operation,
        input_hashes={
            "reference_manifest": hashlib.sha256(reference_bytes).hexdigest(),
            "candidate_manifest": hashlib.sha256(candidate_bytes).hexdigest(),
        },
        evidence_base=[out, Path.cwd()],
        evidence_records=[evidence_record],
        trust_framework_computed_digests=True,
    )
    errors = validate_report(report)
    if errors:
        raise ValueError("invalid report. " + "; ".join(errors))
    (out / "report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    (out / "report.md").write_text(render_markdown(report))
    if args.redacted:
        redacted = redact_report(report, hash_key=key)
        (out / "report.redacted.json").write_text(
            json.dumps(redacted, indent=2, sort_keys=True) + "\n")
        (out / "report.redacted.md").write_text(render_markdown(redacted))
    print("\n".join(gate_summary_lines(report)))
    print(f"Wrote manifests build record and reports to {out}. No raw counts were read and no network was used.")
    return EXIT_CODES[report["overall_disposition"]]


def run_build_manifest(args: argparse.Namespace) -> int:
    """Build one manifest from local artifact metadata."""
    if not _distinct_paths([args.input, args.out, args.record_out]):
        raise ValueError("input, manifest and build record paths must differ")
    manifest, record = build_manifest(
        args.input,
        options_from_args(
            args,
            artifact_id=args.artifact_id,
            dataset_id=args.dataset_id,
            dataset_version=args.dataset_version,
            dataset_provenance=args.dataset_provenance,
            evidence_ref=args.record_out.name,
        ),
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.record_out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    args.record_out.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {args.out} and {args.record_out}. No raw counts were read and no network was used.")
    return 0


def _schema_names() -> list[str]:
    try:
        entries = resources.files("cellboundary").joinpath("schemas").iterdir()
        return sorted(entry.name for entry in entries if entry.name.endswith(".json"))
    except (FileNotFoundError, ModuleNotFoundError, TypeError):
        return []


def run_schemas(args: argparse.Namespace) -> int:
    names = _schema_names()
    if not names:
        raise ValueError("packaged schemas are not available in this installation")
    if args.out_dir is None:
        print("\n".join(names))
        return 0
    args.out_dir.mkdir(parents=True, exist_ok=True)
    base = resources.files("cellboundary").joinpath("schemas")
    for name in names:
        (args.out_dir / name).write_bytes(base.joinpath(name).read_bytes())
    print(f"Wrote {len(names)} schemas to {args.out_dir}.")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="cellboundary")
    parser.add_argument("--version", action="version",
                        version=f"cellboundary {_package_version()}")
    sub = parser.add_subparsers(dest="command", required=True)

    inspect = sub.add_parser(
        "inspect",
        help="Inspect one h5ad cohort against a known checkpoint contract using metadata only.",
    )
    inspect.add_argument("cohort", type=Path, help="Local h5ad cohort file. X count values are never read.")
    inspect.add_argument("--checkpoint", required=True, choices=sorted(CHECKPOINTS), help="Known checkpoint. One of " + ", ".join(sorted(CHECKPOINTS)))
    inspect.add_argument("--checkpoint-vocab", type=Path, help="Local checkpoint vocab.json, token list, CSV, or text file for exact overlap.")
    inspect.add_argument("--checkpoint-config", type=Path, help="Local checkpoint config JSON metadata. Parsed as data only. Weights and code are never loaded.")
    inspect.add_argument("--checkpoint-file", type=Path, help="Local checkpoint file to hash for identity. Weights are never loaded.")
    inspect.add_argument("--vocabulary-version", help="Version of the supplied checkpoint vocabulary file from source evidence.")
    inspect.add_argument("--checkpoint-vocab-complete", action="store_true", help="Assert the supplied vocabulary file is the complete checkpoint vocabulary including special tokens.")
    inspect.add_argument("--gene-mapping", type=Path, help="Optional local HGNC alias mapping CSV with source and target columns.")
    inspect.add_argument("--out-dir", type=Path, default=Path("cellboundary-inspect-out"), help="Output directory. Default cellboundary-inspect-out.")
    inspect.add_argument("--donor-column", help="Obs column naming donors. Auto detected when omitted.")
    inspect.add_argument("--label-column", help="Obs column naming labels. Auto detected when omitted.")
    inspect.add_argument("--batch-column", help="Obs column naming batches. Auto detected when omitted.")
    inspect.add_argument("--partition-column", help="Obs column naming train test partitions. Auto detected when omitted.")
    inspect.add_argument("--gene-id-column", help="Var column naming gene identifiers. Auto detected when omitted.")
    inspect.add_argument("--genes-per-cell-column", help="Detected genes per cell obs metadata column. Auto detected when omitted.")
    inspect.add_argument("--input-scale", help="Documented cohort input scale. Never inferred from counts.")
    inspect.add_argument("--preprocessing-step", action="append", default=[], help="Recorded candidate preprocessing step. Repeat in order.")
    inspect.add_argument("--allow-unmatched-genes", action="store_true", help="Record that candidate genes outside the checkpoint vocabulary are dropped under a documented policy.")
    inspect.add_argument("--require-verified-evidence", action="store_true", help="Kept for compatibility. PASS always requires VERIFIED evidence, with or without this flag.")
    inspect.add_argument("--organism", help="Organism name recorded as supplied evidence.")
    inspect.add_argument("--redacted", action="store_true", help="Pseudonymize gene, label, column name and source identity strings in every output with keyed tokens. Pseudonymization is not anonymization.")

    preflight = sub.add_parser(
        "preflight",
        help="Run Transfer Preflight on two saved artifact manifests.",
    )
    preflight.add_argument("--reference", required=True, type=Path, help="Reference manifest JSON.")
    preflight.add_argument("--candidate", required=True, type=Path, help="Candidate manifest JSON.")
    preflight.add_argument("--operation", default="direct_embedding_comparison", choices=OPERATIONS, help="Named reuse operation. Default direct_embedding_comparison.")
    preflight.add_argument("--json-out", required=True, type=Path, help="Where to write the JSON report.")
    preflight.add_argument("--markdown-out", required=True, type=Path, help="Where to write the Markdown report.")
    preflight.add_argument("--evidence-base", type=Path, default=Path.cwd(), help="Directory evidence paths are resolved under. Default current directory.")

    auto = sub.add_parser(
        "auto",
        help="Build manifests from local files and run Transfer Preflight in one command.",
    )
    auto.add_argument("--reference", required=True, type=Path, help="Reference h5ad csv npz or parquet file.")
    auto.add_argument("--candidate", required=True, type=Path, help="Candidate h5ad csv npz or parquet file.")
    auto.add_argument("--out-dir", type=Path, default=Path("preflight-out"), help="Output directory. Default preflight-out.")
    auto.add_argument("--operation", default="bounded_pipeline_comparison", choices=OPERATIONS, help="Named reuse operation. Default bounded_pipeline_comparison. This differs from preflight, which defaults to direct embedding comparison.")
    auto.add_argument("--redacted", action="store_true", help="Also write a redacted report and pseudonymize gene, label, column name and source identity strings with keyed tokens. Pseudonymization is not anonymization.")
    add_builder_arguments(auto)

    manifest = sub.add_parser(
        "manifest",
        help="Build one Transfer Preflight manifest from local artifact metadata.",
    )
    manifest.add_argument("--input", required=True, type=Path, help="Local artifact file to read metadata from.")
    manifest.add_argument("--out", required=True, type=Path, help="Where to write the manifest JSON.")
    manifest.add_argument("--record-out", type=Path, default=Path("auto_manifest_build_record.json"), help="Where to write the build record. Default auto_manifest_build_record.json.")
    manifest.add_argument("--artifact-id", help="Artifact identifier recorded as supplied.")
    manifest.add_argument("--dataset-id", help="Dataset identifier recorded as supplied.")
    manifest.add_argument("--dataset-version", help="Dataset version recorded as supplied.")
    manifest.add_argument("--dataset-provenance", help="Dataset provenance note recorded as supplied.")
    add_builder_arguments(manifest)

    verify = sub.add_parser(
        "verify-report", aliases=["verify"],
        help="Recompute evidence digests for a saved report and detect modified or missing evidence.",
    )
    verify.add_argument("report", type=Path, help="Saved Transfer Preflight report JSON.")
    verify.add_argument(
        "--evidence-base",
        type=Path,
        action="append",
        required=True,
        help="Directory containing referenced evidence files. Repeat for supplied vocabulary, mapping, config, or checkpoint files.",
    )

    migrate = sub.add_parser(
        "migrate-report", aliases=["migrate"],
        help="Explicitly migrate a legacy report to schema 1.3 without inventing provenance or compatibility.",
    )
    migrate.add_argument("report", type=Path, help="Legacy Transfer Preflight report JSON.")
    migrate.add_argument("--out", type=Path, required=True, help="Migrated report JSON output path.")

    explain = sub.add_parser(
        "explain", aliases=["remediation"],
        help="Explain UNKNOWN gates in a saved report as a work queue, highest priority actions first, with the exact evidence that resolves each one. UNKNOWN stays blocking.",
    )
    explain.add_argument("report", type=Path, help="Saved Transfer Preflight or inspect report JSON.")
    explain.add_argument("--format", choices=("text", "markdown", "json"), default="text", help="Output format. Default text.")

    schemas = sub.add_parser(
        "schemas",
        help="List packaged JSON schemas, or export them with --out-dir.",
    )
    schemas.add_argument("--out-dir", type=Path, help="Directory to write packaged schema files into. Existing files with the same names are overwritten.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    command = args.command
    try:
        if command == "inspect":
            report, record, out = inspect_cohort(
                args.cohort,
                args.checkpoint,
                args.out_dir,
                donor_column=args.donor_column,
                label_column=args.label_column,
                batch_column=args.batch_column,
                partition_column=args.partition_column,
                gene_id_column=args.gene_id_column,
                genes_per_cell_column=args.genes_per_cell_column,
                checkpoint_vocab=args.checkpoint_vocab,
                gene_mapping=args.gene_mapping,
                input_scale=args.input_scale,
                organism=args.organism,
                redacted=args.redacted,
                checkpoint_config=args.checkpoint_config,
                checkpoint_file=args.checkpoint_file,
                vocabulary_version=args.vocabulary_version,
                checkpoint_vocab_complete=args.checkpoint_vocab_complete,
                preprocessing_steps=tuple(args.preprocessing_step),
                allow_unmatched_genes=args.allow_unmatched_genes,
                require_verified_evidence=args.require_verified_evidence,
            )
            print("\n".join(inspect_summary_lines(report, record, out)))
            return int(record["exit_code"])
        if command == "preflight":
            return run_preflight_pair(args)
        if command == "auto":
            return run_auto_pair(args)
        if command == "manifest":
            return run_build_manifest(args)
        if command in ("explain", "remediation"):
            report = load_report(args.report)
            errors = validate_report(report)
            if errors:
                raise ValueError("invalid report: " + "; ".join(errors))
            print(render_remediation(report, args.format), end="")
            return EXIT_CODES[report["overall_disposition"]]
        if command == "schemas":
            return run_schemas(args)
        if command in ("verify-report", "verify"):
            report = load_report(args.report)
            result = verify_report_evidence(report, args.evidence_base)
            print(f"Evidence integrity {result['status']}. Verification basis {result['verification_basis']}.")
            print("Reason codes " + ", ".join(result["reason_codes"]) + ".")
            for item in result["items"]:
                print(f"{item.get('ref') or 'UNKNOWN'} {item['status']} " + ", ".join(item["reason_codes"]))
            print("SHA-256 proves integrity against the recorded digest, not truth of the contents.")
            return {"VERIFIED": 0, "INVALID": 10, "MISSING": 11, "UNVERIFIED": 11}[result["status"]]
        if command in ("migrate-report", "migrate"):
            if args.out.resolve() == args.report.resolve():
                raise ValueError("output path must differ from input report path")
            migrated = migrate_report(load_report(args.report))
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(json.dumps(migrated, indent=2, sort_keys=True) + "\n")
            print(
                f"Migrated report to schema {migrated['schema_version']}. "
                f"Overall {migrated['overall_disposition']}. "
                f"Evidence {migrated['evidence_integrity']['status']}. "
                f"Checkpoint {migrated['checkpoint_compatibility']['status']}."
            )
            return 0
    except (ManifestBuildError, OSError, ValueError) as error:
        print(f"{command} failed. {error}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
