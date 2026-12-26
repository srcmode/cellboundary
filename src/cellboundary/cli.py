"""CellBoundary command line interface.

Installed subcommands cover every documented flow without a repository
checkout. inspect, preflight, auto, manifest, verify-report and
migrate-report, with verify and migrate as short aliases, explain
for UNKNOWN remediation, kit for the external validation kit,
tutorial for the AnnData tutorial, plus schemas to list or export
the packaged JSON schemas. Kit and tutorial live in the package, so
a wheel install carries the commands and packaged schemas with
no checkout. It does not carry the docs, the sample report or the
audit page. Those stay in the repository.

Exit codes. PASS 0, FAIL 10, UNKNOWN 11, invalid input 2.
verify-report also uses 12 for a consistent but unauthenticated
unsigned report. See --expected-report-sha256.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import secrets
import sys
from importlib import metadata, resources
from pathlib import Path

from . import __version__
from .checkpoint_registry import CHECKPOINTS
from .evidence_integrity import (
    COMPATIBLE_SCOPE,
    PASS_SCOPE,
    VERIFIED_SCOPE,
    crosscheck_manifest_provenance,
    make_provenance_record,
    manifest_measured_values,
    utc_now_iso,
    verify_report_evidence,
)
from ._safe_output import check_output_paths, ensure_output_dir, safe_write_bytes, safe_write_text
from .evidence_plan import render_evidence_plan
from .gate_families import render_family_view
from .inspect import inspect_cohort, inspect_summary_lines
from .remediation import _escape_rendered, render_remediation
from .manifest_builder import (
    ManifestBuildError,
    add_builder_arguments,
    build_manifest,
    gate_summary_lines,
    load_evidence_sidecar,
    options_from_args,
    redact_report,
)
from .transfer_preflight import (
    OPERATIONS,
    load_manifest_bytes,
    load_report,
    load_report_bytes,
    read_manifest_bytes,
    read_report_bytes,
    migrate_report,
    render_markdown,
    run_preflight,
    validate_report,
)

EXIT_CODES = {"PASS": 0, "FAIL": 10, "UNKNOWN": 11}


def _annotate_scopes(report: dict) -> dict:
    """Attach scope qualifiers inside the existing report sections.

    The top level report keys are a fixed contract, so pass_scope
    and verified_scope ride in the evidence section and
    compatible_scope rides in the checkpoint section. Every PASS,
    VERIFIED, and COMPATIBLE token in the JSON then carries its
    recorded fields only qualifier with it.
    """
    evidence = report.get("evidence_integrity")
    if isinstance(evidence, dict):
        evidence.setdefault("pass_scope", PASS_SCOPE)
        evidence.setdefault("verified_scope", VERIFIED_SCOPE)
        evidence.setdefault("compatible_scope", COMPATIBLE_SCOPE)
    checkpoint = report.get("checkpoint_compatibility")
    if isinstance(checkpoint, dict):
        checkpoint.setdefault("compatible_scope", COMPATIBLE_SCOPE)
    return report


def _cap_pass_for_provenance(report: dict, findings: list) -> dict:
    """Cap PASS at UNKNOWN when manifest provenance disagrees.

    Findings are code and text pairs from
    crosscheck_manifest_provenance. The finding text travels in the
    warnings list and its report quality mirror, so the saved
    report stays inside the report contract.
    """
    if not findings:
        return report
    for code, finding in findings:
        warning = f"Provenance cross check {code}. {finding} PASS is capped at UNKNOWN until the provenance record agrees with the evidence list."
        for holder in (report, report.get("report_quality") or {}):
            warnings = holder.get("warnings")
            if isinstance(warnings, list) and warning not in warnings:
                warnings.append(warning)
    if report.get("overall_disposition") == "PASS":
        report["overall_disposition"] = "UNKNOWN"
        quality = report.get("report_quality")
        if isinstance(quality, dict):
            quality["overall_disposition"] = "UNKNOWN"
        for holder in (report, quality or {}):
            codes = holder.get("reason_codes")
            if isinstance(codes, list):
                holder["reason_codes"] = sorted(
                    "OVERALL_UNKNOWN" if code == "OVERALL_PASS" else code
                    for code in codes)
    return report


def _discover_local_evidence_records(
    manifests: tuple[dict, dict], evidence_base: Path,
) -> list[dict]:
    """Bind referenced local files when a manifest omits their records.

    ``manifest`` and ``auto`` already emit provenance records. A user may
    also build two manifests separately and then invoke ``preflight``. In
    that workflow the manifest's explicit evidence reference is enough to
    locate the file, but the old CLI passed no corresponding record to the
    integrity checker and reported ``EVIDENCE_REF_WITHOUT_PROVENANCE``.
    The discovered record is deliberately conservative: it hashes the file
    and names the CLI as the recorder, but leaves scientific identity and
    claims absent. Thus the reference is bound and auditable without being
    upgraded to VERIFIED merely because the file exists.
    """
    records: list[dict] = []
    recorded_refs = {
        str(record.get("ref")).strip()
        for manifest in manifests
        for record in manifest.get("evidence_provenance", [])
        if isinstance(record, dict) and record.get("ref")
    }
    refs: set[str] = set()
    for manifest in manifests:
        for ref in manifest.get("evidence_refs", []):
            if isinstance(ref, str) and ref.strip():
                refs.add(ref.strip())
    for ref in sorted(refs - recorded_refs):
        path = Path(ref)
        path = path if path.is_absolute() else evidence_base / path
        if not path.is_file():
            continue
        records.append(make_provenance_record(
            ref,
            path=path,
            created_at=utc_now_iso(),
            source_identity="local evidence file supplied to cellboundary preflight",
            software_name="cellboundary.cli",
            software_version=__version__,
            evidence_id=ref,
            kind="evidence_record",
        ))
    return records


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


def _extract_field_sources(raw: bytes) -> tuple[dict, object]:
    """Load a manifest, extracting provenance.field_sources first.

    The manifest schema does not carry field_sources yet, so a
    manifest that records it would fail schema validation before
    the provenance cross check could cap PASS at UNKNOWN. Parsing
    here is as strict as the manifest loader. Duplicate keys and
    non standard constants are rejected, and the stripped manifest
    still goes through load_manifest_bytes validation.
    """
    def reject_duplicates(pairs):
        data = {}
        for key, value in pairs:
            if key in data:
                raise ValueError("duplicate JSON key in manifest")
            data[key] = value
        return data

    def reject_constant(value):
        raise ValueError("non standard JSON constant in manifest")

    try:
        data = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant)
    except RecursionError as error:
        raise ValueError("manifest JSON is nested too deeply") from error
    except (ValueError, UnicodeDecodeError):
        # Let the manifest loader produce its own error for input
        # that is not a JSON object at all.
        return load_manifest_bytes(raw), None
    if not isinstance(data, dict):
        return load_manifest_bytes(raw), None
    provenance = data.get("provenance")
    sources = None
    if isinstance(provenance, dict) and "field_sources" in provenance:
        sources = provenance.pop("field_sources")
        raw = json.dumps(data).encode()
    return load_manifest_bytes(raw), sources


def run_preflight_pair(args: argparse.Namespace) -> int:
    """Two manifest preflight. Invalid input raises ValueError."""
    paths = [args.reference, args.candidate, args.json_out, args.markdown_out]
    if not _distinct_paths(paths):
        raise ValueError("input and output paths must be distinct")
    # Read each manifest once, under the size cap, and hash and parse
    # the same bytes. Reading whole files first would bypass the cap
    # and could hash different bytes from the ones judged.
    input_bytes = {
        path: read_manifest_bytes(path)
        for path in (args.reference, args.candidate)}
    # Provenance cross check at issuance. Dangling field_sources,
    # duplicate evidence ids, malformed hashes, and claims that
    # disagree with the manifest cap PASS at UNKNOWN below. The
    # manifest schema does not carry provenance.field_sources yet,
    # so it is extracted before schema validation, checked here,
    # and removed from the copy the gates judge. The recorded
    # input hash still covers the file as read.
    reference, reference_sources = _extract_field_sources(
        input_bytes[args.reference])
    candidate, candidate_sources = _extract_field_sources(
        input_bytes[args.candidate])
    discovered_evidence_records = _discover_local_evidence_records(
        (reference, candidate), args.evidence_base)
    provenance_findings = []
    for manifest, sources in ((reference, reference_sources),
                              (candidate, candidate_sources)):
        checked = dict(manifest)
        if sources is not None:
            provenance = manifest.get("provenance")
            checked["provenance"] = {
                **(provenance if isinstance(provenance, dict) else {}),
                "field_sources": sources}
        provenance_findings += crosscheck_manifest_provenance(checked)
    report = run_preflight(
        reference,
        candidate,
        operation=args.operation,
        input_hashes={
            "reference_manifest": hashlib.sha256(input_bytes[args.reference]).hexdigest(),
            "candidate_manifest": hashlib.sha256(input_bytes[args.candidate]).hexdigest(),
        },
        evidence_base=args.evidence_base,
        evidence_records=discovered_evidence_records,
    )
    errors = validate_report(report)
    if errors:
        raise ValueError("invalid report: " + "; ".join(errors))
    _annotate_scopes(report)
    _cap_pass_for_provenance(report, provenance_findings)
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
    check_output_paths(
        [args.json_out, args.markdown_out],
        [args.reference, args.candidate, *sorted(evidence_paths)])
    safe_write_text(
        args.json_out,
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        inputs=[args.reference, args.candidate, *sorted(evidence_paths)])
    safe_write_text(
        args.markdown_out, render_markdown(report),
        inputs=[args.reference, args.candidate, *sorted(evidence_paths)])
    print(report["overall_disposition"])
    print(PASS_SCOPE)
    print(VERIFIED_SCOPE)
    print(COMPATIBLE_SCOPE)
    return EXIT_CODES[report["overall_disposition"]]


def run_auto_pair(args: argparse.Namespace) -> int:
    """Build manifests from local files and run preflight in one command."""
    if args.redacted:
        if args.identity_mode == "raw":
            raise ValueError(
                "--redacted cannot be combined with --identity-mode raw. "
                "Raw mode writes real cell, donor and batch identifiers.")
        args.redact_genes_and_labels = True
        args.redact_source_identity = True
    out = args.out_dir
    record_name = "auto_manifest_build_record.json"
    # A redacted run writes only the redacted report. Writing the
    # unredacted report beside it would make sharing the bundle
    # share the unredacted report.
    output_names = [
        "reference_manifest.json", "candidate_manifest.json", record_name,
    ] + (
        ["report.redacted.json", "report.redacted.md", "evidence_plan.md"]
        if args.redacted else ["report.json", "report.md", "evidence_plan.md"])
    input_paths = [
        args.reference, args.candidate, args.gene_mapping,
        args.label_definitions, args.checkpoint_file,
        args.pretraining_evidence,
    ]
    if out.is_symlink():
        raise ValueError("refusing symlinked output directory")
    # Refuse symlinked outputs and input collisions before building,
    # so a planted name in the output directory cannot destroy an
    # input or redirect a report outside the directory.
    check_output_paths([out / name for name in output_names], input_paths)
    key = secrets.token_bytes(32)
    # Build before creating outputs so a missing artifact writes no report.
    def side_overrides(side: str) -> dict[str, Any]:
        overrides: dict[str, Any] = {}
        for column in ("donor", "label", "batch", "partition",
                       "gene_id", "genes_per_cell"):
            value = getattr(args, f"{side}_{column}_column", None)
            if value is not None:
                overrides[f"{column}_column"] = value
        return overrides

    reference, reference_record = build_manifest(
        args.reference, options_from_args(
            args, evidence_ref=record_name, hash_key=key,
            **side_overrides("reference")))
    candidate, candidate_record = build_manifest(
        args.candidate, options_from_args(
            args, evidence_ref=record_name, hash_key=key,
            **side_overrides("candidate")))
    ensure_output_dir(out)
    reference_bytes = (json.dumps(reference, indent=2, sort_keys=True) + "\n").encode()
    candidate_bytes = (json.dumps(candidate, indent=2, sort_keys=True) + "\n").encode()
    safe_write_bytes(out / "reference_manifest.json", reference_bytes, inputs=input_paths)
    safe_write_bytes(out / "candidate_manifest.json", candidate_bytes, inputs=input_paths)
    # Measured values both manifests agree on. The build record
    # evidence measures these, and its provenance claims them, so
    # the evidence is bound to the manifests it supports instead
    # of measuring unrelated values.
    reference_measured = manifest_measured_values(reference)
    candidate_measured = manifest_measured_values(candidate)
    agreed_measured = {
        field: value for field, value in reference_measured.items()
        if candidate_measured.get(field) == value
        and field in ("vocabulary_size", "donor_count", "cell_count",
                      "label_set", "label_count", "accession_ids",
                      "checkpoint_sha256", "embedding_dimension",
                      "sequence_limit", "overlap_level", "replicates")}
    build_record = {
        "local_only": True,
        "network_used": False,
        "telemetry_used": False,
        "raw_counts_read": False,
        "hash_key_exported": False,
        "measured": agreed_measured,
        "reference": reference_record,
        "candidate": candidate_record,
    }
    build_record_bytes = (json.dumps(build_record, indent=2, sort_keys=True) + "\n").encode()
    safe_write_bytes(out / record_name, build_record_bytes, inputs=input_paths)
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
        evidence_id="auto-manifest-build-record",
        kind="build_record",
        claims=agreed_measured or None,
    )
    report = run_preflight(
        reference,
        candidate,
        operation=args.operation,
        input_hashes={
            "reference_manifest": hashlib.sha256(reference_bytes).hexdigest(),
            "candidate_manifest": hashlib.sha256(candidate_bytes).hexdigest(),
        },
        evidence_base=[out, Path.cwd()] + [
            Path(path).parent for path in (
                args.gene_mapping, args.label_definitions,
                args.checkpoint_file, args.pretraining_evidence)
            if path],
        evidence_records=[evidence_record],
    )
    errors = validate_report(report)
    if errors:
        raise ValueError("invalid report. " + "; ".join(errors))
    _annotate_scopes(report)
    _cap_pass_for_provenance(
        report,
        crosscheck_manifest_provenance(reference)
        + crosscheck_manifest_provenance(candidate))
    if args.redacted:
        redacted = redact_report(report, hash_key=key)
        safe_write_text(
            out / "report.redacted.json",
            json.dumps(redacted, indent=2, sort_keys=True) + "\n",
            inputs=input_paths)
        safe_write_text(
            out / "report.redacted.md",
            render_markdown(redacted),
            inputs=input_paths)
        safe_write_text(
            out / "evidence_plan.md",
            render_evidence_plan(redacted),
            inputs=input_paths)
    else:
        safe_write_text(
            out / "report.json",
            json.dumps(report, indent=2, sort_keys=True) + "\n",
            inputs=input_paths)
        safe_write_text(
            out / "report.md",
            render_markdown(report),
            inputs=input_paths)
        safe_write_text(
            out / "evidence_plan.md",
            render_evidence_plan(report),
            inputs=input_paths)
    print("\n".join(gate_summary_lines(report)))
    if args.redacted:
        print(
            "Redacted shareable files are report.redacted.json and "
            "report.redacted.md only. The manifests and build record "
            "in the same folder are local only pseudonymised detail, "
            "including per cell hashed identifiers in order and donor "
            "partitions. Do not share the whole folder as the "
            "redacted export.")
    print(f"Wrote manifests build record and reports to {out}. No raw counts were read and no network was used.")
    return EXIT_CODES[report["overall_disposition"]]


def run_build_manifest(args: argparse.Namespace) -> int:
    """Build one manifest from local artifact metadata."""
    manifest_inputs = [
        args.input, args.gene_mapping, args.label_definitions,
        args.checkpoint_file, args.pretraining_evidence,
    ]
    check_output_paths([args.out, args.record_out], manifest_inputs)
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
    safe_write_text(
        args.out, json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        inputs=manifest_inputs)
    safe_write_text(
        args.record_out, json.dumps(record, indent=2, sort_keys=True) + "\n",
        inputs=manifest_inputs)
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
    check_output_paths([args.out_dir / name for name in names])
    ensure_output_dir(args.out_dir)
    base = resources.files("cellboundary").joinpath("schemas")
    for name in names:
        safe_write_bytes(args.out_dir / name, base.joinpath(name).read_bytes())
    print(f"Wrote {len(names)} schemas to {args.out_dir}.")
    return 0


_MAX_DISPOSITIONS_BYTES = 10 * 1024 * 1024


def _load_dispositions(path: Path) -> dict:
    """Load dispositions JSON under a size cap with strict parsing."""
    import os
    import stat as stat_module

    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as error:
        raise ValueError("dispositions file could not be read") from error
    if not stat_module.S_ISREG(os.fstat(fd).st_mode):
        os.close(fd)
        raise ValueError("dispositions path is not a regular file")
    with os.fdopen(fd, "rb") as handle:
        raw = handle.read(_MAX_DISPOSITIONS_BYTES + 1)
    if len(raw) > _MAX_DISPOSITIONS_BYTES:
        raise ValueError("dispositions file exceeds the size cap")

    def reject_duplicates(pairs):
        data = {}
        for key, value in pairs:
            if key in data:
                raise ValueError("duplicate JSON key in dispositions file")
            data[key] = value
        return data

    def reject_constant(value):
        raise ValueError("non standard JSON constant in dispositions file")

    try:
        dispositions = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant)
    except RecursionError as error:
        raise ValueError("dispositions JSON is nested too deeply") from error
    except (ValueError, UnicodeDecodeError) as error:
        raise ValueError("dispositions file could not be parsed as JSON") from error
    if not isinstance(dispositions, dict):
        raise ValueError("dispositions file must be a JSON object keyed by gate name")
    return dispositions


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
    inspect.add_argument("--pseudonym-key-file", type=Path, help="Holder secret file of at least 32 bytes. Redacted tokens then match across runs made with the same key. The key is never written to outputs. Keep it private and outside the output directory.")
    inspect.add_argument("--evidence-sidecar", type=Path, help="Local JSON object with manifest evidence fields that cannot be derived from the cohort, such as panel provenance and coverage fractions. Same format as the manifest command sidecar.")

    preflight = sub.add_parser(
        "preflight",
        help="Run Transfer Preflight on two saved artifact manifests.",
    )
    preflight.add_argument("--reference", required=True, type=Path, help="Reference manifest JSON.")
    preflight.add_argument("--candidate", required=True, type=Path, help="Candidate manifest JSON.")
    preflight.add_argument("--operation", required=True, choices=OPERATIONS, help="Named reuse operation (required because same_cells, checkpoint_to_cohort and cohort_to_cohort have different gate semantics). Legacy direct_embedding_comparison and saved_probability_reuse mean same_cells, bounded_pipeline_comparison means cohort_to_cohort.")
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
    auto.add_argument("--operation", default="cohort_to_cohort", choices=OPERATIONS, help="Named reuse operation. Default cohort_to_cohort. The lower-level preflight command requires an explicit operation.")
    auto.add_argument("--redacted", action="store_true", help="Write only a redacted report (no unredacted report.json) and pseudonymize gene, label, column name and source identity strings with keyed tokens. Only report.redacted.json and report.redacted.md are the shareable export. Manifests and the build record stay local only pseudonymised detail. Pseudonymization is not anonymization.")
    # Two cohorts from different studies rarely share metadata
    # schemas. Per side column options override the shared builder
    # column options for that side only.
    for side in ("reference", "candidate"):
        for column in ("donor", "label", "batch", "partition",
                       "gene-id", "genes-per-cell"):
            auto.add_argument(
                f"--{side}-{column}-column",
                help=f"{column.replace('-', ' ')} column in the {side} file. Overrides the shared --{column}-column for the {side} only.")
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
        help="Recompute evidence digests for a saved report and detect modified or missing evidence. "
             "Pointing this at an untrusted report tells its author which referenced files exist "
             "locally and which digests match, so only run it on reports you already trust to that extent.",
    )
    verify.add_argument("report", type=Path, help="Saved Transfer Preflight report JSON.")
    verify.add_argument(
        "--evidence-base",
        type=Path,
        action="append",
        required=True,
        help="Directory containing referenced evidence files. Repeat for supplied vocabulary, mapping, config, or checkpoint files.",
    )
    verify.add_argument(
        "--expected-report-sha256",
        help="Trusted SHA-256 of the report file itself, obtained out of band. "
             "Only with a matching trusted digest does verify-report print "
             "VERIFIED and exit 0. Without it the report is unsigned, so a "
             "consistent report is reported as CONSISTENT_UNAUTHENTICATED "
             "with exit 12, because a forged consistent report would look "
             "the same.")
    verify.add_argument(
        "--consistency-only",
        action="store_true",
        help="Exit 0 when evidence is internally consistent, while still "
             "printing CONSISTENT_UNAUTHENTICATED. This does not "
             "authenticate the unsigned report. Use only where that limit "
             "is understood, never as a CI authenticity gate.")

    migrate = sub.add_parser(
        "migrate-report", aliases=["migrate"],
        help="Explicitly migrate a legacy report to schema 1.3 without inventing provenance or compatibility.",
    )
    migrate.add_argument("report", type=Path, help="Legacy Transfer Preflight report JSON.")
    migrate.add_argument("--out", type=Path, required=True, help="Migrated report JSON output path.")

    explain = sub.add_parser(
        "explain", aliases=["remediation"],
        help="Explain a saved report. Prints the immediate decision first, then the UNKNOWN work queue with the owner and exact evidence for each missing field. UNKNOWN stays blocking and the exit code follows the report.",
    )
    explain.add_argument("report", type=Path, help="Saved Transfer Preflight or inspect report JSON.")
    explain.add_argument("--format", choices=("text", "markdown", "json"), default="text", help="Output format. Default text, a compact deduplicated work queue. Markdown and JSON carry the full per gate rationale.")
    explain.add_argument("--verbose", action="store_true", help="With text format, print the full per gate rationale, decision risk and waiver disposition instead of the compact queue.")
    explain.add_argument("--dispositions", type=Path, help="Optional JSON sidecar keyed by gate name. An approved waiver record needs owner, requester, approver, waiver_status, waiver_reason, decided_on, expiry, artifact_id, cohort_id, operation and report_run_id. Owner, requester and approver must all differ, identities must not be placeholders, decided_on must not be in the future, expiry must be at most 180 days after decided_on, and the scope fields must match the report. A waiver records acceptance until expiry. It never turns UNKNOWN into PASS and never changes the exit code.")

    kit = sub.add_parser(
        "kit",
        help="Mechanics check only. Run the synthetic planted "
             "fixture kit, plus optional redacted inspect of your "
             "own cohort. Not a first run and not biological "
             "evidence.",
    )
    kit.add_argument("--out-dir", type=Path,
                     default=Path("external-validation-out"),
                     help="Output directory. Default external-validation-out.")
    kit.add_argument("--cohort", type=Path,
                     help="Optional local h5ad cohort to inspect, redacted.")
    kit.add_argument("--checkpoint",
                     help="Known checkpoint for --cohort, for example "
                          "scgpt-blood. Required with --cohort.")

    tutorial = sub.add_parser(
        "tutorial",
        help="Guided lesson on a real cohort. Pass --cohort with "
             "your h5ad file or the public PBMC3k file. Without "
             "one it runs a labelled synthetic mechanics fixture "
             "only.",
    )
    tutorial.add_argument("--out-dir", type=Path,
                          default=Path("tutorial-out"),
                          help="Output directory. Default tutorial-out.")
    tutorial.add_argument("--cohort", type=Path,
                          help="Your local h5ad cohort. Omit to use a "
                               "tiny synthetic cohort when h5py is "
                               "available.")
    tutorial.add_argument("--checkpoint", default="scgpt-blood",
                          choices=sorted(CHECKPOINTS),
                          help="Known checkpoint contract to inspect "
                               "against. Default scgpt-blood.")
    tutorial.add_argument("--force", action="store_true",
                          help="Reuse --out-dir even if a tutorial "
                               "summary already exists there.")

    families = sub.add_parser(
        "families",
        help="Show a saved report as four gate families: identity and leakage, vocabulary and scale, labels and batches, provenance and stability. Reads the report only and changes no verdict.",
    )
    families.add_argument("report", type=Path, help="Saved Transfer Preflight or inspect report JSON.")

    plan = sub.add_parser(
        "plan",
        help="Print a compact evidence plan for a saved report: measured failures first, missing evidence grouped by owner, shortest path first. Reads the report only and changes no verdict.",
    )
    plan.add_argument("report", type=Path, help="Saved Transfer Preflight or inspect report JSON.")

    schemas = sub.add_parser(
        "schemas",
        help="List packaged JSON schemas, or export them with --out-dir.",
    )
    schemas.add_argument("--out-dir", type=Path, help="Directory to write packaged schema files into. Existing regular files with the same names are overwritten. Symlinks are refused.")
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
                pseudonym_key_file=args.pseudonym_key_file,
                evidence_sidecar=(
                    load_evidence_sidecar(args.evidence_sidecar)
                    if args.evidence_sidecar else None),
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
            if args.dispositions:
                dispositions = _load_dispositions(args.dispositions)
                report = {**report, "unknown_dispositions": dispositions}
            print(render_remediation(report, args.format, verbose=args.verbose), end="")
            return EXIT_CODES[report["overall_disposition"]]
        if command == "families":
            report = load_report(args.report)
            errors = validate_report(report)
            if errors:
                raise ValueError("invalid report: " + "; ".join(errors))
            print(render_family_view(report), end="")
            return EXIT_CODES[report["overall_disposition"]]
        if command == "plan":
            report = load_report(args.report)
            errors = validate_report(report)
            if errors:
                raise ValueError("invalid report: " + "; ".join(errors))
            print(render_evidence_plan(report), end="")
            return EXIT_CODES[report["overall_disposition"]]
        if command == "kit":
            from .validation_kit import main as kit_main
            kit_argv = ["--out-dir", str(args.out_dir)]
            if args.cohort is not None:
                kit_argv += ["--cohort", str(args.cohort)]
            if args.checkpoint:
                kit_argv += ["--checkpoint", args.checkpoint]
            return kit_main(kit_argv)
        if command == "tutorial":
            from .tutorial import main as tutorial_main
            tutorial_argv = ["--out-dir", str(args.out_dir),
                             "--checkpoint", args.checkpoint]
            if args.cohort is not None:
                tutorial_argv += ["--cohort", str(args.cohort)]
            if args.force:
                tutorial_argv.append("--force")
            return tutorial_main(tutorial_argv)
        if command == "schemas":
            return run_schemas(args)
        if command in ("verify-report", "verify"):
            # Hash and parse the same capped bytes, so the trusted
            # digest covers exactly the report that was checked.
            report_bytes = read_report_bytes(args.report)
            report_digest = hashlib.sha256(report_bytes).hexdigest()
            report = load_report_bytes(report_bytes)
            result = verify_report_evidence(report, args.evidence_base)
            expected = (args.expected_report_sha256 or "").strip().lower()
            if expected and (
                    len(expected) != 64
                    or any(char not in "0123456789abcdef" for char in expected)):
                raise ValueError(
                    "--expected-report-sha256 must be 64 hexadecimal characters")
            authenticated = bool(expected) and expected == report_digest
            if expected and not authenticated:
                print("Evidence integrity INVALID. Report digest does not "
                      "match the trusted digest supplied out of band.")
                print("Reason codes REPORT_DIGEST_MISMATCH_TRUSTED_DIGEST.")
                print(result["verification_scope"])
                return 10
            if result["status"] == "VERIFIED" and authenticated:
                verdict = "VERIFIED"
                exit_code = 0
            elif result["status"] == "VERIFIED":
                # Evidence bytes match digests recorded in an unsigned
                # report. A fully forged consistent report with fake
                # evidence passes the same checks, so this must not
                # be called VERIFIED or exit 0 by default.
                verdict = "CONSISTENT_UNAUTHENTICATED"
                exit_code = 0 if args.consistency_only else 12
            else:
                verdict = result["status"]
                exit_code = {"INVALID": 10, "MISSING": 11,
                             "UNVERIFIED": 11}[result["status"]]
            print(f"Evidence integrity {verdict}. Verification basis {result['verification_basis']}.")
            print("Reason codes " + ", ".join(result["reason_codes"]) + ".")
            for item in result["items"]:
                print(
                    f"{_escape_rendered(item.get('ref') or 'UNKNOWN', False)} "
                    f"{item['status']} "
                    + ", ".join(item["reason_codes"]))
            print("SHA-256 proves integrity against the recorded digest, not truth of the contents.")
            print("This check is an existence and digest match signal for the referenced files. "
                  "That signal is inherent in reporting the result.")
            print(result["verification_scope"])
            print(VERIFIED_SCOPE)
            print(PASS_SCOPE)
            print(COMPATIBLE_SCOPE)
            if verdict == "CONSISTENT_UNAUTHENTICATED":
                print(
                    "The report is unsigned and was not authenticated. "
                    "Supply --expected-report-sha256 with a trusted digest "
                    "obtained out of band for a VERIFIED verdict, or pass "
                    "--consistency-only to accept internal consistency "
                    "alone with exit 0.")
            return exit_code
        if command in ("migrate-report", "migrate"):
            check_output_paths([args.out], [args.report])
            migrated = migrate_report(load_report(args.report))
            safe_write_text(
                args.out,
                json.dumps(migrated, indent=2, sort_keys=True) + "\n",
                inputs=[args.report])
            print(
                f"Migrated report to schema {migrated['schema_version']}. "
                f"Overall {migrated['overall_disposition']}. "
                f"Evidence {migrated['evidence_integrity']['status']}. "
                f"Checkpoint {migrated['checkpoint_compatibility']['status']}."
            )
            print(PASS_SCOPE)
            print(VERIFIED_SCOPE)
            print(COMPATIBLE_SCOPE)
            return 0
    except RecursionError:
        print(f"{command} failed. Input is nested too deeply.",
              file=sys.stderr)
        return 2
    except (ManifestBuildError, ValueError) as error:
        print(f"{command} failed. {error}", file=sys.stderr)
        return 2
    except OSError as error:
        # Raw OS errors carry errno text, and for a directory
        # passed where a file is expected the filename slot holds
        # a descriptor number. Neither helps the user. The plain
        # reason, such as Is a directory or Permission denied, is
        # the part worth printing.
        if error.strerror:
            reason = (f"{error.strerror}. Check the paths supplied "
                      "and try again")
        elif str(error) and "Errno" not in str(error):
            # Loaders raise OSError with a plain written message
            # and no errno. That message is the useful part.
            reason = str(error)
        else:
            reason = "the file could not be accessed"
        print(f"{command} failed. {reason}.", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
