"""Build one Transfer Preflight manifest from local artifact metadata.

For h5ad input this reads obs and var metadata only. It never reads X,
raw, layers, obsm values, or obsp values. Cell and donor identifiers are
hashed by default.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from cellboundary.manifest_builder import (
    ManifestBuildError,
    add_builder_arguments,
    build_manifest,
    options_from_args,
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--record-out", type=Path, default=Path("auto_manifest_build_record.json"))
    parser.add_argument("--artifact-id")
    parser.add_argument("--dataset-id")
    parser.add_argument("--dataset-version")
    parser.add_argument("--dataset-provenance")
    add_builder_arguments(parser)
    args = parser.parse_args()
    if args.out.resolve() == args.record_out.resolve():
        raise SystemExit("manifest and build record paths must differ")
    try:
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
    except (ManifestBuildError, OSError, ValueError) as error:
        raise SystemExit(f"manifest build failed. {error}") from None
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.record_out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    args.record_out.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {args.out} and {args.record_out}. Raw counts read false. Network used false.")


if __name__ == "__main__":
    main()
