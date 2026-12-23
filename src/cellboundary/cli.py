"""CellBoundary command line interface."""

from __future__ import annotations

import argparse
from pathlib import Path

from .checkpoint_registry import CHECKPOINTS
from .inspect import inspect_cohort, inspect_summary_lines
from .manifest_builder import ManifestBuildError


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="cellboundary")
    sub = parser.add_subparsers(dest="command", required=True)
    inspect = sub.add_parser(
        "inspect",
        help="Inspect one h5ad cohort against a known checkpoint contract using metadata only.",
    )
    inspect.add_argument("cohort", type=Path, help="Local h5ad cohort file. X count values are never read.")
    inspect.add_argument("--checkpoint", required=True, help="Known checkpoint. One of " + ", ".join(sorted(CHECKPOINTS)))
    inspect.add_argument("--checkpoint-vocab", type=Path, help="Local checkpoint vocab.json, token list, CSV, or text file for exact overlap.")
    inspect.add_argument("--gene-mapping", type=Path, help="Optional local HGNC alias mapping CSV with source and target columns.")
    inspect.add_argument("--out-dir", type=Path, default=Path("cellboundary-inspect-out"))
    inspect.add_argument("--donor-column")
    inspect.add_argument("--label-column")
    inspect.add_argument("--batch-column")
    inspect.add_argument("--partition-column")
    inspect.add_argument("--gene-id-column")
    inspect.add_argument("--genes-per-cell-column", help="Detected genes per cell obs metadata column. Auto detected when omitted.")
    inspect.add_argument("--input-scale", help="Documented cohort input scale. Never inferred from counts.")
    inspect.add_argument("--organism")
    inspect.add_argument("--redacted", action="store_true", help="Hash gene and label strings in the candidate manifest.")
    args = parser.parse_args(argv)
    if args.command == "inspect":
        try:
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
            )
        except (ManifestBuildError, OSError, ValueError) as error:
            parser.exit(2, f"inspect failed. {error}\n")
        print("\n".join(inspect_summary_lines(report, record, out)))
        return int(record["exit_code"])
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
