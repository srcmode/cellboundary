"""Inspect one h5ad cohort against a known checkpoint contract.

Equivalent to cellboundary inspect cohort.h5ad --checkpoint scgpt-blood.
Metadata only. X count values are never read.
"""

from cellboundary.cli import main

if __name__ == "__main__":
    raise SystemExit(main(["inspect", *(__import__("sys").argv[1:])]))
