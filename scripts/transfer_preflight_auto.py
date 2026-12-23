"""Build manifests from local files and run Transfer Preflight in one command.

Thin wrapper over the installed ``cellboundary auto`` command. No hand
written manifest is needed. For h5ad input only obs and var metadata
are read. X, raw, layers, obsm values, and obsp values are never read.
Identifiers are hashed with one run key that is never written out, so
the pair remains comparable without exporting raw cell or donor ids.
Exit codes. PASS 0, FAIL 10, UNKNOWN 11, invalid input 2.
"""

from __future__ import annotations

import sys

from cellboundary.cli import main


if __name__ == "__main__":
    raise SystemExit(main(["auto", *sys.argv[1:]]))
