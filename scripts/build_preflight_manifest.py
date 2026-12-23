"""Build one Transfer Preflight manifest from local artifact metadata.

Thin wrapper over the installed ``cellboundary manifest`` command. For
h5ad input this reads obs and var metadata only. It never reads X,
raw, layers, obsm values, or obsp values. Cell and donor identifiers
are hashed by default. Invalid input exits 2.
"""

from __future__ import annotations

import sys

from cellboundary.cli import main


if __name__ == "__main__":
    raise SystemExit(main(["manifest", *sys.argv[1:]]))
