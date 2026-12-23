"""Run CellBoundary Transfer Preflight on two saved artifact manifests.

Thin wrapper over the installed ``cellboundary preflight`` command so
checkout and installed flows share one implementation and exit codes.
PASS 0, FAIL 10, UNKNOWN 11, invalid input 2.
"""

from __future__ import annotations

import sys

from cellboundary.cli import main


if __name__ == "__main__":
    raise SystemExit(main(["preflight", *sys.argv[1:]]))
