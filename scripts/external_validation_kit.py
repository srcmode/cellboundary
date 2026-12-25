#!/usr/bin/env python3
"""Checkout wrapper for the installed `cellboundary kit` command.

The kit itself lives in the package at
`src/cellboundary/validation_kit.py` so a wheel install carries it
with no checkout. This wrapper only puts `src` on the path for
checkout runs and calls the same code.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellboundary.validation_kit import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
