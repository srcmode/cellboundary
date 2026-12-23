"""Deterministic runtime extrapolation helpers for bounded pilot design."""

from __future__ import annotations

import math


def pilot_max_cells(donors: int, labels: int, cap_per_donor_label: int) -> int:
    for name, value in (
        ("donors", donors),
        ("labels", labels),
        ("cap_per_donor_label", cap_per_donor_label),
    ):
        if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
            raise ValueError(f"{name} must be a positive integer")
    return donors * labels * cap_per_donor_label


def estimate_seconds(cells: int, seconds_per_cell: float, overhead_fraction: float = 0.25) -> float:
    if isinstance(cells, bool) or not isinstance(cells, int) or cells <= 0:
        raise ValueError("cells must be a positive integer")
    if not math.isfinite(seconds_per_cell) or seconds_per_cell <= 0:
        raise ValueError("seconds_per_cell must be finite and positive")
    if not math.isfinite(overhead_fraction) or overhead_fraction < 0:
        raise ValueError("overhead_fraction must be finite and non negative")
    return cells * seconds_per_cell * (1.0 + overhead_fraction)


def storage_bytes(cells: int, dimensions: int, bytes_per_value: int = 4) -> int:
    for name, value in (
        ("cells", cells),
        ("dimensions", dimensions),
        ("bytes_per_value", bytes_per_value),
    ):
        if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
            raise ValueError(f"{name} must be a positive integer")
    return cells * dimensions * bytes_per_value
