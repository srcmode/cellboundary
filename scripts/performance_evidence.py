"""Run the performance evidence companion on one strict JSON input bundle.

Input keys are candidate_probabilities, baseline_probabilities, labels,
donor_ids, classes, decision_rule, evidence_refs and cell_ids. Missing keys
are passed as missing evidence and produce UNKNOWN. Malformed evidence is an
input error. Exit codes are PASS 0, FAIL 10, UNKNOWN 11, input error 2.
The output path must differ from the input path and must not already exist.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
from pathlib import Path
from typing import Any

from cellboundary.performance_evidence import evaluate_performance_evidence, validate_report

ALLOWED_KEYS = {
    "candidate_probabilities",
    "baseline_probabilities",
    "labels",
    "donor_ids",
    "classes",
    "decision_rule",
    "evidence_refs",
    "cell_ids",
}


def _strict_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key}")
        result[key] = value
    return result


def _reject_constant(value: str) -> Any:
    raise ValueError(f"non standard JSON constant {value}")


def _finite(value: Any, path: str = "input") -> None:
    if isinstance(value, float) and not math.isfinite(value):
        raise ValueError(f"{path} contains a non finite number")
    if isinstance(value, dict):
        for key, item in value.items():
            _finite(item, f"{path}.{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            _finite(item, f"{path}[{index}]")


def _check_types(data: dict[str, Any]) -> None:
    # Exact JSON types per schemas/performance_evidence_input_v1.schema.json.
    # Null is missing evidence for every key except evidence_refs.
    for key in ("candidate_probabilities", "baseline_probabilities"):
        value = data.get(key)
        if value is not None and (not isinstance(value, list) or not all(isinstance(r, list) for r in value)):
            raise ValueError(f"{key} must be an array of arrays or null")
    for key in ("labels", "donor_ids", "classes", "cell_ids"):
        value = data.get(key)
        if value is not None and not isinstance(value, list):
            raise ValueError(f"{key} must be an array or null")
    if data.get("decision_rule") is not None and not isinstance(data["decision_rule"], dict):
        raise ValueError("decision_rule must be an object or null")
    if "evidence_refs" in data and not isinstance(data["evidence_refs"], list):
        raise ValueError("evidence_refs must be an array")
    def depth(value: Any, level: int = 0) -> None:
        if level > 100:
            raise ValueError("input nesting too deep")
        if isinstance(value, dict):
            for item in value.values(): depth(item, level + 1)
        elif isinstance(value, list):
            for item in value: depth(item, level + 1)
        elif isinstance(value, int) and abs(value) > 10**15:
            raise ValueError("input integer magnitude too large")
    depth(data)


MAXIMUM_INPUT_BYTES = 67108864


def load_bundle(path: Path) -> dict[str, Any]:
    if path.stat().st_size > MAXIMUM_INPUT_BYTES:
        raise ValueError("input bundle exceeds the recorded byte cap")
    text = path.read_text(encoding="utf-8")
    data = json.loads(
        text,
        object_pairs_hook=_strict_object,
        parse_constant=_reject_constant,
    )
    if not isinstance(data, dict):
        raise ValueError("input bundle must be a JSON object")
    unknown = sorted(set(data) - ALLOWED_KEYS)
    if unknown:
        raise ValueError(f"unknown input keys {unknown}")
    # Entry cap precheck on parsed shape before recursive walks
    # or value conversion, so a byte capped bundle cannot force
    # large work ahead of the recorded entry cap.
    for key in ("candidate_probabilities", "baseline_probabilities"):
        value = data.get(key)
        if isinstance(value, list):
            entries = 0
            for row in value:
                if isinstance(row, list):
                    entries += len(row)
                    if entries > 1000000:
                        raise ValueError(
                            "probability entry count exceeds the recorded size cap"
                        )
    if isinstance(data.get("evidence_refs"), list) and len(data["evidence_refs"]) > 10000:
        raise ValueError("evidence_refs exceeds the recorded size cap")
    _finite(data)
    _check_types(data)
    return data


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--json-out", required=True, type=Path)
    args = parser.parse_args()
    if args.input.resolve() == args.json_out.resolve():
        print("input error: input and output paths must differ", file=sys.stderr); raise SystemExit(2)
    if args.json_out.exists() or args.json_out.is_symlink():
        print("input error: output path already exists", file=sys.stderr); raise SystemExit(2)
    try:
        data = load_bundle(args.input)
        report = evaluate_performance_evidence(
            data.get("candidate_probabilities"),
            data.get("baseline_probabilities"),
            data.get("labels"),
            data.get("donor_ids"),
            data.get("classes"),
            data.get("decision_rule"),
            data.get("evidence_refs", ()),
            cell_ids=data.get("cell_ids"),
        )
    except (OSError, ValueError, TypeError, OverflowError, RecursionError) as error:
        print(f"input error: {error}", file=sys.stderr); raise SystemExit(2) from None
    errors = validate_report(report)
    if errors:
        print(f"input error: generated report invalid {errors}", file=sys.stderr); raise SystemExit(2)
    try:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        print(f"input error: {error}", file=sys.stderr); raise SystemExit(2) from None
    payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    try:
        fd, temp_name = tempfile.mkstemp(
            dir=args.json_out.parent, prefix=".performance-evidence-"
        )
    except OSError as error:
        print(f"input error: {error}", file=sys.stderr); raise SystemExit(2) from None
    temp = Path(temp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
        # Link then unlink so an existing output is never overwritten.
        os.link(temp, args.json_out)
    except (FileExistsError, OSError) as error:
        print(f"input error: {error}", file=sys.stderr); raise SystemExit(2) from None
    finally:
        if temp.exists():
            temp.unlink()
    print(report["overall_disposition"])
    raise SystemExit({"PASS": 0, "FAIL": 10, "UNKNOWN": 11}[report["overall_disposition"]])


if __name__ == "__main__":
    main()
