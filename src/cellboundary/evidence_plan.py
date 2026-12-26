"""Compact evidence plan beside a finished report.

A first run can end with ten UNKNOWN gates and no obvious order
of work. This plan turns the report into that order: measured
failures first, then missing evidence grouped by who can supply
it, then the fields blocking the most gates. It reads a finished
report only and changes no verdict. Only gate names, missing
field names and corrective actions are shown, so a redacted
report stays redacted.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from typing import Any

from .remediation import GATE_GUIDANCE, OWNER_ORDER, owner_for_missing


def render_evidence_plan(report: Mapping[str, Any]) -> str:
    gates = list(report.get("gates") or [])
    overall = str(report.get("overall_disposition") or "UNKNOWN")
    counts = Counter(str(gate.get("result")) for gate in gates)
    lines = [
        "# Evidence plan",
        "",
        f"Overall disposition: {overall}. "
        f"{counts.get('PASS', 0)} PASS, {counts.get('FAIL', 0)} FAIL, "
        f"{counts.get('UNKNOWN', 0)} UNKNOWN of {len(gates)} gates.",
        "",
        "UNKNOWN blocks reuse. It means evidence is missing, not "
        "that transfer is safe or unsafe. Work in this order.",
        "",
    ]
    failures = [gate for gate in gates if gate.get("result") == "FAIL"]
    if failures:
        lines += ["## Measured failures. Fix or stop", ""]
        for gate in failures:
            lines.append(f"### {gate.get('gate')}")
            for finding in gate.get("findings") or []:
                lines.append(f"- {finding}")
            for action in gate.get("corrective_actions") or []:
                lines.append(f"- Next: {action}")
            lines.append("")
    unknown = [gate for gate in gates if gate.get("result") == "UNKNOWN"]
    if unknown:
        lines += ["## Missing evidence, by who can supply it", ""]
        by_owner: dict[str, list[tuple[str, str]]] = {}
        field_gates: Counter[str] = Counter()
        for gate in unknown:
            for field in gate.get("missing_information") or []:
                owner, _ = owner_for_missing(str(gate.get("gate")), field)
                by_owner.setdefault(owner, []).append(
                    (field, str(gate.get("gate"))))
                field_gates[field] += 1
        for owner in OWNER_ORDER:
            entries = by_owner.get(owner)
            if not entries:
                continue
            unique = sorted({field for field, _ in entries})
            lines.append(f"### Owner: {owner} ({len(unique)} fields)")
            for field in unique:
                blocking = sorted({name for name_field, name in entries
                                   if name_field == field})
                lines.append(
                    f"- `{field}` blocks {', '.join(blocking)}")
            lines.append("")
        shared = [(field, count) for field, count in field_gates.items()
                  if count > 1]
        if shared:
            lines += ["## Shortest path first", "",
                      "These fields block more than one gate. "
                      "Supplying one moves several gates at once.", ""]
            for field, count in sorted(shared, key=lambda item: -item[1]):
                lines.append(f"- `{field}` blocks {count} gates")
            lines.append("")
        lines += ["## Per gate next action", ""]
        for gate in unknown:
            guidance = GATE_GUIDANCE.get(str(gate.get("gate")), {})
            action = guidance.get("next_action") or "; ".join(
                gate.get("corrective_actions") or [])
            lines.append(f"- {gate.get('gate')}: {action}")
        lines.append("")
    passed = [str(gate.get("gate")) for gate in gates
              if gate.get("result") == "PASS"]
    if passed:
        lines += ["## Already proven", "",
                  ", ".join(passed) + ". PASS covers the recorded "
                  "fields only.", ""]
    lines.append(
        "Re-run after supplying evidence. A gate moves only when "
        "the recorded evidence changes, never by editing a report.")
    return "\n".join(lines) + "\n"
