"""Group the thirteen gates into four families.

One overall disposition can hide where a report is strong and where
it is weak. The family view answers a plainer question: which kind
of evidence is missing or failing? Identity and leakage, vocabulary
and scale, labels and batches, or provenance and stability.

This module reads a finished report only. It never changes a gate
result, the overall disposition, or the exit code. A family verdict
is the worst gate inside it: FAIL beats UNKNOWN beats PASS, the
same rule the overall disposition already uses.
"""

from __future__ import annotations

FAMILIES = (
    ("identity_and_leakage", ("cell_identity", "donor_leakage",
                              "pretraining_overlap")),
    ("vocabulary_and_scale", ("gene_vocabulary", "input_scale",
                              "truncation")),
    ("labels_and_batches", ("label_compatibility", "label_rejection",
                            "batch_confounders")),
    ("provenance_and_stability", ("manifest_completeness", "checkpoint",
                                  "stability", "artifact_compatibility")),
)

_RANK = {"PASS": 0, "UNKNOWN": 1, "FAIL": 2}


def family_verdicts(report):
    """Return one verdict per family from a report mapping.

    Raises ValueError when the report does not carry exactly the
    thirteen known gates with PASS, FAIL or UNKNOWN results, so a
    malformed report is refused instead of summarised.
    """
    gates = report.get("gates") if isinstance(report, dict) else None
    if not isinstance(gates, list):
        raise ValueError("report has no gates list")
    results = {}
    for gate in gates:
        if not isinstance(gate, dict):
            raise ValueError("report gate is not an object")
        name = gate.get("gate")
        result = gate.get("result")
        if result not in _RANK:
            raise ValueError(f"gate {name!r} has no PASS, FAIL or UNKNOWN result")
        if name in results:
            raise ValueError(f"gate {name!r} appears twice")
        results[name] = result
    known = {name for _, names in FAMILIES for name in names}
    if set(results) != known:
        missing = sorted(known - set(results))
        extra = sorted(set(results) - known)
        raise ValueError(f"report gates do not match the thirteen known gates; "
                         f"missing {missing}, unexpected {extra}")
    verdicts = []
    for family, names in FAMILIES:
        worst = max(names, key=lambda name: _RANK[results[name]])
        verdicts.append({
            "family": family,
            "verdict": results[worst],
            "gates": {name: results[name] for name in names},
        })
    return verdicts


def render_family_view(report):
    """Render the family view as plain text lines."""
    lines = [
        "Gate families. One disposition, four kinds of evidence.",
        "A family verdict is its worst gate. This view changes no "
        "gate result and no overall disposition.",
        "",
    ]
    for entry in family_verdicts(report):
        gates = ", ".join(f"{name} {result}"
                          for name, result in entry["gates"].items())
        lines.append(f"{entry['family']}: {entry['verdict']}  ({gates})")
    lines.append("")
    lines.append(f"Overall disposition: {report.get('overall_disposition')}. "
                 "PASS covers the recorded fields only. It is not "
                 "biological safety, and gate validity is unproven.")
    return "\n".join(lines) + "\n"
