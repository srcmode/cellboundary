"""Guided remediation for UNKNOWN Transfer Preflight gates.

UNKNOWN is a blocking state. It means the recorded evidence does not
carry the proof a gate needs, and this module never fills that gap
from counts, memory, heuristics, or assumptions. It only turns the
missing information and corrective actions already recorded in a
report into a grouped, concrete next-step list.

Only gate names, missing-information field names, and corrective
actions from the report are shown. Findings, details, and evidence
references are not echoed, so a redacted report stays redacted.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from typing import Any

# Category order is fixed so output is deterministic.
CATEGORIES = (
    "Cohort metadata",
    "Checkpoint identity",
    "Gene vocabulary",
    "Preprocessing and input scale",
    "Labels and label definitions",
    "Donor partitions",
    "Batch structure",
    "Stability evidence",
    "Pretraining-overlap evidence",
    "Artifact compatibility",
)

# Per gate: category, why the value is not inferred, the exact
# evidence input that resolves it, and the next action to take.
GATE_GUIDANCE: dict[str, dict[str, str]] = {
    "manifest_completeness": {
        "category": "Cohort metadata",
        "why_not_inferred": (
            "A missing manifest field is missing provenance. Guessing "
            "it would manufacture the record the gate exists to check."
        ),
        "evidence_input": (
            "The missing fields named below, recorded in the manifest "
            "from source records (dataset, organism, provenance, "
            "artifact identity)."
        ),
        "next_action": (
            "Fill the named fields from source records, rebuild the "
            "manifest with `cellboundary manifest` or `cellboundary "
            "auto`, then re-run preflight."
        ),
    },
    "cell_identity": {
        "category": "Cohort metadata",
        "why_not_inferred": (
            "Cell identity cannot be inferred from cell counts or row "
            "order. Two artifacts with the same shape may hold "
            "different cells."
        ),
        "evidence_input": (
            "Recorded cell identifiers for both artifacts in the "
            "manifest `cells.ids` field. Hashed identifiers are fine."
        ),
        "next_action": (
            "Record cell identifiers from the source artifacts "
            "(hashed if needed) and re-run preflight."
        ),
    },
    "gene_vocabulary": {
        "category": "Gene vocabulary",
        "why_not_inferred": (
            "Exact gene overlap needs the checkpoint vocabulary. No "
            "vocabulary list is bundled or invented, and symbol "
            "similarity is not overlap proof."
        ),
        "evidence_input": (
            "The checkpoint vocabulary file from your own copy of the "
            "model, plus the cohort gene identifiers and namespace "
            "in the manifest `genes` fields."
        ),
        "next_action": (
            "Re-run inspect with `--checkpoint-vocab vocab.json` "
            "(add `--vocabulary-version` and "
            "`--checkpoint-vocab-complete` only when source evidence "
            "supports them), or record both vocabularies in the "
            "manifests and re-run preflight."
        ),
    },
    "input_scale": {
        "category": "Preprocessing and input scale",
        "why_not_inferred": (
            "Input scale is never inferred from count values. Raw, "
            "normalized, log, and binned inputs can look similar "
            "after the fact."
        ),
        "evidence_input": (
            "The documented cohort input scale from preprocessing "
            "records, in the manifest `preprocessing.input_scale` "
            "field."
        ),
        "next_action": (
            "Re-run inspect with `--input-scale <documented scale>` "
            "and `--preprocessing-step` for each recorded step, or "
            "record them in the manifest and re-run preflight."
        ),
    },
    "checkpoint": {
        "category": "Checkpoint identity",
        "why_not_inferred": (
            "Agreement between two recorded manifests does not prove "
            "the actual checkpoint is the one named. Identity needs "
            "checkpoint evidence, not a matching label."
        ),
        "evidence_input": (
            "Checkpoint config, vocabulary, or file evidence from "
            "your own copy of the model. Files are hashed as bytes, "
            "weights and code are never loaded."
        ),
        "next_action": (
            "Re-run inspect with `--checkpoint-config config.json`, "
            "`--checkpoint-vocab vocab.json`, or "
            "`--checkpoint-file <local checkpoint file>` as "
            "available, then re-check this gate."
        ),
    },
    "truncation": {
        "category": "Preprocessing and input scale",
        "why_not_inferred": (
            "Truncation exposure depends on detected genes per cell "
            "against the checkpoint token limit. It cannot be read "
            "off the embedding shape."
        ),
        "evidence_input": (
            "Detected genes per cell metadata, the checkpoint "
            "sequence limit, truncated cell count, and label-flip "
            "evidence in the manifest `truncation` fields."
        ),
        "next_action": (
            "Record a detected-genes column (inspect auto-detects "
            "common names, or pass `--genes-per-cell-column`) and "
            "the truncation record, then re-run."
        ),
    },
    "label_compatibility": {
        "category": "Labels and label definitions",
        "why_not_inferred": (
            "Matching label names do not prove matching biological "
            "meanings. Definitions and mapping versions are the "
            "evidence, not the strings."
        ),
        "evidence_input": (
            "Label vocabulary, definitions, and mapping version for "
            "both sides in the manifest `labels` fields."
        ),
        "next_action": (
            "Record label definitions and the mapping version from "
            "source annotation records for both artifacts, then "
            "re-run preflight."
        ),
    },
    "label_rejection": {
        "category": "Labels and label definitions",
        "why_not_inferred": (
            "Whether unlisted labels are rejected, and how, is a "
            "property of the saved artifact. It is not assumed from "
            "the label vocabulary."
        ),
        "evidence_input": (
            "The rejection record in the manifest "
            "`labels.rejection` fields: supported or not, and the "
            "method."
        ),
        "next_action": (
            "Record the rejection behaviour from the artifact "
            "documentation or evaluation record, then re-run "
            "preflight."
        ),
    },
    "donor_leakage": {
        "category": "Donor partitions",
        "why_not_inferred": (
            "Donor overlap cannot be inferred from cell counts or "
            "split names. It needs donor identifiers per partition."
        ),
        "evidence_input": (
            "Donor identifiers and train/test partitions in the "
            "manifest `cells.donor_ids` and `cells.partitions` "
            "fields. Hashed identifiers are fine."
        ),
        "next_action": (
            "Record donor and partition columns (inspect "
            "auto-detects common names, or pass `--donor-column` "
            "and `--partition-column`), then re-run."
        ),
    },
    "pretraining_overlap": {
        "category": "Pretraining-overlap evidence",
        "why_not_inferred": (
            "A checkpoint trained on public atlases may already "
            "contain this cohort. Absence of a record is not "
            "evidence of absence."
        ),
        "evidence_input": (
            "Cohort-specific pretraining-overlap evidence with a "
            "provenance record, in the manifest "
            "`pretraining_overlap` fields."
        ),
        "next_action": (
            "Supply overlap evidence from the checkpoint training "
            "record or a documented cohort check. Without it, this "
            "gate stays UNKNOWN and blocks PASS."
        ),
    },
    "batch_confounders": {
        "category": "Batch structure",
        "why_not_inferred": (
            "Batch confounding needs the batch-by-group structure. "
            "Correction applied before recording it obscures the "
            "very signal this gate checks."
        ),
        "evidence_input": (
            "Batch and group structure in the manifest `batch` "
            "fields, recorded before correction."
        ),
        "next_action": (
            "Record the batch column (inspect auto-detects common "
            "names, or pass `--batch-column`) and group structure, "
            "then re-run."
        ),
    },
    "stability": {
        "category": "Stability evidence",
        "why_not_inferred": (
            "Stability of a saved artifact is measured, not "
            "assumed. One run cannot prove replicate behaviour."
        ),
        "evidence_input": (
            "Replicate or stability evidence in the manifest "
            "`stability` fields: exact equality, maximum absolute "
            "difference, label flips, replicate count."
        ),
        "next_action": (
            "Record stability evidence from replicate runs of the "
            "saved artifact, then re-run preflight."
        ),
    },
    "artifact_compatibility": {
        "category": "Artifact compatibility",
        "why_not_inferred": (
            "Compatibility is for the named operation. Shape alone "
            "does not prove the artifact kind supports it."
        ),
        "evidence_input": (
            "Artifact kind, shape, and the named operation in the "
            "manifest `artifact` fields and the preflight "
            "`--operation` choice."
        ),
        "next_action": (
            "Record artifact kind and shape from the saved artifact "
            "and confirm the `--operation` names the reuse you "
            "actually intend, then re-run preflight."
        ),
    },
}


def remediation_items(report: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Grouped UNKNOWN remediation items from a report, in fixed order."""
    gates = report.get("gates")
    if not isinstance(gates, list):
        raise ValueError("report gates must be a list")
    items: list[dict[str, Any]] = []
    for gate in gates:
        if not isinstance(gate, Mapping) or gate.get("result") != "UNKNOWN":
            continue
        name = str(gate.get("gate", ""))
        guidance = GATE_GUIDANCE.get(name, {
            "category": "Cohort metadata",
            "why_not_inferred": (
                "The recorded evidence does not carry this proof, "
                "and it is not inferred."
            ),
            "evidence_input": "The missing information named below.",
            "next_action": "Supply the named evidence and re-run.",
        })
        items.append({
            "gate": name,
            "category": guidance["category"],
            "missing": [str(item) for item in
                        gate.get("missing_information") or []],
            "why_not_inferred": guidance["why_not_inferred"],
            "evidence_input": guidance["evidence_input"],
            "next_action": guidance["next_action"],
            "corrective_actions": [str(action) for action in
                                   gate.get("corrective_actions") or []],
        })
    items.sort(key=lambda item: (
        CATEGORIES.index(item["category"])
        if item["category"] in CATEGORIES else len(CATEGORIES),
        item["gate"],
    ))
    return items


def render_remediation(report: Mapping[str, Any],
                       fmt: str = "text") -> str:
    """Render UNKNOWN remediation as text, markdown, or JSON."""
    overall = str(report.get("overall_disposition", "UNKNOWN"))
    items = remediation_items(report)
    if fmt == "json":
        return json.dumps({
            "overall_disposition": overall,
            "unknown_blocks_pass": True,
            "remediation": items,
        }, indent=2, sort_keys=True) + "\n"
    markdown = fmt == "markdown"
    lines: list[str] = []
    title = "How to resolve UNKNOWN"
    lines.append(f"## {title}" if markdown else title)
    lines.append("")
    lines.append(
        f"Overall disposition {overall}. UNKNOWN means the proof is "
        "not there. It is not a soft pass, and it blocks PASS until "
        "the named evidence is supplied from source records. "
        "Nothing below is inferred or auto-filled.")
    lines.append("")
    if not items:
        lines.append("No UNKNOWN gates in this report. Nothing to "
                     "resolve here.")
        lines.append("")
        return "\n".join(lines)
    current = None
    for item in items:
        if item["category"] != current:
            current = item["category"]
            lines.append(f"### {current}" if markdown else current)
            lines.append("")
        lines.append(f"- Gate `{item['gate']}` is UNKNOWN."
                     if markdown else f"  {item['gate']}: UNKNOWN")
        missing = ", ".join(item["missing"]) or "not named in report"
        lines.append(f"  Missing: {missing}")
        lines.append(f"  Why not inferred: {item['why_not_inferred']}")
        lines.append(f"  Evidence needed: {item['evidence_input']}")
        lines.append(f"  Next action: {item['next_action']}")
        for action in item["corrective_actions"]:
            lines.append(f"  Report corrective action: {action}")
        lines.append("")
    lines.append(
        "After supplying evidence, re-run inspect or preflight and "
        "check the new report. Supplying a value you cannot source "
        "does not resolve UNKNOWN honestly.")
    lines.append("")
    return "\n".join(lines)
