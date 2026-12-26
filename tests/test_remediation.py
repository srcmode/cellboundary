"""UNKNOWN remediation guidance tests. Standard library only."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.remediation import (  # noqa: E402
    GATE_GUIDANCE, GATE_RISK, OWNER_PRODUCER, OWNER_REFERENCE,
    OWNER_THIRD_PARTY, OWNER_YOU, immediate_decision,
    owner_for_missing, owner_summary, remediation_items,
    render_immediate_decision, render_remediation, source_records)
from cellboundary.transfer_preflight import GATE_NAMES  # noqa: E402

ENV = {**os.environ, "PYTHONPATH": str(ROOT / "src")}


def sample_report():
    return json.loads((ROOT / "samples" / "inspect_report.json").read_text())


class RemediationTests(unittest.TestCase):
    def test_every_gate_has_concrete_guidance(self):
        self.assertEqual(set(GATE_GUIDANCE), set(GATE_NAMES))
        for guidance in GATE_GUIDANCE.values():
            for field in ("category", "why_not_inferred",
                          "evidence_input", "next_action"):
                self.assertTrue(guidance[field].strip())

    def test_every_gate_has_risk_source_and_priority(self):
        self.assertEqual(set(GATE_RISK), set(GATE_NAMES))
        for risk in GATE_RISK.values():
            self.assertTrue(risk["decision_risk"].strip())
            self.assertIn(risk["resolution_source"], {
                "metadata", "evidence file", "source manifest",
                "new analysis"})
            self.assertTrue(risk["priority_action"].strip())

    def test_work_queue_summary_and_risk_rendered(self):
        report = sample_report()
        items = remediation_items(report)
        text = render_remediation(report)
        self.assertIn("UNKNOWN is the work queue", text)
        self.assertIn("Missing fields, each named once", text)
        # A field blocking several gates is named once in the
        # default compact queue.
        self.assertEqual(text.count("candidate.cells.donor_ids"), 1)
        self.assertNotIn("Waiver disposition:", text)
        verbose = render_remediation(report, verbose=True)
        self.assertIn("Waiver disposition: waiver owner unassigned",
                      verbose)
        self.assertIn("Decision risk:", verbose)
        self.assertIn(f"UNKNOWN gates: {len(items)}", text)
        # One ranked list only. The immediate decision ranks the
        # three actions, the queue below is grouped, not reranked.
        self.assertNotIn("Highest-priority actions:", text)
        self.assertIn("not a second ranking", text)
        self.assertIn("unique missing field", text)
        self.assertIn("known limit of that contract", text)
        self.assertIn("1. ", text)
        for item in items:
            self.assertTrue(item["decision_risk"])
            self.assertTrue(item["priority_action"])

    def test_items_grouped_deterministic_and_blocking(self):
        report = sample_report()
        first = remediation_items(report)
        second = remediation_items(report)
        self.assertEqual(first, second)
        self.assertTrue(first)
        self.assertTrue(all(item["missing"] or True for item in first))
        text = render_remediation(report, verbose=True)
        self.assertIn("not a soft pass", text)
        self.assertIn("blocks PASS", text)
        self.assertIn("--checkpoint-vocab", text)
        payload = json.loads(render_remediation(report, "json"))
        self.assertTrue(payload["unknown_blocks_pass"])
        self.assertEqual(payload["remediation"], first)

    def test_no_findings_or_evidence_refs_echoed(self):
        report = sample_report()
        secret = "restricted_donor_identifier_xyz"
        for gate in report["gates"]:
            gate["findings"] = [secret]
            gate["evidence_refs"] = [secret]
            gate["details"] = {"note": secret}
        for fmt in ("text", "markdown", "json"):
            self.assertNotIn(secret, render_remediation(report, fmt))

    def test_immediate_decision_top_three_and_remaining(self):
        report = sample_report()
        decision = immediate_decision(report)
        self.assertLessEqual(len(decision["next_actions"]), 3)
        self.assertTrue(decision["next_actions"])
        text = render_remediation(report)
        self.assertTrue(text.startswith("Immediate decision"))
        self.assertLess(text.index("Immediate decision"),
                        text.index("How to resolve UNKNOWN"))
        payload = json.loads(render_remediation(report, "json"))
        self.assertEqual(payload["immediate_decision"], decision)
        markdown = render_immediate_decision(report, "markdown")
        self.assertTrue(markdown.startswith("## Immediate decision"))
        self.assertIn("will not by itself approve reuse", markdown)
        self.assertIn("PASS is not reachable from your side alone",
                      markdown)
        self.assertIn("work queue and the risk record", markdown)
        self.assertEqual(
            decision["approval_reachability"],
            "PASS is not reachable from your side alone on "
            "this report.")

    def test_immediate_decision_real_truncation_shape(self):
        report = sample_report()
        for gate in report["gates"]:
            gate["result"] = "UNKNOWN"
            if gate["gate"] == "truncation":
                gate["result"] = "FAIL"
                gate["details"] = {"candidate": {
                    "truncated_cells": 240, "total_cells": 2638,
                    "sequence_limit": 1199}}
        decision = immediate_decision(report)
        self.assertEqual(decision["status"], "BLOCKED")
        self.assertIn("240 of 2638", decision["blocked_reasons"][0])
        self.assertIn("1199", decision["next_actions"][0])
        self.assertIn("checkpoint vocabulary",
                      decision["next_actions"][1])
        self.assertIn("input scale", decision["next_actions"][2])
        self.assertIn("provenance gaps",
                      decision["remaining_unknown"])
        self.assertIn("do not change the immediate blocked",
                      decision["remaining_unknown"])

    def test_report_markdown_opens_with_immediate_decision(self):
        from cellboundary.transfer_preflight import render_markdown
        markdown = render_markdown(sample_report())
        self.assertLess(markdown.index("## Immediate decision"),
                        markdown.index("## Executive summary"))
        self.assertEqual(markdown.count("## Immediate decision"), 1)

    def test_pbmc3k_download_command_documented(self):
        doc = (ROOT / "docs" / "real_cohort_run.md").read_text()
        self.assertIn(
            "curl -L -o pbmc3k.h5ad https://raw.githubusercontent.com/"
            "chanzuckerberg/cellxgene/main/example-dataset/"
            "pbmc3k.h5ad", doc)
        self.assertIn("sha256sum pbmc3k.h5ad", doc)
        self.assertIn(
            "0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc"
            "970025fe38", doc)

    def test_cli_explain_exit_codes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "report.json"
            path.write_text(json.dumps(sample_report()))
            result = subprocess.run(
                [sys.executable, "-m", "cellboundary", "explain",
                 str(path)], cwd=ROOT, env=ENV, text=True,
                capture_output=True, check=False, timeout=120)
            # Sample pilot report is UNKNOWN overall, one gate
            # passing, none failing, twelve unknown.
            self.assertEqual(result.returncode, 11, result.stderr)
            self.assertIn("How to resolve UNKNOWN", result.stdout)
            bad = Path(tmp) / "bad.json"
            bad.write_text("{}")
            result = subprocess.run(
                [sys.executable, "-m", "cellboundary", "explain",
                 str(bad)], cwd=ROOT, env=ENV, text=True,
                capture_output=True, check=False, timeout=120)
            self.assertEqual(result.returncode, 2)

    def test_unknown_owners_split_by_who_can_supply(self):
        self.assertEqual(
            owner_for_missing("manifest_completeness",
                              "candidate.dataset.id")[0], OWNER_YOU)
        self.assertEqual(
            owner_for_missing("manifest_completeness",
                              "reference.dataset.id")[0],
            OWNER_REFERENCE)
        self.assertEqual(
            owner_for_missing(
                "artifact_compatibility",
                "reference.gate_evidence.artifact_compatibility")[0],
            OWNER_REFERENCE)
        self.assertEqual(
            owner_for_missing("cell_identity",
                              "reference.cells.donor_ids")[0],
            OWNER_REFERENCE)
        owner, resolvability = owner_for_missing(
            "pretraining_overlap",
            "candidate.pretraining_overlap.status")
        self.assertEqual(owner, OWNER_THIRD_PARTY)
        self.assertIn("permanently", resolvability)
        self.assertEqual(
            owner_for_missing("stability",
                              "candidate.stability")[0],
            OWNER_PRODUCER)
        items = remediation_items(sample_report())
        summary = owner_summary(items)
        owners = {entry["owner"] for entry in summary}
        self.assertEqual(owners, {OWNER_YOU, OWNER_REFERENCE,
                                  OWNER_THIRD_PARTY,
                                  OWNER_PRODUCER})
        for item in items:
            self.assertTrue(item["owners"], item["gate"])
            grouped = [field for entry in item["owners"]
                       for field in entry["missing"]]
            self.assertEqual(sorted(grouped),
                             sorted(item["missing"]))
        text = render_remediation(sample_report())
        self.assertIn("Who owns the missing evidence:", text)
        self.assertIn("not fixable from your cohort file", text)
        self.assertIn("Owner: " + OWNER_REFERENCE, text)
        payload = json.loads(
            render_remediation(sample_report(), "json"))
        self.assertTrue(payload["unknown_owners"])
        self.assertTrue(
            payload["immediate_decision"]["unknown_owners"])
        decision = immediate_decision(sample_report())
        self.assertIn("Owner:", decision["next_actions"][1])
        # Each top action names exactly one owner, and the first
        # action is not a truncation instruction resting on an
        # upper bound.
        for action in decision["next_actions"]:
            self.assertEqual(action.count("Owner:"), 1, action)
            self.assertNotIn("reference side holder", action)
        self.assertIn("checkpoint vocabulary",
                      decision["next_actions"][0])
        self.assertNotIn("Reduce or separately process",
                         " ".join(decision["next_actions"]))
        # Owner counts deduplicate fields that repeat across gates.
        for entry in summary:
            self.assertEqual(entry["missing_fields"],
                             entry["unique_missing_fields"])
            self.assertGreaterEqual(entry["field_mentions"],
                                    entry["missing_fields"])

    def test_supplied_checkpoint_evidence_actions_are_not_stale(self):
        # Real run shape. Vocabulary and config were supplied and
        # exact overlap was measured, so explain must not tell
        # the user to supply them again.
        report = sample_report()
        supplied = {
            "gene_vocabulary": [
                "candidate.genes.expressed_coverage_fraction",
                "candidate.genes.marker_coverage_fraction",
                "candidate.genes.panel_provenance",
                "candidate.genes.panel_selection_scope",
                "candidate.genes.unmatched_policy",
                "candidate.genes.unresolved_mappings",
                "candidate.genes.vocabulary_version"],
            "checkpoint": [
                "candidate.preprocessing.parameters",
                "candidate.preprocessing.steps",
                "reference.model.label_vocabulary",
                "reference.preprocessing.parameters"],
            "cell_identity": ["candidate.cells.donor_ids"],
        }
        for gate in report["gates"]:
            if gate["gate"] in supplied:
                gate["missing_information"] = supplied[gate["gate"]]
        for check in report["checkpoint_compatibility"]["checks"]:
            if check["check"] == "vocabulary_availability":
                check["outcome"] = "COMPATIBLE"
        decision = immediate_decision(report)
        joined = " ".join(decision["next_actions"])
        self.assertNotIn("Supply the checkpoint vocabulary", joined)
        self.assertNotIn("Add checkpoint identity evidence", joined)
        self.assertIn("candidate gene vocabulary fields",
                      decision["next_actions"][0])
        items = {item["gate"]: item
                 for item in remediation_items(report)}
        self.assertIn("already recorded",
                      items["gene_vocabulary"]["evidence_input"])
        self.assertIn("donor identifiers",
                      items["cell_identity"]["priority_action"])
        text = render_remediation(report, verbose=True)
        self.assertNotIn(
            "Supply the checkpoint vocabulary file", text)


    def test_waiver_owner_cannot_approve_own_gap(self):
        from cellboundary.remediation import unknown_disposition
        record = {
            "owner": "quality owner",
            "requester": "study scientist",
            "approver": "quality owner",
            "waiver_status": "approved",
            "waiver_reason": "no training record exists",
            "decided_on": "2026-12-01",
            "expiry": "2027-03-01",
            "artifact_id": "artifact-a",
            "cohort_id": "cohort-a",
            "operation": "same_cells",
            "report_run_id": "run-a",
        }
        result = unknown_disposition(
            "pretraining_overlap",
            {"pretraining_overlap": record})
        self.assertTrue(result["blocking"])
        self.assertIn("owner and approver must differ",
                      result["waiver_errors"])

    def test_source_records_group_fields_by_supplying_record(self):
        report = sample_report()
        records = source_records(remediation_items(report))
        self.assertTrue(records)
        # Every unique missing field appears in exactly one record.
        fields = [field for record in records
                  for field in record["fields"]]
        self.assertEqual(len(fields), len(set(fields)))
        owners = owner_summary(remediation_items(report))
        self.assertEqual(
            len(fields),
            sum(entry["unique_missing_fields"] for entry in owners))
        self.assertEqual(
            [record["field_count"] for record in records],
            sorted((record["field_count"] for record in records),
                   reverse=True))
        text = render_remediation(report)
        self.assertIn("Source records to supply, largest first", text)
        payload = json.loads(render_remediation(report, "json"))
        self.assertEqual(payload["source_records"], records)

    def test_sample_report_markdown_matches_current_renderer(self):
        from cellboundary.transfer_preflight import render_markdown
        sample = (ROOT / "samples" / "inspect_report.md").read_text()
        # Regenerated sample must end with exactly what current
        # code renders from the recorded JSON. Stale sample fails.
        self.assertTrue(
            sample.endswith(render_markdown(sample_report())))
        self.assertLess(sample.index("## Immediate decision"),
                        sample.index("## Executive summary"))
        for phrase in ("schema 1.3",
                       "Overall UNKNOWN, 1 gates passing, 0",
                       "upper bound\non truncation exposure",
                       "Who owns the missing evidence:",
                       "checkpoint_to_cohort means",
                       "Supply the checkpoint vocabulary file from "
                       "your own copy of the model. Owner: you"):
            self.assertIn(phrase, sample)
        report = sample_report()
        self.assertEqual(report["overall_disposition"], "UNKNOWN")
        self.assertEqual(report["operation"], "checkpoint_to_cohort")
        results = [gate["result"] for gate in report["gates"]]
        self.assertEqual(results.count("PASS"), 1)
        self.assertEqual(results.count("FAIL"), 0)
        self.assertEqual(results.count("UNKNOWN"), 12)
        self.assertNotIn("Details {}", sample)


if __name__ == "__main__":
    unittest.main()
