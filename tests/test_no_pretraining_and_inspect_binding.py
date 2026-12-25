"""Regression tests for two real run failures.

Software fixtures only. These are not biological evidence.

A model trained from scratch has no pretraining corpus to name, so
pretraining_overlap status no_pretraining records that declaration
with checked accessions, a donor comparison against an empty corpus
and hashed evidence, instead of forcing a fabricated corpus identity.

Inspect binds a supplied checkpoint vocabulary to the checkpoint
contract, not to the candidate panel, and binds a supplied checkpoint
config sequence length to the contract total sequence length, not to
the gene token limit that excludes the CLS token. In redacted mode
set valued bindings are dropped because raw evidence values cannot
match pseudonyms in the manifests.
"""

import argparse
import copy
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.inspect import inspect_cohort
from cellboundary.manifest_builder import add_builder_arguments
from cellboundary.transfer_preflight import (
    run_preflight,
    validate_manifest,
    validate_report,
)
from test_gate_edge_cases import (
    EVIDENCE_SHA,
    PRETRAINING_EVIDENCE_REF,
    complete_manifest,
    gate,
    write_evidence_files,
)
from test_inspect import write_cohort

try:
    import h5py  # noqa: F401
except ImportError:
    h5py = None

REPO_ROOT = Path(__file__).resolve().parents[1]


def no_pretraining_record(corpus_donors=0, overlapping=0, evidence=True):
    record = {
        "status": "no_pretraining",
        "accessions_checked": ["FIXTURE-ACC-1"],
        "cutoff_date": "2020-01-01",
        "checked_by": "fixture checker",
        "method": "corpus_manifest_search",
        "overlap_level": "none",
        "donor_comparison": {
            "candidate_donors_checked": 10,
            "corpus_donors_checked": corpus_donors,
            "overlapping_donors": overlapping,
            "donor_identity_namespace": "fixture-donor-namespace",
        },
    }
    if evidence:
        record["evidence_refs"] = [
            {"ref": PRETRAINING_EVIDENCE_REF, "sha256": EVIDENCE_SHA}]
    return record


class NoPretrainingGateTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        write_evidence_files(self.base)

    def pair(self, record):
        reference = complete_manifest()
        candidate = copy.deepcopy(reference)
        candidate["artifact_id"] = "fixture-b"
        reference["pretraining_overlap"] = copy.deepcopy(record)
        candidate["pretraining_overlap"] = copy.deepcopy(record)
        self.assertEqual(validate_manifest(reference), [])
        return run_preflight(
            reference, candidate,
            operation="direct_embedding_comparison",
            evidence_base=self.base)

    def test_no_pretraining_without_corpus_identity_passes(self):
        # No corpus_name, corpus_version, corpus_release_id or
        # corpus_release_date is recorded, because there is no
        # pretraining corpus. The declaration still carries checked
        # accessions, an empty corpus donor comparison and hashed
        # evidence, and the whole pair earns PASS.
        report = self.pair(no_pretraining_record())
        target = gate(report, "pretraining_overlap")
        self.assertEqual(target["result"], "PASS", target["findings"])
        self.assertEqual(target["missing_information"], [])
        self.assertEqual(report["overall_disposition"], "PASS")
        self.assertEqual(report["evidence_integrity"]["status"], "VERIFIED")
        self.assertEqual(validate_report(report), [])

    def test_no_pretraining_with_corpus_donors_is_unknown(self):
        # A nonzero corpus donor count contradicts the declaration
        # that there was no pretraining corpus. Training donors are
        # judged by the donor leakage gate, not recorded here.
        report = self.pair(no_pretraining_record(corpus_donors=5))
        target = gate(report, "pretraining_overlap")
        self.assertEqual(target["result"], "UNKNOWN")
        self.assertTrue(any(
            "corpus_donors_checked_zero" in item
            for item in target["missing_information"]),
            target["missing_information"])
        self.assertNotEqual(report["overall_disposition"], "PASS")

    def test_no_pretraining_without_evidence_is_unknown(self):
        report = self.pair(no_pretraining_record(evidence=False))
        target = gate(report, "pretraining_overlap")
        self.assertEqual(target["result"], "UNKNOWN")
        self.assertTrue(any(
            "evidence_refs" in item
            for item in target["missing_information"]),
            target["missing_information"])

    def test_no_pretraining_with_overlapping_donors_fails(self):
        report = self.pair(no_pretraining_record(overlapping=1))
        self.assertEqual(
            gate(report, "pretraining_overlap")["result"], "FAIL")
        self.assertEqual(report["overall_disposition"], "FAIL")

    def test_builder_and_schemas_accept_no_pretraining(self):
        parser = argparse.ArgumentParser()
        add_builder_arguments(parser)
        args = parser.parse_args(
            ["--pretraining-status", "no_pretraining"])
        self.assertEqual(args.pretraining_status, "no_pretraining")
        for name in ("transfer_preflight_manifest_v1.schema.json",
                     "transfer_preflight_manifest_v1_1.schema.json"):
            for directory in (REPO_ROOT / "schemas",
                              REPO_ROOT / "src" / "cellboundary" / "schemas"):
                schema = json.loads((directory / name).read_text())
                enums = []

                def collect(node):
                    if isinstance(node, dict):
                        if isinstance(node.get("enum"), list):
                            enums.append(node["enum"])
                        for value in node.values():
                            collect(value)
                    elif isinstance(node, list):
                        for value in node:
                            collect(value)

                collect(schema)
                self.assertTrue(
                    any("no_pretraining" in enum
                        and "evidence_no_overlap" in enum
                        for enum in enums),
                    f"{directory / name} lacks the no_pretraining status")


@unittest.skipIf(h5py is None, "h5py optional dependency not installed")
class InspectEvidenceBindingTests(unittest.TestCase):
    """Supplied vocab and config bind to the checkpoint contract.

    The candidate panel carries NOTINDB, which the checkpoint
    vocabulary does not contain. That unmatched gene is a coverage
    fact for the gene gate, not evidence contradicting a manifest.
    The config uses scGPT field names. ntoken counts special tokens,
    embsize is the embedding dimension and max_seq_len is the total
    sequence length including the CLS token, one more than the
    contract gene token limit of 1199.
    """

    def run_inspect(self, redacted, config=None):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        write_cohort(base / "cohort.h5ad", n_genes=(100, 200, 200, 300))
        vocab = base / "vocab.json"
        vocab.write_text(json.dumps(
            {"<pad>": 0, "<cls>": 1, "CD3D": 2, "MS4A1": 3, "LYZ": 4}))
        args = base / "args.json"
        args.write_text(json.dumps(config or {
            "ntoken": 5, "embsize": 512, "max_seq_len": 1200,
            "nheads": 8}))
        report, _record, _out = inspect_cohort(
            base / "cohort.h5ad", "scgpt-blood", base / "out",
            checkpoint_vocab=vocab, checkpoint_config=args,
            redacted=redacted)
        return report

    def test_vocab_and_scgpt_config_verify_not_invalid(self):
        report = self.run_inspect(redacted=False)
        integrity = report["evidence_integrity"]
        self.assertEqual(integrity["status"], "VERIFIED", integrity)
        self.assertEqual(integrity["counts"]["INVALID"], 0)

    def test_vocab_and_scgpt_config_verify_when_redacted(self):
        # Manifest gene sets hold pseudonyms in redacted mode. The
        # raw vocabulary file cannot match them, so only the
        # vocabulary size binds. Integrity must not read INVALID.
        report = self.run_inspect(redacted=True)
        integrity = report["evidence_integrity"]
        self.assertEqual(integrity["status"], "VERIFIED", integrity)
        self.assertEqual(integrity["counts"]["INVALID"], 0)

    def test_wrong_config_values_still_read_invalid(self):
        # Binding is narrowed, not dropped. A config that really
        # contradicts the contract still fails integrity.
        for config in (
                {"ntoken": 5, "embsize": 256, "max_seq_len": 1200},
                {"ntoken": 5, "embsize": 512, "max_seq_len": 999}):
            with self.subTest(config=config):
                report = self.run_inspect(redacted=False, config=config)
                integrity = report["evidence_integrity"]
                self.assertEqual(integrity["status"], "INVALID", integrity)
                codes = [code for item in integrity["items"]
                         for code in item.get("reason_codes", [])]
                self.assertIn("EVIDENCE_CONTENT_MANIFEST_MISMATCH", codes)


if __name__ == "__main__":
    unittest.main()
