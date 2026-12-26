"""Software fixture tests only. These are not biological evidence."""

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from cellboundary.checkpoint_registry import validate_registry
from cellboundary.checkpoint_verification import (
    hash_checkpoint_file,
    inspect_vocabulary,
    load_checkpoint_config_metadata,
    load_vocabulary_metadata,
    normalize_gene_id,
    verify_checkpoint_compatibility,
)

STEPS = ["map genes to Ensembl identifiers", "rank value encoding"]


def contract(**overrides):
    values = {
        "id": "fixture-checkpoint",
        "organism": "human",
        "gene_namespace": "ensembl",
        "vocabulary_size": 4,
        "vocabulary_version": "fixture-vocab-v1",
        "vocabulary_sha256": "a" * 64,
        "max_sequence_length": 2048,
        "embedding_dimension": 256,
        "architecture": "BertForMaskedLM hidden 256 layers 6",
        "model_version": "fixture-v1",
        "checkpoint_sha256": "b" * 64,
        "expected_input_scale": "rank_value_encoding",
        "preprocessing_steps": list(STEPS),
    }
    values.update(overrides)
    return values


def candidate(**overrides):
    values = {
        "gene_ids": ["ENSG000001.5", "ENSG000002"],
        "gene_namespace": "ensembl_id",
        "organism": "human",
        "input_scale": "rank_value_encoding",
        "preprocessing_steps": list(STEPS),
    }
    values.update(overrides)
    return values


def observed(**overrides):
    values = {
        "checkpoint_sha256": "b" * 64,
        "checkpoint_sha256_basis": "observed_file_hash",
        "model_version": "fixture-v1",
        "config": {
            "fields": {
                "architectures": ["BertForMaskedLM"],
                "hidden_size": 256,
                "vocab_size": 4,
                "max_position_embeddings": 2048,
            }
        },
    }
    values.update(overrides)
    return values


def verify(**overrides):
    values = dict(
        vocabulary=["<pad>", "ENSG000001", "ENSG000002", "ENSG000003"],
        vocabulary_metadata={"file_sha256": "a" * 64},
        vocabulary_version="fixture-vocab-v1",
        vocabulary_complete=True,
        observed=observed(),
    )
    values.update(overrides)
    return verify_checkpoint_compatibility(contract(), candidate(), **values)


def check(result, name):
    return next(item for item in result["checks"] if item["check"] == name)


class CheckpointVerificationTests(unittest.TestCase):
    def test_complete_observed_metadata_is_compatible(self):
        result = verify()
        self.assertEqual(result["status"], "COMPATIBLE")
        self.assertTrue(all(item["outcome"] == "COMPATIBLE" for item in result["checks"]))
        self.assertFalse(result["downloads_used"])
        self.assertFalse(result["untrusted_code_executed"])
        self.assertFalse(result["weights_loaded"])
        self.assertEqual(result["vocabulary_overlap"]["matched_candidate_genes"], 2)
        self.assertEqual(result["vocabulary_overlap"]["exact_matched_candidate_genes"], 1)

    def test_metadata_existing_alone_is_unknown_not_compatible(self):
        result = verify_checkpoint_compatibility(contract(), candidate())
        self.assertEqual(result["status"], "UNKNOWN")
        self.assertEqual(check(result, "vocabulary_availability")["outcome"], "UNKNOWN")
        self.assertEqual(check(result, "architecture_config")["outcome"], "UNKNOWN")
        self.assertEqual(check(result, "checkpoint_identity")["outcome"], "UNKNOWN")
        self.assertIn("VOCABULARY_LIST_UNAVAILABLE", result["reason_codes"])

    def test_legacy_slash_symbol_is_valid_but_path_is_not(self):
        # THRA1/BTR is in the real scGPT blood vocabulary. One
        # legacy symbol must not make the checkpoint incompatible.
        inspection = inspect_vocabulary(
            ["THRA1/BTR", "CD3D", "/etc/passwd", "a/b/c"],
            namespace="symbol", organism="human")
        self.assertEqual(inspection["invalid_for_namespace"],
                         ["/etc/passwd", "a/b/c"])

    def test_namespace_normalization_and_duplicates(self):
        self.assertEqual(normalize_gene_id(" ENSG000001.12 ", "ensembl"), "ENSG000001")
        self.assertEqual(normalize_gene_id("cd3d", "symbol", "human"), "CD3D")
        self.assertEqual(normalize_gene_id("Cd3d", "symbol", "mouse"), "Cd3d")
        inspection = inspect_vocabulary(
            ["ENSG000001.1", "ENSG000001", "not-ensembl"],
            namespace="ensembl",
            organism="human",
        )
        self.assertEqual(inspection["duplicate_normalized_count"], 1)
        self.assertEqual(inspection["invalid_for_namespace_count"], 1)

        result = verify_checkpoint_compatibility(
            contract(),
            candidate(gene_namespace="symbol", gene_ids=["CD3D"]),
            vocabulary=["CD3D"],
            observed=observed(),
        )
        self.assertEqual(check(result, "gene_namespace")["outcome"], "INCOMPATIBLE")
        self.assertEqual(result["status"], "INCOMPATIBLE")

        duplicate = verify(vocabulary=["<pad>", "ENSG000001.1", "ENSG000001", "ENSG000002"])
        self.assertEqual(check(duplicate, "vocabulary_duplicates")["outcome"], "INCOMPATIBLE")

    def test_version_digest_dimension_config_and_identity_mismatches(self):
        cases = [
            (dict(vocabulary_version="other"), "vocabulary_version"),
            (dict(vocabulary_metadata={"file_sha256": "c" * 64}), "vocabulary_version"),
            (dict(observed=observed(checkpoint_sha256="c" * 64)), "checkpoint_identity"),
            (dict(observed=observed(model_version="other")), "checkpoint_identity"),
        ]
        for overrides, name in cases:
            result = verify(**overrides)
            self.assertEqual(check(result, name)["outcome"], "INCOMPATIBLE", overrides)
            self.assertEqual(result["status"], "INCOMPATIBLE")

        config = observed()
        config["config"]["fields"]["hidden_size"] = 512
        config["config"]["fields"]["vocab_size"] = 99
        result = verify(observed=config)
        self.assertEqual(check(result, "architecture_config")["outcome"], "INCOMPATIBLE")
        self.assertEqual(check(result, "dimensionality")["outcome"], "INCOMPATIBLE")

    def test_preprocessing_and_unmatched_gene_policy(self):
        result = verify_checkpoint_compatibility(
            contract(),
            candidate(input_scale="raw_counts"),
            vocabulary=["ENSG000001", "ENSG000002"],
            vocabulary_version="fixture-vocab-v1",
            observed=observed(),
        )
        self.assertEqual(check(result, "preprocessing")["outcome"], "INCOMPATIBLE")

        unmatched_candidate = candidate(gene_ids=["ENSG000001", "ENSG999999"])
        unknown = verify_checkpoint_compatibility(
            contract(), unmatched_candidate,
            vocabulary=["<pad>", "ENSG000001", "ENSG000002", "ENSG000003"],
            vocabulary_metadata={"file_sha256": "a" * 64},
            vocabulary_version="fixture-vocab-v1",
            vocabulary_complete=True,
            observed=observed(),
        )
        self.assertEqual(check(unknown, "vocabulary_overlap")["outcome"], "UNKNOWN")
        self.assertEqual(unknown["status"], "UNKNOWN")

        allowed = verify_checkpoint_compatibility(
            contract(), unmatched_candidate,
            vocabulary=["<pad>", "ENSG000001", "ENSG000002", "ENSG000003"],
            vocabulary_metadata={"file_sha256": "a" * 64},
            vocabulary_version="fixture-vocab-v1",
            vocabulary_complete=True,
            observed=observed(),
            allow_unmatched_genes=True,
        )
        self.assertEqual(allowed["status"], "COMPATIBLE")

        required = verify_checkpoint_compatibility(
            contract(), unmatched_candidate,
            vocabulary=["<pad>", "ENSG000001", "ENSG000002", "ENSG000003"],
            vocabulary_metadata={"file_sha256": "a" * 64},
            vocabulary_version="fixture-vocab-v1",
            vocabulary_complete=True,
            observed=observed(),
            require_full_candidate_coverage=True,
        )
        self.assertEqual(check(required, "vocabulary_overlap")["outcome"], "INCOMPATIBLE")

    def test_local_metadata_loaders_preserve_duplicates_and_hash_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            vocab = Path(tmp) / "vocab.json"
            vocab.write_text('{"ENSG1": 0, "ENSG1": 1, "ENSG2": 2}')
            metadata = load_vocabulary_metadata(vocab)
            self.assertEqual(metadata["duplicate_json_keys"], ["ENSG1"])
            self.assertEqual(metadata["genes"].count("ENSG1"), 2)
            self.assertEqual(
                metadata["file_sha256"],
                hashlib.sha256(vocab.read_bytes()).hexdigest(),
            )
            config = Path(tmp) / "config.json"
            config.write_text(json.dumps({
                "architectures": ["BertForMaskedLM"],
                "hidden_size": 256,
                "vocab_size": 4,
                "max_position_embeddings": 2048,
                "nested": {"ignored": True},
            }))
            loaded = load_checkpoint_config_metadata(config)
            self.assertEqual(loaded["fields"]["hidden_size"], 256)
            self.assertNotIn("nested", loaded["fields"])
            checkpoint = Path(tmp) / "checkpoint.bin"
            checkpoint.write_bytes(b"fixture weights are hashed, never loaded")
            hashed = hash_checkpoint_file(checkpoint)
            self.assertEqual(
                hashed["file_sha256"],
                hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            )

    def test_scgpt_config_field_names_are_comparable(self):
        # The real scGPT blood args.json uses embsize, ntoken and
        # max_seq_len. A supplied config in those names must not
        # read as no config supplied.
        with tempfile.TemporaryDirectory() as tmp:
            config = Path(tmp) / "args.json"
            config.write_text(json.dumps({
                "embsize": 512, "ntoken": 36574,
                "max_seq_len": 1200, "nlayers": 12, "nheads": 8,
                "d_hid": 512, "n_bins": 51,
                "data_source": "/private/path/not/recorded"}))
            loaded = load_checkpoint_config_metadata(config)
        self.assertEqual(loaded["fields"]["embsize"], 512)
        self.assertEqual(loaded["fields"]["ntoken"], 36574)
        self.assertNotIn("data_source", loaded["fields"])
        result = verify_checkpoint_compatibility(
            contract(vocabulary_size=36574,
                     max_sequence_length=1200,
                     embedding_dimension=512,
                     architecture="12 transformer layers"),
            candidate(),
            observed={"config": loaded})
        arch = check(result, "architecture_config")
        self.assertEqual(
            arch["details"]["config_observed"],
            {"vocab_size": 36574, "max_sequence_length": 1200,
             "hidden_size": 512})
        self.assertIn("CHECKPOINT_CONFIG_VALUES_MATCH",
                      arch["reason_codes"])
        self.assertNotIn("observed_checkpoint_config",
                         arch["missing_information"])
        self.assertEqual(
            check(result, "dimensionality")["outcome"],
            "COMPATIBLE")
        for action in arch["corrective_actions"]:
            self.assertNotIn("Supply local checkpoint config",
                             action)


    def test_registry_contracts_are_structurally_valid(self):
        self.assertEqual(validate_registry(), [])


    def test_declared_digest_without_file_basis_is_unknown(self):
        # Manifest agreement alone is not strict artifact verification.
        declared = observed()
        declared.pop("checkpoint_sha256_basis")
        result = verify(observed=declared)
        self.assertEqual(
            check(result, "checkpoint_identity")["outcome"], "UNKNOWN")
        self.assertIn(
            "CHECKPOINT_DIGEST_SELF_REPORTED_NOT_RECOMPUTED",
            result["reason_codes"])
        self.assertEqual(result["status"], "UNKNOWN")

    def test_architecture_substring_and_malformed_vocab_digest(self):
        weak = observed()
        weak["config"]["fields"]["architectures"] = ["e"]
        result = verify(observed=weak)
        self.assertNotEqual(
            check(result, "architecture_config")["outcome"], "COMPATIBLE")
        malformed = verify(vocabulary_metadata={"file_sha256": "not-a-digest"})
        self.assertEqual(
            check(malformed, "vocabulary_version")["outcome"],
            "INCOMPATIBLE")
        self.assertIn(
            "VOCABULARY_FILE_SHA256_MALFORMED", malformed["reason_codes"])

    def test_missing_artifact_errors_do_not_echo_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            missing = Path(tmp) / "SECRETCHECKFILE.bin"
            for loader in (hash_checkpoint_file, load_vocabulary_metadata,
                           load_checkpoint_config_metadata):
                with self.assertRaises(ValueError) as caught:
                    loader(missing)
                self.assertNotIn("SECRETCHECKFILE", str(caught.exception))
                self.assertNotIn(tmp, str(caught.exception))
            config = Path(tmp) / "config.json"
            config.write_text(
                '{"hidden_size": 256, "nested": {"a": 1, "a": 2}}')
            loaded = load_checkpoint_config_metadata(config)
            self.assertIn("a", loaded["duplicate_json_keys"])


if __name__ == "__main__":
    unittest.main()
