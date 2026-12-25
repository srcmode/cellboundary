"""Built in public checkpoint contracts for inspect.

Only fields verified from a pinned local experiment manifest or the
model publisher page are recorded. A missing field is deliberate. It
stays UNKNOWN in the report instead of being filled from memory.
Vocabulary lists are not bundled because no redistributable verified
copy is in this repository. Exact overlap therefore needs a local
vocabulary file supplied by the user.
"""

from __future__ import annotations

import copy
import re
from typing import Any

REGISTRY_VERSION = "1.1"

CHECKPOINTS: dict[str, dict[str, Any]] = {
    "scgpt-blood": {
        "id": "scgpt-blood",
        "display_name": "scGPT blood",
        "organism": "human",
        "gene_namespace": "symbol",
        "vocabulary_size": 36574,
        "vocabulary_version": "perturblab/scgpt-blood vocab.json revision f750d986",
        "vocabulary_sha256": "9b8df99caf1da1d58f0b7c7f871c64b75f2c5fba256d1f18fe14b29c4529e64c",
        "max_sequence_length": 1200,
        "max_gene_tokens": 1199,
        "embedding_dimension": 512,
        "architecture": "12 transformer layers, 8 heads, embedding 512, feedforward 512, vocab 36574, max length 1200",
        "model_version": "perturblab/scgpt-blood revision f750d986",
        "checkpoint_sha256": "56e68896b1b4e8c708b695f1a60bb7560e08952ea76842f695109737beaeeb41",
        "training_vocabulary": "perturblab/scgpt-blood vocab.json revision f750d986",
        "expected_input_scale": "quantile_binned_log1p",
        "preprocessing_steps": [
            "map gene symbols to checkpoint vocabulary",
            "sum duplicate gene symbols",
            "total count normalize to 10000",
            "log1p",
            "per cell quantile binning into 51 bins",
            "prepend CLS token",
        ],
        "pretraining_note": "Pretraining used blood and bone marrow cells from CELLxGENE and may overlap a candidate PBMC cohort. Overlap for a specific cohort is UNKNOWN without cohort evidence.",
        "sources": [
            "experiments/CB-010/model_manifest.json in this repository",
            "https://raw.githubusercontent.com/bowang-lab/scGPT/main/README.md",
        ],
        "field_notes": {
            "max_gene_tokens": "Sequence length 1200 includes the CLS token in the local verified protocol, so at most 1199 detected vocabulary genes are carried.",
            "vocabulary_list": "Not bundled. Supply --checkpoint-vocab for exact overlap.",
        },
    },
    "scgpt-human": {
        "id": "scgpt-human",
        "display_name": "scGPT whole human",
        "organism": "human",
        "gene_namespace": "symbol",
        "vocabulary_size": 60697,
        "vocabulary_version": None,
        "vocabulary_sha256": None,
        "max_sequence_length": 1200,
        "max_gene_tokens": 1199,
        "embedding_dimension": 512,
        "architecture": "scGPT transformer encoder, embedding 512",
        "model_version": None,
        "checkpoint_sha256": None,
        "training_vocabulary": "scGPT whole human checkpoint vocabulary, 60697 gene symbols",
        "expected_input_scale": "quantile_binned_log1p",
        "preprocessing_steps": [
            "map gene symbols to checkpoint vocabulary",
            "total count normalize to 10000",
            "log1p",
            "per cell quantile binning into 51 bins",
            "prepend CLS token",
        ],
        "pretraining_note": "Pretraining used about 33 million normal human cells. Overlap for a specific cohort is UNKNOWN without cohort evidence.",
        "sources": [
            "https://raw.githubusercontent.com/bowang-lab/scGPT/main/README.md",
        ],
        "field_notes": {
            "vocabulary_size": "Publisher checkpoint folder carries a paired vocab.json. Exact list is not bundled, so exact overlap needs --checkpoint-vocab.",
            "checkpoint_sha256": "No pinned hash is recorded in this registry, so checkpoint identity stays UNKNOWN.",
        },
    },
    "geneformer-v1-10m": {
        "id": "geneformer-v1-10m",
        "display_name": "Geneformer V1 10M",
        "organism": "human",
        "gene_namespace": "ensembl",
        "vocabulary_size": 25426,
        "vocabulary_version": "ctheodoris/Geneformer Geneformer-V1-10M revision 1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5",
        "vocabulary_sha256": "ab9dc40973fa5224d77b793e2fd114cacf3d08423ed9c4c49caf0ba9c7f218f1",
        "max_sequence_length": 2048,
        "max_gene_tokens": 2048,
        "embedding_dimension": 256,
        "architecture": "BertForMaskedLM hidden 256 layers 6 heads 4 vocab 25426 max_len 2048 relu",
        "model_version": "ctheodoris/Geneformer Geneformer-V1-10M revision 1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5",
        "checkpoint_sha256": "a5e33a757431643b3697de7ef6127950cdc49e06e58d4266b3a3ab191b683f14",
        "training_vocabulary": "ctheodoris/Geneformer Geneformer-V1-10M revision 1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5",
        "expected_input_scale": "rank_value_encoding",
        "preprocessing_steps": [
            "map genes to Ensembl identifiers",
            "median scaled rank value encoding with gc30M dictionaries",
            "truncate to 2048 gene tokens",
        ],
        "pretraining_note": "Genecorpus-30M may contain datasets overlapping a candidate cohort. Overlap for a specific cohort is UNKNOWN without cohort evidence.",
        "sources": [
            "experiments/CB-004/model_manifest.json in this repository",
            "https://huggingface.co/ctheodoris/Geneformer/blob/main/README.md",
        ],
        "field_notes": {
            "vocabulary_list": "Not bundled. Supply --checkpoint-vocab for exact overlap.",
        },
    },
    "geneformer-v2-104m": {
        "id": "geneformer-v2-104m",
        "display_name": "Geneformer V2 104M",
        "organism": "human",
        "gene_namespace": "ensembl",
        "vocabulary_size": None,
        "vocabulary_version": None,
        "vocabulary_sha256": None,
        "max_sequence_length": 4096,
        "max_gene_tokens": 4096,
        "embedding_dimension": 512,
        "architecture": "Geneformer V2 BERT encoder, 104M parameters, input size 4096",
        "model_version": None,
        "checkpoint_sha256": None,
        "training_vocabulary": "Geneformer V2 protein coding gene vocabulary, about 20000 genes as published",
        "expected_input_scale": "rank_value_encoding",
        "preprocessing_steps": [
            "map genes to Ensembl identifiers",
            "rank value encoding",
            "truncate to 4096 gene tokens",
        ],
        "pretraining_note": "Pretraining used about 104 million human single cell transcriptomes. Overlap for a specific cohort is UNKNOWN without cohort evidence.",
        "sources": [
            "https://huggingface.co/ctheodoris/Geneformer/blob/main/README.md",
            "https://huggingface.co/nvidia/geneformer_V2_104M",
        ],
        "field_notes": {
            "vocabulary_size": "Publisher states about 20K protein coding genes. No exact count is recorded here.",
            "checkpoint_sha256": "No pinned hash is recorded in this registry, so checkpoint identity stays UNKNOWN.",
            "vocabulary_list": "Not bundled. Supply --checkpoint-vocab for exact overlap.",
        },
    },
}

_ARCHITECTURE_FAMILIES = {
    "scgpt-blood": "scGPT transformer",
    "scgpt-human": "scGPT transformer",
    "geneformer-v1-10m": "BertForMaskedLM",
    "geneformer-v2-104m": "Geneformer BERT encoder",
}
_VERIFICATION_REQUIREMENTS = [
    "local checkpoint vocabulary list",
    "vocabulary version or file digest",
    "observed checkpoint config metadata",
    "observed checkpoint file digest and version",
    "candidate input scale and preprocessing steps",
]
for _checkpoint_id, _contract in CHECKPOINTS.items():
    _contract["architecture_family"] = _ARCHITECTURE_FAMILIES[_checkpoint_id]
    _contract["config_expectations"] = {
        "hidden_size": _contract["embedding_dimension"],
        "vocab_size": _contract["vocabulary_size"],
        "max_position_embeddings": _contract["max_sequence_length"],
    }
    _contract["verification_requirements"] = list(_VERIFICATION_REQUIREMENTS)
    _contract["metadata_only_verification"] = True
del _checkpoint_id, _contract


def validate_registry() -> list[str]:
    """Return structural errors in the built in contracts.

    Missing checkpoint hashes, versions, and vocabulary sizes are
    deliberate UNKNOWNs for some checkpoints and are not errors.
    Malformed recorded values are errors.
    """
    errors: list[str] = []
    for checkpoint_id, contract in CHECKPOINTS.items():
        if contract.get("id") != checkpoint_id:
            errors.append(f"{checkpoint_id} id does not match registry key")
        for field in ("vocabulary_sha256", "checkpoint_sha256"):
            value = contract.get(field)
            if value is not None and not re.fullmatch(r"[0-9a-fA-F]{64}", str(value)):
                errors.append(f"{checkpoint_id} {field} is malformed")
        for field in ("max_sequence_length", "max_gene_tokens", "embedding_dimension"):
            value = contract.get(field)
            if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
                errors.append(f"{checkpoint_id} {field} must be a positive integer")
        vocabulary_size = contract.get("vocabulary_size")
        if vocabulary_size is not None and (
            not isinstance(vocabulary_size, int) or isinstance(vocabulary_size, bool) or vocabulary_size <= 0
        ):
            errors.append(f"{checkpoint_id} vocabulary_size must be positive or null")
        if contract.get("gene_namespace") not in ("symbol", "ensembl"):
            errors.append(f"{checkpoint_id} gene_namespace is not recognised")
        if not contract.get("preprocessing_steps") or not contract.get("expected_input_scale"):
            errors.append(f"{checkpoint_id} preprocessing contract is incomplete")
        if not contract.get("sources"):
            errors.append(f"{checkpoint_id} sources are missing")
    return errors


def checkpoint_contract(name: str) -> dict[str, Any]:
    """Return a contract copy ready for checkpoint verification."""
    return get_checkpoint(name)


ALIASES = {
    "scgpt_blood": "scgpt-blood",
    "blood": "scgpt-blood",
    "scgpt_human": "scgpt-human",
    "whole-human": "scgpt-human",
    "human": "scgpt-human",
    "geneformer-v1": "geneformer-v1-10m",
    "geneformer_v1_10m": "geneformer-v1-10m",
    "geneformer-v2": "geneformer-v2-104m",
    "geneformer_v2_104m": "geneformer-v2-104m",
}


def get_checkpoint(name: str) -> dict[str, Any]:
    key = ALIASES.get(name.strip().casefold(), name.strip().casefold())
    if key not in CHECKPOINTS:
        raise ValueError(
            "unknown checkpoint " + name + ". Known checkpoints are " + ", ".join(sorted(CHECKPOINTS))
        )
    return copy.deepcopy(CHECKPOINTS[key])
