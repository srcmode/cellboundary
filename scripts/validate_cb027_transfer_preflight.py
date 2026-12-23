"""Validate Transfer Preflight against saved CB011, CB014 and CB024-R1 artifacts.

No foundation inference, sampling or population modelling is run.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from cellboundary.reliability import embedding_repeatability, probability_stability
from cellboundary.transfer_preflight import render_markdown, run_preflight, validate_report

ROOT = Path(__file__).resolve().parents[1]
FROZEN_OUT = ROOT / "experiments" / "CB-027-transfer-preflight"
OUT = FROZEN_OUT


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_case(name: str, reference: dict, candidate: dict, hashes: dict[str, str], operation: str = "direct_embedding_comparison") -> dict:
    case_dir = OUT / name
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "reference_manifest.json").write_text(json.dumps(reference, indent=2, sort_keys=True) + "\n")
    (case_dir / "candidate_manifest.json").write_text(json.dumps(candidate, indent=2, sort_keys=True) + "\n")
    report = run_preflight(reference, candidate, operation=operation, input_hashes=hashes, evidence_base=ROOT)
    errors = validate_report(report)
    if errors:
        raise RuntimeError(f"{name} invalid report {errors}")
    (case_dir / "preflight_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    (case_dir / "preflight_report.md").write_text(render_markdown(report))
    return report


GATE_NAMES = ("manifest_completeness", "cell_identity", "gene_vocabulary", "input_scale", "checkpoint", "truncation", "label_compatibility", "label_rejection", "donor_leakage", "pretraining_overlap", "batch_confounders", "stability", "artifact_compatibility")


def all_gate_evidence(refs: list[str], specific: dict[str, list[str]] | None = None) -> dict[str, list[str]]:
    specific = specific or {}
    return {name: specific.get(name, refs) for name in GATE_NAMES}


def gate(report: dict, name: str) -> dict:
    return next(item for item in report["gates"] if item["gate"] == name)


def main() -> None:
    global OUT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for regenerated validation outputs. Use a temporary or new directory.")
    parser.add_argument("--allow-overwrite-frozen", action="store_true", help="Explicitly allow writing into the frozen CB027 experiment directory.")
    args = parser.parse_args()
    OUT = args.output_dir.expanduser().resolve()
    if OUT == FROZEN_OUT.resolve() and not args.allow_overwrite_frozen:
        raise SystemExit("Refusing to overwrite frozen CB027 reports. Choose another --output-dir or pass --allow-overwrite-frozen explicitly.")
    OUT.mkdir(parents=True, exist_ok=True)
    cb024 = ROOT / "experiments" / "CB-024-R1-aida-confirmatory"
    cb011 = ROOT / "experiments" / "CB-011-truncation-sensitivity"
    cb014 = ROOT / "experiments" / "CB-014-runtime-reproducibility"
    manifest = pd.read_csv(cb024 / "sampling_manifest.csv.gz")
    label_gate = json.loads((cb024 / "label_gate.json").read_text())
    model_manifest = json.loads((cb024 / "model_manifest.json").read_text())
    data_manifest = json.loads((cb024 / "data_manifest.json").read_text())
    with np.load(cb024 / "embeddings.npz", allow_pickle=False) as data:
        shapes = {"scgpt": list(data["scgpt"].shape), "geneformer": list(data["geneformer"].shape)}
        embedding_identity = bool(np.array_equal(data["source_row"], manifest["source_row"].to_numpy()))
    with np.load(cb024 / "probabilities_full.npz", allow_pickle=False) as data:
        probability_identity = bool(np.array_equal(data["source_row"], manifest["source_row"].to_numpy()))
    if not embedding_identity or not probability_identity:
        raise RuntimeError("CB024-R1 source row identity mismatch")

    definitions = {}
    for broad in label_gate["classes"]:
        authors = sorted(author for author, mapped in label_gate["mapped"].items() if mapped == broad)
        definitions[broad] = "Author labels mapped by frozen CB024-R1 label gate: " + ", ".join(authors)
    batch_by_group = {}
    grouped = manifest.groupby(["library_id", "population_group"]).size()
    for (library, group), count in grouped.items():
        batch_by_group.setdefault(str(library), {})[str(group)] = int(count)
    common = {
        "schema_version": "1.0",
        "dataset": {
            "id": "AIDA Data Freeze v2 CB024-R1 sampled cohort",
            "version": data_manifest["asset_sha256"],
            "organism": "human",
            "provenance": "experiments/CB-024-R1-aida-confirmatory/data_manifest.json",
        },
        "cells": {
            "ids": [str(value) for value in manifest["source_row"].tolist()],
            "donor_ids": manifest["donor_id"].astype(str).tolist(),
        },
        "labels": {
            "vocabulary": label_gate["classes"],
            "definitions": definitions,
            "mapping_version": "CB024-R1 frozen complete label gate",
            "excluded": label_gate["excluded"],
            "unlisted": label_gate["unlisted"],
        },
        "pretraining_overlap": {"status": "unknown", "evidence_refs": [{"ref": "docs/provenance/pretraining_overlap_2026-12-22.md", "sha256": sha256(ROOT / "docs/provenance/pretraining_overlap_2026-12-22.md")}]},
        "batch": {"batch_by_group": batch_by_group, "batch_field": "library_id", "group_field": "population_group"},
        "provenance": {"source_refs": ["experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz"], "field_sources": {"preprocessing_and_model_contract": "docs/preregistrations/cb024_r1_aida_confirmatory.md", "checkpoint_and_truncation": "experiments/CB-024-R1-aida-confirmatory/model_manifest.json", "labels": "experiments/CB-024-R1-aida-confirmatory/label_gate.json", "cells_and_batch": "experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz"}},
        "evidence_refs": [
            "experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz",
            "experiments/CB-024-R1-aida-confirmatory/embeddings.npz",
            "experiments/CB-024-R1-aida-confirmatory/probabilities_full.npz",
            "experiments/CB-024-R1-aida-confirmatory/label_gate.json",
            "experiments/CB-024-R1-aida-confirmatory/model_manifest.json",
        ],
        "gate_evidence": all_gate_evidence(["experiments/CB-024-R1-aida-confirmatory/data_manifest.json"], {
            "cell_identity": ["experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz", "experiments/CB-024-R1-aida-confirmatory/embeddings.npz", "experiments/CB-024-R1-aida-confirmatory/probabilities_full.npz"],
            "gene_vocabulary": ["docs/preregistrations/cb024_r1_aida_confirmatory.md"],
            "input_scale": ["docs/preregistrations/cb024_r1_aida_confirmatory.md"],
            "checkpoint": ["experiments/CB-024-R1-aida-confirmatory/model_manifest.json"],
            "truncation": ["experiments/CB-024-R1-aida-confirmatory/model_manifest.json"],
            "label_compatibility": ["experiments/CB-024-R1-aida-confirmatory/label_gate.json"],
            "pretraining_overlap": ["docs/provenance/pretraining_overlap_2026-12-22.md"],
            "batch_confounders": ["experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz"],
            "artifact_compatibility": ["experiments/CB-024-R1-aida-confirmatory/embeddings.npz"],
        }),
    }
    scgpt = copy.deepcopy(common)
    scgpt.update({
        "artifact_id": "CB024-R1-scGPT-embedding",
        "genes": {"namespace": "gene_symbol"},
        "preprocessing": {"input_scale": "quantile_binned_log1p", "steps": ["normalize 10000", "log1p", "quantile binning", "seeded gene sampling", "CLS pooling"]},
        "model": {"id": "scGPT blood", "version": "recorded checkpoint", "architecture": "scGPT transformer CLS", "checkpoint_sha256": model_manifest["scgpt"]["checkpoint_sha256"], "training_vocabulary": "scGPT blood gene symbol vocabulary", "input_dimension": 1200},
        "truncation": {"sequence_limit": 1200, "rule": "seeded gene sampling", "truncated_cells": model_manifest["scgpt"]["truncated_cells"], "total_cells": len(manifest)},
        "artifact": {"kind": "embedding", "shape": shapes["scgpt"]},
    })
    geneformer = copy.deepcopy(common)
    geneformer.update({
        "artifact_id": "CB024-R1-Geneformer-embedding",
        "genes": {"namespace": "ensembl_id"},
        "preprocessing": {"input_scale": "rank_value_encoding", "steps": ["raw count rank value encoding", "rank truncation", "mean pooling"]},
        "model": {"id": "Geneformer V1 10M", "version": "V1 10M", "architecture": "Geneformer transformer mean pooled", "checkpoint_sha256": model_manifest["geneformer"]["weights_sha256"], "training_vocabulary": "Geneformer Ensembl identifier vocabulary", "input_dimension": 2048},
        "truncation": {"sequence_limit": 2048, "rule": "rank truncation", "truncated_cells": model_manifest["geneformer"]["truncated_cells"], "total_cells": len(manifest)},
        "artifact": {"kind": "embedding", "shape": shapes["geneformer"]},
    })
    cb024_hashes = {
        str(path.relative_to(ROOT)): sha256(path)
        for path in (cb024 / "sampling_manifest.csv.gz", cb024 / "embeddings.npz", cb024 / "probabilities_full.npz", cb024 / "label_gate.json", cb024 / "model_manifest.json", cb024 / "data_manifest.json")
    }
    identity_candidate = copy.deepcopy(scgpt)
    identity_candidate["artifact_id"] = "CB024-R1-scGPT-embedding-identity-check"
    identity_report = write_case("identity-cb024-r1", scgpt, identity_candidate, cb024_hashes)
    cross_report = write_case("scgpt-vs-geneformer-cb024-r1", scgpt, geneformer, cb024_hashes)

    cb011_dataset = json.loads((cb011 / "dataset_manifest.json").read_text())
    cb011_model = json.loads((cb011 / "model_manifest.json").read_text())
    cb011_reports = {}
    cb011_stability = {}
    with np.load(cb011 / "probabilities_full.npz", allow_pickle=False) as data:
        for cohort in ("kang", "wilk"):
            reference_probs = data[f"{cohort}__reference__fixed_head"]
            replicates = [data[f"{cohort}__random_replicate_{index}__fixed_head"] for index in range(1, 6)]
            stability = probability_stability(reference_probs, replicates)
            retrained = probability_stability(data[f"{cohort}__reference__retrained_head"], [data[f"{cohort}__random_replicate_{index}__retrained_head"] for index in range(1, 6)])
            stability["retrained_head_cells_flipping_in_any_replicate"] = retrained["cells_flipping_in_any_replicate"]
            cb011_stability[cohort] = stability
            base = {
                "schema_version": "1.0",
                "dataset": {"id": f"CB011 {cohort} pilot", "version": "CB-010 pilot cells", "organism": "human", "provenance": "experiments/CB-011-truncation-sensitivity/dataset_manifest.json"},
                "labels": {"vocabulary": cb011_dataset["cohorts"][cohort]["classes"]},
                "preprocessing": {"input_scale": "quantile_binned_log1p", "steps": ["CB010 scGPT preprocessing", "fixed linear head"]},
                "model": {"id": "scGPT blood", "version": cb011_model["revision"], "architecture": "scGPT transformer CLS", "checkpoint_sha256": cb011_model["checkpoint_hashes"]["best_model.pt"], "training_vocabulary": "scGPT blood gene symbol vocabulary", "input_dimension": 1200},
                "truncation": {"sequence_limit": 1200, "rule": "random gene sampling replicates", "truncated_cells": cb011_dataset["truncated_cells"][cohort], "total_cells": cb011_dataset["cohorts"][cohort]["n_pilot"], "label_flip_cells": stability["cells_flipping_in_any_replicate"]},
                "stability": {"label_flip_cells": stability["cells_flipping_in_any_replicate"], "replicates": 5, "any_replicate_flip_rate": stability["any_replicate_flip_rate"]},
                "artifact": {"kind": "probabilities", "shape": list(reference_probs.shape)},
                "provenance": {"source_refs": ["experiments/CB-011-truncation-sensitivity/probabilities_full.npz"]},
                "evidence_refs": ["experiments/CB-011-truncation-sensitivity/probabilities_full.npz", "experiments/CB-011-truncation-sensitivity/dataset_manifest.json", "experiments/CB-011-truncation-sensitivity/model_manifest.json"],
                "gate_evidence": all_gate_evidence(["experiments/CB-011-truncation-sensitivity/dataset_manifest.json"], {"truncation": ["experiments/CB-011-truncation-sensitivity/dataset_manifest.json", "experiments/CB-011-truncation-sensitivity/probabilities_full.npz"], "stability": ["experiments/CB-011-truncation-sensitivity/probabilities_full.npz"], "checkpoint": ["experiments/CB-011-truncation-sensitivity/model_manifest.json"]}),
            }
            reference = copy.deepcopy(base); reference["artifact_id"] = f"CB011-{cohort}-reference-probabilities"
            candidate = copy.deepcopy(base); candidate["artifact_id"] = f"CB011-{cohort}-random-truncation-replicates"
            hashes = {str(path.relative_to(ROOT)): sha256(path) for path in (cb011 / "probabilities_full.npz", cb011 / "dataset_manifest.json", cb011 / "model_manifest.json")}
            cb011_reports[cohort] = write_case(f"cb011-{cohort}", reference, candidate, hashes, operation="saved_probability_reuse")

    cb014_model = json.loads((cb014 / "model_manifest.json").read_text())
    cb014_reports = {}
    cb014_repeatability = {}
    with np.load(cb014 / "runtime_embeddings.npz", allow_pickle=False) as data:
        for model, checkpoint_key in (("scgpt", "scgpt_checkpoint_sha256"), ("geneformer", "geneformer_weights_sha256")):
            repeatability = embedding_repeatability(data[f"{model}_24_rep1"], data[f"{model}_24_rep2"])
            cb014_repeatability[model] = repeatability
            base = {
                "schema_version": "1.0",
                "dataset": {"id": "CB014 Wilk pilot subset", "version": "24 cells", "organism": "human", "provenance": "experiments/CB-014-runtime-reproducibility/dataset_manifest.json"},
                "model": {"id": model, "checkpoint_sha256": cb014_model[checkpoint_key]},
                "stability": {"exact_equal": repeatability["exact_equal"], "maximum_absolute_difference": repeatability["maximum_absolute_difference"], "replicates": 2, "median_cosine": repeatability["median_cosine"], "minimum_cosine": repeatability["minimum_cosine"]},
                "artifact": {"kind": "embedding", "shape": list(data[f"{model}_24_rep1"].shape)},
                "provenance": {"source_refs": ["experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz"]},
                "evidence_refs": ["experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz", "experiments/CB-014-runtime-reproducibility/model_manifest.json", "experiments/CB-014-runtime-reproducibility/dataset_manifest.json"],
                "gate_evidence": all_gate_evidence(["experiments/CB-014-runtime-reproducibility/dataset_manifest.json"], {"stability": ["experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz"], "checkpoint": ["experiments/CB-014-runtime-reproducibility/model_manifest.json"], "artifact_compatibility": ["experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz"]}),
            }
            reference = copy.deepcopy(base); reference["artifact_id"] = f"CB014-{model}-rep1"
            candidate = copy.deepcopy(base); candidate["artifact_id"] = f"CB014-{model}-rep2"
            hashes = {str(path.relative_to(ROOT)): sha256(path) for path in (cb014 / "runtime_embeddings.npz", cb014 / "model_manifest.json", cb014 / "dataset_manifest.json")}
            cb014_reports[model] = write_case(f"cb014-{model}", reference, candidate, hashes)

    summary = {
        "study": "CB027 Transfer Preflight validation",
        "scope": "saved real artifacts only. No foundation inference. No sampling. No population modelling.",
        "identity": {
            "cells": int(len(manifest)), "donors": int(manifest["donor_id"].nunique()),
            "embedding_source_row_identity": embedding_identity,
            "probability_source_row_identity": probability_identity,
            "unique_barcodes": int(manifest["barcode"].nunique()),
            "selected_row_index_is_contiguous": bool((manifest["selected_row_index"].to_numpy() == np.arange(len(manifest))).all()),
            "cell_identity_gate": gate(identity_report, "cell_identity"),
            "overall_disposition": identity_report["overall_disposition"],
        },
        "scgpt_vs_geneformer": {
            "overall_disposition": cross_report["overall_disposition"],
            "failed_gates": [item["gate"] for item in cross_report["gates"] if item["result"] == "FAIL"],
            "unknown_gates": [item["gate"] for item in cross_report["gates"] if item["result"] == "UNKNOWN"],
        },
        "cb011": {
            cohort: {
                "stability": cb011_stability[cohort],
                "truncation_gate": gate(cb011_reports[cohort], "truncation")["result"],
                "stability_gate": gate(cb011_reports[cohort], "stability")["result"],
                "overall_disposition": cb011_reports[cohort]["overall_disposition"],
            } for cohort in ("kang", "wilk")
        },
        "cb014": {
            model: {
                "repeatability": cb014_repeatability[model],
                "stability_gate": gate(cb014_reports[model], "stability")["result"],
                "overall_disposition": cb014_reports[model]["overall_disposition"],
            } for model in ("scgpt", "geneformer")
        },
        "input_hashes": {**cb024_hashes,
            "experiments/CB-011-truncation-sensitivity/probabilities_full.npz": sha256(cb011 / "probabilities_full.npz"),
            "experiments/CB-014-runtime-reproducibility/runtime_embeddings.npz": sha256(cb014 / "runtime_embeddings.npz")},
        "limits": [
            "Software correctness is separate from biological interpretation.",
            "CB011 covers random truncation replicates with a fixed head only.",
            "CB014 covers 24 Wilk pilot cells only.",
            "Cross model FAIL applies to direct embedding comparison, not every bounded pipeline comparison.",
            "External validation on independent user data has not been reported.",
        ],
    }
    expected = [
        summary["identity"]["cells"] == 4395,
        summary["identity"]["donors"] == 47,
        gate(identity_report, "cell_identity")["result"] == "PASS",
        cross_report["overall_disposition"] == "FAIL",
        cb011_stability["kang"]["cells_flipping_in_any_replicate"] == 7,
        cb011_stability["wilk"]["cells_flipping_in_any_replicate"] == 24,
        all(gate(cb011_reports[c], "stability")["result"] == "FAIL" for c in cb011_reports),
        all(cb014_repeatability[m]["exact_equal"] for m in cb014_repeatability),
        all(gate(cb014_reports[m], "stability")["result"] == "PASS" for m in cb014_reports),
    ]
    if not all(expected):
        raise RuntimeError(f"CB027 validation expectation failed {expected}")
    (OUT / "validation_results.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
