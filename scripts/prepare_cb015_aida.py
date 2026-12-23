#!/usr/bin/env python3
"""CB015 amendment and sampling stages.

Amendment stage records donor selection and label map before sampling.
Sampling stage requires amendment hash and refuses overwrite.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import resource
import shutil
import tempfile
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.aida import read_h5_column, sample_cells, select_donors
from cellboundary.data import sha256

OUT = ROOT / "experiments/CB-015-aida-unseen-pilot"
DATA = ROOT / "data/raw/cb015"
ASSET = DATA / "f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad"
TARGET_LABELS = [
    "B cells", "CD4 T cells", "CD8 T cells", "NK cells",
    "CD14 monocytes", "FCGR3A monocytes", "dendritic cells",
]
EIGHTH_OPTIONS = {
    "platelet or megakaryocyte lineage",
    "other innate lymphoid or gamma delta T cells",
}
REQUIRED_FIELDS = {
    "donor_id", "country", "population_group", "sample_id", "library_id",
    "author_label", "cell_type", "cell_type_ontology_term_id", "disease",
    "sex", "age", "assay", "tissue", "is_primary_data",
}


def rss_gib():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def atomic_write(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise


def write_json(path, obj):
    atomic_write(path, (json.dumps(obj, indent=2, default=str) + "\n").encode())


def write_csv_gzip(path, frame):
    raw = frame.to_csv(index=False).encode()
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            with gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as gz:
                gz.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise


def validate_config(config):
    fields = config.get("fields", {})
    missing = REQUIRED_FIELDS - set(fields)
    nulls = [name for name in REQUIRED_FIELDS if not fields.get(name)]
    if missing or nulls:
        raise ValueError(f"required fields missing {sorted(missing)} null {sorted(nulls)}")
    if config.get("healthy_disease_values") != ["normal"]:
        raise ValueError("healthy disease values must be exactly normal")
    if config.get("eighth_label") not in EIGHTH_OPTIONS:
        raise ValueError("eighth label is not a protocol option")
    if int(config.get("min_potential_cells", 128)) != 128:
        raise ValueError("min potential cells frozen at 128")
    if int(config.get("min_labels_present", 8)) != 8:
        raise ValueError("min labels present frozen at 8")
    if config.get("country_allocation") != {"JP": 5, "KR": 5, "SG": 6, "TH": 4}:
        raise ValueError("country allocation frozen by metadata feasibility amendment")
    classes = TARGET_LABELS + [config["eighth_label"]]
    label_map = config.get("author_label_map", {})
    if set(label_map.values()) != set(classes):
        raise ValueError("label map must cover exactly eight protocol classes")
    if not config.get("var_gene_name_field"):
        raise ValueError("var gene name field required")
    return classes


def load_metadata(config):
    fields = config["fields"]
    acquisition = json.loads((OUT / "acquisition_manifest.json").read_text())
    inventory = json.loads((OUT / "metadata_inventory.json").read_text())
    if not acquisition["size_match"] or not acquisition["etag_in_download_headers"]:
        raise ValueError("acquisition gate not passed")
    if sha256(ASSET) != acquisition["local_sha256"]:
        raise ValueError("asset SHA256 changed")
    if not inventory["dimension_checks"]["n_obs_matches_pinned"]:
        raise ValueError("obs dimension mismatch")
    if not inventory["dimension_checks"]["n_var_matches_pinned"]:
        raise ValueError("var dimension mismatch")
    if not inventory["dimension_checks"]["raw_var_identity"].get("exact_index_identity"):
        raise ValueError("raw var identity mismatch")
    with h5py.File(ASSET, "r") as handle:
        obs, var = handle["obs"], handle["var"]
        obs_index = obs.attrs.get("_index", "_index")
        var_index = var.attrs.get("_index", "_index")
        if isinstance(obs_index, bytes):
            obs_index = obs_index.decode()
        if isinstance(var_index, bytes):
            var_index = var_index.decode()
        meta = pd.DataFrame({"barcode": read_h5_column(obs, obs_index).astype(str)})
        meta.insert(0, "source_row", np.arange(len(meta)))
        for logical, physical in fields.items():
            if physical not in obs:
                raise ValueError(f"required obs field absent {physical}")
            meta[logical] = read_h5_column(obs, physical)
        gene_ids = read_h5_column(var, var_index).astype(str).tolist()
        gene_names = read_h5_column(
            var, config["var_gene_name_field"]
        ).astype(str).tolist()
        raw_var = handle["raw/var"]
        raw_index = raw_var.attrs.get("_index", "_index")
        if isinstance(raw_index, bytes):
            raw_index = raw_index.decode()
        raw_gene_ids = read_h5_column(raw_var, raw_index).astype(str).tolist()
        if raw_gene_ids != gene_ids:
            raise ValueError("raw var gene IDs do not exactly match var")
        raw = handle["raw/X"]
        encoding = raw.attrs.get("encoding-type", "")
        if isinstance(encoding, bytes):
            encoding = encoding.decode()
        shape = [int(x) for x in raw.attrs.get("shape", [])]
        if encoding != "csr_matrix" or shape != [len(meta), len(gene_ids)]:
            raise ValueError(f"raw X encoding shape gate failed {encoding} {shape}")
        indptr = raw["indptr"][:]
        if len(indptr) != len(meta) + 1 or not np.all(np.diff(indptr) >= 0):
            raise ValueError("raw indptr gate failed")
    for column in REQUIRED_FIELDS - {"is_primary_data"}:
        meta[column] = meta[column].astype(object)
        meta[column] = meta[column].where(meta[column].notna(), "unknown").astype(str)
    return meta, gene_ids, gene_names, acquisition, inventory


def eligible_frames(meta, config, classes):
    control_donors = set(map(str, config.get("control_donor_ids", [])))
    control_mask = meta["donor_id"].isin(control_donors)
    for field, values in config.get("control_field_values", {}).items():
        if field not in meta:
            raise ValueError(f"control field absent {field}")
        control_mask |= meta[field].astype(str).isin(set(map(str, values)))
    control_donor_ids = sorted(meta.loc[control_mask, "donor_id"].unique().tolist())
    if len(control_donor_ids) != 6:
        raise ValueError(
            f"exactly six control donors required, found {len(control_donor_ids)} {control_donor_ids}"
        )
    healthy_mask = meta["disease"].eq("normal")
    primary_mask = np.array(
        [value is True or str(value).lower() == "true" for value in meta["is_primary_data"]]
    )
    base = meta[(~control_mask) & healthy_mask & primary_mask].copy()
    base["broad_label"] = base["author_label"].map(config["author_label_map"])
    excluded = base[base["broad_label"].isna()]
    eligible = base[base["broad_label"].notna()].copy()
    crosstab = (
        base.groupby(["author_label", "cell_type", "cell_type_ontology_term_id"])
        .size()
        .reset_index(name="cells")
        .sort_values(["author_label", "cell_type"])
    )
    proof = {
        "control_donor_ids": control_donor_ids,
        "control_cells_excluded": int(control_mask.sum()),
        "healthy_cells_before_label_map": int(len(base)),
        "mapped_cells": int(len(eligible)),
        "excluded_author_label_counts": excluded["author_label"].value_counts().sort_index().astype(int).to_dict(),
        "author_ontology_crosstab": crosstab.to_dict(orient="records"),
    }
    return eligible, proof


def donor_summary(eligible, classes):
    rows = []
    for donor, group in eligible.groupby("donor_id"):
        counts = group["broad_label"].value_counts().to_dict()
        sample_ids = sorted(group["sample_id"].unique().tolist())
        library_ids = sorted(group["library_id"].unique().tolist())
        rows.append(
            {
                "donor_id": donor,
                "country": Counter(group["country"]).most_common(1)[0][0],
                "population_group": Counter(group["population_group"]).most_common(1)[0][0],
                "sex": Counter(group["sex"]).most_common(1)[0][0],
                "age": Counter(group["age"]).most_common(1)[0][0],
                "sample_ids": sample_ids,
                "library_ids": library_ids,
                "conflict_ids": [f"sample:{x}" for x in sample_ids]
                + [f"library:{x}" for x in library_ids],
                "mapped_cells": int(len(group)),
                "potential_cells": int(
                    sum(min(20, int(counts.get(label, 0))) for label in classes)
                ),
                "labels_present": int(
                    sum(counts.get(label, 0) > 0 for label in classes)
                ),
                "label_counts": {
                    label: int(counts.get(label, 0)) for label in classes
                },
                "countries_seen": sorted(group["country"].unique().tolist()),
                "populations_seen": sorted(group["population_group"].unique().tolist()),
                "metadata_consistent": bool(
                    group["country"].nunique() == 1
                    and group["population_group"].nunique() == 1
                    and group["country"].iloc[0] != "unknown"
                    and group["population_group"].iloc[0] != "unknown"
                    and "unknown" not in sample_ids
                    and "unknown" not in library_ids
                ),
            }
        )
    return pd.DataFrame(rows)


def amendment_stage(config_path):
    if (OUT / "donor_label_amendment.json").exists() or (OUT / "donor_summary.csv.gz").exists():
        raise ValueError("amendment artifacts already exist, refusing overwrite")
    config = json.loads(config_path.read_text())
    classes = validate_config(config)
    meta, gene_ids, gene_names, acquisition, inventory = load_metadata(config)
    eligible, proof = eligible_frames(meta, config, classes)
    summary_all = donor_summary(eligible, classes)
    eighth = classes[-1]
    eighth_counts = np.array(
        [row[eighth] for row in summary_all["label_counts"]], dtype=int
    )
    eighth_support = {
        "donors_at_least_1": int(np.sum(eighth_counts >= 1)),
        "donors_at_least_5": int(np.sum(eighth_counts >= 5)),
        "required_donors_at_least_1": 20,
        "required_donors_at_least_5": 10,
    }
    if (
        eighth_support["donors_at_least_1"] < 20
        or eighth_support["donors_at_least_5"] < 10
    ):
        raise ValueError(f"eighth class support gate failed {eighth_support}")
    inconsistent = summary_all.loc[
        ~summary_all["metadata_consistent"], "donor_id"
    ].tolist()
    summary = summary_all[summary_all["metadata_consistent"]].copy()
    # Barcode plus sample duplicates in eligible pool abort.
    if eligible.duplicated(["barcode", "sample_id"]).any():
        raise ValueError("duplicate barcode sample identities in eligible pool")
    # A sample ID must map to one donor. Library may pool donors, selection
    # enforces disjoint libraries among selected donors.
    sample_donors = eligible.groupby("sample_id")["donor_id"].nunique()
    if (sample_donors > 1).any():
        raise ValueError("sample ID maps to multiple donors")
    selected_donors, selection = select_donors(
        summary, n_donors=20, seed=20261221,
        min_potential_cells=128, min_labels_present=8,
        country_allocation=config["country_allocation"],
    )
    if set(selected_donors) & set(proof["control_donor_ids"]):
        raise ValueError("control donor selected")
    selected_summary = summary[summary["donor_id"].isin(selected_donors)].copy()
    class_support = {
        label: {
            "selected_donors_present": int(
                sum(row[label] > 0 for row in selected_summary["label_counts"])
            ),
            "selected_potential_cells": int(
                sum(min(20, row[label]) for row in selected_summary["label_counts"])
            ),
        }
        for label in classes
    }
    if any(v["selected_donors_present"] != 20 for v in class_support.values()):
        raise ValueError("class donor support gate failed")
    summary_out = summary.copy()
    for column in ("sample_ids", "library_ids", "conflict_ids", "label_counts", "countries_seen", "populations_seen"):
        summary_out[column] = summary_out[column].apply(lambda x: json.dumps(x, sort_keys=True))
    write_csv_gzip(OUT / "donor_summary.csv.gz", summary_out)
    amendment = {
        "experiment_id": "CB-015",
        "amendment": "donor_selection_and_label_map",
        "dated_utc": datetime.now(timezone.utc).isoformat(),
        "before_sampling_or_performance": True,
        "protocol_sha256": "8ff0f601ad9c70a54f5489e2a9ec6b4ce8699b943d166b5b1d9fd5ed445e6664",
        "amendment01_sha256": "55b14538d4543d6ef660f46f6b4005c4cbfe6427ed2f643c80a54fc6c5614e83",
        "design_review_sha256": sha256(OUT / "design_review.md"),
        "config": config,
        "config_sha256": sha256(config_path),
        "acquisition_manifest_sha256": sha256(OUT / "acquisition_manifest.json"),
        "metadata_inventory_sha256": sha256(OUT / "metadata_inventory.json"),
        "donor_summary_sha256": sha256(OUT / "donor_summary.csv.gz"),
        "classes": classes,
        "eighth_support": eighth_support,
        "control_and_label_proof": proof,
        "inconsistent_metadata_donors_excluded": inconsistent,
        "donor_selection": selection,
        "selected_donor_summary": selected_summary.to_dict(orient="records"),
        "class_support": class_support,
        "eligible_mapped_cells": int(len(eligible)),
        "eligible_donors_before_quality_gate": int(len(summary)),
        "peak_rss_gib": rss_gib(),
    }
    if rss_gib() > 4:
        raise ValueError("peak RSS exceeds 4 GiB in amendment stage")
    write_json(OUT / "donor_label_amendment.json", amendment)
    digest = sha256(OUT / "donor_label_amendment.json")
    atomic_write(
        OUT / "donor_label_amendment.sha256",
        f"{digest}  donor_label_amendment.json\n".encode(),
    )
    print(json.dumps({"amendment_sha256": digest, "selected_donors": selected_donors, "class_support": class_support}, indent=2))


def sampling_stage(amendment_hash):
    existing = [
        OUT / "sampling_manifest.csv.gz",
        OUT / "data_manifest.json",
        DATA / "selected_counts.npz",
        OUT / "metrics.json",
        OUT / "probabilities_full.npz",
    ]
    if any(path.exists() for path in existing):
        raise ValueError("sampling or performance artifacts already exist, refusing overwrite")
    if shutil.disk_usage(ROOT).free < 5 * 1024**3:
        raise ValueError("free storage below 5 GiB before extraction")
    amendment_path = OUT / "donor_label_amendment.json"
    if sha256(amendment_path) != amendment_hash:
        raise ValueError("amendment hash mismatch")
    amendment = json.loads(amendment_path.read_text())
    config = amendment["config"]
    classes = validate_config(config)
    if classes != amendment["classes"]:
        raise ValueError("classes differ from amendment")
    started = time.time()
    log = []

    def say(message):
        line = f"{datetime.now(timezone.utc).isoformat()} {message}"
        print(line, flush=True)
        log.append(line)

    meta, gene_ids, gene_names, acquisition, inventory = load_metadata(config)
    eligible, proof = eligible_frames(meta, config, classes)
    if proof["control_donor_ids"] != amendment["control_and_label_proof"]["control_donor_ids"]:
        raise ValueError("control proof changed")
    selected_donors = amendment["donor_selection"]["selected_donor_ids"]
    pool = eligible[eligible["donor_id"].isin(selected_donors)].copy()
    selected, sampling = sample_cells(pool, cap=20, seed=20261221)
    if len(selected) > 3200 or selected["donor_id"].nunique() != 20:
        raise ValueError("sampling size or donor gate failed")
    if set(selected["broad_label"]) != set(classes):
        raise ValueError("sampling class gate failed")
    # Sample and library disjointness across selected donors.
    for field in ("sample_id", "library_id"):
        owners = selected.groupby(field)["donor_id"].nunique()
        if (owners > 1).any():
            raise ValueError(f"{field} crosses selected donors")

    with h5py.File(ASSET, "r") as handle:
        raw = handle["raw/X"]
        indptr_all = raw["indptr"][:]
        rows = selected["source_row"].values.astype(int)
        starts, stops = indptr_all[rows], indptr_all[rows + 1]
        lengths = (stops - starts).astype(np.int64)
        indptr = np.zeros(len(rows) + 1, dtype=np.int64)
        indptr[1:] = np.cumsum(lengths)
        indices = np.empty(int(indptr[-1]), dtype=np.int32)
        data = np.empty(int(indptr[-1]), dtype=np.float64)
        for i, (start, stop) in enumerate(zip(starts, stops)):
            if stop > start:
                indices[indptr[i]:indptr[i + 1]] = raw["indices"][int(start):int(stop)]
                data[indptr[i]:indptr[i + 1]] = raw["data"][int(start):int(stop)]
            if (i + 1) % 256 == 0:
                say(f"extracted {i + 1} of {len(rows)} selected rows")
    if not np.all(np.isfinite(data)) or np.any(data < 0) or not np.all(data == np.rint(data)):
        raise ValueError("selected raw counts are not nonnegative integers")
    if np.any((indices < 0) | (indices >= len(gene_ids))):
        raise ValueError("selected raw indices out of range")
    counts = sparse.csr_matrix((data, indices, indptr), shape=(len(rows), len(gene_ids)))
    counts.sum_duplicates()
    counts.eliminate_zeros()
    selected["detected_genes_raw"] = np.diff(counts.indptr)
    selected["total_counts_raw"] = np.asarray(counts.sum(1)).ravel()
    if np.any(selected["detected_genes_raw"].values == 0):
        raise ValueError("selected cell with zero detected raw genes")
    if rss_gib() > 4:
        raise ValueError("peak RSS exceeds 4 GiB in sampling stage")

    DATA.mkdir(parents=True, exist_ok=True)
    counts_path = DATA / "selected_counts.npz"
    fd, tmp = tempfile.mkstemp(dir=DATA, prefix="selected_counts.", suffix=".npz")
    os.close(fd)
    try:
        sparse.save_npz(tmp, counts)
        os.replace(tmp, counts_path)
    except BaseException:
        try:
            os.unlink(tmp)
        except FileNotFoundError:
            pass
        raise
    var_path = DATA / "selected_var.json"
    write_json(var_path, {"gene_ids": gene_ids, "gene_names": gene_names})
    columns = [
        "selected_row_index", "source_row", "barcode", "donor_id", "country",
        "population_group", "sample_id", "library_id", "author_label",
        "broad_label", "cell_type", "cell_type_ontology_term_id", "disease",
        "sex", "age", "assay", "tissue", "is_primary_data",
        "detected_genes_raw", "total_counts_raw",
    ]
    write_csv_gzip(OUT / "sampling_manifest.csv.gz", selected[columns])
    manifest = {
        "experiment_id": "CB-015",
        "asset_sha256": acquisition["local_sha256"],
        "asset_bytes": acquisition["local_bytes"],
        "dataset_id": acquisition["pinned"]["dataset_id"],
        "dataset_version_id": acquisition["pinned"]["dataset_version_id"],
        "licence": "CC BY 4.0 public CELLxGENE matrix with attribution per the experiment acquisition manifest",
        "raw_location": "raw.X",
        "raw_encoding": "csr_matrix",
        "selected_cells": int(len(selected)),
        "selected_donors": selected_donors,
        "classes": classes,
        "selected_counts_path": str(counts_path.relative_to(ROOT)),
        "selected_counts_sha256": sha256(counts_path),
        "selected_counts_shape": list(counts.shape),
        "selected_counts_nnz": int(counts.nnz),
        "selected_var_sha256": sha256(var_path),
        "sampling_manifest_sha256": sha256(OUT / "sampling_manifest.csv.gz"),
        "donor_label_amendment_sha256": amendment_hash,
        "sampling": sampling,
        "detected_genes_raw": {
            "min": int(selected["detected_genes_raw"].min()),
            "median": float(selected["detected_genes_raw"].median()),
            "max": int(selected["detected_genes_raw"].max()),
        },
        "total_counts_raw": {
            "min": float(selected["total_counts_raw"].min()),
            "median": float(selected["total_counts_raw"].median()),
            "max": float(selected["total_counts_raw"].max()),
        },
        "cells_per_donor": selected["donor_id"].value_counts().sort_index().astype(int).to_dict(),
        "cells_per_label": selected["broad_label"].value_counts().sort_index().astype(int).to_dict(),
        "cells_per_country": selected["country"].value_counts().sort_index().astype(int).to_dict(),
        "peak_rss_gib": rss_gib(),
        "runtime_seconds": time.time() - started,
        "performance_inspected": False,
        "full_cohort_extraction": "NO_GO",
    }
    write_json(OUT / "data_manifest.json", manifest)
    write_json(OUT / "label_map.json", {"author_label_map": config["author_label_map"], "classes": classes})
    say(f"prepared {len(selected)} cells shape {counts.shape} nnz {counts.nnz}")
    atomic_write(OUT / "prepare_run.log", ("\n".join(log) + "\n").encode())
    print(json.dumps(manifest, indent=2, default=str))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=("amendment", "sample"), required=True)
    parser.add_argument("--config")
    parser.add_argument("--amendment-sha256")
    args = parser.parse_args()
    if args.stage == "amendment":
        if not args.config:
            raise ValueError("config required for amendment stage")
        path = Path(args.config)
        if not path.is_absolute():
            path = ROOT / path
        amendment_stage(path)
    else:
        if not args.amendment_sha256:
            raise ValueError("amendment hash required for sampling stage")
        sampling_stage(args.amendment_sha256)


if __name__ == "__main__":
    main()
