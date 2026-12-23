#!/usr/bin/env python3
"""Independent CB024 R1 cohort audit.

This script does not import the sampling implementation. It recomputes the
eligible donor pool and frozen selection from source metadata, then checks
the sampled manifest and counts against the pinned AIDA asset.
"""
from __future__ import annotations

import hashlib
import json
import resource
import shutil
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-024-R1-aida-confirmatory"
ASSET = ROOT / "data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad"
PREREG = ROOT / "docs/preregistrations/cb024_r1_aida_confirmatory.md"
ALLOC = {"JP": 10, "KR": 11, "SG": 22, "TH": 4}
CLASSES = [
    "B cells", "CD4 T cells", "CD8 T cells", "NK cells",
    "CD14 monocytes", "FCGR3A monocytes", "dendritic cells",
    "platelet or megakaryocyte lineage",
]
MAP = {
    "naive_B": "B cells", "memory_B_unknown": "B cells",
    "atypical_B": "B cells", "B_unknown": "B cells",
    "memory_B_IGHMhi": "B cells", "memory_B_IGHMlo": "B cells",
    "CD4+_T_naive": "CD4 T cells", "CD4+_T_cm": "CD4 T cells",
    "CD4+_T_em": "CD4 T cells", "Treg": "CD4 T cells",
    "CD4+_T_cyt": "CD4 T cells", "CD4+_T_unknown": "CD4 T cells",
    "CD8+_T_naive": "CD8 T cells", "CD8+_T_GZMBhi": "CD8 T cells",
    "CD8+_T_GZMKhi": "CD8 T cells", "CD8+_T_unknown": "CD8 T cells",
    "CD16+_NK": "NK cells", "CD56+_NK": "NK cells",
    "NK_unknown": "NK cells", "CD14+_Monocyte": "CD14 monocytes",
    "CD16+_Monocyte": "FCGR3A monocytes", "cDC2": "dendritic cells",
    "cDC1": "dendritic cells", "pDC": "dendritic cells",
    "DC_SIGLEC6hi": "dendritic cells",
    "Platelet": "platelet or megakaryocyte lineage",
}
EXCLUDED = {
    "T_unknown", "Myeloid_unknown", "MAIT", "gdT_GZMKhi",
    "gdT_GZMBhi", "ILC", "dnT", "Plasma_Cell", "CD34_HSPC",
}
CONTROLS = {
    "LONZA3038016", "LONZA3038099", "LONZA3038097",
    "LONZA3038306", "LONZA3061635", "LONZA3030004",
}
FIELDS = {
    "donor_id": "donor_id", "country": "Country",
    "population_group": "self_reported_ethnicity",
    "sample_id": "sample_id", "library_id": "library_id",
    "author_label": "author_cell_type", "cell_type": "cell_type",
    "cell_type_ontology_term_id": "cell_type_ontology_term_id",
    "disease": "disease", "sex": "sex", "age": "development_stage",
    "assay": "assay", "tissue": "tissue",
    "is_primary_data": "is_primary_data",
}
EXPECTED_HASHES = {
    "asset": "9f60a7217408bab362e86ccbdcfa20e6e700ba318fe8ccab940b18a4fcb5380e",
    "preregistration": "c184c106e1f57bfd780aede6ce8667cab5299c3c91b18cf494257756903abf68",
    "label_gate": "c75cd1f0dbafd32ace70eef4e7fd1bf29e78187ff961c86f383f4779be4c837b",
}
FREE_FLOOR = 107374182400
SEED = 20261222


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verdict(ok: bool, limits: bool = False) -> str:
    if not ok:
        return "FAIL"
    return "PASS_WITH_LIMITATIONS" if limits else "PASS"


def decode(values) -> list:
    return [
        value.decode("utf-8", "replace") if isinstance(value, bytes) else value
        for value in np.asarray(values).tolist()
    ]


def read_h5_column(group, name: str) -> np.ndarray:
    node = group[name]
    if isinstance(node, h5py.Group):
        categories = decode(node["categories"][:])
        codes = np.asarray(node["codes"][:])
        return np.array(
            [categories[int(code)] if int(code) >= 0 else None for code in codes],
            dtype=object,
        )
    values = node[:]
    if values.dtype.kind in "SUO":
        return np.array(decode(values), dtype=object)
    return values


def rank_key(donor: str) -> str:
    return hashlib.sha256(f"{SEED}{donor}".encode()).hexdigest()


def select_country(pool: list[dict], target: int):
    strata = defaultdict(list)
    for row in sorted(pool, key=lambda r: (r["rank"], r["donor_id"])):
        strata[(row["population_group"], row["sex"])].append(dict(row))
    keys = sorted(strata)
    occupied = set()
    chosen = []
    skipped = []
    while len(chosen) < target:
        progressed = False
        for key in keys:
            if len(chosen) >= target:
                break
            queue = strata[key]
            while queue and tuple(queue[0]["library_set"]) in occupied:
                skipped.append(queue.pop(0)["donor_id"])
            if queue:
                row = queue.pop(0)
                chosen.append(row["donor_id"])
                occupied.add(tuple(row["library_set"]))
                progressed = True
        if not progressed:
            break
    remaining = [
        row["donor_id"]
        for row in sorted(pool, key=lambda r: (r["rank"], r["donor_id"]))
        if row["donor_id"] not in chosen
    ]
    return chosen, remaining, keys, skipped


def main() -> int:
    started = time.time()
    checks: dict[str, str] = {}
    evidence: dict[str, object] = {}

    free = shutil.disk_usage(ROOT).free
    checks["disk_floor"] = verdict(free >= FREE_FLOOR)
    evidence["free_disk_bytes"] = free
    evidence["free_disk_floor_bytes"] = FREE_FLOOR

    hashes = {
        "asset": sha256(ASSET),
        "preregistration": sha256(PREREG),
        "label_gate": sha256(OUT / "label_gate.json"),
    }
    evidence["frozen_hashes"] = hashes
    checks["asset_hash"] = verdict(hashes["asset"] == EXPECTED_HASHES["asset"])
    checks["preregistration_hash"] = verdict(
        hashes["preregistration"] == EXPECTED_HASHES["preregistration"]
    )
    checks["label_gate_hash"] = verdict(
        hashes["label_gate"] == EXPECTED_HASHES["label_gate"]
    )

    label = json.loads((OUT / "label_gate.json").read_text())
    observed = set(label["observed_author_labels"])
    class_gate_ok = all(
        label["class_gate"][name]["cells"] >= 500
        and label["class_gate"][name]["donors_at_least_5"] >= 30
        and label["class_gate"][name]["pass"]
        for name in CLASSES
    )
    checks["complete_35_label_gate"] = verdict(
        len(observed) == 35
        and observed == set(MAP) | EXCLUDED
        and label["mapped"] == MAP
        and set(label["excluded"]) == EXCLUDED
        and label["classes"] == CLASSES
        and not label["unlisted"]
        and not label["listed_absent_in_scope"]
        and class_gate_ok
        and label["asset_sha256"] == EXPECTED_HASHES["asset"]
        and label["preregistration_sha256"] == EXPECTED_HASHES["preregistration"]
    )
    evidence["label_gate"] = {
        "observed_author_labels": len(observed),
        "mapped_author_labels": len(MAP),
        "excluded_author_labels": len(EXCLUDED),
        "unlisted_author_labels": len(label["unlisted"]),
        "class_gate": label["class_gate"],
        "excluded_by_country": label["excluded_by_country"],
    }

    required = [
        OUT / "sampling_manifest.csv.gz",
        OUT / "donor_selection_gate.json",
        OUT / "donor_summary.csv.gz",
        OUT / "data_manifest.json",
    ]
    if not all(path.exists() for path in required):
        for key in [
            "47_donor_slots", "allocation", "donor_uniqueness", "eligibility",
            "selection_recomputation", "prior_donor_disjointness",
            "library_disjointness", "sample_disjointness", "sampling_cap",
            "barcode_identity", "source_metadata_identity",
            "raw_integer_counts", "provenance_traceability",
            "leakage_controls",
        ]:
            checks[key] = "FAIL"
        evidence["missing_artifacts"] = [
            str(path.relative_to(ROOT)) for path in required if not path.exists()
        ]
        overall = "FAIL"
    else:
        frame = pd.read_csv(OUT / "sampling_manifest.csv.gz")
        gate = json.loads((OUT / "donor_selection_gate.json").read_text())
        data = json.loads((OUT / "data_manifest.json").read_text())
        saved_summary = pd.read_csv(OUT / "donor_summary.csv.gz")

        prior_frames = {}
        prior = set()
        for name, folder in [
            ("CB015", "CB-015-aida-unseen-pilot"),
            ("CB018", "CB-018-cb015-corrected-b-sensitivity"),
        ]:
            prior_frame = pd.read_csv(
                ROOT / "experiments" / folder / "sampling_manifest.csv.gz"
            )
            prior_frames[name] = prior_frame
            prior.update(prior_frame.donor_id.astype(str))

        with h5py.File(ASSET, "r") as handle:
            obs = handle["obs"]
            var = handle["var"]
            obs_index = obs.attrs.get("_index", "_index")
            var_index = var.attrs.get("_index", "_index")
            obs_index = obs_index.decode() if isinstance(obs_index, bytes) else obs_index
            var_index = var_index.decode() if isinstance(var_index, bytes) else var_index
            meta = pd.DataFrame(
                {"barcode": read_h5_column(obs, obs_index).astype(str)}
            )
            meta.insert(0, "source_row", np.arange(len(meta)))
            for logical, physical in FIELDS.items():
                meta[logical] = read_h5_column(obs, physical)
            gene_ids = read_h5_column(var, var_index).astype(str).tolist()
            gene_names = read_h5_column(var, "feature_name").astype(str).tolist()
            raw_shape = [int(x) for x in handle["raw/X"].attrs.get("shape", [])]
            raw_indptr = handle["raw/X/indptr"][:]
            selected_rows = frame.source_row.to_numpy(dtype=int)
            source_counts = []
            for row in selected_rows:
                start, stop = int(raw_indptr[row]), int(raw_indptr[row + 1])
                source_counts.append(
                    (
                        handle["raw/X/indices"][start:stop].astype(np.int32),
                        handle["raw/X/data"][start:stop].astype(np.float64),
                    )
                )

        for column in FIELDS:
            if column != "is_primary_data":
                meta[column] = meta[column].where(meta[column].notna(), "unknown").astype(str)
        primary = np.array(
            [value is True or str(value).lower() == "true" for value in meta.is_primary_data]
        )
        scope = meta[
            (~meta.donor_id.isin(CONTROLS))
            & (meta.disease == "normal")
            & primary
            & meta.country.isin(ALLOC)
        ].copy()
        source_observed = sorted(scope.author_label.unique())
        scope["broad_label"] = scope.author_label.map(MAP)
        mapped = scope[scope.broad_label.notna()].copy()

        donor_rows = []
        for donor, group in mapped.groupby("donor_id", sort=True):
            counts = group.broad_label.value_counts().to_dict()
            samples = sorted(group.sample_id.unique())
            libraries = sorted(group.library_id.unique())
            consistent = all(
                group[column].nunique() == 1
                for column in ["country", "population_group", "sex", "age"]
            )
            present = all(
                str(value).strip() not in ("", "unknown", "nan", "None")
                for value in [
                    donor, group.country.iloc[0], group.population_group.iloc[0],
                    group.sex.iloc[0], group.age.iloc[0],
                ] + samples + libraries
            )
            donor_rows.append(
                {
                    "donor_id": donor,
                    "country": group.country.iloc[0],
                    "population_group": group.population_group.iloc[0],
                    "sex": group.sex.iloc[0],
                    "age": group.age.iloc[0],
                    "sample_ids": samples,
                    "library_set": libraries,
                    "label_counts": {name: int(counts.get(name, 0)) for name in CLASSES},
                    "mapped_cells": int(len(group)),
                    "metadata_consistent": bool(consistent),
                    "metadata_present": bool(present),
                    "prior_cb015_cb018": donor in prior,
                    "rank": rank_key(donor),
                    "eligible": bool(
                        consistent
                        and present
                        and donor not in prior
                        and all(counts.get(name, 0) >= 5 for name in CLASSES)
                    ),
                }
            )
        recomputed = pd.DataFrame(donor_rows)
        eligible = recomputed[recomputed.eligible].copy()

        saved_by_donor = saved_summary.set_index("donor_id")
        summary_matches = len(saved_summary) == len(recomputed)
        if summary_matches:
            for row in donor_rows:
                if row["donor_id"] not in saved_by_donor.index:
                    summary_matches = False
                    break
                saved = saved_by_donor.loc[row["donor_id"]]
                if not (
                    saved.country == row["country"]
                    and saved.population_group == row["population_group"]
                    and saved.sex == row["sex"]
                    and saved.age == row["age"]
                    and json.loads(saved.sample_ids) == row["sample_ids"]
                    and json.loads(saved.library_set) == row["library_set"]
                    and json.loads(saved.label_counts) == row["label_counts"]
                    and int(saved.mapped_cells) == row["mapped_cells"]
                    and bool(saved.metadata_consistent) == row["metadata_consistent"]
                    and bool(saved.metadata_present) == row["metadata_present"]
                    and bool(saved.prior_cb015_cb018) == row["prior_cb015_cb018"]
                    and saved["rank"] == row["rank"]
                    and bool(saved.eligible) == row["eligible"]
                ):
                    summary_matches = False
                    break

        distinct_sets = {tuple(row.library_set) for row in eligible.itertuples()}
        partial_overlap = any(
            set(a) & set(b)
            for index, a in enumerate(distinct_sets)
            for b in list(distinct_sets)[index + 1:]
        )

        recomputed_selection = {}
        recomputed_reserve = {}
        selection_matches = not partial_overlap
        for country, target in ALLOC.items():
            pool = eligible[eligible.country == country].to_dict(orient="records")
            chosen, remaining, keys, skipped = select_country(pool, target)
            recomputed_selection[country] = chosen
            recomputed_reserve[country] = remaining
            saved_detail = gate["selection"][country]
            selection_matches = selection_matches and (
                chosen == saved_detail["selected"]
                and remaining == saved_detail["reserve_order_rank"]
                and [list(key) for key in keys] == saved_detail["strata_order"]
                and skipped == saved_detail["moved_to_reserve_for_occupied_library"]
            )
        selected = gate["selected_donors"]
        flattened = [
            donor for country in ALLOC for donor in recomputed_selection[country]
        ]
        selection_matches = selection_matches and flattened == selected

        donors_by_country = frame.groupby("donor_id").country.first()
        selected_summary = recomputed[recomputed.donor_id.isin(selected)]
        checks["47_donor_slots"] = verdict(
            frame.donor_id.nunique() == 47 and len(selected) == 47
        )
        checks["allocation"] = verdict(
            donors_by_country.value_counts().sort_index().to_dict() == ALLOC
            and gate["allocation"] == ALLOC
            and data["allocation"] == ALLOC
        )
        checks["donor_uniqueness"] = verdict(len(set(selected)) == 47)
        checks["eligibility"] = verdict(
            summary_matches
            and len(selected_summary) == 47
            and selected_summary.eligible.all()
            and set(frame.country) == set(ALLOC)
            and set(frame.disease) == {"normal"}
            and not set(frame.donor_id) & CONTROLS
            and frame.author_label.map(MAP).equals(frame.broad_label)
            and all("blood" in value.lower() for value in frame.tissue.unique())
            and frame.is_primary_data.astype(str).str.lower().eq("true").all()
        )
        checks["selection_recomputation"] = verdict(selection_matches)
        checks["prior_donor_disjointness"] = verdict(
            not set(frame.donor_id) & prior
            and all(
                not set(frame.donor_id) & set(prior_frame.donor_id)
                for prior_frame in prior_frames.values()
            )
        )

        full_libraries = [
            library
            for libraries in selected_summary.library_set
            for library in libraries
        ]
        sampled_libraries = frame.groupby("donor_id").library_id.apply(
            lambda values: tuple(sorted(set(values)))
        )
        checks["library_disjointness"] = verdict(
            len(full_libraries) == len(set(full_libraries))
            and sum(len(values) for values in sampled_libraries)
            == len({library for values in sampled_libraries for library in values})
        )
        full_samples = [
            sample for samples in selected_summary.sample_ids for sample in samples
        ]
        checks["sample_disjointness"] = verdict(
            len(full_samples) == len(set(full_samples)) == 47
            and frame.sample_id.nunique() == 47
        )

        class_counts = (
            frame.groupby(["donor_id", "broad_label"]).size().unstack(fill_value=0)
        )
        checks["sampling_cap"] = verdict(
            set(class_counts.columns) == set(CLASSES)
            and class_counts.min().min() >= 5
            and class_counts.max().max() <= 12
            and len(frame) <= 4512
            and data["selected_cells"] == len(frame)
            and data["sampling"]["cap_per_donor_broad_label"] == 12
            and data["sampling"]["seed"] == SEED
        )
        checks["barcode_identity"] = verdict(
            not frame.duplicated(["barcode", "sample_id"]).any()
            and not frame.source_row.duplicated().any()
            and frame.selected_row_index.tolist() == list(range(len(frame)))
            and frame.source_row.is_monotonic_increasing
        )

        source_selected = meta.iloc[selected_rows].reset_index(drop=True)
        metadata_columns = [
            "source_row", "barcode", "donor_id", "country",
            "population_group", "sex", "age", "sample_id", "library_id",
            "author_label", "cell_type", "cell_type_ontology_term_id",
            "disease", "assay", "tissue",
        ]
        metadata_matches = all(
            frame[column].astype(str).tolist()
            == source_selected[column].astype(str).tolist()
            for column in metadata_columns
        ) and (
            frame.is_primary_data.astype(str).str.lower().tolist()
            == source_selected.is_primary_data.astype(str).str.lower().tolist()
        )
        checks["source_metadata_identity"] = verdict(
            metadata_matches
            and source_observed == sorted(observed)
            and raw_shape == [len(meta), len(gene_ids)]
        )

        matrix = sparse.load_npz(ROOT / data["selected_counts_path"]).tocsr()
        counts_match = matrix.shape == (len(frame), len(gene_ids))
        if counts_match:
            for index, (indices, values) in enumerate(source_counts):
                start, stop = matrix.indptr[index], matrix.indptr[index + 1]
                if not (
                    np.array_equal(matrix.indices[start:stop], indices)
                    and np.array_equal(matrix.data[start:stop], values)
                ):
                    counts_match = False
                    break
        detected = np.diff(matrix.indptr)
        totals = np.asarray(matrix.sum(axis=1)).ravel()
        checks["raw_integer_counts"] = verdict(
            counts_match
            and np.all(np.isfinite(matrix.data))
            and np.all(matrix.data >= 0)
            and np.all(matrix.data == np.rint(matrix.data))
            and np.array_equal(detected, frame.detected_genes.to_numpy())
            and np.allclose(totals, frame.total_counts.to_numpy())
            and np.all(detected > 0)
        )

        selected_var = json.loads(
            (ROOT / "data/raw/cb024_r1/selected_var.json").read_text()
        )
        provenance_ok = (
            data["sampling_manifest_sha256"]
            == sha256(OUT / "sampling_manifest.csv.gz")
            and data["donor_selection_gate_sha256"]
            == sha256(OUT / "donor_selection_gate.json")
            and data["selected_counts_sha256"]
            == sha256(ROOT / data["selected_counts_path"])
            and data["selected_var_sha256"]
            == sha256(ROOT / "data/raw/cb024_r1/selected_var.json")
            and gate["label_gate_sha256"] == hashes["label_gate"]
            and gate["preregistration_sha256"] == hashes["preregistration"]
            and gate["asset_sha256"] == hashes["asset"]
            and data["label_gate_sha256"] == hashes["label_gate"]
            and data["asset_sha256"] == hashes["asset"]
            and selected_var["gene_ids"] == gene_ids
            and selected_var["gene_names"] == gene_names
            and data["licence"] == "CC BY 4.0 public matrix with attribution"
        )
        checks["provenance_traceability"] = verdict(provenance_ok)

        prior_library_overlap = {
            name: len(set(frame.library_id) & set(prior_frame.library_id))
            for name, prior_frame in prior_frames.items()
        }
        prior_sample_overlap = {
            name: len(set(frame.sample_id) & set(prior_frame.sample_id))
            for name, prior_frame in prior_frames.items()
        }
        prior_barcode_sample_overlap = {
            name: len(
                set(zip(frame.barcode, frame.sample_id))
                & set(zip(prior_frame.barcode, prior_frame.sample_id))
            )
            for name, prior_frame in prior_frames.items()
        }
        checks["leakage_controls"] = verdict(
            checks["prior_donor_disjointness"] == "PASS"
            and checks["library_disjointness"] == "PASS"
            and checks["sample_disjointness"] == "PASS"
            and not any(prior_sample_overlap.values())
            and not any(prior_barcode_sample_overlap.values()),
            limits=True,
        )

        ineligible = recomputed[~recomputed.eligible]
        class_below_five = recomputed[
            recomputed.label_counts.map(lambda counts: min(counts.values()) < 5)
        ]
        evidence.update(
            {
                "cells": int(len(frame)),
                "donors": int(frame.donor_id.nunique()),
                "allocation": donors_by_country.value_counts()
                .sort_index()
                .astype(int)
                .to_dict(),
                "cells_per_country": frame.country.value_counts()
                .sort_index()
                .astype(int)
                .to_dict(),
                "cells_per_label": frame.broad_label.value_counts()
                .sort_index()
                .astype(int)
                .to_dict(),
                "cells_per_donor_min": int(frame.groupby("donor_id").size().min()),
                "cells_per_donor_max": int(frame.groupby("donor_id").size().max()),
                "cells_per_donor_class_min": int(class_counts.min().min()),
                "cells_per_donor_class_max": int(class_counts.max().max()),
                "scope_donors": int(len(recomputed)),
                "eligible_donors": int(len(eligible)),
                "eligible_pool_by_country": eligible.country.value_counts()
                .sort_index()
                .astype(int)
                .to_dict(),
                "reserve_donors": int(
                    sum(len(values) for values in recomputed_reserve.values())
                ),
                "exclusions": {
                    "ineligible_donors": int(len(ineligible)),
                    "ineligible_by_country": ineligible.country.value_counts()
                    .sort_index()
                    .astype(int)
                    .to_dict(),
                    "prior_cb015_cb018_donors": int(
                        recomputed.prior_cb015_cb018.sum()
                    ),
                    "donors_below_five_cells_in_a_class": int(
                        len(class_below_five)
                    ),
                    "metadata_inconsistent_donors": int(
                        (~recomputed.metadata_consistent).sum()
                    ),
                    "metadata_missing_donors": int(
                        (~recomputed.metadata_present).sum()
                    ),
                    "note": "Exclusion reasons overlap. Counts are not additive.",
                },
                "selected_full_library_ids": int(len(full_libraries)),
                "selected_sample_ids": int(len(full_samples)),
                "prior_library_overlap_sampled": prior_library_overlap,
                "prior_sample_overlap": prior_sample_overlap,
                "prior_barcode_sample_overlap": prior_barcode_sample_overlap,
                "selected_counts_shape": list(matrix.shape),
                "selected_counts_nonzero": int(matrix.nnz),
                "limitations": [
                    "Singapore contributes 22 of 47 donors. Country results remain descriptive only.",
                    "New donors do not guarantee new library sets or batches relative to CB015 and CB018.",
                    "Private pretraining exposure cannot be excluded.",
                    "No embeddings or models were run and no performance was inspected.",
                ],
            }
        )
        overall = (
            "PASS_WITH_LIMITATIONS"
            if all(value.startswith("PASS") for value in checks.values())
            else "FAIL"
        )

    cb020_text = (
        ROOT / "experiments/CB-020-cb009-corrected-conformal/second_review.md"
    ).read_text()
    checks["cb020_fail_preserved"] = verdict("Verdict FAIL preserved" in cb020_text)
    if checks["cb020_fail_preserved"] == "FAIL":
        overall = "FAIL"

    evidence["runtime_seconds"] = time.time() - started
    evidence["peak_rss_gib"] = (
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024
    )
    evidence["free_disk_bytes_after"] = shutil.disk_usage(ROOT).free
    result = {
        "experiment_id": "CB-025",
        "audit_target": "CB-024-R1 cohort",
        "overall_verdict": overall,
        "checks": checks,
        "evidence": evidence,
        "model_execution_authorized": False,
        "next_authorization_required": (
            "Model execution gate after cohort PASS or "
            "PASS_WITH_LIMITATIONS"
        ),
        "cb020_status": "FAIL_UNCHANGED",
        "performance_inspected": False,
    }
    (OUT / "cohort_audit.json").write_text(json.dumps(result, indent=2) + "\n")
    lines = [
        "# CB025 independent cohort audit",
        "",
        f"Overall verdict {overall}.",
        "",
    ]
    lines += [f"- {key} {value}" for key, value in checks.items()]
    if "cells" in evidence:
        lines += [
            "",
            f"Sampled cohort is {evidence['donors']} donors and "
            f"{evidence['cells']} cells.",
            f"Allocation is {evidence['allocation']}.",
            f"Cells by country are {evidence['cells_per_country']}.",
            f"Cells by broad label are {evidence['cells_per_label']}.",
            "",
            "Leakage controls pass with limitations. Donors and samples and "
            "barcode sample pairs are disjoint from CB015 and CB018. "
            "Libraries are disjoint inside R1. Sampled library overlap with "
            f"prior work is {evidence['prior_library_overlap_sampled']}. "
            "New donors do not guarantee new library sets or batches.",
            "",
            "Singapore contributes 22 of 47 donors. Country results remain "
            "descriptive only. Private pretraining exposure cannot be excluded.",
        ]
    lines += [
        "",
        "No embeddings were extracted. No model was run. No performance was inspected.",
        "Model execution is outside this audit. The cohort gate must pass first.",
        "CB020 FAIL remains unchanged.",
    ]
    (OUT / "cohort_audit.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(result, indent=2))
    return 0 if overall.startswith("PASS") else 2


if __name__ == "__main__":
    raise SystemExit(main())
