#!/usr/bin/env python3
"""CB015 AIDA acquisition integrity and backed metadata inspection.

Reads obs and var only plus bounded raw count samples. It does not load
the full expression matrix and does not inspect model performance.
"""
from __future__ import annotations

import hashlib
import json
import resource
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np
import sys

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-015-aida-unseen-pilot"
ASSET = ROOT / "data/raw/cb015/f89a12c2-7a3b-415b-ab87-bbc550fe17f4.h5ad"
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.aida import read_h5_column
PINNED = json.loads(
    (ROOT / "docs/preregistrations/unseen_cohort_pinned_asset.json").read_text()
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def decode(values):
    out = []
    for value in np.asarray(values).tolist():
        if isinstance(value, bytes):
            out.append(value.decode("utf-8", "replace"))
        else:
            out.append(value)
    return out


def read_column(obs: h5py.Group, name: str):
    node = obs[name]
    if isinstance(node, h5py.Group):
        encoding = node.attrs.get("encoding-type", "")
        if isinstance(encoding, bytes):
            encoding = encoding.decode()
        if encoding == "categorical" or ("categories" in node and "codes" in node):
            categories = decode(node["categories"][:])
            codes = node["codes"][:]
            values = np.array(
                [categories[int(code)] if int(code) >= 0 else None for code in codes],
                dtype=object,
            )
            return values, {
                "encoding": "categorical",
                "categories": [str(x) for x in categories],
                "missing_codes": int(np.sum(codes < 0)),
                "dtype": str(codes.dtype),
            }
        return None, {"encoding": str(encoding), "keys": list(node.keys())}
    values = node[:]
    if values.dtype.kind in "SUO":
        values = np.array(decode(values), dtype=object)
    return values, {"encoding": "dataset", "dtype": str(node.dtype), "shape": list(node.shape)}


def value_counts(values, limit=200):
    counter = Counter("None" if value is None else str(value) for value in values)
    return dict(counter.most_common(limit)), len(counter)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    started = time.time()
    if not ASSET.exists():
        raise FileNotFoundError(ASSET)
    size = ASSET.stat().st_size
    digest = sha256(ASSET)
    headers = (OUT / "download_headers.txt").read_text(errors="replace")
    header_map = {}
    status_lines = []
    for line in headers.splitlines():
        if line.startswith("HTTP/"):
            status_lines.append(line.strip())
        elif ":" in line:
            key, value = line.split(":", 1)
            header_map[key.strip().lower()] = value.strip()
    etag_seen = header_map.get("etag") == PINNED["head_etag"]
    content_length_seen = header_map.get("content-length") == str(
        PINNED["asset_filesize_bytes"]
    )
    last_modified_seen = header_map.get("last-modified") == PINNED["head_last_modified"]
    status_ok = any(" 200 " in f" {line} " for line in status_lines)
    acquisition = {
        "experiment_id": "CB-015",
        "verified_utc": datetime.now(timezone.utc).isoformat(),
        "protocol decision": "AIDA 14.24 GB download and pilot gates recorded on 2026-12-21",
        "pinned": PINNED,
        "local_path": str(ASSET.relative_to(ROOT)),
        "local_bytes": size,
        "expected_bytes": PINNED["asset_filesize_bytes"],
        "size_match": size == PINNED["asset_filesize_bytes"],
        "local_sha256": digest,
        "etag_in_download_headers": etag_seen,
        "content_length_in_download_headers": content_length_seen,
        "last_modified_in_download_headers": last_modified_seen,
        "http_status_ok": status_ok,
        "download_header_map": header_map,
        "etag_handling": "Multipart ETag recorded for provenance only. It is not MD5 and was not used as checksum. Local SHA256 is the integrity hash for this acquired copy.",
        "download_headers_file": "download_headers.txt",
    }
    if not (
        acquisition["size_match"]
        and etag_seen
        and content_length_seen
        and last_modified_seen
        and status_ok
    ):
        (OUT / "acquisition_manifest.json").write_text(json.dumps(acquisition, indent=2) + "\n")
        raise ValueError("AIDA size or ETag gate failed")

    with h5py.File(ASSET, "r") as handle:
        root_keys = list(handle.keys())
        obs = handle["obs"]
        var = handle["var"]
        obs_columns = list(obs.keys())
        var_columns = list(var.keys())
        obs_index_name = obs.attrs.get("_index", "_index")
        if isinstance(obs_index_name, bytes):
            obs_index_name = obs_index_name.decode()
        var_index_name = var.attrs.get("_index", "_index")
        if isinstance(var_index_name, bytes):
            var_index_name = var_index_name.decode()
        n_obs = int(obs[obs_index_name].shape[0])
        n_var = int(var[var_index_name].shape[0])

        columns = {}
        values_by_column = {}
        for name in obs_columns:
            values, info = read_column(obs, name)
            if values is not None and len(values) == n_obs:
                distinct = len(set(map(str, values)))
                info["distinct"] = distinct
                if distinct <= 1000:
                    counts, _ = value_counts(values)
                    info["value_counts_top200"] = counts
                else:
                    info["value_counts_top200"] = {}
                    info["value_counts_skipped_high_cardinality"] = True
            columns[name] = info

        var_info = {}
        for name in var_columns:
            values, info = read_column(var, name)
            if values is not None and len(values) == n_var:
                counts, distinct = value_counts(values, limit=20)
                info["distinct"] = distinct
                info["value_counts_top20"] = counts
                info["first_values"] = [str(x) for x in values[:10]]
            var_info[name] = info

        def matrix_info(path):
            if path not in handle:
                return {"present": False}
            node = handle[path]
            info = {"present": True, "attrs": {str(k): str(v) for k, v in node.attrs.items()}}
            if isinstance(node, h5py.Group):
                info["keys"] = list(node.keys())
                for key in node.keys():
                    child = node[key]
                    if isinstance(child, h5py.Dataset):
                        info[key] = {
                            "shape": list(child.shape),
                            "dtype": str(child.dtype),
                            "chunks": list(child.chunks) if child.chunks else None,
                            "compression": child.compression,
                        }
            else:
                info["shape"] = list(node.shape)
                info["dtype"] = str(node.dtype)
                info["chunks"] = list(node.chunks) if node.chunks else None
                info["compression"] = node.compression
            return info

        raw_info = matrix_info("raw/X")
        x_info = matrix_info("X")
        raw_var_columns = list(handle["raw/var"].keys()) if "raw/var" in handle else []
        raw_var_identity = {"present": "raw/var" in handle}
        if "raw/var" in handle:
            raw_var = handle["raw/var"]
            raw_index_name = raw_var.attrs.get("_index", "_index")
            if isinstance(raw_index_name, bytes):
                raw_index_name = raw_index_name.decode()
            raw_ids = read_h5_column(raw_var, raw_index_name).astype(str).tolist()
            var_ids = read_h5_column(var, var_index_name).astype(str).tolist()
            raw_var_identity.update(
                {
                    "raw_index_name": str(raw_index_name),
                    "raw_n_var": int(len(raw_ids)),
                    "var_n_var": int(len(var_ids)),
                    "exact_index_identity": raw_ids == var_ids,
                    "raw_index_sha256": hashlib.sha256(
                        "\n".join(map(str, raw_ids)).encode()
                    ).hexdigest(),
                    "var_index_sha256": hashlib.sha256(
                        "\n".join(map(str, var_ids)).encode()
                    ).hexdigest(),
                }
            )
            for field in ("feature_name", "feature_id"):
                if field in raw_var and field in var:
                    raw_values = read_h5_column(raw_var, field).astype(str).tolist()
                    var_values = read_h5_column(var, field).astype(str).tolist()
                    raw_var_identity[f"{field}_exact_identity"] = raw_values == var_values
        dimension_checks = {
            "n_obs_matches_pinned": n_obs == PINNED["cell_count"],
            "n_var_matches_pinned": n_var == PINNED["feature_count"],
            "raw_var_identity": raw_var_identity,
        }

        # Bounded deterministic raw samples across the file. This checks
        # dtype and integer valued counts without full extraction.
        sample_rows = np.unique(
            np.concatenate(
                [
                    np.arange(0, min(32, n_obs)),
                    np.linspace(0, n_obs - 1, 256).round().astype(int),
                    np.arange(max(0, n_obs - 32), n_obs),
                ]
            )
        )
        raw_samples = {"rows": sample_rows.astype(int).tolist()}
        if "raw/X" in handle and isinstance(handle["raw/X"], h5py.Group):
            group = handle["raw/X"]
            encoding = group.attrs.get("encoding-type", "")
            if isinstance(encoding, bytes):
                encoding = encoding.decode()
            raw_samples["encoding"] = encoding
            shape = group.attrs.get("shape", None)
            raw_samples["shape_attr"] = [int(x) for x in shape] if shape is not None else None
            if encoding == "csr_matrix":
                indptr = group["indptr"][:]
                raw_samples["indptr_length"] = int(len(indptr))
                raw_samples["indptr_length_matches_obs_plus_1"] = bool(
                    len(indptr) == n_obs + 1
                )
                raw_samples["indptr_monotonic"] = bool(np.all(np.diff(indptr) >= 0))
                raw_samples["shape_matches_obs_raw_var"] = bool(
                    raw_samples.get("shape_attr") == [n_obs, raw_var_identity.get("raw_n_var")]
                )
                starts = indptr[sample_rows]
                stops = indptr[sample_rows + 1]
                lengths = stops - starts
                values = []
                indices_ok = True
                for start, stop in zip(starts, stops):
                    if stop > start:
                        values.append(group["data"][int(start):int(stop)])
                        idx = group["indices"][int(start):int(stop)]
                        indices_ok = indices_ok and bool(np.all((idx >= 0) & (idx < n_var)))
                data = np.concatenate(values) if values else np.array([])
                raw_samples.update(
                    {
                        "nnz_total_from_indptr": int(indptr[-1]),
                        "sample_nnz": int(len(data)),
                        "sample_detected_genes_min": int(lengths.min()),
                        "sample_detected_genes_median": float(np.median(lengths)),
                        "sample_detected_genes_max": int(lengths.max()),
                        "sample_total_counts_min": float(
                            min(
                                group["data"][int(a):int(b)].sum() if b > a else 0
                                for a, b in zip(starts, stops)
                            )
                        ),
                        "sample_data_dtype": str(group["data"].dtype),
                        "sample_data_min": float(data.min()) if len(data) else None,
                        "sample_data_max": float(data.max()) if len(data) else None,
                        "sample_all_finite": bool(np.all(np.isfinite(data))),
                        "sample_all_nonnegative": bool(np.all(data >= 0)),
                        "sample_all_integer_valued": bool(
                            np.all(data == np.rint(data))
                        ),
                        "sample_indices_in_range": indices_ok,
                    }
                )
            elif encoding == "csc_matrix":
                raw_samples["warning"] = "CSC encoding requires column based extraction design review"
        elif "raw/X" in handle:
            node = handle["raw/X"]
            block = node[sample_rows[:32], :]
            raw_samples.update(
                {
                    "encoding": "dense_dataset",
                    "sample_shape": list(block.shape),
                    "sample_all_integer_valued": bool(np.all(block == np.rint(block))),
                    "sample_all_nonnegative": bool(np.all(block >= 0)),
                }
            )

        inventory = {
            "experiment_id": "CB-015",
            "inspected_utc": datetime.now(timezone.utc).isoformat(),
            "root_keys": root_keys,
            "n_obs": n_obs,
            "n_var": n_var,
            "obs_index_name": str(obs_index_name),
            "var_index_name": str(var_index_name),
            "obs_columns": obs_columns,
            "var_columns": var_columns,
            "raw_var_columns": raw_var_columns,
            "dimension_checks": dimension_checks,
            "obs_column_info": columns,
            "var_column_info": var_info,
            "raw_X": raw_info,
            "X": x_info,
            "raw_bounded_sample": raw_samples,
            "retained_design_fields": [],
            "peak_rss_gib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024,
            "runtime_seconds": time.time() - started,
            "performance_inspected": False,
            "full_matrix_loaded": False,
        }

    (OUT / "acquisition_manifest.json").write_text(json.dumps(acquisition, indent=2) + "\n")
    (OUT / "metadata_inventory.json").write_text(json.dumps(inventory, indent=2, default=str) + "\n")
    print(
        json.dumps(
            {
                "size_match": acquisition["size_match"],
                "sha256": digest,
                "n_obs": inventory["n_obs"],
                "n_var": inventory["n_var"],
                "obs_columns": inventory["obs_columns"],
                "var_columns": inventory["var_columns"],
                "raw_sample": inventory["raw_bounded_sample"],
                "peak_rss_gib": inventory["peak_rss_gib"],
            },
            indent=2,
            default=str,
        )
    )


if __name__ == "__main__":
    main()
