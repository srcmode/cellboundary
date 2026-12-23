#!/usr/bin/env python3
"""Bounded official scGPT CPU parity check for CB010 validation.

This script never writes to experiments/CB-010. It compares the frozen
CB010 encoder with the pinned official scGPT package on 32 fixed real
pilot cells, first with identical tensors and then through the official
end to end embedding helper when that helper is available.
"""

from __future__ import annotations

import hashlib
import inspect
import json
import platform
import sys
import time
import traceback
import warnings
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellboundary.kang import load_kang_control
from cellboundary.scgpt import bin_expression, collapse_to_vocab, load_scgpt
from cellboundary.wilk import load_wilk_healthy

OUT = ROOT / "experiments/CB-010-validation"
MODEL_DIR = ROOT / "data/raw/cb010"
FEASIBILITY = OUT / "official_parity_feasibility.json"
SEED = 20261220
MAX_LENGTH = 1200


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def jsonable(value):
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def compare_embeddings(reference: np.ndarray, candidate: np.ndarray) -> dict:
    reference = np.asarray(reference, dtype=np.float64)
    candidate = np.asarray(candidate, dtype=np.float64)
    ref_norm = np.linalg.norm(reference, axis=1)
    cand_norm = np.linalg.norm(candidate, axis=1)
    ref_unit = reference / ref_norm[:, None]
    cand_unit = candidate / cand_norm[:, None]
    cosine = np.sum(ref_unit * cand_unit, axis=1)
    raw_diff = candidate - reference
    unit_diff = cand_unit - ref_unit
    return {
        "cosine": cosine,
        "reference_norm": ref_norm,
        "candidate_norm": cand_norm,
        "raw_max_abs_diff": np.max(np.abs(raw_diff), axis=1),
        "raw_relative_l2": np.linalg.norm(raw_diff, axis=1) / ref_norm,
        "normalized_max_abs_diff": np.max(np.abs(unit_diff), axis=1),
        "normalized_relative_l2": np.linalg.norm(unit_diff, axis=1),
        "summary": {
            "cosine_min": float(np.min(cosine)),
            "cosine_median": float(np.median(cosine)),
            "cosine_mean": float(np.mean(cosine)),
            "raw_max_abs_diff_max": float(np.max(np.abs(raw_diff))),
            "raw_relative_l2_median": float(np.median(np.linalg.norm(raw_diff, axis=1) / ref_norm)),
            "raw_relative_l2_max": float(np.max(np.linalg.norm(raw_diff, axis=1) / ref_norm)),
            "normalized_max_abs_diff_max": float(np.max(np.abs(unit_diff))),
            "normalized_relative_l2_median": float(np.median(np.linalg.norm(unit_diff, axis=1))),
            "normalized_relative_l2_max": float(np.max(np.linalg.norm(unit_diff, axis=1))),
            "reference_norm_min": float(np.min(ref_norm)),
            "reference_norm_max": float(np.max(ref_norm)),
            "candidate_norm_min": float(np.min(cand_norm)),
            "candidate_norm_max": float(np.max(cand_norm)),
        },
    }


def build_cb010_tensors(cells, cohort_data, vocab, config):
    """Reconstruct exact CB010 per-cell tensors for selected pilot cells."""
    pad_id = vocab[config["pad_token"]]
    cls_id = vocab["<cls>"]
    pad_value = float(config["pad_value"])
    sequences = []
    values_list = []
    details = []
    for cell in cells:
        data = cohort_data[cell["cohort"]]
        row = data["collapsed"][cell["selected_row_in_collapsed"]]
        counts = row.data.astype(float)
        symbols = [data["symbols"][i] for i in row.indices]
        genes = np.array([vocab[s] for s in symbols], dtype=np.int64)
        detected = len(genes)
        if detected != cell["detected_vocab_genes"]:
            raise ValueError(
                f"detected gene mismatch {cell['cohort']} {cell['barcode']} "
                f"{detected} != {cell['detected_vocab_genes']}"
            )
        normalized = np.log1p(counts / counts.sum() * 10000.0)
        rng = np.random.default_rng(SEED + cell["pilot_position"])
        binned = bin_expression(normalized, int(config["n_bins"]), rng)
        retained_symbols = symbols
        retained_counts = counts
        if len(genes) > MAX_LENGTH - 1:
            chosen = np.sort(rng.choice(len(genes), size=MAX_LENGTH - 1, replace=False))
            genes = genes[chosen]
            binned = binned[chosen]
            retained_symbols = [symbols[i] for i in chosen]
            retained_counts = counts[chosen]
        sequences.append(np.concatenate([[cls_id], genes]))
        values_list.append(np.concatenate([[pad_value], binned.astype(float)]))
        details.append(
            {
                "detected_vocab_genes_recomputed": int(detected),
                "retained_vocab_genes": int(len(genes)),
                "omitted_vocab_genes": int(detected - len(genes)),
                "sequence_length_with_cls": int(len(genes) + 1),
                "retained_gene_symbols": retained_symbols,
                "retained_gene_ids": genes.astype(int).tolist(),
                "retained_binned_values": binned.astype(int).tolist(),
                "retained_count_mass_fraction": float(retained_counts.sum() / counts.sum()),
                "collapsed_vocab_count_total": float(counts.sum()),
            }
        )
    seq_len = max(len(seq) for seq in sequences)
    gene_batch = np.full((len(cells), seq_len), pad_id, dtype=np.int64)
    value_batch = np.full((len(cells), seq_len), pad_value, dtype=np.float32)
    for i, (genes, values) in enumerate(zip(sequences, values_list)):
        gene_batch[i, : len(genes)] = genes
        value_batch[i, : len(values)] = values
    return gene_batch, value_batch, gene_batch == pad_id, details


def reproduce_heads(cells, predictions, saved_embeddings):
    """Train each donor-fold head exactly as CB010 and verify selected cells."""
    heads = {}
    verification = []
    for cohort in ("kang", "wilk"):
        pred = predictions[predictions["cohort"] == cohort].reset_index(drop=True)
        emb = saved_embeddings[cohort]
        classes = np.array(sorted(pred["label"].unique()))
        y_idx = np.searchsorted(classes, pred["label"].values)
        donors = pred["donor"].astype(str).values
        for donor in sorted(set(donors)):
            train = np.where(donors != donor)[0]
            test = np.where(donors == donor)[0]
            scaler = StandardScaler().fit(emb[train])
            clf = LogisticRegression(C=1.0, max_iter=1000, solver="lbfgs")
            clf.fit(scaler.transform(emb[train]), y_idx[train])
            heads[(cohort, donor)] = (classes, scaler, clf)
            selected = [c for c in cells if c["cohort"] == cohort and c["donor"] == donor]
            for cell in selected:
                pos = cell["pilot_position"]
                if pos not in set(test.tolist()):
                    raise ValueError("selected cell is not in its donor test fold")
                proba = np.zeros(len(classes))
                proba[clf.classes_] = clf.predict_proba(scaler.transform(emb[[pos]]))[0]
                pred_label = classes[int(np.argmax(proba))]
                conf = float(np.max(proba))
                verification.append(
                    {
                        "cohort": cohort,
                        "barcode": cell["barcode"],
                        "donor": donor,
                        "saved_pred": cell["scgpt_pred"],
                        "reproduced_pred": str(pred_label),
                        "saved_conf": float(cell["scgpt_conf"]),
                        "reproduced_conf": conf,
                        "conf_abs_diff": abs(conf - float(cell["scgpt_conf"])),
                        "prediction_match": bool(pred_label == cell["scgpt_pred"]),
                    }
                )
    return heads, verification


def apply_heads(cells, embeddings, heads):
    rows = []
    for cell, emb in zip(cells, embeddings):
        classes, scaler, clf = heads[(cell["cohort"], cell["donor"])]
        proba = np.zeros(len(classes))
        proba[clf.classes_] = clf.predict_proba(scaler.transform(np.asarray(emb)[None, :]))[0]
        pred = str(classes[int(np.argmax(proba))])
        conf = float(np.max(proba))
        rows.append(
            {
                "pred": pred,
                "conf": conf,
                "prediction_match_saved": bool(pred == cell["scgpt_pred"]),
                "conf_abs_diff_saved": abs(conf - float(cell["scgpt_conf"])),
                "probabilities": proba,
                "classes": classes.tolist(),
            }
        )
    return rows


def official_model_and_load(config, vocab):
    """Construct and load official model without patching official code."""
    import scgpt
    from scgpt.model import TransformerModel
    from scgpt.tokenizer import GeneVocab
    from scgpt.utils import load_pretrained

    gene_vocab = GeneVocab.from_dict(vocab)
    # GeneVocab may reserve special tokens. Verify IDs did not move.
    vocab_checks = {
        token: {
            "checkpoint_id": int(vocab[token]),
            "official_id": int(gene_vocab[token]),
        }
        for token in ("<pad>", "<cls>", "<eoc>", "CD3D", "MS4A1", "LYZ")
        if token in vocab
    }
    signature = inspect.signature(TransformerModel.__init__)
    kwargs = {
        "ntoken": len(vocab),
        "d_model": int(config["embsize"]),
        "nhead": int(config["nheads"]),
        "d_hid": int(config["d_hid"]),
        "nlayers": int(config["nlayers"]),
        "vocab": gene_vocab,
        "dropout": float(config["dropout"]),
        "pad_token": config["pad_token"],
        "pad_value": int(config["pad_value"]),
        "n_bins": int(config["n_bins"]),
        "input_embeddings_style": config["input_embeddings_style"],
        "cell_embeddings_style": config["cell_embeddings_style"],
        "mvc_decoder_style": config["mvc_decoder_style"],
        "ecs_threshold": float(config["ecs_threshold"]),
        "explicit_zero_prob": bool(config["explicit_zero_prob"]),
        "use_fast_transformer": False,
        "pre_norm": bool(config["pre_norm"]),
        "use_batch_labels": bool(config["use_batch_labels"]),
        "domain_spec_batchnorm": bool(config["domain_spec_batchnorm"]),
    }
    kwargs = {k: v for k, v in kwargs.items() if k in signature.parameters}
    model = TransformerModel(**kwargs)
    checkpoint = torch.load(MODEL_DIR / "best_model.pt", map_location="cpu", weights_only=True)
    before = {k: v.detach().clone() for k, v in model.state_dict().items()}
    load_result = load_pretrained(model, checkpoint, verbose=True)
    model.eval()
    after = model.state_dict()

    def mapped_key(key: str) -> str:
        return key.replace(".self_attn.Wqkv.", ".self_attn.in_proj_")

    accounting = []
    for key, tensor in checkpoint.items():
        target = mapped_key(key)
        present = target in after
        shape_match = bool(present and tuple(after[target].shape) == tuple(tensor.shape))
        exact = bool(shape_match and torch.equal(after[target].cpu(), tensor.cpu()))
        changed = bool(present and not torch.equal(before[target].cpu(), after[target].cpu()))
        accounting.append(
            {
                "checkpoint_key": key,
                "official_key": target,
                "checkpoint_shape": list(tensor.shape),
                "official_shape": list(after[target].shape) if present else None,
                "present": bool(present),
                "shape_match": shape_match,
                "exact_after_load": exact,
                "changed_from_initialization": changed,
                "encoder_tensor": key.startswith(("encoder.", "value_encoder.", "transformer_encoder.")),
            }
        )
    encoder = [row for row in accounting if row["encoder_tensor"]]
    info = {
        "scgpt_module_file": str(Path(scgpt.__file__).resolve()),
        "scgpt_version": getattr(scgpt, "__version__", None),
        "transformer_signature": str(signature),
        "constructor_kwargs": {k: str(v) if k == "vocab" else v for k, v in kwargs.items()},
        "vocab_checks": vocab_checks,
        "load_pretrained_return": str(load_result),
        "checkpoint_tensors": len(checkpoint),
        "official_state_tensors": len(after),
        "encoder_checkpoint_tensors": len(encoder),
        "encoder_present": int(sum(row["present"] for row in encoder)),
        "encoder_shape_match": int(sum(row["shape_match"] for row in encoder)),
        "encoder_exact_after_load": int(sum(row["exact_after_load"] for row in encoder)),
        "all_checkpoint_present": int(sum(row["present"] for row in accounting)),
        "all_checkpoint_exact_after_load": int(sum(row["exact_after_load"] for row in accounting)),
        "missing_checkpoint_keys": [row["checkpoint_key"] for row in accounting if not row["present"]],
        "non_exact_checkpoint_keys": [row["checkpoint_key"] for row in accounting if not row["exact_after_load"]],
        "official_keys_not_in_checkpoint": sorted(set(after) - {mapped_key(k) for k in checkpoint}),
        "accounting": accounting,
    }
    return model, gene_vocab, info


def official_encode(model, gene_batch, value_batch, padding_mask):
    genes = torch.from_numpy(gene_batch)
    values = torch.from_numpy(value_batch)
    mask = torch.from_numpy(padding_mask)
    with torch.no_grad():
        encoded = model._encode(genes, values, src_key_padding_mask=mask)
    if isinstance(encoded, tuple):
        encoded = encoded[0]
    encoded = encoded.detach().cpu().numpy()
    if encoded.ndim == 3:
        return encoded[:, 0, :]
    if encoded.ndim == 2:
        return encoded
    raise ValueError(f"unexpected official encoded shape {encoded.shape}")


def main() -> int:
    started = datetime.now(timezone.utc)
    start = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    feasibility = json.loads(FEASIBILITY.read_text())
    cells = feasibility["fixed_cell_selection"]["cells"]
    predictions = pd.read_csv(ROOT / "experiments/CB-010/predictions_lodo.csv.gz")
    saved = np.load(ROOT / "experiments/CB-010/embeddings_pilot.npz")
    saved_embeddings = {name: saved[name] for name in saved.files}

    for cell in cells:
        cohort_pred = predictions[predictions["cohort"] == cell["cohort"]].reset_index(drop=True)
        match = cohort_pred[
            (cohort_pred["barcode"] == cell["barcode"])
            & (cohort_pred["row_index_full"] == cell["row_index_full"])
        ]
        if len(match) != 1:
            raise ValueError(f"fixed cell not uniquely found {cell}")
        cell["pilot_position"] = int(match.index[0])
        row = match.iloc[0]
        if str(row["donor"]) != cell["donor"] or row["label"] != cell["label"]:
            raise ValueError(f"fixed cell metadata mismatch {cell} versus {row.to_dict()}")

    loaders = {
        "kang": (load_kang_control, ROOT / "data/raw/cb002"),
        "wilk": (load_wilk_healthy, ROOT / "data/raw/cb003"),
    }
    local_model, vocab, config, local_info = load_scgpt(MODEL_DIR)
    cohort_data = {}
    for cohort, (loader, data_dir) in loaders.items():
        X, y, meta, gene_names, gene_ids, manifest = loader(data_dir)
        selected = [c for c in cells if c["cohort"] == cohort]
        selected_rows = [c["row_index_full"] for c in selected]
        for cell in selected:
            row = meta.iloc[cell["row_index_full"]]
            if row["barcode"] != cell["barcode"] or str(row["donor"]) != cell["donor"] or row["label"] != cell["label"]:
                raise ValueError(f"loader metadata mismatch {cell}")
            cell["selected_row_in_collapsed"] = selected_rows.index(cell["row_index_full"])
        collapsed, symbols, mapping_info = collapse_to_vocab(X[selected_rows], gene_names, vocab)
        cohort_data[cohort] = {
            "X": X,
            "y": y,
            "meta": meta,
            "gene_names": gene_names,
            "gene_ids": gene_ids,
            "manifest": manifest,
            "collapsed": collapsed,
            "symbols": symbols,
            "mapping_info": mapping_info,
            "selected_rows": selected_rows,
        }

    gene_batch, value_batch, padding_mask, tensor_details = build_cb010_tensors(
        cells, cohort_data, vocab, config
    )
    with torch.no_grad():
        local_encoded = local_model(
            torch.from_numpy(gene_batch),
            torch.from_numpy(value_batch),
            torch.from_numpy(padding_mask),
        ).numpy()
    local_cls_raw = local_encoded[:, 0, :]
    local_cls = local_cls_raw / np.linalg.norm(local_cls_raw, axis=1, keepdims=True)
    saved_selected = np.vstack(
        [saved_embeddings[c["cohort"]][c["pilot_position"]] for c in cells]
    )
    local_vs_saved = compare_embeddings(saved_selected, local_cls)

    heads, head_verification = reproduce_heads(cells, predictions, saved_embeddings)

    result = {
        "study": "CB010 Part 2 official scGPT inference parity",
        "started_utc": started.isoformat(),
        "branch": "research/cb010-validation",
        "official_commit": feasibility["official_source"]["commit"],
        "checkpoint_sha256": {
            name: sha256(MODEL_DIR / name)
            for name in ("args.json", "vocab.json", "best_model.pt")
        },
        "environment": {
            "python": sys.version,
            "executable": sys.executable,
            "platform": platform.platform(),
            "torch": torch.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "fixed_cells": cells,
        "cb010_tensor_reconstruction": {
            "seed_rule": "20261220 plus pilot position within cohort",
            "gene_batch_shape": list(gene_batch.shape),
            "value_batch_shape": list(value_batch.shape),
            "padding_tokens": int(padding_mask.sum()),
            "details": tensor_details,
            "local_vs_saved_embedding": local_vs_saved["summary"],
            "local_vs_saved_cosine": local_vs_saved["cosine"],
        },
        "head_reproduction": {
            "n": len(head_verification),
            "prediction_matches": int(sum(r["prediction_match"] for r in head_verification)),
            "max_conf_abs_diff": float(max(r["conf_abs_diff"] for r in head_verification)),
            "rows": head_verification,
        },
        "local_model_info": {
            k: v for k, v in local_info.items() if k != "config"
        },
    }

    official_cls_raw = None
    tier2_cls = None
    try:
        official_model, gene_vocab, official_info = official_model_and_load(config, vocab)
        result["official_model"] = official_info
        official_cls_raw = official_encode(official_model, gene_batch, value_batch, padding_mask)
        official_cls = official_cls_raw / np.linalg.norm(official_cls_raw, axis=1, keepdims=True)
        tier1_raw = compare_embeddings(local_cls_raw, official_cls_raw)
        tier1_norm = compare_embeddings(local_cls, official_cls)
        tier1_heads = apply_heads(cells, official_cls, heads)
        gate = {
            "all_153_encoder_tensors_exact": bool(
                official_info["encoder_checkpoint_tensors"] == 153
                and official_info["encoder_exact_after_load"] == 153
            ),
            "median_cosine_at_least_0_999": bool(tier1_norm["summary"]["cosine_median"] >= 0.999),
            "max_normalized_abs_diff_at_most_0_001": bool(
                tier1_norm["summary"]["normalized_max_abs_diff_max"] <= 0.001
            ),
        }
        gate["pass"] = bool(all(gate.values()))
        result["tier1_identical_tensors"] = {
            "gate": gate,
            "raw_embedding_comparison": tier1_raw["summary"],
            "normalized_embedding_comparison": tier1_norm["summary"],
            "cosine_by_cell": tier1_norm["cosine"],
            "normalized_max_abs_diff_by_cell": tier1_norm["normalized_max_abs_diff"],
            "normalized_relative_l2_by_cell": tier1_norm["normalized_relative_l2"],
            "prediction_agreement": int(sum(r["prediction_match_saved"] for r in tier1_heads)),
            "prediction_n": len(tier1_heads),
            "max_conf_abs_diff": float(max(r["conf_abs_diff_saved"] for r in tier1_heads)),
            "median_conf_abs_diff": float(np.median([r["conf_abs_diff_saved"] for r in tier1_heads])),
            "head_rows": [
                {k: v for k, v in row.items() if k != "probabilities"} for row in tier1_heads
            ],
        }
    except Exception as exc:
        result["tier1_identical_tensors"] = {
            "status": "FAILED",
            "error_type": type(exc).__name__,
            "error": str(exc),
            "traceback": traceback.format_exc(),
            "gate": {"pass": False},
        }

    # Tier 2 is filled by the execution wrapper after official API inspection
    # if embed_data requires a different call shape. The script records a
    # clear failure instead of silently omitting it.
    try:
        from anndata import AnnData
        from scgpt.tasks import embed_data

        frames = []
        preprocessing = []
        for cohort in ("kang", "wilk"):
            data = cohort_data[cohort]
            selected = [c for c in cells if c["cohort"] == cohort]
            rows = [c["row_index_full"] for c in selected]
            X = data["X"][rows].astype(float).tocsr()
            # Match CB010 denominator. CB010 normalizes collapsed vocabulary
            # counts. Here each original column is scaled by that same total
            # before official duplicate handling, then log1p is applied.
            collapsed_totals = np.asarray(data["collapsed"].sum(1)).ravel()
            scale = 10000.0 / collapsed_totals
            X = X.multiply(scale[:, None]).tocsr()
            X.data = np.log1p(X.data)
            obs = pd.DataFrame(
                {
                    "cohort": [c["cohort"] for c in selected],
                    "donor": [c["donor"] for c in selected],
                    "label": [c["label"] for c in selected],
                },
                index=[c["barcode"] for c in selected],
            )
            var = pd.DataFrame({"gene_name": data["gene_names"]}, index=data["gene_names"])
            adata = AnnData(X=X, obs=obs, var=var)
            frames.append(adata)
            preprocessing.append(
                {
                    "cohort": cohort,
                    "input_shape": list(X.shape),
                    "gene_columns": len(data["gene_names"]),
                    "unique_gene_symbols": len(set(data["gene_names"])),
                    "vocab_gene_columns": int(sum(g in vocab for g in data["gene_names"])),
                    "duplicate_vocab_columns": int(
                        sum(g in vocab for g in data["gene_names"])
                        - len({g for g in data["gene_names"] if g in vocab})
                    ),
                    "normalization": "original columns scaled by collapsed vocabulary total to 10000 then log1p",
                    "collapsed_totals": collapsed_totals,
                }
            )
        # Official helper is run cohort by cohort because gene universes differ.
        tier2_parts = []
        signatures = {"embed_data": str(inspect.signature(embed_data))}
        for adata in frames:
            torch.manual_seed(SEED)
            np.random.seed(SEED)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                embedded = embed_data(
                    adata,
                    model_dir=MODEL_DIR,
                    gene_col="gene_name",
                    batch_size=32,
                    max_length=MAX_LENGTH,
                    device="cpu",
                    use_fast_transformer=False,
                )
            tier2_parts.append(embedded)
            preprocessing[len(tier2_parts) - 1]["warnings"] = [str(w.message) for w in caught]
            preprocessing[len(tier2_parts) - 1]["obsm_keys"] = list(embedded.obsm.keys())
        tier2_cls = np.vstack([part.obsm["X_scGPT"] for part in tier2_parts])
        tier2_norm = tier2_cls / np.linalg.norm(tier2_cls, axis=1, keepdims=True)
        tier2_compare = compare_embeddings(local_cls, tier2_norm)
        tier2_heads = apply_heads(cells, tier2_norm, heads)
        result["tier2_official_end_to_end"] = {
            "status": "EXECUTED",
            "signatures": signatures,
            "preprocessing": preprocessing,
            "normalized_embedding_comparison_vs_cb010": tier2_compare["summary"],
            "cosine_by_cell": tier2_compare["cosine"],
            "normalized_max_abs_diff_by_cell": tier2_compare["normalized_max_abs_diff"],
            "prediction_agreement": int(sum(r["prediction_match_saved"] for r in tier2_heads)),
            "prediction_n": len(tier2_heads),
            "max_conf_abs_diff": float(max(r["conf_abs_diff_saved"] for r in tier2_heads)),
            "median_conf_abs_diff": float(np.median([r["conf_abs_diff_saved"] for r in tier2_heads])),
            "head_rows": [
                {k: v for k, v in row.items() if k != "probabilities"} for row in tier2_heads
            ],
            "limitations": [
                "Official embed_data does not expose token IDs or binned values, so Tier 2 token-level equality is not directly observed.",
                "Official tie spreading and truncation sampling are stochastic. Torch and NumPy seeds were fixed before each cohort call, but internal DataLoader order and RNG consumption were not independently traced.",
                "Duplicate gene symbols are not collapsed by the official helper, unlike CB010.",
            ],
        }
    except Exception as exc:
        result["tier2_official_end_to_end"] = {
            "status": "FAILED",
            "error_type": type(exc).__name__,
            "error": str(exc),
            "traceback": traceback.format_exc(),
        }

    result["runtime_seconds"] = time.time() - start
    result["finished_utc"] = datetime.now(timezone.utc).isoformat()
    tier1_pass = bool(result.get("tier1_identical_tensors", {}).get("gate", {}).get("pass"))
    tier2_status = result.get("tier2_official_end_to_end", {}).get("status")
    result["verdict"] = {
        "identical_tensor_parity": "PASS" if tier1_pass else "FAIL_OR_NOT_ESTABLISHED",
        "official_end_to_end_status": tier2_status,
        "full_cohort_extraction": "NO_GO_UNTIL_AUDIT_AND_OTHER_VALIDATION_GATES_PASS",
    }

    arrays = {
        "cb010_gene_ids": gene_batch,
        "cb010_binned_values": value_batch,
        "cb010_padding_mask": padding_mask,
        "cb010_local_cls_raw": local_cls_raw,
        "cb010_local_cls_normalized": local_cls,
        "cb010_saved_cls_normalized": saved_selected,
    }
    if official_cls_raw is not None:
        arrays["official_tier1_cls_raw"] = official_cls_raw
        arrays["official_tier1_cls_normalized"] = official_cls_raw / np.linalg.norm(
            official_cls_raw, axis=1, keepdims=True
        )
    if tier2_cls is not None:
        arrays["official_tier2_cls"] = tier2_cls
        arrays["official_tier2_cls_normalized"] = tier2_cls / np.linalg.norm(
            tier2_cls, axis=1, keepdims=True
        )
    np.savez_compressed(OUT / "official_parity_embeddings.npz", **arrays)

    pred_rows = []
    for i, cell in enumerate(cells):
        row = {
            "cohort": cell["cohort"],
            "barcode": cell["barcode"],
            "donor": cell["donor"],
            "label": cell["label"],
            "pilot_position": cell["pilot_position"],
            "detected_vocab_genes": cell["detected_vocab_genes"],
            "truncated": cell["truncated"],
            "saved_pred": cell["scgpt_pred"],
            "saved_conf": cell["scgpt_conf"],
            "local_vs_saved_cosine": float(local_vs_saved["cosine"][i]),
        }
        if "head_rows" in result.get("tier1_identical_tensors", {}):
            h = result["tier1_identical_tensors"]["head_rows"][i]
            row.update(
                {
                    "tier1_pred": h["pred"],
                    "tier1_conf": h["conf"],
                    "tier1_prediction_match": h["prediction_match_saved"],
                    "tier1_conf_abs_diff": h["conf_abs_diff_saved"],
                    "tier1_cosine": float(result["tier1_identical_tensors"]["cosine_by_cell"][i]),
                }
            )
        if "head_rows" in result.get("tier2_official_end_to_end", {}):
            h = result["tier2_official_end_to_end"]["head_rows"][i]
            row.update(
                {
                    "tier2_pred": h["pred"],
                    "tier2_conf": h["conf"],
                    "tier2_prediction_match": h["prediction_match_saved"],
                    "tier2_conf_abs_diff": h["conf_abs_diff_saved"],
                    "tier2_cosine": float(result["tier2_official_end_to_end"]["cosine_by_cell"][i]),
                }
            )
        pred_rows.append(row)
    pd.DataFrame(pred_rows).to_csv(OUT / "official_parity_predictions.csv", index=False)

    (OUT / "official_parity_results.json").write_text(
        json.dumps(jsonable(result), indent=2) + "\n", encoding="utf-8"
    )

    tier1 = result.get("tier1_identical_tensors", {})
    tier2 = result.get("tier2_official_end_to_end", {})
    lines = [
        "# CB010 official scGPT parity results",
        "",
        f"Started UTC {result['started_utc']}. Finished UTC {result['finished_utc']}. Runtime seconds {result['runtime_seconds']:.2f}.",
        "",
        "## Verdict",
        "",
        f"Identical tensor parity {result['verdict']['identical_tensor_parity']}. Official end to end status {tier2.get('status')}. Full cohort extraction remains NO GO until audit and other validation gates pass.",
        "",
        "## Fixed cells and CB010 reconstruction",
        "",
        f"Fixed real pilot cells {len(cells)}. Local reconstruction versus saved CB010 embeddings median cosine {local_vs_saved['summary']['cosine_median']:.12f}, minimum cosine {local_vs_saved['summary']['cosine_min']:.12f}, maximum normalized absolute difference {local_vs_saved['summary']['normalized_max_abs_diff_max']:.12g}.",
        f"Donor fold head reproduction matched {result['head_reproduction']['prediction_matches']} of {result['head_reproduction']['n']} saved predictions. Maximum confidence difference {result['head_reproduction']['max_conf_abs_diff']:.12g}.",
        "",
        "## Tier 1 identical tensors",
        "",
    ]
    if tier1.get("status") == "FAILED":
        lines += [f"Failed with {tier1.get('error_type')}. {tier1.get('error')}", ""]
    else:
        s = tier1["normalized_embedding_comparison"]
        lines += [
            f"Gate pass {tier1['gate']['pass']}. Encoder tensors exact {result['official_model']['encoder_exact_after_load']} of {result['official_model']['encoder_checkpoint_tensors']}.",
            f"Median cosine {s['cosine_median']:.12f}. Minimum cosine {s['cosine_min']:.12f}. Maximum normalized absolute difference {s['normalized_max_abs_diff_max']:.12g}. Median normalized relative L2 {s['normalized_relative_l2_median']:.12g}.",
            f"Prediction agreement {tier1['prediction_agreement']} of {tier1['prediction_n']}. Maximum confidence difference {tier1['max_conf_abs_diff']:.12g}. Median confidence difference {tier1['median_conf_abs_diff']:.12g}.",
            "",
        ]
    lines += ["## Tier 2 official end to end", ""]
    if tier2.get("status") == "FAILED":
        lines += [f"Failed with {tier2.get('error_type')}. {tier2.get('error')}", ""]
    else:
        s = tier2["normalized_embedding_comparison_vs_cb010"]
        lines += [
            f"Median cosine versus CB010 {s['cosine_median']:.12f}. Minimum cosine {s['cosine_min']:.12f}. Maximum normalized absolute difference {s['normalized_max_abs_diff_max']:.12g}.",
            f"Prediction agreement {tier2['prediction_agreement']} of {tier2['prediction_n']}. Maximum confidence difference {tier2['max_conf_abs_diff']:.12g}. Median confidence difference {tier2['median_conf_abs_diff']:.12g}.",
            "",
        ]
    lines += [
        "## Artifacts",
        "",
        "official_parity_results.json contains tensor accounting, per cell metrics, preprocessing details, failures, and limitations.",
        "official_parity_embeddings.npz contains CB010 tensors and embeddings plus official embeddings when execution succeeded.",
        "official_parity_predictions.csv contains per cell prediction and confidence comparisons.",
        "official_parity_run.log contains install and execution logs.",
        "",
        "## Limitations",
        "",
        "Official CPU fallback uses PyTorch TransformerEncoderLayer. Its feed forward activation differs from the flash path and CB010 encoder, so identical tensor failure can reflect official backend semantics rather than checkpoint mapping error.",
        "Tier 2 official preprocessing does not collapse duplicate gene symbols and does not expose token IDs or binned values through embed_data.",
        "No CB010 artifact, original encoder, or main branch file was modified by this script.",
        "",
    ]
    (OUT / "official_parity_results.md").write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps(jsonable(result["verdict"]), indent=2))
    print(f"results={OUT / 'official_parity_results.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
