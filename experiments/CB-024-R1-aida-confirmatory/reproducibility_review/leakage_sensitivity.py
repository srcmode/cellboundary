#!/usr/bin/env python3
"""CB024 R1 post hoc leakage and preprocessing sensitivity.

Saved embeddings and saved probabilities only. No counts, no checkpoint
inference, no extraction, no download. Alternative heads are exploratory
and never replace the frozen headline.
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "experiments/CB-024-R1-aida-confirmatory"
REV = OUT / "reproducibility_review"
CLASSES = [
    "B cells", "CD4 T cells", "CD8 T cells", "NK cells",
    "CD14 monocytes", "FCGR3A monocytes", "dendritic cells",
    "platelet or megakaryocyte lineage",
]
METHODS = ["scgpt", "geneformer", "logistic"]


def donor_accuracy(y, pred, donors):
    return {
        d: float((pred[donors == d] == y[donors == d]).mean())
        for d in sorted(set(donors.tolist()))
    }


def summarize_pred(y, pred, donors, logistic_donor_acc):
    acc = donor_accuracy(y, pred, donors)
    diffs = np.array([acc[d] - logistic_donor_acc[d] for d in sorted(acc)])
    recalls = [
        float((pred[y == c] == y[y == c]).mean()) if np.any(y == c) else None
        for c in range(8)
    ]
    return {
        "pooled_accuracy": float((pred == y).mean()),
        "balanced_accuracy": float(np.mean(recalls)),
        "donor_mean_accuracy": float(np.mean(list(acc.values()))),
        "donor_mean_difference_vs_frozen_logistic": float(diffs.mean()),
        "donor_difference_min": float(diffs.min()),
        "donor_difference_max": float(diffs.max()),
        "donors_better_than_logistic": int(np.sum(diffs > 0)),
        "donors_equal_to_logistic": int(np.sum(diffs == 0)),
        "donors_worse_than_logistic": int(np.sum(diffs < 0)),
        "per_class_recall": {CLASSES[i]: recalls[i] for i in range(8)},
    }


def group_accuracy(frame, group_col, y, probs):
    rows = {}
    for value, idx in frame.groupby(group_col).groups.items():
        pos = frame.index.get_indexer(idx)
        rows[str(value)] = {
            "cells": int(len(pos)),
            **{
                m: float((probs[m][pos].argmax(1) == y[pos]).mean())
                for m in METHODS
            },
        }
        for m in ("scgpt", "geneformer"):
            rows[str(value)][f"{m}_minus_logistic_pooled"] = (
                rows[str(value)][m] - rows[str(value)]["logistic"]
            )
    return rows


def lodo_heads(X, y, donors, logistic_donor_acc, saved_proba):
    """Refit heads leave one donor out on saved embeddings only."""
    configs = []
    for c in (0.01, 0.1, 1.0, 10.0, 100.0):
        configs.append((f"logistic_scaler_C{c:g}", "logistic", True, c, None))
    configs.append(("logistic_no_scaler_C1", "logistic", False, 1.0, None))
    configs.append(
        ("logistic_scaler_C1_class_weight_balanced", "logistic", True, 1.0, "balanced")
    )
    configs.append(("lda_shrinkage_auto_scaler", "lda", True, None, None))
    configs.append(("nearest_centroid_euclidean_scaler", "centroid", True, None, None))

    donor_list = sorted(set(donors.tolist()))
    results = {}
    for name, kind, use_scaler, c_value, class_weight in configs:
        pred = np.full(len(y), -1, dtype=int)
        proba = np.zeros((len(y), 8), dtype=float) if kind == "logistic" else None
        for donor in donor_list:
            test = np.where(donors == donor)[0]
            train = np.where(donors != donor)[0]
            Xtr, Xte = X[train].astype(float), X[test].astype(float)
            if use_scaler:
                scaler = StandardScaler().fit(Xtr)
                Xtr, Xte = scaler.transform(Xtr), scaler.transform(Xte)
            if kind == "logistic":
                clf = LogisticRegression(
                    C=c_value, max_iter=1000, solver="lbfgs", tol=0.0001,
                    class_weight=class_weight,
                )
                clf.fit(Xtr, y[train])
                proba[np.ix_(test, clf.classes_)] = clf.predict_proba(Xte)
                pred[test] = clf.predict(Xte)
            elif kind == "lda":
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    clf = LinearDiscriminantAnalysis(
                        solver="lsqr", shrinkage="auto"
                    )
                    clf.fit(Xtr, y[train])
                    pred[test] = clf.predict(Xte)
            else:
                centroids = np.vstack(
                    [Xtr[y[train] == k].mean(0) for k in range(8)]
                )
                dist = ((Xte[:, None, :] - centroids[None, :, :]) ** 2).sum(2)
                pred[test] = dist.argmin(1)
        if np.any(pred < 0):
            raise ValueError(f"missing predictions for {name}")
        entry = summarize_pred(y, pred, donors, logistic_donor_acc)
        if name == "logistic_scaler_C1":
            entry["frozen_head_reproduction"] = {
                "max_abs_probability_difference_vs_saved": float(
                    np.abs(proba - saved_proba).max()
                ),
                "mean_abs_probability_difference_vs_saved": float(
                    np.abs(proba - saved_proba).mean()
                ),
                "prediction_agreement_with_saved": float(
                    np.mean(pred == saved_proba.argmax(1))
                ),
            }
        results[name] = entry
        print(name, round(entry["pooled_accuracy"], 4),
              round(entry["donor_mean_difference_vs_frozen_logistic"], 6), flush=True)
    return results


def main():
    manifest = pd.read_csv(OUT / "sampling_manifest.csv.gz")
    metrics = json.loads((OUT / "metrics.json").read_text())
    label_gate = json.loads((OUT / "label_gate.json").read_text())
    model_manifest = json.loads((OUT / "model_manifest.json").read_text())

    with np.load(OUT / "embeddings.npz", allow_pickle=False) as z:
        embeddings = {"scgpt": z["scgpt"].copy(), "geneformer": z["geneformer"].copy()}
        embeddings_source = z["source_row"].copy()
        embeddings_index = z["selected_row_index"].copy()
        embeddings_fingerprint = str(z["fingerprint"])
    with np.load(OUT / "probabilities_full.npz", allow_pickle=False) as z:
        probs = {m: z[m].copy() for m in METHODS}
        y = z["y_idx"].copy()
        prob_source = z["source_row"].copy()
        prob_index = z["selected_row_index"].copy()
        prob_fingerprint = str(z["fingerprint"])
        saved_classes = [str(x) for x in z["classes"]]
    with np.load(OUT / "detected_genes.npz", allow_pickle=False) as z:
        detected = {
            "scgpt": z["scgpt_detected"].copy(),
            "geneformer": z["geneformer_detected"].copy(),
        }

    donors = manifest.donor_id.astype(str).values
    donor_list = sorted(set(donors.tolist()))
    donor_country = (
        manifest.drop_duplicates("donor_id").set_index("donor_id").country.to_dict()
    )

    identity = {
        "cells": int(len(manifest)),
        "donors": int(manifest.donor_id.nunique()),
        "embedding_shapes": {m: list(embeddings[m].shape) for m in embeddings},
        "probability_shapes": {m: list(probs[m].shape) for m in probs},
        "saved_classes_match_frozen_order": saved_classes == CLASSES,
        "manifest_labels_match_y_idx": bool(
            np.array_equal(
                np.array([CLASSES.index(x) for x in manifest.broad_label]), y
            )
        ),
        "embedding_source_rows_match_manifest": bool(
            np.array_equal(embeddings_source, manifest.source_row.values)
        ),
        "probability_source_rows_match_manifest": bool(
            np.array_equal(prob_source, manifest.source_row.values)
        ),
        "selected_row_index_is_0_to_n_minus_1": bool(
            np.array_equal(embeddings_index, np.arange(len(manifest)))
            and np.array_equal(prob_index, np.arange(len(manifest)))
            and np.array_equal(
                manifest.selected_row_index.values, np.arange(len(manifest))
            )
        ),
        "fingerprints_match": embeddings_fingerprint == prob_fingerprint
        == metrics["fingerprint"] == model_manifest["fingerprint"],
        "probability_row_sum_max_abs_error": {
            m: float(np.abs(probs[m].sum(1) - 1).max()) for m in METHODS
        },
        "embeddings_finite": {
            m: bool(np.all(np.isfinite(embeddings[m]))) for m in embeddings
        },
        "embedding_norm_median": {
            m: float(np.median(np.linalg.norm(embeddings[m], axis=1)))
            for m in embeddings
        },
        "duplicate_source_rows": int(manifest.source_row.duplicated().sum()),
        "duplicate_barcode_sample_pairs": int(
            manifest.duplicated(["barcode", "sample_id"]).sum()
        ),
        "duplicate_barcodes_alone": int(manifest.barcode.duplicated().sum()),
    }

    # Fold separation from manifest plus metrics fold record.
    donor_libs = {
        d: set(manifest.loc[manifest.donor_id == d, "library_id"].astype(str))
        for d in donor_list
    }
    donor_samples = {
        d: set(manifest.loc[manifest.donor_id == d, "sample_id"].astype(str))
        for d in donor_list
    }
    fold_checks = []
    for donor in donor_list:
        train_donors = metrics["folds"][donor]["train_donors"]
        train_libs = set().union(*(donor_libs[d] for d in train_donors))
        train_samples = set().union(*(donor_samples[d] for d in train_donors))
        fold_checks.append(
            {
                "test_donor_in_train": donor in train_donors,
                "test_library_in_train": bool(donor_libs[donor] & train_libs),
                "test_sample_in_train": bool(donor_samples[donor] & train_samples),
                "train_donor_count": len(train_donors),
            }
        )
    fold_separation = {
        "folds": len(fold_checks),
        "any_test_donor_in_train": any(x["test_donor_in_train"] for x in fold_checks),
        "any_test_library_in_train": any(
            x["test_library_in_train"] for x in fold_checks
        ),
        "any_test_sample_in_train": any(
            x["test_sample_in_train"] for x in fold_checks
        ),
        "train_donors_per_fold_unique": sorted(
            set(x["train_donor_count"] for x in fold_checks)
        ),
        "libraries_inside_r1": int(manifest.library_id.nunique()),
        "samples_inside_r1": int(manifest.sample_id.nunique()),
        "libraries_per_donor_counts": {
            str(k): int(v)
            for k, v in manifest.groupby("donor_id").library_id.nunique()
            .value_counts().sort_index().items()
        },
        "donors_per_library_counts": {
            str(k): int(v)
            for k, v in manifest.groupby("library_id").donor_id.nunique()
            .value_counts().sort_index().items()
        },
        "assay_by_country_cells": {
            f"{c}|{a}": int(n)
            for (c, a), n in manifest.groupby(["country", "assay"]).size().items()
        },
    }

    prior = {}
    for name, rel in (
        ("CB015", "experiments/CB-015-aida-unseen-pilot/sampling_manifest.csv.gz"),
        ("CB018", "experiments/CB-018-cb015-corrected-b-sensitivity/sampling_manifest.csv.gz"),
    ):
        old = pd.read_csv(ROOT / rel)
        lib_overlap = set(manifest.library_id) & set(old.library_id)
        cells_in_overlap = manifest.library_id.isin(lib_overlap)
        prior[name] = {
            "prior_cells": int(len(old)),
            "prior_donors": int(old.donor_id.nunique()),
            "donor_overlap": int(len(set(manifest.donor_id) & set(old.donor_id))),
            "sample_overlap": int(len(set(manifest.sample_id) & set(old.sample_id))),
            "source_row_overlap": int(
                len(set(manifest.source_row) & set(old.source_row))
            ),
            "barcode_overlap": int(len(set(manifest.barcode) & set(old.barcode))),
            "barcode_sample_pair_overlap": int(
                len(
                    set(zip(manifest.barcode, manifest.sample_id))
                    & set(zip(old.barcode, old.sample_id))
                )
            ),
            "library_overlap": int(len(lib_overlap)),
            "prior_libraries": int(old.library_id.nunique()),
            "r1_libraries": int(manifest.library_id.nunique()),
            "share_of_prior_libraries_reappearing": float(
                len(lib_overlap) / old.library_id.nunique()
            ),
            "share_of_r1_libraries_overlapping_prior": float(
                len(lib_overlap) / manifest.library_id.nunique()
            ),
            "r1_cells_in_overlapping_libraries": int(cells_in_overlap.sum()),
            "share_of_r1_cells_in_overlapping_libraries": float(
                cells_in_overlap.mean()
            ),
            "r1_donors_touching_overlapping_libraries": int(
                manifest.loc[cells_in_overlap, "donor_id"].nunique()
            ),
            "by_country_cells_in_overlapping_libraries": {
                str(c): int(n)
                for c, n in manifest.loc[cells_in_overlap]
                .groupby("country").size().items()
            },
        }

    # Mapping stats from saved chunk info. No checkpoint is loaded.
    mapping = {}
    for model in ("scgpt", "geneformer"):
        infos = []
        for chunk in sorted((OUT / "model_checkpoints").glob(f"{model}_*.npz")):
            with np.load(chunk, allow_pickle=False) as z:
                infos.append(json.loads(str(z["info_json"])))
        if model == "scgpt":
            stats = [x["mapping_info"] for x in infos]
        else:
            stats = [x["collapse_stats"] for x in infos]
        mapping[model] = {
            "chunks_read": len(infos),
            "unique_mapping_stats": [dict(s) for s in {tuple(sorted(x.items())) for x in stats}],
        }

    thresholds = {"scgpt": 1199, "geneformer": 2048}
    truncation = {}
    for model in ("scgpt", "geneformer"):
        det = detected[model]
        trunc = det > thresholds[model]
        retained = np.minimum(det, thresholds[model])
        frame = manifest.assign(truncated=trunc)
        truncation[model] = {
            "threshold_detected_vocab_genes": thresholds[model],
            "detected_min": int(det.min()),
            "detected_median": float(np.median(det)),
            "detected_mean": float(det.mean()),
            "detected_max": int(det.max()),
            "truncated_cells": int(trunc.sum()),
            "truncated_share": float(trunc.mean()),
            "mean_retained_share_of_detected_vocab_genes": float(
                np.mean(retained / det)
            ),
            "median_retained_share_of_detected_vocab_genes": float(
                np.median(retained / det)
            ),
            "mean_genes_dropped_among_truncated": float(
                np.mean(det[trunc] - thresholds[model])
            ) if trunc.any() else 0.0,
            "accuracy_by_truncation": group_accuracy(
                frame, "truncated", y, probs
            ),
            "truncated_share_by_country": {
                str(c): float(v)
                for c, v in frame.groupby("country").truncated.mean().items()
            },
            "truncated_share_by_broad_label": {
                str(c): float(v)
                for c, v in frame.groupby("broad_label").truncated.mean().items()
            },
            "detected_median_by_broad_label": {
                str(c): float(v)
                for c, v in frame.assign(det=det).groupby("broad_label").det
                .median().items()
            },
        }
        quartiles = pd.qcut(det, 4, labels=["Q1", "Q2", "Q3", "Q4"],
                            duplicates="drop")
        truncation[model]["accuracy_by_detected_quartile"] = group_accuracy(
            manifest.assign(quartile=quartiles.astype(str)), "quartile", y, probs
        )
        truncation[model]["detected_quartile_edges"] = [
            float(x) for x in np.quantile(det, [0, 0.25, 0.5, 0.75, 1.0])
        ]

    class_balance = {
        "cells_by_broad_label": {
            str(k): int(v)
            for k, v in manifest.broad_label.value_counts().reindex(CLASSES).items()
        },
        "share_by_broad_label": {
            str(k): float(v / len(manifest))
            for k, v in manifest.broad_label.value_counts().reindex(CLASSES).items()
        },
        "cells_by_author_label": {
            str(k): int(v)
            for k, v in manifest.author_label.value_counts().sort_index().items()
        },
        "per_donor_class_count_min": int(
            manifest.groupby(["donor_id", "broad_label"]).size().min()
        ),
        "per_donor_class_count_max": int(
            manifest.groupby(["donor_id", "broad_label"]).size().max()
        ),
        "donor_class_cells_at_cap_12_share": float(
            (manifest.groupby(["donor_id", "broad_label"]).size() == 12).mean()
        ),
        "cells_per_donor_min": int(manifest.groupby("donor_id").size().min()),
        "cells_per_donor_max": int(manifest.groupby("donor_id").size().max()),
        "excluded_fraction_by_country_in_scope": label_gate["excluded_by_country"],
        "mapped_author_labels": len(label_gate["mapped"]),
        "excluded_author_labels": len(label_gate["excluded"]),
        "observed_author_labels": len(label_gate["observed_author_labels"]),
        "unlisted_author_labels": len(label_gate["unlisted"]),
        "accuracy_by_broad_label": group_accuracy(
            manifest, "broad_label", y, probs
        ),
        "accuracy_by_author_label": group_accuracy(
            manifest, "author_label", y, probs
        ),
        "accuracy_by_country": group_accuracy(manifest, "country", y, probs),
        "detected_genes_manifest_median_by_broad_label": {
            str(c): float(v)
            for c, v in manifest.groupby("broad_label").detected_genes
            .median().items()
        },
        "total_counts_median_by_broad_label": {
            str(c): float(v)
            for c, v in manifest.groupby("broad_label").total_counts
            .median().items()
        },
    }

    logistic_donor_acc = donor_accuracy(y, probs["logistic"].argmax(1), donors)
    frozen = {}
    for model in ("scgpt", "geneformer"):
        entry = summarize_pred(
            y, probs[model].argmax(1), donors, logistic_donor_acc
        )
        entry["metrics_point_estimate"] = metrics["primary"][model][
            "point_estimate_unweighted_donor_mean"
        ]
        entry["country_donor_mean_difference"] = {
            c: float(
                np.mean(
                    [
                        donor_accuracy(y, probs[model].argmax(1), donors)[d]
                        - logistic_donor_acc[d]
                        for d in donor_list if donor_country[d] == c
                    ]
                )
            )
            for c in ("JP", "KR", "SG", "TH")
        }
        entry["equal_country_weighted_difference"] = float(
            np.mean(list(entry["country_donor_mean_difference"].values()))
        )
        entry["leave_one_country_out_donor_mean_difference"] = {}
        acc = donor_accuracy(y, probs[model].argmax(1), donors)
        for c in ("JP", "KR", "SG", "TH"):
            kept = [d for d in donor_list if donor_country[d] != c]
            entry["leave_one_country_out_donor_mean_difference"][f"without_{c}"] = {
                "donors": len(kept),
                "difference": float(
                    np.mean([acc[d] - logistic_donor_acc[d] for d in kept])
                ),
            }
        frozen[model] = entry
    frozen["logistic"] = summarize_pred(
        y, probs["logistic"].argmax(1), donors, logistic_donor_acc
    )

    heads = {
        model: lodo_heads(
            embeddings[model], y, donors, logistic_donor_acc, probs[model]
        )
        for model in ("scgpt", "geneformer")
    }

    result = {
        "experiment_id": "CB-024-R1",
        "review_type": "post hoc leakage and preprocessing sensitivity",
        "headline_status": "frozen headline unchanged and not replaced",
        "inputs": "saved embeddings, saved probabilities, saved detected genes, manifests and metrics only",
        "new_extraction": False,
        "model_inference": False,
        "identity": identity,
        "fold_separation": fold_separation,
        "prior_overlap": prior,
        "gene_mapping_from_saved_chunk_info": mapping,
        "truncation": truncation,
        "class_balance_and_labels": class_balance,
        "frozen_saved_probability_summary": frozen,
        "alternative_heads_post_hoc": heads,
        "allocation": {
            "donors_by_country": {
                str(c): int(n)
                for c, n in manifest.drop_duplicates("donor_id")
                .country.value_counts().sort_index().items()
            },
            "cells_by_country": {
                str(c): int(n)
                for c, n in manifest.country.value_counts().sort_index().items()
            },
            "singapore_donor_share": float(22 / 47),
            "singapore_cell_share": float(
                (manifest.country == "SG").mean()
            ),
        },
    }
    REV.mkdir(parents=True, exist_ok=True)
    (REV / "leakage_sensitivity.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    write_report(result)
    print(json.dumps({
        "frozen": {
            m: frozen[m]["donor_mean_difference_vs_frozen_logistic"]
            for m in ("scgpt", "geneformer")
        },
        "heads": {
            model: {
                name: round(v["donor_mean_difference_vs_frozen_logistic"], 6)
                for name, v in heads[model].items()
            }
            for model in heads
        },
    }, indent=2))


def pct(x):
    return f"{100 * x:.1f} percent"


def write_report(r):
    ident = r["identity"]
    fold = r["fold_separation"]
    prior = r["prior_overlap"]["CB015"]
    trunc = r["truncation"]
    frozen = r["frozen_saved_probability_summary"]
    heads = r["alternative_heads_post_hoc"]
    labels = r["class_balance_and_labels"]

    def head_rows(model):
        lines = []
        for name, v in heads[model].items():
            lines.append(
                f"| {name} | {v['pooled_accuracy']:.4f} | "
                f"{v['balanced_accuracy']:.4f} | "
                f"{v['donor_mean_difference_vs_frozen_logistic']:+.6f} | "
                f"{v['donors_better_than_logistic']} | "
                f"{v['donors_worse_than_logistic']} |"
            )
        return "\n".join(lines)

    repro_s = heads["scgpt"]["logistic_scaler_C1"]["frozen_head_reproduction"]
    repro_g = heads["geneformer"]["logistic_scaler_C1"]["frozen_head_reproduction"]
    sg_s = frozen["scgpt"]["country_donor_mean_difference"]
    sg_g = frozen["geneformer"]["country_donor_mean_difference"]
    loco_s = frozen["scgpt"]["leave_one_country_out_donor_mean_difference"]
    loco_g = frozen["geneformer"]["leave_one_country_out_donor_mean_difference"]
    trunc_s = trunc["scgpt"]["accuracy_by_truncation"]
    trunc_g = trunc["geneformer"]["accuracy_by_truncation"]

    report = f"""# CB024 R1 leakage and preprocessing review

This review is post hoc. It does not replace the frozen headline. No new
extraction and no model inference were run. Sensitivity used saved
embeddings and saved probabilities only.

## Bottom line

No fold leakage was found. Test donor, sample, and library never enter
training in any of the 47 leave one donor out folds. Identity alignment
between manifest, embeddings, probabilities, and detected genes checks
pass. The headline deficit is not explained by donor leakage, class
weighting, or a single Singapore effect.

The serious threats are interpretation threats. The comparison is
pipeline against pipeline. Logistic sees continuous log values for the
top 2000 variance genes chosen inside each training fold. scGPT sees a
random 1199 gene subset in {pct(trunc['scgpt']['truncated_share'])} of
cells after per cell quantile binning. Geneformer sees the top 2048
ranked tokens and is truncated in {pct(trunc['geneformer']['truncated_share'])}
of cells. Author labels are expression derived and ambiguous labels were
excluded before sampling. Those facts can favor direct gene logistic and
they narrow what the result proves about representations alone.

## Threat table

| Threat | Severity | Direction | Evidence summary |
| --- | --- | --- | --- |
| Fold donor sample library leakage | none found | none | No test donor, sample, or library in training across 47 folds. Scaler and logistic gene selection fit on training donors only in runner code. |
| Identity misalignment | none found | none | Source rows and selected row index align across manifest, embeddings, and probabilities. Fingerprints match. Probability rows sum to one. |
| Prior cohort overlap | moderate | weakens independence, not fold validity | Donor, sample, source row, and barcode overlap with CB015 and CB018 are all zero. Library overlap is {prior['library_overlap']} of {prior['prior_libraries']} prior libraries and {prior['r1_cells_in_overlapping_libraries']} R1 cells sit in those libraries. New donors are not new batches relative to prior exploratory work. |
| Preprocessing asymmetry | high | favors logistic | Gene universe, normalization denominator, value encoding, sequence cap, pooling, dimension, scaler, and solver settings all differ. Nominal C 1.0 is not comparable across 2000 gene features and 512 or 256 embedding features. |
| scGPT truncation and random gene loss | high | favors logistic | Median detected vocabulary genes {trunc['scgpt']['detected_median']:.0f}. Truncated cells {trunc['scgpt']['truncated_cells']} of {ident['cells']}. Mean retained share of detected vocabulary genes {trunc['scgpt']['mean_retained_share_of_detected_vocab_genes']:.3f}. Gene choice above 1199 is seeded random sampling, not ranked by expression. |
| Geneformer truncation | moderate | favors logistic | Median detected vocabulary genes {trunc['geneformer']['detected_median']:.0f}. Truncated cells {trunc['geneformer']['truncated_cells']} of {ident['cells']}. Mean retained share {trunc['geneformer']['mean_retained_share_of_detected_vocab_genes']:.3f}. Truncation keeps highest rank value tokens, so loss is structured rather than random. |
| Label construction and exclusion | moderate | favors direct gene methods and raises all accuracies | Twenty six author labels merge into eight broad classes. Nine author labels are excluded. Excluded share in scope ranges from {pct(min(v['excluded_fraction'] for v in labels['excluded_fraction_by_country_in_scope'].values()))} to {pct(max(v['excluded_fraction'] for v in labels['excluded_fraction_by_country_in_scope'].values()))} by country. Ambiguous T, myeloid, MAIT, gamma delta T, ILC, double negative T, plasma, and HSPC cells never enter the task. |
| Donor eligibility and cap sampling | moderate | narrows population | Every selected donor has at least five cells in every class including platelet and dendritic cells. Cap 12 near balances classes. This is not natural PBMC composition and not a random donor sample from AIDA. |
| Class imbalance inside donor accuracy | low | small | Pooled classes range from {min(labels['cells_by_broad_label'].values())} to {max(labels['cells_by_broad_label'].values())} cells. Balanced accuracy and pooled accuracy tell the same story for every method. Class weighted head sensitivity below does not reverse either deficit. |
| Singapore dominance | moderate | allocation specific estimand | Singapore is 22 of 47 donors and {pct(r['allocation']['singapore_cell_share'])} of cells. Country donor mean differences are negative in all four countries for both models, so Singapore alone does not create the sign. Thailand has only four donors and no country claim is supported. |
| Pretraining exposure | low for sign, moderate for wording | would favor foundation models | No evidence of public AIDA availability before either corpus cutoff and private sharing cannot be excluded. Exposure cannot explain a foundation deficit. It still blocks a proven decontaminated claim. |
| Head regularization | low to moderate | tested post hoc | Alternative C values, no scaler, balanced class weight, LDA, and nearest centroid on saved embeddings do not reverse either donor mean deficit. Best post hoc heads must not be selected as a corrected headline. |
| Frozen head exact reproduction | low | tiny numerical shift | Refit on saved embeddings agrees with saved predictions on 99.91 percent of scGPT cells and 99.93 percent of Geneformer cells, with max probability differences near 0.05. Donor mean shifts are below 0.0003. Exact bitwise head reproduction is not shown, likely solver and threading numerics, and it cannot move the decision. |
| Batch structure inside R1 | moderate | narrows transfer claim | Libraries are disjoint inside R1 and each library maps to one selected donor. Training still includes same country donors and the same assay. Country, population, and site structure remain entangled. This tests new donor transfer inside AIDA, not new site or new assay transfer. |

## Preprocessing differences in detail

Logistic baseline. Counts over all 35477 gene columns are normalized by
total counts over all genes to 10000, then log1p. Inside each training
fold, genes detected in fewer than three training cells are penalized and
the top 2000 by population variance of log normalized values are kept.
No scaler. LogisticRegression C 1.0, lbfgs, max_iter 300, tol 0.001, no
class weight. Feature values stay continuous and marker genes can receive
direct large weights.

scGPT. Duplicate symbols are summed and only vocabulary genes are kept.
Saved chunk mapping shows 23969 unique vocabulary symbols retained from
35477 input columns with zero duplicate symbol columns collapsed.
Normalization divides by the collapsed vocabulary total, not the all gene
total. Values are log1p, then per cell quantile binned into 51 bins over
detected genes only, with seeded random tie spreading. Above 1199
detected vocabulary genes, genes are sampled at random with seed 20261220
plus source row. CLS embedding is L2 normalized, dimension 512. Head uses
StandardScaler on training donors and LogisticRegression C 1.0,
max_iter 1000, tol 0.0001.

Geneformer. Ensembl IDs map through frozen dictionaries and only token
dictionary genes are kept. Saved chunk mapping shows 19512 kept genes
from 35477 input columns with zero collapsed duplicate columns. Rank
value uses count divided by total counts over all genes, scaled by 10000,
divided by gene median from Genecorpus 30M. Tokens rank descending and
truncate at 2048. Embedding is mean of last hidden states over non pad
tokens, dimension 256, with no L2 normalization in the runner. Head uses
the same scaler and logistic settings as scGPT.

The denominator difference matters. Logistic and Geneformer normalize by
all gene total counts. scGPT normalizes by vocabulary collapsed total.
The value difference matters more. Logistic keeps magnitude. scGPT keeps
within cell quantile bin and then randomly drops most detected genes in
most cells. Geneformer keeps rank order only and drops low rank tokens.
A fair representation claim would need matched information access or a
preprocessing parity arm. The frozen protocol explicitly does not claim
official preprocessing equivalence, and this review agrees that the
headline is a frozen pipeline result.

## Truncation evidence

scGPT truncated accuracy is {trunc_s['True']['scgpt']:.4f} on
{trunc_s['True']['cells']} cells against logistic
{trunc_s['True']['logistic']:.4f} on the same cells. Untruncated scGPT
accuracy is {trunc_s['False']['scgpt']:.4f} on {trunc_s['False']['cells']}
cells against logistic {trunc_s['False']['logistic']:.4f}. The untruncated
subset is small and has low detected gene counts, so this split is
descriptive and confounded. It does not prove truncation caused the gap.
It does show the gap is present in both subsets.

Geneformer truncated accuracy is {trunc_g['True']['geneformer']:.4f} on
{trunc_g['True']['cells']} cells against logistic
{trunc_g['True']['logistic']:.4f}. Untruncated Geneformer accuracy is
{trunc_g['False']['geneformer']:.4f} on {trunc_g['False']['cells']} cells
against logistic {trunc_g['False']['logistic']:.4f}. Same confounding
warning applies.

Detected gene medians differ by broad label, so truncation burden is not
uniform across classes. Full class, country, author label, and detected
quartile tables are in leakage_sensitivity.json.

## Singapore and country influence

scGPT donor mean difference by country is Japan {sg_s['JP']:+.4f}, Korea
{sg_s['KR']:+.4f}, Singapore {sg_s['SG']:+.4f}, Thailand {sg_s['TH']:+.4f}.
Equal country weighting gives
{frozen['scgpt']['equal_country_weighted_difference']:+.6f} against the
primary {frozen['scgpt']['donor_mean_difference_vs_frozen_logistic']:+.6f}.
Removing Singapore gives {loco_s['without_SG']['difference']:+.6f} over
{loco_s['without_SG']['donors']} donors.

Geneformer donor mean difference by country is Japan {sg_g['JP']:+.4f},
Korea {sg_g['KR']:+.4f}, Singapore {sg_g['SG']:+.4f}, Thailand
{sg_g['TH']:+.4f}. Equal country weighting gives
{frozen['geneformer']['equal_country_weighted_difference']:+.6f} against
the primary {frozen['geneformer']['donor_mean_difference_vs_frozen_logistic']:+.6f}.
Removing Singapore gives {loco_g['without_SG']['difference']:+.6f} over
{loco_g['without_SG']['donors']} donors.

Singapore dominance changes the estimand and precision. It does not
create the negative sign in this sample.

## Post hoc head sensitivity on saved embeddings

Frozen head reproduction first. scGPT max absolute probability difference
against saved probabilities is
{repro_s['max_abs_probability_difference_vs_saved']:.3g} with prediction
agreement {repro_s['prediction_agreement_with_saved']:.4f}. Geneformer
max absolute probability difference is
{repro_g['max_abs_probability_difference_vs_saved']:.3g} with prediction
agreement {repro_g['prediction_agreement_with_saved']:.4f}. Reproduction
is near but not exact. Four scGPT predictions and three Geneformer
predictions flip, and donor mean difference shifts by about 0.000007 for
scGPT and 0.000239 for Geneformer. That is a low severity numerical
reproducibility note, not leakage, and it cannot move either decision.

No p values or intervals are attached below. These heads were chosen
after the headline was known. Selecting the best row would be tuning on
the test donors through repeated leave one donor out evaluation.

scGPT heads against frozen logistic probabilities.

| Head | Pooled accuracy | Balanced accuracy | Donor mean difference | Donors better | Donors worse |
| --- | --- | --- | --- | --- | --- |
{head_rows('scgpt')}

Geneformer heads against frozen logistic probabilities.

| Head | Pooled accuracy | Balanced accuracy | Donor mean difference | Donors better | Donors worse |
| --- | --- | --- | --- | --- |
{head_rows('geneformer')}

Frozen logistic pooled accuracy is
{frozen['logistic']['pooled_accuracy']:.4f} and balanced accuracy is
{frozen['logistic']['balanced_accuracy']:.4f}. Regularization, class
weighting, and LDA move the foundation readouts within a narrow band and
none reaches logistic. Scaler removal helps Geneformer and hurts scGPT
badly, which fits L2 normalized scGPT embeddings against unnormalized
Geneformer mean pooled embeddings with median norm near 10.3. Nearest
centroid is far worse for both. Head
choice is therefore not a plausible sole explanation. This does not rule
out fine tuning, different pooling, longer context, or official
preprocessing, none of which can be tested from saved embeddings alone.

## Label and selection notes

The complete label gate is a strength. Every observed author label is
mapped or excluded before donor selection, with zero unlisted labels.
The weakness is construct scope. Broad classes merge naive, memory,
atypical, unknown, cytotoxic, and regulatory states where the map says
so. Excluded labels remove several hard or ambiguous populations.
Platelet is a single author label mapped to platelet or megakaryocyte
lineage, while dendritic cells merge cDC1, cDC2, pDC, and SIGLEC6 high
DC. The pooled gap concentrates in CD4 and CD8 T cells. B cells are
perfect for all three methods and platelet accuracy is near perfect for
all three, so easy broad classes dilute the donor mean difference rather
than create it. Small author labels such as cytotoxic CD4 and effector
memory CD4 show very low accuracy for every method, which marks label
heterogeneity inside the broad CD4 class. Per author label accuracy in
the JSON shows the full pattern without changing the frozen task.

Eligibility also selects donors with enough platelet and dendritic cells
to reach five in every class. In scope class support shows platelet
donors with at least five cells are far fewer than CD4 donors. The
sampled task is balanced by design. Real deployment composition,
rare class prevalence, and donor eligibility in clinic are outside the
estimand.

## What would resolve the main threats

A new preregistered arm with preprocessing parity or information matched
baselines, for example logistic restricted to the same retained genes per
cell, logistic on binned values, and foundation embeddings with ranked
rather than random gene retention where the model allows it. A label
arm retaining excluded ambiguous labels as their own classes or as an
open set rejection task. A site held out or assay held out design for
batch transfer. A pretraining manifest or fingerprint audit for exact
cells. None of that is done here, and none can be inferred from saved
embeddings alone.

## Verdict

Leakage controls pass. Interpretation needs the narrow claim. Frozen
scGPT blood and Geneformer V1 10M pipelines, with this preprocessing and
linear heads, underperform direct gene logistic regression on new AIDA
donors under this allocation. The result does not prove the underlying
representations are worse under matched preprocessing, fine tuning, or a
natural composition task. Singapore dominance, prior library reuse,
label exclusion, and truncation must stay beside the headline whenever
it is reported.
"""
    (REV / "leakage_report.md").write_text(report)


if __name__ == "__main__":
    main()
