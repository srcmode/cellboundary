"""Deterministic CB015 AIDA pilot design and evaluation helpers."""

from __future__ import annotations

import hashlib
import json
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

from .experiment import log_normalize, select_genes
from .metrics import classification_metrics


def _require_int(value, name, minimum):
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer")
    value = int(value)
    if value < minimum:
        raise ValueError(f"{name} must be at least {minimum}")
    return value


def _require_text_column(frame, name):
    values = frame[name]
    if values.isna().any():
        raise ValueError(f"{name} must not contain missing values")
    text = values.astype(str)
    if (text.str.strip() == "").any():
        raise ValueError(f"{name} must not contain blank values")
    return text


def decode_values(values):
    out = []
    for value in np.asarray(values).tolist():
        if isinstance(value, bytes):
            out.append(value.decode("utf-8", "replace"))
        else:
            out.append(value)
    return out


def read_h5_column(group, name):
    """Read one AnnData obs or var column from an open HDF5 group."""
    import h5py

    node = group[name]
    if isinstance(node, h5py.Group):
        if "categories" in node and "codes" in node:
            categories = decode_values(node["categories"][:])
            if len(set(map(str, categories))) != len(categories):
                raise ValueError(f"duplicate categories in HDF5 column {name}")
            codes = np.asarray(node["codes"][:])
            if codes.ndim != 1 or codes.dtype.kind not in "iu":
                raise ValueError(f"invalid categorical codes in HDF5 column {name}")
            if codes.size and (codes.min() < -1 or codes.max() >= len(categories)):
                raise ValueError(f"categorical code out of range in HDF5 column {name}")
            return np.array(
                [categories[int(code)] if int(code) >= 0 else None for code in codes],
                dtype=object,
            )
        raise ValueError(f"unsupported HDF5 group column {name}")
    values = node[:]
    if values.dtype.kind in "SUO":
        return np.array(decode_values(values), dtype=object)
    return values


def select_donors(
    donor_summary: pd.DataFrame,
    n_donors: int = 20,
    seed: int = 20261221,
    min_potential_cells: int = 128,
    min_labels_present: int = 8,
    country_allocation: dict | None = None,
):
    """Stratified donor selection using metadata only.

    Allocation is as equal as possible across countries with eligible
    donors. Remainder seats go to countries with more eligible donors,
    with seeded tie breaking. Within a country, population groups are
    visited round robin. Donors inside each country population stratum
    are seeded shuffled after sorting by donor ID.
    """
    n_donors = _require_int(n_donors, "n_donors", 1)
    seed = _require_int(seed, "seed", 0)
    min_potential_cells = _require_int(
        min_potential_cells, "min_potential_cells", 0
    )
    min_labels_present = _require_int(min_labels_present, "min_labels_present", 0)
    if not isinstance(donor_summary, pd.DataFrame) or donor_summary.empty:
        raise ValueError("donor summary must be a non empty DataFrame")
    required = {
        "donor_id",
        "country",
        "population_group",
        "potential_cells",
        "labels_present",
    }
    missing = required - set(donor_summary.columns)
    if missing:
        raise ValueError(f"donor summary missing columns {sorted(missing)}")
    donor_ids = _require_text_column(donor_summary, "donor_id")
    _require_text_column(donor_summary, "country")
    _require_text_column(donor_summary, "population_group")
    if donor_ids.duplicated().any():
        raise ValueError("donor summary contains duplicate donor_id values")
    for column in ("potential_cells", "labels_present"):
        values = pd.to_numeric(donor_summary[column], errors="coerce").to_numpy(
            dtype=float
        )
        if not np.all(np.isfinite(values)) or (values < 0).any():
            raise ValueError(f"{column} must contain finite non negative values")
    eligible = donor_summary[
        (donor_summary["potential_cells"] >= min_potential_cells)
        & (donor_summary["labels_present"] >= min_labels_present)
    ].copy()
    if len(eligible) < n_donors:
        raise ValueError(
            f"only {len(eligible)} eligible donors for requested {n_donors}"
        )
    rng = np.random.default_rng(seed)
    countries = sorted(eligible["country"].astype(str).unique())
    base = n_donors // len(countries)
    remainder = n_donors % len(countries)
    eligible_counts = eligible.groupby("country")["donor_id"].nunique().to_dict()
    tie = {country: rng.random() for country in countries}
    remainder_order = sorted(
        countries, key=lambda c: (-eligible_counts[c], tie[c], c)
    )
    if country_allocation is not None:
        if not country_allocation:
            raise ValueError("country allocation must not be empty")
        allocation = {}
        for key, value in country_allocation.items():
            country = str(key)
            if not country.strip() or country in allocation:
                raise ValueError("country allocation contains an invalid country")
            allocation[country] = _require_int(
                value, f"country allocation for {country}", 0
            )
        if sum(allocation.values()) != n_donors:
            raise ValueError("country allocation must sum to n_donors")
        if not set(allocation) <= set(countries):
            raise ValueError("country allocation contains ineligible country")
        countries = sorted(allocation)
    else:
        allocation = {country: base for country in countries}
        for country in remainder_order[:remainder]:
            allocation[country] += 1
    # If a country cannot fill its allocation, redistribute deterministically.
    shortfall = 0 if country_allocation is None else 0
    for country in countries:
        available = int(eligible_counts[country])
        if allocation[country] > available:
            shortfall += allocation[country] - available
            allocation[country] = available
    while shortfall:
        progressed = False
        for country in remainder_order:
            if shortfall == 0:
                break
            if allocation[country] < eligible_counts[country]:
                allocation[country] += 1
                shortfall -= 1
                progressed = True
        if not progressed:
            raise ValueError("cannot allocate requested donors across countries")

    selected = []
    selected_conflicts = set()
    selection_record = {}
    for country in countries:
        country_rows = eligible[eligible["country"].astype(str) == country]
        populations = sorted(country_rows["population_group"].astype(str).unique())
        queues = {}
        for population in populations:
            donors = sorted(
                country_rows[
                    country_rows["population_group"].astype(str) == population
                ]["donor_id"].astype(str).tolist()
            )
            order = rng.permutation(len(donors))
            queues[population] = [donors[int(i)] for i in order]
        chosen = []
        conflict_map = {}
        if "conflict_ids" in eligible.columns:
            conflict_map = {
                str(row.donor_id): set(row.conflict_ids or [])
                for row in eligible.itertuples()
            }
        used_conflicts = set(selected_conflicts)
        while len(chosen) < allocation[country]:
            progressed = False
            for population in populations:
                if len(chosen) >= allocation[country]:
                    break
                queue = queues[population]
                candidate_index = None
                for idx, donor in enumerate(queue):
                    if not (conflict_map.get(donor, set()) & used_conflicts):
                        candidate_index = idx
                        break
                if candidate_index is not None:
                    donor = queue.pop(candidate_index)
                    chosen.append(donor)
                    used_conflicts.update(conflict_map.get(donor, set()))
                    progressed = True
            if not progressed:
                break
        selected_conflicts = used_conflicts
        if len(chosen) != allocation[country]:
            raise ValueError(f"country allocation failed for {country}")
        selected.extend(chosen)
        selection_record[country] = {
            "eligible_donors": int(eligible_counts[country]),
            "allocated": int(allocation[country]),
            "selected_donor_ids": chosen,
            "population_counts_selected": dict(
                Counter(
                    eligible.set_index("donor_id").loc[chosen, "population_group"].astype(str)
                )
            ),
        }
    if len(selected) != n_donors or len(set(selected)) != n_donors:
        raise ValueError("donor selection did not produce unique requested count")
    return selected, {
        "seed": seed,
        "n_donors": n_donors,
        "min_potential_cells": min_potential_cells,
        "min_labels_present": min_labels_present,
        "eligible_donors": int(len(eligible)),
        "allocation_by_country": selection_record,
        "selected_donor_ids": selected,
        "algorithm": "equal country allocation as possible, remainder by eligible donor count with seeded tie break, population round robin within country, seeded shuffle within country population stratum after donor ID sort, skip sample or library conflicts",
    }


def sample_cells(meta: pd.DataFrame, cap: int = 20, seed: int = 20261221):
    """Sample cap per donor broad label and return ascending source order."""
    cap = _require_int(cap, "cap", 1)
    seed = _require_int(seed, "seed", 0)
    if not isinstance(meta, pd.DataFrame) or meta.empty:
        raise ValueError("sampling metadata must be a non empty DataFrame")
    required = {"source_row", "donor_id", "broad_label"}
    missing = required - set(meta.columns)
    if missing:
        raise ValueError(f"sampling metadata missing {sorted(missing)}")
    _require_text_column(meta, "donor_id")
    _require_text_column(meta, "broad_label")
    source_rows = pd.to_numeric(meta["source_row"], errors="coerce").to_numpy(
        dtype=float
    )
    if (
        not np.all(np.isfinite(source_rows))
        or (source_rows < 0).any()
        or not np.all(source_rows == np.floor(source_rows))
    ):
        raise ValueError("source_row must contain finite non negative integers")
    if meta["source_row"].duplicated().any():
        raise ValueError("sampling metadata contains duplicate source_row values")
    rng = np.random.default_rng(seed)
    chosen_positions = []
    strata = {}
    for donor in sorted(meta["donor_id"].astype(str).unique()):
        for label in sorted(meta["broad_label"].astype(str).unique()):
            positions = np.where(
                (meta["donor_id"].astype(str).values == donor)
                & (meta["broad_label"].astype(str).values == label)
            )[0]
            available = int(len(positions))
            if available > cap:
                positions = np.sort(rng.choice(positions, size=cap, replace=False))
            chosen_positions.extend(positions.tolist())
            strata[f"{donor}|{label}"] = {
                "available": available,
                "selected": int(len(positions)),
            }
    selected = meta.iloc[chosen_positions].copy()
    selected = selected.sort_values("source_row", kind="stable").reset_index(drop=True)
    selected.insert(0, "selected_row_index", np.arange(len(selected)))
    if selected["source_row"].duplicated().any():
        raise ValueError("duplicate source rows selected")
    return selected, {
        "seed": seed,
        "cap_per_donor_broad_label": cap,
        "selected_cells": int(len(selected)),
        "maximum_cells": int(
            selected["donor_id"].nunique() * selected["broad_label"].nunique() * cap
        ),
        "strata": strata,
        "extraction_order": "ascending source row index",
        "sampling_order": "donor ID sorted then broad label sorted with one seeded generator",
    }


def paired_donor_bootstrap(
    y_idx, first_proba, second_proba, donors, seed=20261221, n_boot=10000
):
    seed = _require_int(seed, "seed", 0)
    n_boot = _require_int(n_boot, "n_boot", 1)
    y_idx = np.asarray(y_idx)
    if y_idx.ndim != 1 or y_idx.size == 0 or y_idx.dtype.kind not in "iu":
        raise ValueError("y_idx must be a non empty one dimensional integer array")
    donor_values = np.asarray(donors, dtype=object)
    if donor_values.ndim != 1 or donor_values.shape[0] != y_idx.shape[0]:
        raise ValueError("donors must match y_idx length")
    if any(value is None or str(value).strip() == "" for value in donor_values):
        raise ValueError("donors must not contain missing or blank values")
    donors = donor_values.astype(str)
    probas = []
    for name, proba in (("first_proba", first_proba), ("second_proba", second_proba)):
        try:
            values = np.asarray(proba, dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{name} must be a numeric probability matrix") from exc
        if values.ndim != 2 or values.shape[0] != y_idx.shape[0] or values.shape[1] < 2:
            raise ValueError(f"{name} shape must match y_idx with at least two classes")
        if (
            not np.all(np.isfinite(values))
            or (values < 0).any()
            or (values > 1).any()
            or not np.allclose(values.sum(1), 1, atol=1e-6)
        ):
            raise ValueError(f"{name} must contain valid probability rows")
        probas.append(values)
    if probas[0].shape != probas[1].shape:
        raise ValueError("probability matrices must have the same shape")
    if y_idx.min() < 0 or y_idx.max() >= probas[0].shape[1]:
        raise ValueError("y_idx contains a label outside the probability classes")
    first_ok = probas[0].argmax(1) == y_idx
    second_ok = probas[1].argmax(1) == y_idx
    donor_list = sorted(set(donors))
    first_counts = np.array(
        [first_ok[donors == donor].sum() for donor in donor_list], dtype=float
    )
    second_counts = np.array(
        [second_ok[donors == donor].sum() for donor in donor_list], dtype=float
    )
    totals = np.array(
        [(donors == donor).sum() for donor in donor_list], dtype=float
    )
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, len(donor_list), size=(n_boot, len(donor_list)))
    diffs = (
        first_counts[draws].sum(1) - second_counts[draws].sum(1)
    ) / totals[draws].sum(1)
    b = int((first_ok & ~second_ok).sum())
    c = int((second_ok & ~first_ok).sum())
    point = float(first_ok.mean() - second_ok.mean())
    ci = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
    if point >= 0.01 and ci[0] > 0:
        decision = "material_advantage"
    elif point <= -0.01 and ci[1] < 0:
        decision = "material_disadvantage"
    else:
        decision = "inconclusive_or_not_material"
    return {
        "accuracy_diff_first_minus_second": point,
        "donor_bootstrap_95ci_diff": ci,
        "donor_bootstrap_resamples": int(n_boot),
        "donor_bootstrap_seed": int(seed),
        "materiality_threshold": 0.01,
        "decision": decision,
        "mcnemar_discordant_first_only_correct": b,
        "mcnemar_discordant_second_only_correct": c,
        "mcnemar_binomial_p": float(binomtest(min(b, c), b + c, 0.5).pvalue)
        if b + c
        else 1.0,
    }


def lodo_probabilities(embeddings_by_method, counts, y_idx, donors, n_classes):
    """Leave one donor out heads and logistic baseline on identical cells."""
    donors = np.asarray(donors).astype(str)
    y_idx = np.asarray(y_idx)
    probabilities = {
        method: np.zeros((len(y_idx), n_classes), dtype=float)
        for method in list(embeddings_by_method) + ["logistic"]
    }
    fold_record = {}
    xlog = log_normalize(counts)
    for donor in sorted(set(donors)):
        test = np.where(donors == donor)[0]
        train = np.where(donors != donor)[0]
        if donor in set(donors[train]):
            raise ValueError("donor leakage")
        if set(y_idx[train]) != set(range(n_classes)):
            raise ValueError(f"training fold for {donor} lacks a class")
        fold_record[donor] = {
            "train_cells": int(len(train)),
            "test_cells": int(len(test)),
            "train_donors": sorted(set(donors[train])),
        }
        for method, embeddings in embeddings_by_method.items():
            scaler = StandardScaler().fit(embeddings[train])
            clf = LogisticRegression(C=1.0, max_iter=1000, solver="lbfgs")
            clf.fit(scaler.transform(embeddings[train]), y_idx[train])
            probabilities[method][np.ix_(test, clf.classes_)] = clf.predict_proba(
                scaler.transform(embeddings[test])
            )
        genes = select_genes(xlog[train], 2000)
        baseline = LogisticRegression(
            C=1.0, max_iter=300, tol=0.001, solver="lbfgs"
        )
        baseline.fit(xlog[train][:, genes], y_idx[train])
        probabilities["logistic"][np.ix_(test, baseline.classes_)] = (
            baseline.predict_proba(xlog[test][:, genes])
        )
        fold_record[donor]["baseline_selected_gene_count"] = int(len(genes))
        fold_record[donor]["baseline_selected_genes_sha256"] = hashlib.sha256(
            np.ascontiguousarray(genes, dtype=np.int64).tobytes()
        ).hexdigest()
    for method, proba in probabilities.items():
        if not np.all(np.isfinite(proba)) or not np.allclose(proba.sum(1), 1, atol=1e-6):
            raise ValueError(f"invalid probabilities for {method}")
    return probabilities, fold_record


def metric_bundle(meta, classes, probabilities):
    y_idx = np.array([classes.index(label) for label in meta["broad_label"]])
    donors = meta["donor_id"].astype(str).values
    countries = meta["country"].astype(str).values
    bundle = {"classes": classes, "methods": {}, "paired": {}}
    predictions = {}
    for method, proba in probabilities.items():
        pred = proba.argmax(1)
        predictions[method] = pred
        confusion = np.zeros((len(classes), len(classes)), dtype=int)
        for truth, guess in zip(y_idx, pred):
            confusion[truth, guess] += 1
        per_donor = {}
        for donor in sorted(set(donors)):
            mask = donors == donor
            per_donor[donor] = {
                "n": int(mask.sum()),
                "accuracy": float((pred[mask] == y_idx[mask]).mean()),
            }
        per_country = {}
        for country in sorted(set(countries)):
            mask = countries == country
            per_country[country] = {
                "n": int(mask.sum()),
                "accuracy": float((pred[mask] == y_idx[mask]).mean()),
            }
        per_label = {}
        for idx, label in enumerate(classes):
            mask = y_idx == idx
            per_label[label] = {
                "n": int(mask.sum()),
                "recall": float((pred[mask] == y_idx[mask]).mean()) if mask.any() else None,
                "predicted_n": int((pred == idx).sum()),
            }
        conf = proba.max(1)
        bundle["methods"][method] = {
            **classification_metrics(y_idx, proba),
            "confusion_matrix_rows_true_cols_pred": confusion.tolist(),
            "per_donor": per_donor,
            "per_country": per_country,
            "per_label": per_label,
            "confidence_saturation_exact_1": int(np.sum(conf == 1.0)),
            "confidence_saturation_ge_0_999999": int(np.sum(conf >= 0.999999)),
            "confidence_saturation_exact_1_errors": int(
                np.sum((conf == 1.0) & (pred != y_idx))
            ),
        }
    for method in probabilities:
        if method != "logistic":
            bundle["paired"][f"{method}_minus_logistic"] = paired_donor_bootstrap(
                y_idx, probabilities[method], probabilities["logistic"], donors
            )
    methods = list(probabilities)
    agreement = {}
    for i, first in enumerate(methods):
        for second in methods[i + 1:]:
            agreement[f"{first}_vs_{second}"] = float(
                (predictions[first] == predictions[second]).mean()
            )
    bundle["prediction_agreement"] = agreement
    return bundle


def fingerprint_payload(payload) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, default=str).encode()
    ).hexdigest()
