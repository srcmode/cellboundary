#!/usr/bin/env python3
"""CB-007: mechanistic marker-deletion consistency.

In-silico deletion of canonical lineage marker genes from real Kang pilot
cells' rank-value sequences, then real Geneformer re-inference. If the
representation is mechanistically structured, deleting T-cell markers should
displace T cells toward/away from T class centroids specifically and degrade
T recall more than deleting a matched number of random detected genes, and
likewise for B and monocyte markers. Random deletion is a control
intervention on real cells, not synthetic biological evidence.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.pilot import load_pilot, ROOT
from cellboundary.embedding import embed_cohort, load_model
from cellboundary.geneformer import load_dictionaries, collapse_columns, tokenize_cells
from cellboundary.metrics import classification_metrics
from cellboundary.reporting import Experiment

MARKERS = {
    "t_cell": ["CD3D", "CD3E", "CD3G", "CD4", "CD8A", "CD8B", "TRAC", "IL7R"],
    "b_cell": ["MS4A1", "CD79A", "CD79B", "CD74", "HLA-DRA", "CD37"],
    "monocyte": ["LYZ", "S100A8", "S100A9", "CD14", "FCGR3A", "CST3", "CTSS"],
    "nk": ["NKG7", "GNLY", "PRF1", "GZMB", "KLRD1"],
    "megakaryocyte": ["PPBP", "PF4", "GP9", "TUBB1"],
}
TARGET_LABELS = {"t_cell": ["CD4 T cells", "CD8 T cells"], "b_cell": ["B cells"],
                 "monocyte": ["CD14+ Monocytes", "FCGR3A+ Monocytes"],
                 "nk": ["NK cells"], "megakaryocyte": ["Megakaryocytes"]}
CFG = {"seed": 20261220, "cap_per_donor_label_subset": 20, "markers": MARKERS}


def marker_token_map(markers, gene_ids, gene_names, token, mapping):
    """Map marker symbols to Geneformer tokens.

    Every gene column carrying a marker symbol contributes its token:
    duplicate symbols (e.g. CD79A and HLA-DRA each have a second Ensembl
    gene with its own token in the Kang panel) must all be deleted, not
    just the first column a name lookup happens to keep. A symbol counts
    as found only if at least one of its genes maps into the vocabulary.
    """
    gene_ids, gene_names = list(gene_ids), list(gene_names)
    if len(gene_ids) != len(gene_names):
        raise ValueError(
            f"gene_ids and gene_names must align; got {len(gene_ids)} and {len(gene_names)}")
    ids_by_name = {}
    for gid, name in zip(gene_ids, gene_names):
        ids_by_name.setdefault(name, []).append(gid)
    marker_tokens, marker_found = {}, {}
    for group, symbols in markers.items():
        if len(set(symbols)) != len(symbols):
            raise ValueError(f"marker group {group!r} contains duplicate symbols")
        toks, found = set(), []
        for symbol in symbols:
            symbol_toks = {token[mapping.get(gid, gid)]
                           for gid in ids_by_name.get(symbol, [])
                           if mapping.get(gid, gid) in token}
            if symbol_toks:
                toks |= symbol_toks
                found.append(symbol)
        marker_tokens[group] = toks
        marker_found[group] = found
    return marker_tokens, marker_found


def _as_sequence(seq):
    seq = np.asarray(seq)
    if seq.ndim != 1:
        raise ValueError(f"token sequences must be 1D; got shape {seq.shape}")
    return seq


def delete_tokens(seqs, tokens):
    """Remove every occurrence of the given tokens from each sequence."""
    tokens = set(tokens)
    return [np.array([x for x in _as_sequence(seq) if x not in tokens], dtype=np.int64)
            for seq in seqs]


def random_matched_delete(seqs, marker_tokens, rng):
    """Delete, per cell, as many random non-marker tokens as marker deletion
    would remove from that cell, keeping the markers themselves.

    Deletion is by position, so exactly the matched count is removed even
    if a token value repeats. If a cell has fewer non-marker tokens than
    the matched count, an exactly matched control is impossible and this
    raises instead of silently returning the undeleted sequence.
    """
    marker_tokens = set(marker_tokens)
    out = []
    for seq in seqs:
        seq = _as_sequence(seq)
        is_marker = np.array([x in marker_tokens for x in seq], dtype=bool)
        n_del = int(is_marker.sum())
        non_marker_pos = np.where(~is_marker)[0]
        if n_del > len(non_marker_pos):
            raise ValueError(
                f"cannot match deletion of {n_del} marker tokens with only "
                f"{len(non_marker_pos)} non-marker tokens in a sequence")
        drop = set(rng.choice(non_marker_pos, size=n_del, replace=False).tolist()) \
            if n_del else set()
        out.append(np.array([x for i, x in enumerate(seq) if i not in drop],
                            dtype=np.int64))
    return out


def specificity_contrast(per_label, classes, targets):
    """Target minus non-target mean recall drop for one deletion variant."""
    classes, targets = list(classes), list(targets)
    if not classes or len(set(classes)) != len(classes):
        raise ValueError("classes must be non-empty and unique")
    if not targets or len(set(targets)) != len(targets) \
            or not set(targets) <= set(classes):
        raise ValueError(f"targets must be a non-empty unique subset of classes; got {targets}")
    non_targets = [c for c in classes if c not in targets]
    if not non_targets:
        raise ValueError("specificity needs at least one non-target class")
    drops = {}
    for lab in classes:
        if lab not in per_label:
            raise ValueError(f"per_label is missing class {lab!r}")
        drop = per_label[lab]["baseline_recall"] - per_label[lab]["recall"]
        if not np.isfinite(drop):
            raise ValueError(f"recall drop for class {lab!r} is not finite")
        drops[lab] = float(drop)
    drop_t = float(np.mean([drops[l] for l in targets]))
    drop_o = float(np.mean([drops[l] for l in non_targets]))
    return {"target_recall_drop": drop_t, "nontarget_recall_drop": drop_o,
            "specificity": drop_t - drop_o}


def main():
    exp = Experiment("CB-007")
    d = load_pilot("kang")
    # Deterministic subset of CB-004 pilot: first 20 per donor-label by pilot order
    keep = []
    for donor in sorted(set(d["donors"])):
        for lab in sorted(set(d["y"])):
            idx = np.where((d["donors"] == donor) & (d["y"] == lab))[0][:20]
            keep.extend(idx.tolist())
    keep = np.sort(np.array(keep))
    X, y, donors, emb0 = d["X"][keep], d["y"][keep], d["donors"][keep], d["emb"][keep]
    exp.say(f"subset n={len(keep)} from CB-004 Kang pilot")
    token, median, mapping = load_dictionaries(ROOT / "data/raw/cb004")
    marker_tokens, marker_found = marker_token_map(
        MARKERS, d["gene_ids"], d["gene_names"], token, mapping)
    for group in MARKERS:
        exp.say(f"{group} markers found {marker_found[group]}")
    all_marker_tokens = set().union(*marker_tokens.values())
    model = load_model()
    # Head trained on full CB-004 pilot embeddings (all donors), tested on subset variants.
    classes = np.array(sorted(set(d["y"])))
    scaler = StandardScaler().fit(d["emb"])
    clf = LogisticRegression(C=1.0, max_iter=1000).fit(
        scaler.transform(d["emb"]), np.searchsorted(classes, d["y"]))
    def predict(emb):
        p = np.zeros((len(emb), len(classes)))
        p[:, clf.classes_] = clf.predict_proba(scaler.transform(emb))
        return p
    base_proba = predict(emb0)
    y_idx = np.searchsorted(classes, y)
    results = {"n_subset": int(len(keep)), "marker_found": marker_found,
               "baseline": classification_metrics(y_idx, base_proba), "variants": {}}
    # Token sequences for subset, to build matched random deletions
    Xc, kept_genes, _ = collapse_columns(X, d["gene_ids"], token, mapping)
    totals = np.asarray(X.sum(1)).ravel()
    seqs, _ = tokenize_cells(Xc, totals, kept_genes, token, median)
    rng = np.random.default_rng(CFG["seed"])
    variants = {}
    for group in MARKERS:
        toks = marker_tokens[group]
        variants[f"delete_{group}"] = (lambda toks: lambda s, k, t:
                                       delete_tokens(s, toks))(toks)
    variants["delete_all_markers"] = lambda s, k, t: delete_tokens(s, all_marker_tokens)
    # Matched random: per cell delete same count as all-marker deletion removed,
    # sampled from that cell's non-marker tokens.
    variants["delete_random_matched"] = lambda s, k, t: random_matched_delete(
        s, all_marker_tokens, rng)
    # Class centroids from full pilot for displacement direction analysis
    centroids = {lab: d["emb"][d["y"] == lab].mean(0) for lab in classes}
    for name, transform in variants.items():
        emb, info = embed_cohort(X, d["gene_ids"],
                                 ROOT / f"data/raw/cb004/embeddings_cb007_{name}.npz",
                                 model=model, log=exp.say, seq_transform=transform,
                                 cache_key_extra=name)
        proba = predict(emb)
        disp = np.linalg.norm(emb - emb0, axis=1)
        row = {"metrics": classification_metrics(y_idx, proba),
               "mean_displacement": float(disp.mean()),
               "per_label": {}}
        for lab in classes:
            m = y == lab
            # Movement relative to own-class centroid: positive = moved away
            away = (np.linalg.norm(emb[m] - centroids[lab], axis=1) -
                    np.linalg.norm(emb0[m] - centroids[lab], axis=1))
            row["per_label"][lab] = {
                "n": int(m.sum()),
                "recall": float((classes[proba.argmax(1)][m] == lab).mean()),
                "baseline_recall": float((classes[base_proba.argmax(1)][m] == lab).mean()),
                "mean_displacement": float(disp[m].mean()),
                "mean_moved_away_from_own_centroid": float(away.mean())}
        results["variants"][name] = row
        exp.say(f"{name}: acc {row['metrics']['accuracy']:.4f} "
                f"(base {results['baseline']['accuracy']:.4f}) disp {row['mean_displacement']:.3f}")
    # Specificity contrasts: target-label recall drop minus non-target drop,
    # marker deletion versus random matched deletion.
    contrasts = {}
    for group, targets in TARGET_LABELS.items():
        contrasts[group] = specificity_contrast(
            results["variants"][f"delete_{group}"]["per_label"], classes, targets)
    results["specificity_contrasts"] = contrasts
    exp.write_json("metrics.json", results)
    exp.write_json("dataset_manifest.json",
                   {"cells": "Deterministic 20-per-donor-label subset of CB-004 Kang pilot real cells",
                    "intervention": "Marker tokens removed from rank-value sequence; counts and labels untouched; random matched-count deletion control"})
    exp.write_json("model_manifest.json",
                   {"model": "Geneformer V1-10M frozen CB-004 revision; new real inference per deletion variant",
                    "head": "Logistic head trained on full CB-004 Kang pilot embeddings; subset baseline is in-sample for head, deletion contrast is within-cell paired"})
    lines = "\n".join(
        f"- {g}: target recall drop {c['target_recall_drop']:+.3f}, non-target {c['nontarget_recall_drop']:+.3f}, specificity {c['specificity']:+.3f}"
        for g, c in contrasts.items())
    report = f"""# CB-007 analysis report

## Question
Is Geneformer class structure mechanistically tied to canonical lineage markers, such that deleting a lineage's markers selectively displaces and misclassifies that lineage?

## Method
Real Kang pilot subset (n={len(keep)}, 20 per donor-label). Marker sets per lineage from canonical immunology (CD3/CD4/CD8 T, MS4A1/CD79 B, LYZ/S100A/CD14/FCGR3A monocyte, NKG7/GNLY NK, PPBP/PF4 megakaryocyte), mapped through Ensembl IDs to Geneformer tokens; found markers in metrics.json. Each variant deletes those tokens from every cell's rank-value sequence and re-runs real Geneformer inference. Control deletes a matched number of random non-marker tokens per cell. Head trained on full CB-004 pilot; baseline subset accuracy {results['baseline']['accuracy']:.4f} is in-sample for the head, so only paired within-cell deletion contrasts are interpreted.

## Results
All-marker deletion acc {results['variants']['delete_all_markers']['metrics']['accuracy']:.4f}, mean displacement {results['variants']['delete_all_markers']['mean_displacement']:.3f}. Random matched deletion acc {results['variants']['delete_random_matched']['metrics']['accuracy']:.4f}, mean displacement {results['variants']['delete_random_matched']['mean_displacement']:.3f}.

Specificity contrasts (target minus non-target recall drop):
{lines}

Per-label displacement and movement away from own-class centroid are in metrics.json.

## Interpretation
Positive specificity means marker deletion hurts the corresponding lineage more than other lineages, evidence that embedding class axes align with known marker biology rather than arbitrary token statistics. Displacement without recall drop means redundancy: remaining transcriptome compensates. Both outcomes are informative and neither is dressed up as mechanism proof; deletion is an in-silico intervention on a model, not a wet-lab perturbation.

## Limitations
Head in-sample baseline; one cohort; marker sets are canonical but incomplete; rank re-encoding after deletion also shifts positions of remaining tokens, which is part of the model's input semantics; random control matched on count, not rank position.

## Next
CB-008 failure geometry; a rank-position-matched random control and Wilk replication are the justified follow-ups if specificity is positive.
"""
    exp.finish("Mechanistic marker-deletion consistency",
               "Deleting canonical lineage markers selectively displaces and degrades the corresponding lineage beyond matched random deletion.",
               CFG, report)

if __name__ == "__main__":
    main()
