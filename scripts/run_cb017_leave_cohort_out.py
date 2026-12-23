#!/usr/bin/env python3
"""CB017: preregistered leave cohort out head transfer from saved embeddings.

See docs/preregistrations/leave_domain_out_2026-12-22.md. No foundation
model inference is performed. Linear heads (StandardScaler on training
cohort only plus LogisticRegression C=1.0) are fitted on frozen scGPT blood
and Geneformer V1-10M embeddings saved by CB004, CB010, and CB015, trained
on one cohort (primary) or two pooled cohorts (secondary), and tested on a
held cohort with disjoint donors. Primary task is 7 shared classes with
platelet/megakaryocyte lineage excluded; a 6 class sensitivity arm also
excludes B cells because the CB015 AIDA B cell definition is narrowed.
"""
import hashlib, json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from itertools import permutations
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from sklearn.preprocessing import StandardScaler
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.data import sha256
from cellboundary.metrics import classification_metrics

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments/CB-017-leave-cohort-out"
PREREG = ROOT / "docs/preregistrations/leave_domain_out_2026-12-22.md"
SEED = 20261222
BOOT = 2000
CLASSES7 = ["B cells", "CD14+ Monocytes", "CD4 T cells", "CD8 T cells",
            "Dendritic cells", "FCGR3A+ Monocytes", "NK cells"]
AIDA_MAP = {"B cells": "B cells", "CD4 T cells": "CD4 T cells",
            "CD8 T cells": "CD8 T cells", "NK cells": "NK cells",
            "CD14 monocytes": "CD14+ Monocytes",
            "FCGR3A monocytes": "FCGR3A+ Monocytes",
            "dendritic cells": "Dendritic cells"}
EXCLUDED = {"kang": "Megakaryocytes", "wilk": "Platelet",
            "aida": "platelet or megakaryocyte lineage"}
COHORTS = ["kang", "wilk", "aida"]
MODELS = ["scgpt", "geneformer"]


def write_json(p, obj):
    p.write_text(json.dumps(obj, indent=2, default=str) + "\n")


def load_cohorts():
    """Return {cohort: {meta DataFrame, scgpt emb, geneformer emb}} with
    harmonized 7 class labels and excluded lineage rows removed."""
    pred10 = pd.read_csv(ROOT / "experiments/CB-010/predictions_lodo.csv.gz")
    pred04 = pd.read_csv(ROOT / "experiments/CB-004/predictions_lodo.csv.gz")
    if not (pred10[["cohort", "barcode", "donor", "label"]].values
            == pred04[["cohort", "barcode", "donor", "label"]].values).all():
        raise ValueError("CB004 and CB010 pilot metadata order differ")
    embeddings_scgpt = np.load(ROOT / "experiments/CB-010/embeddings_pilot.npz")
    embeddings_gf = np.load(ROOT / "experiments/CB-004/embeddings_pilot.npz")
    cohorts = {}
    for name in ["kang", "wilk"]:
        meta = pred10[pred10["cohort"] == name].reset_index(drop=True)
        if len(meta) != embeddings_scgpt[name].shape[0] or len(meta) != embeddings_gf[name].shape[0]:
            raise ValueError(f"{name} embedding rows do not match metadata rows")
        keep = meta["label"].values != EXCLUDED[name]
        cohorts[name] = {
            "meta": pd.DataFrame({"barcode": meta.loc[keep, "barcode"].values,
                                  "donor": meta.loc[keep, "donor"].astype(str).values,
                                  "label": meta.loc[keep, "label"].values}),
            "scgpt": embeddings_scgpt[name][keep], "geneformer": embeddings_gf[name][keep],
            "n_before_exclusion": int(len(meta))}
    pred15 = pd.read_csv(
        ROOT / "experiments/CB-015-aida-unseen-pilot/predictions_full_probabilities.csv.gz")
    emb15 = np.load(ROOT / "experiments/CB-015-aida-unseen-pilot/embeddings.npz")
    order = np.argsort(pred15["selected_row_index"].values)
    pred15 = pred15.iloc[order].reset_index(drop=True)
    if not (pred15["selected_row_index"].values == emb15["selected_row_index"]).all():
        raise ValueError("CB015 prediction and embedding row identity differ")
    labels = np.array([AIDA_MAP.get(v) for v in pred15["broad_label"].values], dtype=object)
    keep = np.array([v is not None for v in labels])
    if set(pred15.loc[~keep, "broad_label"]) != {EXCLUDED["aida"]}:
        raise ValueError("Unmapped AIDA labels beyond the excluded lineage")
    cohorts["aida"] = {
        "meta": pd.DataFrame({"barcode": pred15.loc[keep, "barcode"].values,
                              "donor": pred15.loc[keep, "donor_id"].astype(str).values,
                              "label": labels[keep]}),
        "scgpt": emb15["scgpt"][keep], "geneformer": emb15["geneformer"][keep],
        "n_before_exclusion": int(len(pred15))}
    return cohorts


def gate_checks(cohorts, classes):
    checks = {}
    for name, c in cohorts.items():
        checks[f"{name}_all_classes_present"] = set(classes) <= set(c["meta"]["label"])
        checks[f"{name}_labels_mapped"] = bool(c["meta"]["label"].isin(classes).all())
        for model in MODELS:
            emb = c[model]
            checks[f"{name}_{model}_rows_match"] = emb.shape[0] == len(c["meta"])
            checks[f"{name}_{model}_finite"] = bool(np.all(np.isfinite(emb)))
    for a, b in permutations(COHORTS, 2):
        checks[f"donors_disjoint_{a}_{b}"] = not (
            set(cohorts[a]["meta"]["donor"]) & set(cohorts[b]["meta"]["donor"]))
    return checks


def fit_head_predict(embeddings_tr, y_tr, embeddings_te, classes):
    y_idx = np.searchsorted(np.array(classes), y_tr)
    scaler = StandardScaler().fit(embeddings_tr)
    clf = LogisticRegression(C=1.0, max_iter=1000, solver="lbfgs")
    clf.fit(scaler.transform(embeddings_tr), y_idx)
    proba = np.zeros((embeddings_te.shape[0], len(classes)))
    proba[:, clf.classes_] = clf.predict_proba(scaler.transform(embeddings_te))
    return proba


def donor_bootstrap_accuracy(correct, donors, seed=SEED, n_boot=BOOT):
    """Pooled accuracy CI resampling whole test donors with replacement."""
    donor_list = sorted(set(donors))
    per = {d: (int(correct[donors == d].sum()), int((donors == d).sum()))
           for d in donor_list}
    rng = np.random.default_rng(seed); vals = []
    for _ in range(n_boot):
        chosen = rng.choice(donor_list, size=len(donor_list), replace=True)
        vals.append(sum(per[d][0] for d in chosen) / sum(per[d][1] for d in chosen))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def paired_bootstrap_diff(correct_a, correct_b, donors, seed=SEED, n_boot=BOOT):
    donor_list = sorted(set(donors))
    per = {d: (int(correct_a[donors == d].sum() - correct_b[donors == d].sum()),
               int((donors == d).sum())) for d in donor_list}
    rng = np.random.default_rng(seed); vals = []
    for _ in range(n_boot):
        chosen = rng.choice(donor_list, size=len(donor_list), replace=True)
        vals.append(sum(per[d][0] for d in chosen) / sum(per[d][1] for d in chosen))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def run_arm(cohorts, train_names, test_name, model, classes):
    embeddings_tr = np.vstack([cohorts[t][model] for t in train_names])
    y_tr = np.concatenate([cohorts[t]["meta"]["label"].values for t in train_names])
    meta_te = cohorts[test_name]["meta"]
    mask = meta_te["label"].isin(classes).values
    if len(classes) < len(CLASSES7):
        keep_tr = np.isin(y_tr, classes)
        embeddings_tr, y_tr = embeddings_tr[keep_tr], y_tr[keep_tr]
    proba = fit_head_predict(embeddings_tr, y_tr, cohorts[test_name][model][mask], classes)
    y_te = meta_te.loc[mask, "label"].values
    y_idx = np.searchsorted(np.array(classes), y_te)
    donors_te = meta_te.loc[mask, "donor"].values
    metrics = classification_metrics(y_idx, proba)
    correct = proba.argmax(1) == y_idx
    per_donor = {d: {"n": int((donors_te == d).sum()),
                     "accuracy": float(correct[donors_te == d].mean())}
                 for d in sorted(set(donors_te))}
    donor_acc = [v["accuracy"] for v in per_donor.values()]
    per_class = {}
    for i, c in enumerate(classes):
        m = y_idx == i
        per_class[c] = {"n": int(m.sum()), "recall": float(correct[m].mean())}
    cm = confusion_matrix(y_idx, proba.argmax(1), labels=list(range(len(classes))))
    result = {"train_cohorts": train_names, "test_cohort": test_name, "model": model,
              "classes": classes, "n_train": int(len(y_tr)), "n_test": int(mask.sum()),
              "n_test_donors": int(len(set(donors_te))), "metrics": metrics,
              "accuracy_donor_bootstrap_95ci": donor_bootstrap_accuracy(correct, donors_te),
              "per_donor": per_donor,
              "donor_accuracy_mean": float(np.mean(donor_acc)),
              "donor_accuracy_sd": float(np.std(donor_acc, ddof=1)) if len(donor_acc) > 1 else 0.0,
              "per_class_recall": per_class,
              "confusion_matrix": cm.tolist()}
    frame = pd.DataFrame({
        "train_cohorts": "+".join(train_names), "test_cohort": test_name,
        "model": model, "task": f"{len(classes)}class",
        "barcode": meta_te.loc[mask, "barcode"].values, "donor": donors_te,
        "label": y_te, "predicted_label": np.array(classes)[proba.argmax(1)],
        "confidence": proba.max(1), "correct": correct})
    for i, c in enumerate(classes):
        frame[f"prob_{c}"] = proba[:, i]
    return result, frame, correct, donors_te


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "metrics.json").exists():
        raise SystemExit("CB017 metrics already exist; refusing to overwrite")
    start = time.time(); log = []
    def say(s): print(s, flush=True); log.append(s)
    say(f"CB017 leave cohort out started {datetime.now(timezone.utc).isoformat()}")
    say(f"preregistration sha256 {sha256(PREREG)}")
    cohorts = load_cohorts()
    for name in COHORTS:
        c = cohorts[name]
        say(f"{name}: retained {len(c['meta'])} of {c['n_before_exclusion']} cells, "
            f"{c['meta']['donor'].nunique()} donors, labels "
            f"{c['meta']['label'].value_counts().sort_index().to_dict()}")
    checks = gate_checks(cohorts, CLASSES7)
    say(f"gate checks all pass: {all(checks.values())}")
    if not all(checks.values()):
        write_json(OUT / "gate_failure.json", checks)
        raise SystemExit(f"Execution gate failed, preserved in gate_failure.json: "
                         f"{[k for k, v in checks.items() if not v]}")

    results = {"primary_pairwise_7class": {}, "secondary_pooled_loco_7class": {},
               "sensitivity_pairwise_6class_no_b": {}, "paired_contrasts": {}}
    frames = []; correct_store = {}
    for train_name, test_name in permutations(COHORTS, 2):
        key = f"{train_name}_to_{test_name}"
        for model in MODELS:
            res, frame, correct, donors_te = run_arm(
                cohorts, [train_name], test_name, model, CLASSES7)
            results["primary_pairwise_7class"].setdefault(key, {})[model] = res
            frames.append(frame); correct_store[(key, model)] = (correct, donors_te)
            say(f"{key} {model}: acc={res['metrics']['accuracy']:.4f} "
                f"macroF1={res['metrics']['macro_f1']:.4f} ECE={res['metrics']['ece']:.4f}")
        ca, donors_te = correct_store[(key, "scgpt")]
        cb, _ = correct_store[(key, "geneformer")]
        diff = float(ca.mean() - cb.mean())
        ci = paired_bootstrap_diff(ca, cb, donors_te)
        results["paired_contrasts"][key] = {
            "scgpt_minus_geneformer_accuracy": diff,
            "donor_bootstrap_95ci": ci,
            "material": bool(abs(diff) >= 0.01 and (ci[0] > 0 or ci[1] < 0))}
        say(f"{key} paired scGPT-Geneformer acc diff={diff:+.4f} CI {ci}")
    for test_name in COHORTS:
        train_names = [c for c in COHORTS if c != test_name]
        key = f"{'+'.join(train_names)}_to_{test_name}"
        for model in MODELS:
            res, frame, correct, donors_te = run_arm(
                cohorts, train_names, test_name, model, CLASSES7)
            results["secondary_pooled_loco_7class"].setdefault(key, {})[model] = res
            frames.append(frame)
            say(f"pooled {key} {model}: acc={res['metrics']['accuracy']:.4f} "
                f"macroF1={res['metrics']['macro_f1']:.4f}")
    classes6 = [c for c in CLASSES7 if c != "B cells"]
    for train_name, test_name in permutations(COHORTS, 2):
        key = f"{train_name}_to_{test_name}"
        for model in MODELS:
            res, frame, correct, donors_te = run_arm(
                cohorts, [train_name], test_name, model, classes6)
            results["sensitivity_pairwise_6class_no_b"].setdefault(key, {})[model] = res
            frames.append(frame)
            say(f"sensitivity 6class {key} {model}: acc={res['metrics']['accuracy']:.4f}")

    predictions = pd.concat(frames, ignore_index=True)
    predictions.to_csv(OUT / "predictions_full_probabilities.csv.gz",
                       index=False, compression="gzip")
    write_json(OUT / "metrics.json", results)

    # Audit: recompute headline metrics from saved probabilities.
    saved = pd.read_csv(OUT / "predictions_full_probabilities.csv.gz")
    audit = {"gate_checks": checks, "arms_recomputed": 0,
             "max_accuracy_abs_diff": 0.0, "max_macro_f1_abs_diff": 0.0,
             "probability_rows_sum_to_one": True}
    sections = [("primary_pairwise_7class", "7class"),
                ("secondary_pooled_loco_7class", "7class"),
                ("sensitivity_pairwise_6class_no_b", "6class")]
    for section, task in sections:
        for key, by_model in results[section].items():
            for model, res in by_model.items():
                sub = saved[(saved["train_cohorts"] == "+".join(res["train_cohorts"]))
                            & (saved["test_cohort"] == res["test_cohort"])
                            & (saved["model"] == model) & (saved["task"] == task)]
                classes = res["classes"]
                proba = sub[[f"prob_{c}" for c in classes]].values
                if not np.allclose(proba.sum(1), 1.0, atol=1e-6):
                    audit["probability_rows_sum_to_one"] = False
                y_idx = np.searchsorted(np.array(classes), sub["label"].values)
                recomputed = classification_metrics(y_idx, proba)
                audit["max_accuracy_abs_diff"] = max(
                    audit["max_accuracy_abs_diff"],
                    abs(recomputed["accuracy"] - res["metrics"]["accuracy"]))
                audit["max_macro_f1_abs_diff"] = max(
                    audit["max_macro_f1_abs_diff"],
                    abs(recomputed["macro_f1"] - res["metrics"]["macro_f1"]))
                audit["arms_recomputed"] += 1
    audit["verdict"] = ("PASS" if audit["probability_rows_sum_to_one"]
                        and audit["max_accuracy_abs_diff"] <= 1e-12
                        and audit["max_macro_f1_abs_diff"] <= 1e-12
                        and all(checks.values()) else "FAIL")
    write_json(OUT / "audit.json", audit)
    say(f"audit verdict {audit['verdict']} arms={audit['arms_recomputed']} "
        f"max_acc_diff={audit['max_accuracy_abs_diff']:.3e}")

    inputs = ["experiments/CB-004/embeddings_pilot.npz",
              "experiments/CB-004/predictions_lodo.csv.gz",
              "experiments/CB-010/embeddings_pilot.npz",
              "experiments/CB-010/predictions_lodo.csv.gz",
              "experiments/CB-015-aida-unseen-pilot/embeddings.npz",
              "experiments/CB-015-aida-unseen-pilot/predictions_full_probabilities.csv.gz"]
    write_json(OUT / "dataset_manifest.json", {
        "cohorts": {name: {"n_retained_7class": int(len(cohorts[name]["meta"])),
                           "n_before_exclusion": cohorts[name]["n_before_exclusion"],
                           "excluded_label": EXCLUDED[name],
                           "donors": sorted(cohorts[name]["meta"]["donor"].unique().tolist()),
                           "label_counts": cohorts[name]["meta"]["label"]
                           .value_counts().sort_index().astype(int).to_dict()}
                    for name in COHORTS},
        "classes_7": CLASSES7, "aida_label_map": AIDA_MAP,
        "input_files_sha256": {p: sha256(ROOT / p) for p in inputs},
        "known_label_issues": [
            "AIDA B cells exclude memory_B_IGHMhi and memory_B_IGHMlo (CB015 REQUIRES_REVISION); 6 class sensitivity arm excludes B cells",
            "Platelet and Megakaryocytes lineage excluded as non identical labels",
            "Kang lupus pooled capture, Wilk healthy Seq-Well separate libraries, AIDA healthy 10x 5 prime v2 multi site",
            "Pilot caps differ: Kang and Wilk cap 50 per donor label, AIDA cap 20"]})
    write_json(OUT / "model_manifest.json", {
        "foundation_model_inference_performed": False,
        "embeddings": {"scgpt": "scGPT blood frozen embeddings from CB010 (Kang, Wilk) and CB015 (AIDA), 512 dims",
                       "geneformer": "Geneformer V1-10M frozen embeddings from CB004 (Kang, Wilk) and CB015 (AIDA), 256 dims"},
        "head": "StandardScaler fitted on training cohort only plus LogisticRegression C=1.0 lbfgs max_iter 1000",
        "seed": SEED, "bootstrap_resamples": BOOT,
        "script": "scripts/run_cb017_leave_cohort_out.py",
        "script_sha256": sha256(Path(__file__))})
    write_json(OUT / "experiment_metadata.json", {
        "experiment_id": "CB-017-leave-cohort-out",
        "title": "Leave cohort out linear head transfer of frozen scGPT and Geneformer embeddings among Kang, Wilk, and AIDA pilots",
        "preregistration": "docs/preregistrations/leave_domain_out_2026-12-22.md",
        "preregistration_sha256": sha256(PREREG),
        "repository_commit_at_registration": "f37243f1e09cda978144d9bc4bfec4534c466a39",
        "started_utc": datetime.fromtimestamp(start, timezone.utc).isoformat(),
        "runtime_seconds": time.time() - start, "seed": SEED,
        "hardware": "CPU only; see environment.txt"})
    env = [f"python={sys.version}", f"platform={platform.platform()}", f"cpu_count={os.cpu_count()}"]
    try: env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
    except Exception as e: env.append(str(e))
    (OUT / "environment.txt").write_text("\n".join(env))

    lines = ["# CB017 leave cohort out head transfer: analysis report", "",
             "Preregistration: docs/preregistrations/leave_domain_out_2026-12-22.md "
             f"(SHA256 {sha256(PREREG)}), registered before any cross cohort "
             "performance inspection. No foundation model inference was performed; "
             "heads were fitted on saved CB004, CB010, and CB015 embeddings.", "",
             "## Primary pairwise transfer, 7 shared classes", "",
             "| Train to test | Model | n test | Accuracy | Macro F1 | ECE | Error AUROC | Donor mean acc |",
             "|---|---|---|---|---|---|---|---|"]
    for key, by_model in results["primary_pairwise_7class"].items():
        for model, res in by_model.items():
            m = res["metrics"]
            lines.append(f"| {key} | {model} | {res['n_test']} | {m['accuracy']:.4f} | "
                         f"{m['macro_f1']:.4f} | {m['ece']:.4f} | "
                         f"{m['error_detection_auroc_confidence']:.4f} | "
                         f"{res['donor_accuracy_mean']:.4f} |")
    lines += ["", "Paired scGPT minus Geneformer accuracy differences with test donor "
              "bootstrap 95 percent intervals:", ""]
    for key, pc in results["paired_contrasts"].items():
        lines.append(f"- {key}: {pc['scgpt_minus_geneformer_accuracy']:+.4f}, CI "
                     f"[{pc['donor_bootstrap_95ci'][0]:+.4f}, {pc['donor_bootstrap_95ci'][1]:+.4f}], "
                     f"material {pc['material']}")
    lines += ["", "## Secondary pooled leave one cohort out, 7 classes", "",
              "| Train to test | Model | Accuracy | Macro F1 | ECE |", "|---|---|---|---|---|"]
    for key, by_model in results["secondary_pooled_loco_7class"].items():
        for model, res in by_model.items():
            m = res["metrics"]
            lines.append(f"| {key} | {model} | {m['accuracy']:.4f} | {m['macro_f1']:.4f} | {m['ece']:.4f} |")
    lines += ["", "## Sensitivity pairwise transfer, 6 classes excluding B cells", "",
              "| Train to test | Model | Accuracy | Macro F1 |", "|---|---|---|---|"]
    for key, by_model in results["sensitivity_pairwise_6class_no_b"].items():
        for model, res in by_model.items():
            m = res["metrics"]
            lines.append(f"| {key} | {model} | {m['accuracy']:.4f} | {m['macro_f1']:.4f} |")
    lines += ["", "## Interpretation and limitations", "",
              "This measures linear head transfer of frozen embeddings between three "
              "pilot samples under different chemistry, disease, depth, site, sampling "
              "cap, truncation burden, and annotation protocol. Pretraining overlap "
              "differs by cohort and checkpoint (see "
              "docs/provenance/pretraining_overlap_2026-12-22.md): scGPT blood Wilk "
              "probable overlap, Kang probable exclusion, AIDA cannot determine; "
              "Geneformer V1 cannot determine for Kang and Wilk and cannot determine "
              "for AIDA with no public route evidence. Head donor disjointness does "
              "not make the foundation model cohort naive, so no arm is clean unseen "
              "cohort generalization. AIDA B cells are narrowed by the CB015 label map "
              "flaw; the 6 class arm bounds that definition. Platelet and "
              "megakaryocyte lineage were excluded as non identical labels. Labels are "
              "annotation derived, not sorted ground truth. Test donor bootstrap "
              "intervals with 6 Wilk and 8 Kang donors are coarse. Full probabilities "
              "are in predictions_full_probabilities.csv.gz, metrics in metrics.json, "
              f"audit verdict {audit['verdict']} in audit.json. Runtime "
              f"{time.time()-start:.0f}s on CPU."]
    (OUT / "analysis_report.md").write_text("\n".join(lines) + "\n")
    say(f"Completed in {time.time()-start:.1f}s")
    (OUT / "run.log").write_text("\n".join(log) + "\n")
    hash_lines = []
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name != "sha256sums.txt":
            hash_lines.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}")
    (OUT / "sha256sums.txt").write_text("\n".join(hash_lines) + "\n")


if __name__ == "__main__":
    main()
