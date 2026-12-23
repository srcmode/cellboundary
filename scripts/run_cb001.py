#!/usr/bin/env python3
import json, os, platform, subprocess, sys, time
from datetime import datetime, timezone
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from sklearn.metrics import confusion_matrix
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from cellboundary.data import load_pbmc3k
from cellboundary.experiment import run_cv
from cellboundary.metrics import classification_metrics

ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"experiments/CB-001"
def write_json(p,obj): p.write_text(json.dumps(obj,indent=2,default=str)+"\n")
def main():
    OUT.mkdir(parents=True,exist_ok=True); start=time.time(); log=[]
    def say(s): print(s,flush=True); log.append(s)
    config=json.loads((ROOT/"configs/cb001.json").read_text())
    say(f"CB-001 started {datetime.now(timezone.utc).isoformat()}")
    X,y,meta,genes,gene_ids,manifest=load_pbmc3k(ROOT/"data/raw")
    say(f"Loaded real counts {X.shape}; labels {manifest['label_counts']}")
    classes,y_idx,oof,results=run_cv(X,y,config)
    proba=oof["logistic"]; pred=classes[proba.argmax(1)]; conf=proba.max(1); entropy=-(proba*np.log(np.clip(proba,1e-15,1))).sum(1)
    pred_df=meta.copy(); pred_df["predicted_label"]=pred; pred_df["confidence"]=conf; pred_df["entropy"]=entropy; pred_df["correct"]=(pred==y)
    for i,c in enumerate(classes): pred_df[f"prob_{c}"]=proba[:,i]
    pred_df.to_csv(OUT/"predictions_oof.csv.gz",index=False,compression="gzip")
    cm=confusion_matrix(y,pred,labels=classes)
    pd.DataFrame(cm,index=classes,columns=classes).to_csv(OUT/"confusion_matrix.csv")
    per=[]
    for i,c in enumerate(classes):
        m=y==c; per.append({"label":c,"n":int(m.sum()),"recall":float((pred[m]==y[m]).mean()),"mean_confidence":float(conf[m].mean()),"mean_entropy":float(entropy[m].mean()),"median_n_counts":float(np.median(meta.loc[m,"n_counts_raw"]))})
    pd.DataFrame(per).to_csv(OUT/"per_class.csv",index=False); results["per_class"]=per
    # Depth quartiles, defined on all matched cells for descriptive stratification.
    qs=np.quantile(meta["n_counts_raw"],[0,.25,.5,.75,1]); depth=[]
    for i in range(4):
        m=(meta["n_counts_raw"].values>=qs[i])&(meta["n_counts_raw"].values<=qs[i+1] if i==3 else meta["n_counts_raw"].values<qs[i+1])
        depth.append({"quartile":i+1,"n":int(m.sum()),"count_range":[float(qs[i]),float(qs[i+1])],"accuracy":float((pred[m]==y[m]).mean()),"mean_confidence":float(conf[m].mean())})
    results["depth_quartiles"]=depth
    # Bootstrap OOF cells; descriptive interval, cells from one donor are not independent biological replicates.
    rng=np.random.default_rng(config["seed"]); boots=[]
    for _ in range(config["bootstrap"]):
        idx=rng.integers(0,len(y),len(y))
        if len(np.unique(y_idx[idx]))<len(classes): continue
        mm=classification_metrics(y_idx[idx],proba[idx]); boots.append([mm["accuracy"],mm["macro_f1"],mm.get("error_detection_auroc_confidence",np.nan),mm["ece"]])
    boots=np.array(boots); names=["accuracy","macro_f1","error_auroc","ece"]
    results["bootstrap_oof_95ci"]={n:[float(np.nanpercentile(boots[:,i],2.5)),float(np.nanpercentile(boots[:,i],97.5))] for i,n in enumerate(names)}
    # Plots
    cal=results["logistic_oof"]["calibration_bins"]
    plt.figure(figsize=(6,5)); plt.plot([0,1],[0,1],"--",label="perfect")
    plt.plot([r["mean_confidence"] for r in cal],[r["accuracy"] for r in cal],"o-",label="logistic OOF")
    plt.xlabel("Mean confidence"); plt.ylabel("Accuracy"); plt.legend(); plt.tight_layout(); plt.savefig(OUT/"calibration.png",dpi=200); plt.close()
    order=np.argsort(-conf); cum=np.cumsum(pred[order]==y[order])/np.arange(1,len(y)+1)
    plt.figure(figsize=(6,5)); plt.plot(np.arange(1,len(y)+1)/len(y),cum); plt.xlabel("Coverage (most confident first)"); plt.ylabel("Selective accuracy"); plt.tight_layout(); plt.savefig(OUT/"selective_accuracy.png",dpi=200); plt.close()
    dataset_manifest={**manifest,"dataset_id":"10x Genomics pbmc3k filtered gene-barcode matrices, Cell Ranger 1.1.0",
      "original_source":"10x Genomics public datasets","dataset_page":"https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0",
      "platform_publication":"Zheng et al., Nature Communications 2017","platform_doi":"10.1038/ncomms14049",
      "doi_note":"DOI is for the platform publication; whether this exact library is one of its libraries is not asserted.",
      "licence":"CC BY 4.0 reported for the 10x public dataset in secondary provenance records; verify current 10x terms before redistribution. Raw data are not redistributed in this repository.",
      "access_date":"2026-12-20","biological_context":"Peripheral blood mononuclear cells from one healthy donor, Chromium 3-prime v1",
      "annotations":"Louvain cluster-derived cell-type labels from CELLxGENE example pbmc3k.h5ad, matched by barcode; silver-standard labels, not independent ground truth",
      "preprocessing":"Raw filtered counts retained; library-size normalization to 10,000 and log1p inside experiment; gene selection inside training folds",
      "limitations":["One donor","Cluster-derived labels create circularity","No independent cohort","Technical downsampling is a stress test, not a biological intervention"]}
    model_manifest={"primary_model":"Multinomial logistic regression on log-normalized counts","implementation":"scikit-learn LogisticRegression lbfgs","config":config,
      "baseline":"Nearest class centroid with cosine similarity and temperature-scaled softmax (temperature factor 10)",
      "foundation_model_executed":False,"foundation_model_note":"Geneformer and scGPT were assessed but not executed in CB-001; see docs/foundation_model_feasibility.md"}
    metadata={"experiment_id":"CB-001","title":"Uncertainty and failure structure in PBMC cell-type annotation","hypothesis":"Predictive confidence and entropy identify annotation errors, and failures concentrate in specific cell types, low-depth cells, reduced gene panels and technically downsampled counts.",
      "started_utc":datetime.now(timezone.utc).isoformat(),"runtime_seconds":time.time()-start,"seed":config["seed"],"hardware":"CPU only; see environment.txt"}
    write_json(OUT/"dataset_manifest.json",dataset_manifest); write_json(OUT/"model_manifest.json",model_manifest)
    write_json(OUT/"experiment_metadata.json",metadata); write_json(OUT/"metrics.json",results)
    env=[f"python={sys.version}",f"platform={platform.platform()}",f"cpu_count={os.cpu_count()}"]
    try: env.append(subprocess.check_output([sys.executable,"-m","pip","freeze"],text=True))
    except Exception as e: env.append(str(e))
    (OUT/"environment.txt").write_text("\n".join(env))
    m=results["logistic_oof"]; c=results["centroid_oof"]
    report=f"""# CB-001 analysis report\n\n## Question\nCan predictive uncertainty identify where a strong classical PBMC annotation model fails, and how does failure change under reduced sequencing depth and smaller gene panels?\n\n## Data and labels\nReal 10x Genomics PBMC3k filtered counts were matched by barcode to Louvain labels in the CELLxGENE example file. Matched cells: {len(y)}. Labels are cluster-derived silver-standard annotations, not independent ground truth. This is one donor.\n\n## Execution\nFive-fold stratified cross-validation, repeated {config['repeats']} times for split stability. Gene selection and model fitting occurred inside training folds. Primary metrics are repeat-0 out-of-fold predictions. CPU only.\n\n## Results\nLogistic regression accuracy {m['accuracy']:.4f}, balanced accuracy {m['balanced_accuracy']:.4f}, macro F1 {m['macro_f1']:.4f}, log loss {m['log_loss']:.4f}, Brier {m['brier']:.4f}, ECE {m['ece']:.4f}. Confidence error-detection AUROC {m.get('error_detection_auroc_confidence',float('nan')):.4f}; entropy AUROC {m.get('error_detection_auroc_entropy',float('nan')):.4f}. Selective accuracy at 80% coverage {m['selective_accuracy_at_0.80_coverage']:.4f} and at 50% coverage {m['selective_accuracy_at_0.50_coverage']:.4f}.\n\nCentroid baseline accuracy {c['accuracy']:.4f}, macro F1 {c['macro_f1']:.4f}, ECE {c['ece']:.4f}.\n\nDownsampling, panel, repeat, bootstrap, per-class and depth-stratified results are in metrics.json and per_class.csv; see failure-structure interpretation in the committed report.\n\n## Interpretation\nThis experiment measures reproducibility of a cluster-derived annotation under held-out cells and technical stress. It does not establish biological mechanism, clinical validity, cross-donor transfer, or foundation-model superiority. Uncertainty is useful only to the extent shown by error-detection and selective-accuracy metrics.\n\n## Limitations\nOne healthy donor; silver-standard labels derived from expression clustering; possible optimism from label circularity; no external cohort; binomial downsampling is a technical stress test; bootstrap over cells understates donor-level uncertainty.\n\n## Next experiment\nRepeat the identical protocol on an independent labelled PBMC cohort with donor-held-out evaluation, then compare a CPU-feasible Geneformer V1-10M embedding or scGPT blood checkpoint against this baseline under the same splits and uncertainty metrics.\n"""
    (OUT/"analysis_report.md").write_text(report)
    say(f"Completed in {time.time()-start:.1f}s accuracy={m['accuracy']:.4f} macroF1={m['macro_f1']:.4f} ECE={m['ece']:.4f}")
    (OUT/"run.log").write_text("\n".join(log)+"\n")
if __name__=="__main__": main()
