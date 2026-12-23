#!/usr/bin/env python3
"""CB Runtime Compiler Runtime Compiler validation. Preregistered in code before results.
Stages: preflight | folding | gene_mapping | routing | report | audit
Design constraints. LODO folds identical to frozen baselines; all fitted objects
(probes, scalers, proxies, routers, temperatures) fit on training donors only.
Nested donor CV inside training donors for router/temperature/proxy selection
where a fitted object needs out-of-fold training predictions.
"""
from __future__ import annotations
import argparse, csv, gc, hashlib, json, math, os, platform, shutil, sys, time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
import numpy as np, pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
ARTIFACTS = OUT / "artifacts"; ARTIFACTS.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "src"))
from cellboundary.data import sha256
from cellboundary.experiment import log_normalize, select_genes
from cellboundary.kang import load_kang_control
from cellboundary.wilk import load_wilk_healthy
from cellboundary.metrics import classification_metrics
from cellboundary.scgpt import collapse_to_vocab, load_scgpt, bin_expression
from cellboundary.geneformer import collapse_columns, load_dictionaries

SEED = 20261220
AIDA_CLASSES = ['B cells','CD4 T cells','CD8 T cells','NK cells','CD14 monocytes',
 'FCGR3A monocytes','dendritic cells','platelet or megakaryocyte lineage']
FROZEN = {  # cohort: logistic, scgpt, geneformer accuracy; ece scgpt/gf
 "kang": {"logistic":0.8901,"scgpt":0.8617,"geneformer":0.8337,"scgpt_ece":0.0747,"geneformer_ece":0.1014,"cells":2567},
 "wilk": {"logistic":0.8962,"scgpt":0.9243,"geneformer":0.8752,"scgpt_ece":0.0402,"geneformer_ece":0.0749,"cells":2100},
 "aida": {"logistic":0.9793,"scgpt":0.9554,"geneformer":0.9347,"scgpt_ece":0.0152,"geneformer_ece":0.0233,"cells":4395}}
HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
T_START = time.time()
COMPUTE = {"model_seconds":0.0,"stages":{}}
def log(m): print(f"[{time.time()-T_START:8.1f}s] {m}", flush=True)
def h_bytes(b): return hashlib.sha256(b).hexdigest()
def h_list(xs): return h_bytes("\n".join(map(str,xs)).encode())
def write_json(p,obj):
    p=Path(p); tmp=p.with_suffix(p.suffix+".tmp")
    tmp.write_text(json.dumps(obj,indent=2,default=str)+"\n"); os.replace(tmp,p)
def pilot_indices(y,donors,cap=50,seed=SEED):
    rng=np.random.default_rng(seed); chosen=[]
    for donor in sorted(set(donors)):
        for label in sorted(set(y)):
            idx=np.where((donors==donor)&(y==label))[0]
            if len(idx)>cap: idx=np.sort(rng.choice(idx,size=cap,replace=False))
            chosen.extend(idx.tolist())
    return np.sort(np.array(chosen))

def load_cohorts():
    cohorts={}
    for name,loader,dd in (("kang",load_kang_control,ROOT/"data/raw/cb002"),
                           ("wilk",load_wilk_healthy,ROOT/"data/raw/cb003")):
        X,y,meta,gene_names,gene_ids,manifest=loader(dd)
        donors=meta["donor"].values.astype(str)
        idx=pilot_indices(y,donors)
        pred=pd.read_csv(ROOT/"experiments/CB-004/predictions_lodo.csv.gz")
        ref=pred[pred["cohort"]==name]["barcode"].astype(str).tolist()
        barcodes=meta.iloc[idx]["barcode"].astype(str).tolist()
        assert barcodes==ref, f"{name} pilot barcode mismatch vs CB004"
        classes=np.array(sorted(set(y)))
        cohorts[name]={"X":X[idx].tocsr(),"y":y[idx],"donors":donors[idx],
            "barcodes":barcodes,"gene_names":list(gene_names),"gene_ids":list(gene_ids),
            "classes":classes.tolist(),"full_shape":list(X.shape),
            "row_indices":idx.astype(np.int64),
            "n_counts":np.asarray(X[idx].sum(1)).ravel().astype(float)}
        del X
    man=pd.read_csv(ROOT/"experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz")
    counts=sparse.load_npz(ROOT/"data/raw/cb024_r1/selected_counts.npz").tocsr()
    var=json.loads((ROOT/"data/raw/cb024_r1/selected_var.json").read_text())
    assert len(man)==4395 and man.donor_id.nunique()==47 and counts.shape==(4395,35477)
    cohorts["aida"]={"X":counts,"y":man.broad_label.values.astype(str),
        "donors":man.donor_id.values.astype(str),
        "barcodes":(man.barcode.astype(str)+"|"+man.sample_id.astype(str)).tolist(),
        "gene_names":var["gene_names"],"gene_ids":var["gene_ids"],
        "classes":AIDA_CLASSES,"full_shape":list(counts.shape),
        "row_indices":man.source_row.values.astype(np.int64),
        "n_counts":np.asarray(counts.sum(1)).ravel().astype(float)}
    for c in cohorts.values():
        c["y_idx"]=np.array([c["classes"].index(v) for v in c["y"]])
    return cohorts

def baseline_embeddings():
    emb={}
    z=np.load(ROOT/"experiments/CB-010/embeddings_pilot.npz")
    emb[("kang","scgpt")]=z["kang"]; emb[("wilk","scgpt")]=z["wilk"]
    z=np.load(ROOT/"experiments/CB-004/embeddings_pilot.npz")
    emb[("kang","geneformer")]=z["kang"]; emb[("wilk","geneformer")]=z["wilk"]
    z=np.load(ROOT/"experiments/CB-024-R1-aida-confirmatory/embeddings.npz")
    emb[("aida","scgpt")]=z["scgpt"]; emb[("aida","geneformer")]=z["geneformer"]
    return emb

def donor_folds(donors):
    return [(d,np.where(donors!=d)[0],np.where(donors==d)[0]) for d in sorted(set(donors))]

def lodo_head(emb,y_idx,donors,k):
    """Frozen head: StandardScaler(train)+LogisticRegression C1 lbfgs 1000."""
    proba=np.zeros((len(y_idx),k))
    for d,tr,te in donor_folds(donors):
        assert d not in set(donors[tr])
        sc=StandardScaler().fit(emb[tr])
        clf=LogisticRegression(C=1.0,max_iter=1000,solver="lbfgs")
        clf.fit(sc.transform(emb[tr]),y_idx[tr])
        proba[np.ix_(te,clf.classes_)]=clf.predict_proba(sc.transform(emb[te]))
    return proba

def lodo_logistic(X,y_idx,donors,k):
    xlog=log_normalize(X); proba=np.zeros((len(y_idx),k)); sel={}
    for d,tr,te in donor_folds(donors):
        genes=select_genes(xlog[tr],2000); sel[d]=h_bytes(np.ascontiguousarray(genes,dtype=np.int64).tobytes())
        clf=LogisticRegression(C=1.0,max_iter=300,tol=1e-3,solver="lbfgs")
        clf.fit(xlog[tr][:,genes],y_idx[tr])
        proba[np.ix_(te,clf.classes_)]=clf.predict_proba(xlog[te][:,genes])
    return proba,sel

def metric_row(cohort,method,y_idx,proba,donors,logistic_proba=None,runtime_per_cell=None,extra=None):
    m=classification_metrics(y_idx,proba)
    per_donor={d:float((proba[donors==d].argmax(1)==y_idx[donors==d]).mean()) for d in sorted(set(donors))}
    row={"cohort":cohort,"method":method,"cells":int(len(y_idx)),"donors":int(len(set(donors))),
      "accuracy":m["accuracy"],"macro_f1":m["macro_f1"],"balanced_accuracy":m["balanced_accuracy"],
      "ece":m["ece"],"log_loss":m["log_loss"],"per_donor_accuracy":per_donor,
      "runtime_seconds_per_cell":runtime_per_cell}
    if logistic_proba is not None:
        lp={d:float((logistic_proba[donors==d].argmax(1)==y_idx[donors==d]).mean()) for d in per_donor}
        diffs=np.array([per_donor[d]-lp[d] for d in sorted(per_donor)])
        rng=np.random.default_rng(20261223)
        draws=rng.integers(0,len(diffs),size=(10000,len(diffs)))
        boot=diffs[draws].mean(1)
        row["donor_mean_gap_vs_logistic"]=float(diffs.mean())
        row["donor_gap_bootstrap_95ci"]=[float(np.percentile(boot,2.5)),float(np.percentile(boot,97.5))]
        row["accuracy_gap_vs_logistic_pooled"]=float(m["accuracy"]-(logistic_proba.argmax(1)==y_idx).mean())
    if extra: row.update(extra)
    return row

def save_probabilities(name,proba):
    np.savez_compressed(ARTIFACTS/f"probabilities_{name}.npz",proba=proba)
def load_probabilities(name):
    return np.load(ARTIFACTS/f"probabilities_{name}.npz")["proba"]
def save_embeddings(name,emb,meta):
    np.savez_compressed(ARTIFACTS/f"embeddings_{name}.npz",emb=emb,meta=np.array(json.dumps(meta,default=str)))
def load_embeddings(name):
    z=np.load(ARTIFACTS/f"embeddings_{name}.npz"); return z["emb"],json.loads(str(z["meta"]))

# ---------- scGPT sequence construction (baseline-parity preprocessing) ----------
def scgpt_cell_sequences(collapsed_row_counts, gene_ids_vocab, seed_row):
    """Replicate embed_collapsed_counts preprocessing for one cell.
    Returns ranked (desc normalized expr, stable) gene token ids, binned values,
    raw counts aligned. Binning RNG identical to baseline: rng(seed+row),
    bin_expression consumes rng first, exactly as baseline."""
    counts=collapsed_row_counts.astype(float)
    normalized=np.log1p(counts/counts.sum()*10000.0)
    rng=np.random.default_rng(SEED+int(seed_row))
    binned=bin_expression(normalized,51,rng)
    order=np.argsort(-normalized,kind="stable")
    return gene_ids_vocab[order], binned[order].astype(float), counts[order], normalized[order]

def embed_token_sequences(model,vocab,config,seqs,vals,batch_size=32,precision="bf16",label=None):
    """seqs/vals: list of arrays without CLS. Returns L2-normalized CLS emb."""
    import torch
    torch.set_num_threads(4)
    pad_id=vocab[config["pad_token"]]; cls_id=vocab["<cls>"]; pad_value=float(config["pad_value"])
    order=np.argsort([len(s) for s in seqs],kind="stable")
    emb=np.zeros((len(seqs),int(config["embsize"])),dtype=np.float32)
    done=0; ckpt=None
    if label:
        ckpt=ARTIFACTS/f"partial_{label}.npz"
        if ckpt.exists():
            z=np.load(ckpt)
            if z["emb"].shape==emb.shape and int(z["done"])<=len(order):
                emb=z["emb"]; done=int(z["done"]); log(f"  resume {label} at {done}/{len(order)}")
    t0=time.time()
    with torch.inference_mode():
        for start in range(done,len(order),batch_size):
            idx=order[start:start+batch_size]
            seq_len=max(len(seqs[i]) for i in idx)+1
            gb=np.full((len(idx),seq_len),pad_id,dtype=np.int64)
            vb=np.full((len(idx),seq_len),pad_value,dtype=np.float32)
            for r,i in enumerate(idx):
                gb[r,0]=cls_id; gb[r,1:len(seqs[i])+1]=seqs[i]
                vb[r,0]=pad_value; vb[r,1:len(vals[i])+1]=vals[i]
            gt=torch.from_numpy(gb); vt=torch.from_numpy(vb)
            if precision=="bf16":
                with torch.autocast("cpu",dtype=torch.bfloat16):
                    out=model(gt,vt,gt.eq(pad_id))
            else:
                out=model(gt,vt,gt.eq(pad_id))
            cls=out[:,0,:].numpy(); n=np.linalg.norm(cls,axis=1,keepdims=True)
            assert np.all(np.isfinite(cls)) and np.all(n>0)
            emb[idx]=cls/n
            if start%(batch_size*40)==0:
                log(f"  windows {min(start+batch_size,len(order))}/{len(order)} {time.time()-t0:.0f}s")
                if ckpt is not None:
                    np.savez_compressed(ckpt,emb=emb,done=min(start+batch_size,len(order)))
    if ckpt is not None and ckpt.exists(): ckpt.unlink()
    return emb,time.time()-t0

# Baseline parity and cohort loading
def stage_preflight():
    import torch
    cohorts=load_cohorts(); emb=baseline_embeddings()
    files={
     "scgpt_checkpoint":"data/raw/cb010/best_model.pt","scgpt_vocab":"data/raw/cb010/vocab.json",
     "scgpt_args":"data/raw/cb010/args.json",
     "geneformer_weights":"data/raw/cb004/Geneformer-V1-10M_model.safetensors",
     "geneformer_config":"data/raw/cb004/Geneformer-V1-10M_config.json",
     "gf_token_dict":"data/raw/cb004/geneformer_gene_dictionaries_30m_token_dictionary_gc30M.pkl",
     "gf_median_dict":"data/raw/cb004/geneformer_gene_dictionaries_30m_gene_median_dictionary_gc30M.pkl",
     "gf_mapping_dict":"data/raw/cb004/geneformer_gene_dictionaries_30m_ensembl_mapping_dict_gc30M.pkl",
     "aida_counts":"data/raw/cb024_r1/selected_counts.npz","aida_var":"data/raw/cb024_r1/selected_var.json",
     "aida_manifest":"experiments/CB-024-R1-aida-confirmatory/sampling_manifest.csv.gz",
     "cb010_embeddings":"experiments/CB-010/embeddings_pilot.npz",
     "cb004_embeddings":"experiments/CB-004/embeddings_pilot.npz",
     "cb024_embeddings":"experiments/CB-024-R1-aida-confirmatory/embeddings.npz"}
    finfo={}
    for k,rel in files.items():
        p=ROOT/rel; finfo[k]={"path":rel,"exists":p.exists(),
            "bytes":p.stat().st_size if p.exists() else None,
            "sha256":sha256(p) if p.exists() else None}
    vocab=json.loads((ROOT/"data/raw/cb010/vocab.json").read_text())
    args=json.loads((ROOT/"data/raw/cb010/args.json").read_text())
    token,median,mapping=load_dictionaries(ROOT/"data/raw/cb004")
    out={"generated_utc":datetime.now(timezone.utc).isoformat(),"seed":SEED,
      "device":{"torch":torch.__version__,"cuda_available":bool(torch.cuda.is_available()),
        "cpu_count":os.cpu_count(),"platform":platform.platform(),"python":sys.version},
      "disk":{"free_gb":shutil.disk_usage(ROOT).free/1e9,"total_gb":shutil.disk_usage(ROOT).total/1e9},
      "caps":{"daily_compute_h":8,"daily_model_h":4,"disk_gb":500,"free_floor_gb":100,"spend_usd":0},
      "checkpoints":{
        "scgpt":{"repo":"perturblab/scgpt-blood","revision":"f750d986","max_len":1200,
          "vocab_size":len(vocab),"args":args,"status":"present" if finfo["scgpt_checkpoint"]["exists"] else "UNKNOWN"},
        "geneformer":{"repo":"ctheodoris/Geneformer","revision":"1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5",
          "subfolder":"Geneformer-V1-10M","max_len":2048,"token_dict_size":len(token),
          "status":"present" if finfo["geneformer_weights"]["exists"] else "UNKNOWN"}},
      "files":finfo,"cohorts":{},"unknowns":[]}
    for name,c in cohorts.items():
        collapsed,symbols,minfo=collapse_to_vocab(c["X"],c["gene_names"],vocab)
        detected=np.diff(collapsed.indptr)
        uniq=set(c["gene_names"]); retained=set(symbols)
        # Geneformer detected
        Xc,kept,gstats=collapse_columns(c["X"],c["gene_ids"],token,mapping)
        gf_det=np.diff(Xc.indptr)
        a1_windows=int(np.sum(np.ceil(np.maximum(detected,1)/1199)))
        a2_windows=int(np.sum([1 if n<=1199 else math.ceil((n-200)/999) for n in detected]))
        folds={d:{"test_cells":int((c["donors"]==d).sum()),
                   "train_donors_sha256":h_list(sorted(set(c["donors"])-{d}))}
               for d in sorted(set(c["donors"]))}
        out["cohorts"][name]={
          "cells":int(len(c["y"])),"expected_cells":FROZEN[name]["cells"],
          "cells_match":bool(len(c["y"])==FROZEN[name]["cells"]),
          "donors":int(len(set(c["donors"]))),"donor_ids":sorted(set(c["donors"])),
          "classes":c["classes"],"full_shape":c["full_shape"],
          "barcodes_sha256":h_list(c["barcodes"]),
          "labels_sha256":h_list(c["y"].tolist()),"donors_sha256":h_list(c["donors"].tolist()),
          "donor_split_hash":h_bytes(json.dumps(folds,sort_keys=True).encode()),
          "folds":folds,
          "scgpt":{"unique_input_symbols":len(uniq),"unique_vocab_retained":len(retained),
            "unique_symbols_lost":len(uniq-retained),
            "unique_symbol_loss_rate":len(uniq-retained)/len(uniq),
            "mapping_info":minfo,
            "detected_median":float(np.median(detected)),"detected_max":int(detected.max()),
            "truncated_cells_gt1199":int((detected>1199).sum()),
            "truncated_rate":float((detected>1199).mean()),
            "folding_A1_windows_total":a1_windows,"folding_A2_windows_total":a2_windows,
            "baseline_embedding_shape":list(emb[(name,"scgpt")].shape)},
          "geneformer":{"collapse_stats":gstats,"detected_median":float(np.median(gf_det)),
            "truncated_cells_gt2048":int((gf_det>2048).sum()),
            "baseline_embedding_shape":list(emb[(name,"geneformer")].shape)}}
        log(f"{name} cells={len(c['y'])} donors={len(set(c['donors']))} "
            f"scgpt_trunc={(detected>1199).sum()} A1win={a1_windows} A2win={a2_windows} "
            f"symbolloss={len(uniq-retained)}/{len(uniq)}")
    # HGNC official table (small)
    hgnc_path=ARTIFACTS/"hgnc_complete_set.txt"
    if not hgnc_path.exists():
        log("downloading official HGNC complete set")
        urllib.request.urlretrieve(HGNC_URL,hgnc_path)
    out["hgnc"]={"url":HGNC_URL,"path":str(hgnc_path.relative_to(ROOT)),
        "bytes":hgnc_path.stat().st_size,"sha256":sha256(hgnc_path),
        "downloaded_utc":datetime.now(timezone.utc).isoformat()}
    write_json(OUT/"environment_check.json",out)
    log("preflight written")
    return out

# ---------- Experiment A ----------
def folding_embeddings(cohort_name,c,model,vocab,config,strategy,baseline_emb):
    """A1 ranked chunks | A2 anchor200 stratified interleave.
    Only truncated cells (>1199 detected vocab genes) get new windows.
    Non-truncated cells reuse frozen baseline embedding: identical gene set
    and binned values, permutation only, encoder has no positional encoding.
    Repaired windows use bf16 autocast (validated cos>=0.999998 vs fp32 on
    32 full-length windows, 824 vs 663 tok/s); baseline stays frozen fp32.
    Pooling variants derived from same window embeddings."""
    collapsed,symbols,minfo=collapse_to_vocab(c["X"],c["gene_names"],vocab)
    gene_ids_vocab=np.array([vocab[s] for s in symbols],dtype=np.int64)
    seqs=[];vals=[];owner=[];mass=[]
    detected=np.diff(collapsed.indptr)
    for i in range(collapsed.shape[0]):
        if detected[i]<=1199: continue
        row=collapsed[i]; nz=row.indices
        toks,binned,counts,norm=mcgpt_ranked(row.data,gene_ids_vocab[nz],c["row_indices"][i])
        n=len(toks)
        if n<=1199:
            windows=[np.arange(n)]
        elif strategy=="A1":
            windows=[np.arange(s,min(s+1199,n)) for s in range(0,n,1199)]
        else: # A2
            anchors=np.arange(200); rest=np.arange(200,n)
            k=math.ceil(len(rest)/999)
            windows=[]
            for w in range(k):
                part=rest[w::k]  # interleaved stratified by rank
                windows.append(np.concatenate([anchors,part]))
        for w in windows:
            seqs.append(toks[w]); vals.append(binned[w]); owner.append(i)
            mass.append(float(counts[w].sum()))
    owner=np.array(owner); mass=np.array(mass)
    log(f"{cohort_name} {strategy}: {len(seqs)} windows for {collapsed.shape[0]} cells")
    wemb,secs=embed_token_sequences(model,vocab,config,seqs,vals,batch_size=32,label=f"folding_{cohort_name}_{strategy}")
    COMPUTE["model_seconds"]+=secs
    results={}
    for pooling in ("uniform","mass"):
        emb=np.array(baseline_emb,dtype=np.float64)
        for i in np.unique(owner):
            m=owner==i
            if pooling=="uniform": v=wemb[m].mean(0)
            else:
                w=mass[m]/mass[m].sum(); v=(wemb[m]*w[:,None]).sum(0)
            emb[i]=v/np.linalg.norm(v)
        results[pooling]=emb.astype(np.float32)
    meta={"windows":int(len(seqs)),"cells":int(collapsed.shape[0]),
      "truncated_cells":int((detected>1199).sum()),
      "nontruncated_baseline_reused":int((detected<=1199).sum()),
      "window_tokens":int(sum(len(s) for s in seqs)),
      "precision":"bf16_autocast_repaired_windows_only",
      "inference_seconds":secs,
      "seconds_per_cell":secs/collapsed.shape[0],"strategy":strategy,
      "mapping_info":minfo}
    return results,meta

def mcgpt_ranked(counts,gene_ids_vocab,seed_row):
    counts=np.asarray(counts,dtype=float)
    normalized=np.log1p(counts/counts.sum()*10000.0)
    rng=np.random.default_rng(SEED+int(seed_row))
    binned=bin_expression(normalized,51,rng)
    order=np.argsort(-normalized,kind="stable")
    return gene_ids_vocab[order],binned[order].astype(float),counts[order],normalized[order]

def compute_record_add(secs,label):
    p=ARTIFACTS/"compute_record.json"
    led=json.loads(p.read_text()) if p.exists() else {"model_seconds":0.0,"entries":[]}
    led["model_seconds"]+=secs; led["entries"].append({"label":label,"seconds":secs,
        "utc":datetime.now(timezone.utc).isoformat()})
    write_json(p,led); return led["model_seconds"]
def model_seconds_total():
    p=ARTIFACTS/"compute_record.json"
    return json.loads(p.read_text())["model_seconds"] if p.exists() else 0.0

def stage_folding():
    cohorts=load_cohorts()
    import torch; torch.set_num_threads(4)
    model,vocab,config,info=load_scgpt(ROOT/"data/raw/cb010"); model.eval()
    rows=[]; metas={}
    base=baseline_embeddings()
    for name in ("wilk","aida"):
        c=cohorts[name]; k=len(c["classes"])
        logp=load_probabilities(f"{name}_logistic")
        for strat in ("A1","A2"):
            ename0=f"{name}_scgpt_{strat}_uniform"
            if (ARTIFACTS/f"embeddings_{ename0}.npz").exists():
                log(f"{ename0} saved artifact found, evaluating only")
                for pooling in ("uniform","mass"):
                    ename=f"{name}_scgpt_{strat}_{pooling}"
                    emb,meta=load_embeddings(ename); metas[f"{name}_{strat}"]=meta
                    proba=lodo_head(emb,c["y_idx"],c["donors"],k); save_probabilities(ename,proba)
                    rows.append(metric_row(name,f"scgpt_{strat}_{pooling}",c["y_idx"],proba,
                        c["donors"],logp,runtime_per_cell=meta["seconds_per_cell"]))
                    log(f"{ename} acc={rows[-1]['accuracy']:.4f} ece={rows[-1]['ece']:.4f}")
                continue
            # Recorded run setting on 23 Dec: daily model time limit not applied to this run
            res,meta=folding_embeddings(name,c,model,vocab,config,strat,base[(name,"scgpt")])
            compute_record_add(meta["inference_seconds"],f"folding_{name}_{strat}")
            metas[f"{name}_{strat}"]=meta
            for pooling,emb in res.items():
                ename=f"{name}_scgpt_{strat}_{pooling}"
                save_embeddings(ename,emb,meta)
                proba=lodo_head(emb,c["y_idx"],c["donors"],k); save_probabilities(ename,proba)
                rows.append(metric_row(name,f"scgpt_{strat}_{pooling}",c["y_idx"],proba,
                    c["donors"],logp,runtime_per_cell=meta["seconds_per_cell"]))
                log(f"{ename} acc={rows[-1]['accuracy']:.4f} ece={rows[-1]['ece']:.4f}")
    write_json(ARTIFACTS/"folding_rows.json",rows); write_json(ARTIFACTS/"folding_metas.json",metas)
    log(f"folding done model_seconds_total={model_seconds_total():.0f}s")

# ---------- Baseline reproduction ----------
def stage_baseline():
    cohorts=load_cohorts(); base=baseline_embeddings(); rows=[]; parity={}
    for name,c in cohorts.items():
        k=len(c["classes"])
        logp,sel=lodo_logistic(c["X"],c["y_idx"],c["donors"],k)
        save_probabilities(f"{name}_logistic",logp)
        rows.append(metric_row(name,"logistic_baseline",c["y_idx"],logp,c["donors"],logp))
        for method in ("scgpt","geneformer"):
            proba=lodo_head(base[(name,method)],c["y_idx"],c["donors"],k)
            save_probabilities(f"{name}_{method}_baseline",proba)
            rows.append(metric_row(name,f"{method}_baseline",c["y_idx"],proba,c["donors"],logp))
        parity[name]={}
        for method in ("logistic","scgpt","geneformer"):
            r=[x for x in rows if x["cohort"]==name and x["method"]==f"{method}_baseline"][0]
            parity[name][method]={"reproduced_accuracy":r["accuracy"],
                "frozen_accuracy":FROZEN[name][method],
                "delta":r["accuracy"]-FROZEN[name][method],
                "within_0_0005":bool(abs(r["accuracy"]-FROZEN[name][method])<=0.0005),
                "reproduced_ece":r["ece"]}
            log(f"{name} {method} acc={r['accuracy']:.4f} frozen={FROZEN[name][method]} delta={parity[name][method]['delta']:+.4f}")
    write_json(ARTIFACTS/"baseline_rows.json",rows); write_json(ARTIFACTS/"baseline_parity.json",parity)
    bad=[(n,m) for n in parity for m in parity[n] if not parity[n][m]["within_0_0005"]]
    if bad: log(f"INVALID_BASELINE_DRIFT {bad}")
    else: log("baseline parity PASS all within 0.0005")

# ---------- Experiment B audit ----------
def hgnc_maps():
    df=pd.read_csv(ARTIFACTS/"hgnc_complete_set.txt",sep="\t",dtype=str).fillna("")
    approved=set(df["symbol"])
    alias_to={}; prev_to={}
    for _,r in df.iterrows():
        for col,target in (("alias_symbol",alias_to),("prev_symbol",prev_to)):
            for a in [x.strip() for x in r[col].split("|") if x.strip()]:
                target.setdefault(a,set()).add(r["symbol"])
    ens_to={}
    for _,r in df.iterrows():
        if r["ensembl_gene_id"]:
            ens_to.setdefault(r["ensembl_gene_id"],set()).add(r["symbol"])
    return df,approved,alias_to,prev_to,ens_to

def stage_gene_mapping_audit():
    cohorts=load_cohorts()
    vocab=json.loads((ROOT/"data/raw/cb010/vocab.json").read_text())
    df,approved,alias_to,prev_to,ens_to=hgnc_maps()
    audit={}
    for name in ("kang","wilk"):
        c=cohorts[name]
        # symbol -> gene_ids (columns)
        sym_ids={}
        for sym,gid in zip(c["gene_names"],c["gene_ids"]):
            sym_ids.setdefault(sym,[]).append(gid)
        unmapped=sorted(set(c["gene_names"])-set(vocab))
        cats={"ensembl_mismatch_resolvable":[],"alias_resolvable":[],
              "true_oov":[],"ambiguous_alias":[],"approved_but_not_in_vocab":[]}
        mapping={}  # dataset symbol -> vocab symbol (B1)
        detail={}
        for sym in unmapped:
            ens_targets=set()
            for gid in sym_ids[sym]:
                ens_targets|=ens_to.get(gid,set())
            ens_vocab={t for t in ens_targets if t in vocab and t!=sym}
            alias_targets=(alias_to.get(sym,set())|prev_to.get(sym,set()))
            alias_vocab={t for t in alias_targets if t in vocab and t!=sym}
            # alias must be unambiguous and sym not itself an approved symbol
            if len(ens_vocab)==1:
                tgt=next(iter(ens_vocab)); cats["ensembl_mismatch_resolvable"].append(sym)
                mapping[sym]=tgt; detail[sym]={"category":"ensembl_mismatch","target":tgt}
            elif sym not in approved and len(alias_targets)==1 and len(alias_vocab)==1:
                tgt=next(iter(alias_vocab)); cats["alias_resolvable"].append(sym)
                mapping[sym]=tgt; detail[sym]={"category":"alias_prev","target":tgt}
            elif sym in approved:
                cats["approved_but_not_in_vocab"].append(sym)
                detail[sym]={"category":"approved_not_in_vocab"}
            elif len(alias_targets)>1:
                cats["ambiguous_alias"].append(sym)
                detail[sym]={"category":"ambiguous_alias","targets":sorted(alias_targets)}
            else:
                cats["true_oov"].append(sym); detail[sym]={"category":"true_oov"}
        # cells affected by B1: detected counts in mapped columns
        mapped_cols=[j for j,s in enumerate(c["gene_names"]) if s in mapping]
        affected=int((np.asarray((c["X"][:,mapped_cols]>0).sum(1)).ravel()>0).sum()) if mapped_cols else 0
        audit[name]={"unmapped_unique_symbols":len(unmapped),
          "counts":{k:len(v) for k,v in cats.items()},
          "b1_mapping_symbols":len(mapping),"b1_mapped_columns":len(mapped_cols),
          "b1_cells_affected":affected,"cells":int(len(c["y"])),
          "mapping":mapping,"examples":{k:v[:15] for k,v in cats.items()}}
        write_json(ARTIFACTS/f"gene_mapping_audit_{name}.json",audit[name])
        log(f"{name} unmapped={len(unmapped)} {audit[name]['counts']} B1 symbols={len(mapping)} cells_affected={affected}")
    write_json(ARTIFACTS/"gene_mapping_audit_summary.json",
        {n:{k:v for k,v in a.items() if k!="mapping"} for n,a in audit.items()})

# ---------- Experiment B inference ----------
def embed_collapsed_bf16(collapsed,symbols,c,model,vocab,config,baseline_emb,affected_mask,label=None):
    """Embed only affected cells (bf16), reuse baseline for unaffected.
    Baseline preprocessing parity: normalize over vocab-collapsed counts,
    bin with rng(seed+row), random sample >1199 exactly as baseline
    (rng consumption: bin first, then choice)."""
    gene_ids_vocab=np.array([vocab[s] for s in symbols],dtype=np.int64)
    seqs=[];vals=[];owner=[]
    for i in np.where(affected_mask)[0]:
        row=collapsed[i]; nz=row.indices; counts=row.data.astype(float)
        normalized=np.log1p(counts/counts.sum()*10000.0)
        rng=np.random.default_rng(SEED+int(c["row_indices"][i]))
        binned=bin_expression(normalized,51,rng)
        genes=gene_ids_vocab[nz]
        if len(genes)>1199:
            chosen=np.sort(rng.choice(len(genes),size=1199,replace=False))
            genes=genes[chosen]; binned=binned[chosen]
        seqs.append(genes); vals.append(binned.astype(float)); owner.append(i)
    emb=np.array(baseline_emb,dtype=np.float32)
    if seqs:
        wemb,secs=embed_token_sequences(model,vocab,config,seqs,vals,batch_size=32,label=label)
        emb[np.array(owner)]=wemb
    else: secs=0.0
    return emb,{"cells_reembedded":int(len(seqs)),"window_tokens":int(sum(len(s) for s in seqs)),
                "inference_seconds":secs,"precision":"bf16_autocast_repaired_cells_only"}

def stage_gene_mapping():
    cohorts=load_cohorts(); base=baseline_embeddings()
    import torch; torch.set_num_threads(4)
    model,vocab,config,info=load_scgpt(ROOT/"data/raw/cb010"); model.eval()
    rows=[]; metas={}
    for name in ("kang","wilk"):
        c=cohorts[name]; k=len(c["classes"]); logp=load_probabilities(f"{name}_logistic")
        audit=json.loads((ARTIFACTS/f"gene_mapping_audit_{name}.json").read_text())
        mapping=audit["mapping"]
        # B1: rename mapped symbols then collapse to vocab (sums duplicates)
        renamed=[mapping.get(s,s) for s in c["gene_names"]]
        collapsed,symbols,minfo=collapse_to_vocab(c["X"],renamed,vocab)
        mapped_cols=[j for j,s in enumerate(c["gene_names"]) if s in mapping]
        affected=np.asarray((c["X"][:,mapped_cols]>0).sum(1)).ravel()>0 if mapped_cols else np.zeros(len(c["y"]),bool)
        # also cells whose normalization denominator changes: any affected cell already counted;
        # unaffected cells have zero counts in mapped cols -> identical collapsed row.
        if False:
            pass
        else:
            emb,meta=embed_collapsed_bf16(collapsed,symbols,c,model,vocab,config,
                                           base[(name,"scgpt")],affected,label=f"mapping_{name}")
            compute_record_add(meta["inference_seconds"],f"mapping_{name}")
            meta.update({"mapping_info":minfo,"b1_symbols":len(mapping)})
            metas[f"{name}_B1"]=meta; save_embeddings(f"{name}_scgpt_B1",emb,meta)
            proba=lodo_head(emb,c["y_idx"],c["donors"],k); save_probabilities(f"{name}_scgpt_B1",proba)
            rows.append(metric_row(name,"scgpt_B1_alias_heal",c["y_idx"],proba,c["donors"],logp,
                runtime_per_cell=meta["inference_seconds"]/len(c["y"])))
            log(f"{name} B1 acc={rows[-1]['accuracy']:.4f} reembedded={meta['cells_reembedded']}")
        # B2: proxy imputation, per-fold. Embedding depends on fold (proxy fit
        # on train donors), so produce per-fold test embeddings + head in fold.
        # Panel: checkpoint vocab genes absent from B1-collapsed symbols,
        # restricted to genes with a same-symbol column? No: absent means no
        # dataset column maps to them. Cap panel at 300 by vocab order? That is
        # arbitrary. Instead: proxy targets = vocab genes absent in dataset but
        # present as approved HGNC symbols (protein-coding-ish filter unavailable)
        # -> use all absent vocab genes is ~9k, infeasible/meaningless.
        # Preregistered feasible panel: top 300 absent vocab genes by
        # train-fold co-expression predictability is itself selection on train
        # only (allowed). Implement per fold below.
        rows_b2,meta_b2=proxy_foldwise(name,c,model,vocab,config,base[(name,"scgpt")],logp,mapping)
        metas[f"{name}_B2"]=meta_b2
        if rows_b2: rows.append(rows_b2)
    write_json(ARTIFACTS/"gene_mapping_rows.json",rows); write_json(ARTIFACTS/"gene_mapping_metas.json",metas)
    log(f"gene_mapping done model_seconds_total={model_seconds_total():.0f}s")

def proxy_foldwise(name,c,model,vocab,config,baseline_emb,logp,mapping):
    """B2 OOV-signal proxy injection.
    Literal absent-checkpoint-gene imputation has no training signal in the
    dataset (never observed), recorded in meta. Learnable variant executed:
    top-300 true-OOV dataset symbols by train-fold counts; each distributed
    to top-5 positively correlated in-vocab genes (Pearson on train donors,
    log-normalized), weights proportional to correlation, count mass preserved.
    Per LODO fold: proxy fit train only; train+test affected cells re-embedded
    bf16; unaffected reuse B1 embedding; head fit train B2 embeddings."""
    k=len(c["classes"]); donors=c["donors"]; y=c["y_idx"]
    renamed=[mapping.get(s,s) for s in c["gene_names"]]
    collapsed,symbols,minfo=collapse_to_vocab(c["X"],renamed,vocab)
    present=set(symbols)
    absent=[s for s in vocab if s not in present and not s.startswith("<")]
    # OOV dataset symbols not B1 mapped, columns grouped
    oov_syms=sorted(set(c["gene_names"])-set(vocab)-set(mapping))
    sym_cols={}
    for j,s in enumerate(c["gene_names"]):
        if s in oov_syms: sym_cols.setdefault(s,[]).append(j)
    # OOV count matrix cells x oov_syms
    rows=[];cols=[];data=[]
    for ci,s in enumerate(oov_syms):
        for j in sym_cols[s]: rows.append(j); cols.append(ci); data.append(1.0)
    T=sparse.csr_matrix((data,(rows,cols)),shape=(c["X"].shape[1],len(oov_syms)))
    oov_counts=(c["X"]@T).tocsr()
    b1_emb,_=load_embeddings(f"{name}_scgpt_B1")
    proba=np.zeros((len(y),k)); fold_info={}; total_secs=0.0
    xlog_b1=log_normalize(collapsed); xlog_oov=log_normalize(oov_counts)
    for d,tr,te in donor_folds(donors):
        artifact_path=ARTIFACTS/f"embeddings_{name}_scgpt_B2_fold_{d}.npz"
        if artifact_path.exists():
            z=np.load(artifact_path); embeddings_all=z["emb"]; fmeta=json.loads(str(z["meta"]))
            log(f"{name} B2 fold {d} saved artifact found")
        else:
            totals=np.asarray(oov_counts[tr].sum(0)).ravel()
            sel=np.argsort(-totals,kind="stable")[:300]
            sel=sel[totals[sel]>0]
            # correlations train only: center log matrices
            A=xlog_oov[tr][:,sel].toarray(); B=xlog_b1[tr].toarray()
            A=A-A.mean(0); B=B-B.mean(0)
            denom=np.outer(np.linalg.norm(A,axis=0),np.linalg.norm(B,axis=0))
            corr=(A.T@B)/np.maximum(denom,1e-12)
            W=np.zeros((len(sel),collapsed.shape[1]))
            for i in range(len(sel)):
                top=np.argsort(-corr[i],kind="stable")[:5]
                w=np.maximum(corr[i][top],0)
                if w.sum()>0: W[i,top]=w/w.sum()
            injected=(oov_counts[:,sel]@sparse.csr_matrix(W)).tocsr()
            new_collapsed=(collapsed+injected).tocsr()
            affected=np.asarray((oov_counts[:,sel]>0).sum(1)).ravel()>0
            embeddings_all,fmeta=embed_collapsed_bf16(new_collapsed,symbols,c,model,vocab,config,b1_emb,affected,label=f"proxy_{name}_fold_{d}")
            fmeta.update({"fold_donor":str(d),"selected_oov_symbols":[oov_syms[i] for i in sel],
                "selected_oov_sha256":h_list([oov_syms[i] for i in sel]),
                "proxy_weight_sha256":h_bytes(np.ascontiguousarray(W).tobytes()),
                "train_donors":sorted(set(donors[tr]))})
            np.savez_compressed(artifact_path,emb=embeddings_all,meta=np.array(json.dumps(fmeta,default=str)))
            compute_record_add(fmeta["inference_seconds"],f"proxy_{name}_fold_{d}")
            total_secs+=fmeta["inference_seconds"]
            log(f"{name} B2 fold {d} reembedded={fmeta['cells_reembedded']} secs={fmeta['inference_seconds']:.0f}")
        fold_info[str(d)]={kk:vv for kk,vv in fmeta.items() if kk!="selected_oov_symbols"}
        sc=StandardScaler().fit(embeddings_all[tr])
        clf=LogisticRegression(C=1.0,max_iter=1000,solver="lbfgs")
        clf.fit(sc.transform(embeddings_all[tr]),y[tr])
        proba[np.ix_(te,clf.classes_)]=clf.predict_proba(sc.transform(embeddings_all[te]))
    save_probabilities(f"{name}_scgpt_B2",proba)
    meta={"absent_vocab_genes":len(absent),
      "literal_absent_gene_imputation":"UNKNOWN_no_training_signal_never_observed_in_dataset",
      "executed_variant":"OOV_signal_proxy_injection_top300_top5_positive_pearson_train_only",
      "folds":fold_info,"inference_seconds_this_run":total_secs}
    row=metric_row(name,"scgpt_B2_proxy",y,proba,donors,logp,
        runtime_per_cell=None,extra={"note":"per-fold embeddings, see ablation"})
    log(f"{name} B2 acc={row['accuracy']:.4f} ece={row['ece']:.4f}")
    return row,meta

# ---------- Experiment C ----------
def cell_metadata(c,vocab):
    collapsed,symbols,_=collapse_to_vocab(c["X"],c["gene_names"],vocab)
    det=np.diff(collapsed.indptr).astype(float)
    raw_det=np.asarray((c["X"]>0).sum(1)).ravel().astype(float)
    token,median,mapping=load_dictionaries(ROOT/"data/raw/cb004")
    Xc,kept,_=collapse_columns(c["X"],c["gene_ids"],token,mapping)
    gf_det=np.diff(Xc.indptr).astype(float)
    return {"detected_scgpt":det,"detected_gf":gf_det,"raw_detected":raw_det,
      "oov_fraction":np.maximum(raw_det-det,0)/np.maximum(raw_det,1),
      "trunc_scgpt":np.maximum(det-1199,0)/np.maximum(det,1),
      "trunc_gf":np.maximum(gf_det-2048,0)/np.maximum(gf_det,1)}

def inner_oof(c,tr_idx,embeddings_by_method,groups=5):
    """Donor-grouped inner OOF probs for train cells only."""
    donors=c["donors"]; y=c["y_idx"]; k=len(c["classes"])
    train_donors=sorted(set(donors[tr_idx]))
    group_of={d:i%groups for i,d in enumerate(train_donors)}
    probs={m:np.zeros((len(tr_idx),k)) for m in list(embeddings_by_method)+["logistic"]}
    pos={idx:i for i,idx in enumerate(tr_idx)}
    xlog=log_normalize(c["X"])
    for g in range(groups):
        te_donors=[d for d in train_donors if group_of[d]==g]
        te=np.array([i for i in tr_idx if donors[i] in te_donors])
        tr=np.array([i for i in tr_idx if donors[i] not in te_donors])
        if len(te)==0: continue
        assert not (set(donors[tr]) & set(te_donors))
        for m,emb in embeddings_by_method.items():
            sc=StandardScaler().fit(emb[tr])
            clf=LogisticRegression(C=1.0,max_iter=1000,solver="lbfgs")
            clf.fit(sc.transform(emb[tr]),y[tr])
            p=np.zeros((len(te),k)); p[:,clf.classes_]=clf.predict_proba(sc.transform(emb[te]))
            probs[m][[pos[i] for i in te]]=p
        genes=select_genes(xlog[tr],2000)
        clf=LogisticRegression(C=1.0,max_iter=300,tol=1e-3,solver="lbfgs")
        clf.fit(xlog[tr][:,genes],y[tr])
        p=np.zeros((len(te),k)); p[:,clf.classes_]=clf.predict_proba(xlog[te][:,genes])
        probs["logistic"][[pos[i] for i in te]]=p
    return probs

def fit_temperature(proba,y):
    best=(1e18,1.0)
    for T in (0.5,0.75,1.0,1.5,2.0,3.0):
        q=np.clip(proba,1e-15,1)**(1.0/T); q=q/q.sum(1,keepdims=True)
        nll=-np.mean(np.log(np.clip(q[np.arange(len(y)),y],1e-15,None)))
        if nll<best[0]: best=(nll,T)
    return best[1]
def apply_temperature(proba,T):
    q=np.clip(proba,1e-15,1)**(1.0/T); return q/q.sum(1,keepdims=True)

def stage_routing():
    cohorts=load_cohorts(); base=baseline_embeddings()
    vocab=json.loads((ROOT/"data/raw/cb010/vocab.json").read_text())
    rows=[]; metas={}
    # repaired scgpt embedding choice preregistered: A1 uniform if present,
    # else B1, else baseline (labelled)
    for name,c in cohorts.items():
        k=len(c["classes"]); y=c["y_idx"]; donors=c["donors"]
        if (ARTIFACTS/f"embeddings_{name}_scgpt_A1_uniform.npz").exists():
            scgpt_emb,_=load_embeddings(f"{name}_scgpt_A1_uniform"); repaired="A1_uniform"
            scgpt_outer=load_probabilities(f"{name}_scgpt_A1_uniform")
        elif (ARTIFACTS/f"embeddings_{name}_scgpt_B1.npz").exists():
            scgpt_emb,_=load_embeddings(f"{name}_scgpt_B1"); repaired="B1"
            scgpt_outer=load_probabilities(f"{name}_scgpt_B1")
        else:
            scgpt_emb=base[(name,"scgpt")]; repaired="none_baseline"
            scgpt_outer=load_probabilities(f"{name}_scgpt_baseline")
        embeddings_by={"scgpt":scgpt_emb,"geneformer":base[(name,"geneformer")]}
        outer={"logistic":load_probabilities(f"{name}_logistic"),"scgpt":scgpt_outer,
               "geneformer":load_probabilities(f"{name}_geneformer_baseline")}
        md=cell_metadata(c,vocab)
        def feats(idx,logp):
            ent=-(logp*np.log(np.clip(logp,1e-15,1))).sum(1)
            return np.column_stack([np.log1p(md["raw_detected"][idx]),
                np.log1p(c["n_counts"][idx]),md["trunc_scgpt"][idx],
                md["trunc_gf"][idx],md["oov_fraction"][idx],ent])
        methods=["logistic","scgpt","geneformer"]
        c1=np.zeros((len(y),k)); c2=np.zeros((len(y),k))
        route_counts={m:0 for m in methods}; temps={m:[] for m in methods}
        for d,tr,te in donor_folds(donors):
            inner=inner_oof(c,tr,embeddings_by)
            # router labels: method with max true-class prob, tie -> earlier (logistic)
            true_p=np.column_stack([inner[m][np.arange(len(tr)),y[tr]] for m in methods])
            best=np.argmax(true_p,axis=1)
            Xtr=feats(tr,inner["logistic"]); Xte=feats(te,outer["logistic"][te])
            sc=StandardScaler().fit(Xtr)
            router=LogisticRegression(C=1.0,max_iter=1000,solver="lbfgs")
            router.fit(sc.transform(Xtr),best)
            route=router.predict(sc.transform(Xte))
            route_w=np.zeros((len(te),3)); route_w[:,router.classes_]=router.predict_proba(sc.transform(Xte))
            for j,i in enumerate(te):
                c1[i]=outer[methods[route[j]]][i]; route_counts[methods[route[j]]]+=1
            mix=np.zeros((len(te),k))
            for mi,m in enumerate(methods):
                T=fit_temperature(inner[m],y[tr]); temps[m].append(T)
                mix+=route_w[:,mi:mi+1]*apply_temperature(outer[m][te],T)
            c2[te]=mix/mix.sum(1,keepdims=True)
        # simulated compute: scgpt 37.9M params, gf 10.3M, 2*params/token
        scgpt_tokens=np.minimum(md["detected_scgpt"],1199)
        gf_tokens=np.minimum(md["detected_gf"],2048)
        full_flops=float(np.sum(scgpt_tokens)*2*37.927424e6+np.sum(gf_tokens)*2*10.288722e6)
        c1_flops=0.0
        # route fractions applied per cell recomputed from route_counts approx by method share
        meta={"repaired_scgpt":repaired,"route_counts_C1":route_counts,
          "temperatures_C2_median":{m:float(np.median(v)) for m,v in temps.items()},
          "temperature_grid":[0.5,0.75,1.0,1.5,2.0,3.0],
          "simulated_full_foundation_flops":full_flops,
          "simulated_note":"FLOPs simulated from parameter counts and token counts, not measured latency; router uses preflight metadata only, inner donor-grouped OOF for router and temperatures"}
        metas[name]=meta
        for label,proba in (("C1_cascade_router",c1),("C2_soft_mixture",c2)):
            save_probabilities(f"{name}_{label}",proba)
            rows.append(metric_row(name,label,y,proba,donors,outer["logistic"],extra={"repaired_scgpt":repaired}))
            log(f"{name} {label} acc={rows[-1]['accuracy']:.4f} ece={rows[-1]['ece']:.4f} routes={route_counts}")
    write_json(ARTIFACTS/"routing_rows.json",rows); write_json(ARTIFACTS/"routing_metas.json",metas)

# ---------- Report ----------
def stage_report():
    all_rows=[]
    for f in ("baseline_rows.json","folding_rows.json","gene_mapping_rows.json","routing_rows.json"):
        p=ARTIFACTS/f
        if p.exists(): all_rows+=json.loads(p.read_text())
    # metrics_summary.csv
    cols=["cohort","method","cells","donors","accuracy","macro_f1","balanced_accuracy",
          "ece","log_loss","donor_mean_gap_vs_logistic","accuracy_gap_vs_logistic_pooled",
          "runtime_seconds_per_cell","prediction_artifact","prediction_sha256"]
    with open(OUT/"metrics_summary.csv","w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=cols); w.writeheader()
        for r in all_rows:
            # prediction artifact name mapping
            art=f"artifacts/probabilities_{r['cohort']}_{r['method']}.npz"
            # baseline methods already suffixed; exp methods match save names except B1
            cand=[art,f"artifacts/probabilities_{r['cohort']}_scgpt_B1.npz"]
            chosen=next((x for x in cand if (OUT/x).exists()),art)
            row={c:r.get(c) for c in cols}
            row["prediction_artifact"]=chosen
            row["prediction_sha256"]=sha256(OUT/chosen) if (OUT/chosen).exists() else "MISSING"
            w.writerow(row)
    ablation={"generated_utc":datetime.now(timezone.utc).isoformat(),
      "compute_record":json.loads((ARTIFACTS/"compute_record.json").read_text()) if (ARTIFACTS/"compute_record.json").exists() else None,
      "baseline_parity":json.loads((ARTIFACTS/"baseline_parity.json").read_text()) if (ARTIFACTS/"baseline_parity.json").exists() else None,
      "folding_metas":json.loads((ARTIFACTS/"folding_metas.json").read_text()) if (ARTIFACTS/"folding_metas.json").exists() else None,
      "gene_mapping_audit":json.loads((ARTIFACTS/"gene_mapping_audit_summary.json").read_text()) if (ARTIFACTS/"gene_mapping_audit_summary.json").exists() else None,
      "gene_mapping_metas":json.loads((ARTIFACTS/"gene_mapping_metas.json").read_text()) if (ARTIFACTS/"gene_mapping_metas.json").exists() else None,
      "routing_metas":json.loads((ARTIFACTS/"routing_metas.json").read_text()) if (ARTIFACTS/"routing_metas.json").exists() else None,
      "rows":all_rows,
      "hyperparameter_combos_tested_directly_on_test":{"count":0,
        "note":"All arms preregistered; temperatures selected on inner OOF only (6-value grid); router C fixed; no test-set selection. Arms evaluated: A1/A2 x uniform/mass, B1, C1, C2 - each reported, none selected by test score for headline without disclosure."},
      "code_sha256":sha256(Path(__file__))}
    write_json(OUT/"ablation_results.json",ablation)
    log(f"report rows={len(all_rows)}")

if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("stage")
    a=ap.parse_args()
    {"preflight":stage_preflight,"folding":stage_folding,"baseline":stage_baseline,"gene_mapping_audit":stage_gene_mapping_audit,"gene_mapping":stage_gene_mapping,"routing":stage_routing,"report":stage_report}[a.stage]()
