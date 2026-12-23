import numpy as np
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from .metrics import classification_metrics

def log_normalize(X,target=10000.0):
    if not np.isfinite(target) or target<=0:
        raise ValueError(f"target must be a positive finite number; got {target!r}")
    X=X.tocsr().astype(np.float64)
    if X.data.size and (not np.all(np.isfinite(X.data)) or np.any(X.data<0)):
        raise ValueError("counts must be finite and non-negative")
    totals=np.asarray(X.sum(1)).ravel(); totals[totals==0]=1
    Xn=sparse.diags(target/totals)@X
    Xn.data=np.log1p(Xn.data)
    return Xn.tocsr()

def select_genes(Xlog_train,top_genes):
    if int(top_genes)!=top_genes or top_genes<1:
        raise ValueError(f"top_genes must be a positive integer; got {top_genes!r}")
    detected=np.asarray((Xlog_train>0).sum(0)).ravel()
    mean=np.asarray(Xlog_train.mean(0)).ravel(); mean_sq=np.asarray(Xlog_train.multiply(Xlog_train).mean(0)).ravel()
    var=np.maximum(mean_sq-mean**2,0); var[detected<3]=-1
    return np.argsort(-var,kind="stable")[:min(top_genes,Xlog_train.shape[1])]

def centroid_proba(Xtr,ytr,Xte,classes):
    ytr=np.asarray(ytr); classes=list(classes)
    if not classes or len(set(classes))!=len(classes):
        raise ValueError("classes must be non-empty and unique")
    if Xtr.ndim!=2 or Xte.ndim!=2 or Xtr.shape[1]!=Xte.shape[1]:
        raise ValueError(f"train and test features must be 2D with matching width; got {Xtr.shape} and {Xte.shape}")
    if ytr.ndim!=1 or len(ytr)!=Xtr.shape[0]:
        raise ValueError(f"ytr must be 1D with one label per training row; got {ytr.shape} for {Xtr.shape[0]} rows")
    for name,X in (("Xtr",Xtr),("Xte",Xte)):
        values=X.data if sparse.issparse(X) else np.asarray(X)
        if values.size and not np.all(np.isfinite(values)):
            raise ValueError(f"{name} must contain only finite values")
    cents=[]
    for c in classes:
        rows=Xtr[ytr==c]
        if rows.shape[0]==0:
            raise ValueError(f"class {c!r} has no training rows; centroid would be undefined")
        m=rows.mean(0); cents.append(np.asarray(m).ravel())
    C=np.vstack(cents); C=C/np.maximum(np.linalg.norm(C,axis=1,keepdims=True),1e-12)
    Xn=Xte.toarray() if sparse.issparse(Xte) else np.asarray(Xte)
    Xn=Xn/np.maximum(np.linalg.norm(Xn,axis=1,keepdims=True),1e-12)
    sim=Xn@C.T; sim=(sim-sim.max(1,keepdims=True))*10.0; p=np.exp(sim); return p/p.sum(1,keepdims=True)

def downsample_counts(X,fraction,rng):
    if not np.isfinite(fraction) or fraction<0 or fraction>1:
        raise ValueError(f"fraction must be between 0 and 1 inclusive; got {fraction!r}")
    if fraction==1: return X.tocsr()
    Y=X.tocsr().copy(); Y.data=rng.binomial(np.rint(Y.data).astype(int),fraction).astype(float); Y.eliminate_zeros(); return Y

def _config_int(config,name,minimum):
    value=config[name]
    if isinstance(value,bool) or not isinstance(value,(int,np.integer)) or value<minimum:
        raise ValueError(f"{name} must be an integer of at least {minimum}; got {value!r}")
    return int(value)

def _validate_run_cv(X,y,config):
    if not isinstance(config,dict):
        raise ValueError("config must be a dict")
    required=("seed","repeats","n_splits","top_genes","logistic_C","downsample_fractions","panel_sizes")
    missing=[name for name in required if name not in config]
    if missing:
        raise ValueError(f"config is missing keys {missing}")
    if not sparse.issparse(X) or X.ndim!=2 or X.shape[0]==0 or X.shape[1]==0:
        raise ValueError("X must be a non empty 2D sparse count matrix")
    y=np.asarray(y)
    if y.ndim!=1 or len(y)!=X.shape[0]:
        raise ValueError(f"y must be 1D with one label per row of X; got {y.shape} for {X.shape[0]} rows")
    classes,counts=np.unique(y,return_counts=True)
    if len(classes)<2:
        raise ValueError("y must contain at least two classes")
    seed=_config_int(config,"seed",0); repeats=_config_int(config,"repeats",1)
    n_splits=_config_int(config,"n_splits",2); top_genes=_config_int(config,"top_genes",1)
    if top_genes>X.shape[1]:
        raise ValueError(f"top_genes {top_genes} exceeds the {X.shape[1]} genes in X and would be silently truncated")
    if n_splits>counts.min():
        raise ValueError(f"n_splits {n_splits} exceeds the smallest class count {counts.min()} so stratified folds cannot hold every class")
    logistic_C=config["logistic_C"]
    if isinstance(logistic_C,bool) or not isinstance(logistic_C,(int,float,np.integer,np.floating)) or not np.isfinite(logistic_C) or logistic_C<=0:
        raise ValueError(f"logistic_C must be finite and positive; got {logistic_C!r}")
    fractions=config["downsample_fractions"]; panels=config["panel_sizes"]
    if isinstance(fractions,(str,bytes)) or not isinstance(fractions,(list,tuple)):
        raise ValueError("downsample_fractions must be a list or tuple of fractions")
    clean_fractions=[]
    for fraction in fractions:
        if isinstance(fraction,bool) or not isinstance(fraction,(int,float,np.integer,np.floating)) or not np.isfinite(fraction) or fraction<0 or fraction>1:
            raise ValueError(f"downsample fractions must be finite and between 0 and 1; got {fraction!r}")
        clean_fractions.append(float(fraction))
    if len(set(clean_fractions))!=len(clean_fractions):
        raise ValueError("downsample_fractions must not contain duplicates which would overwrite each other in the results")
    if isinstance(panels,(str,bytes)) or not isinstance(panels,(list,tuple)):
        raise ValueError("panel_sizes must be a list or tuple of positive integers")
    clean_panels=[]
    for panel in panels:
        if isinstance(panel,bool) or not isinstance(panel,(int,np.integer)) or panel<1:
            raise ValueError(f"panel sizes must be positive integers; got {panel!r}")
        if panel>top_genes:
            raise ValueError(f"panel size {panel} exceeds top_genes {top_genes} and would be silently truncated while keeping its label")
        clean_panels.append(int(panel))
    if len(set(clean_panels))!=len(clean_panels):
        raise ValueError("panel_sizes must not contain duplicates which would overwrite each other in the results")
    clean=dict(config,seed=seed,repeats=repeats,n_splits=n_splits,top_genes=top_genes,
               logistic_C=float(logistic_C),downsample_fractions=clean_fractions,panel_sizes=clean_panels)
    return y,classes,clean

def run_cv(X,y,config):
    y,classes,config=_validate_run_cv(X,y,config)
    y_idx=np.searchsorted(classes,y); rng=np.random.default_rng(config["seed"])
    results={}; oof={}; repeat_metrics=[]; Xlog=log_normalize(X)
    # Primary OOF is repeat 0; repeats quantify split stability.
    for rep in range(config["repeats"]):
        skf=StratifiedKFold(config["n_splits"],shuffle=True,random_state=config["seed"]+rep)
        proba=np.zeros((len(y),len(classes))); cent=np.zeros_like(proba)
        stress={str(f):np.zeros_like(proba) for f in config["downsample_fractions"]}
        panels={str(p):np.zeros_like(proba) for p in config["panel_sizes"]}
        for fold,(tr,te) in enumerate(skf.split(X,y_idx)):
            genes=select_genes(Xlog[tr],config["top_genes"])
            clf=LogisticRegression(C=config["logistic_C"],max_iter=300,tol=1e-3,solver="lbfgs")
            clf.fit(Xlog[tr][:,genes],y_idx[tr]); proba[te]=clf.predict_proba(Xlog[te][:,genes])
            if rep==0: cent[te]=centroid_proba(Xlog[tr][:,genes],y_idx[tr],Xlog[te][:,genes],list(range(len(classes))))
            for f in (config["downsample_fractions"] if rep==0 else []):
                Xs=downsample_counts(X[te],f,np.random.default_rng(config["seed"]+1000*rep+100*fold+int(f*100)))
                stress[str(f)][te]=clf.predict_proba(log_normalize(Xs)[:,genes])
            for p in (config["panel_sizes"] if rep==0 else []):
                g=genes[:p]; m=LogisticRegression(C=config["logistic_C"],max_iter=300,tol=1e-3,solver="lbfgs")
                m.fit(Xlog[tr][:,g],y_idx[tr]); panels[str(p)][te]=m.predict_proba(Xlog[te][:,g])
        repeat_metrics.append(classification_metrics(y_idx,proba))
        if rep==0:
            oof={"logistic":proba,"centroid":cent,"stress":stress,"panels":panels}
    results["logistic_repeat_metrics"]=repeat_metrics
    results["logistic_oof"]=classification_metrics(y_idx,oof["logistic"])
    results["centroid_oof"]=classification_metrics(y_idx,oof["centroid"])
    results["downsampling_oof"]={k:classification_metrics(y_idx,v) for k,v in oof["stress"].items()}
    results["panel_oof"]={k:classification_metrics(y_idx,v) for k,v in oof["panels"].items()}
    return classes,y_idx,oof,results
