import numpy as np
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score, log_loss, roc_auc_score, average_precision_score

def _validate(y, proba):
    """Return (y, proba) as arrays, rejecting inputs that would otherwise
    produce plausible but meaningless metric values instead of an error."""
    proba = np.asarray(proba, dtype=float)
    if proba.ndim != 2 or proba.shape[0] == 0 or proba.shape[1] == 0:
        raise ValueError(f"probabilities must be a non empty 2D array; shape={proba.shape}")
    if not np.all(np.isfinite(proba)):
        raise ValueError("probabilities must be finite")
    if proba.min() < -1e-6 or proba.max() > 1 + 1e-6:
        raise ValueError(f"probabilities must lie in [0, 1]; range={proba.min()}-{proba.max()}")
    if not np.allclose(proba.sum(1), 1.0, atol=1e-6):
        raise ValueError(f"Probability rows must sum to 1; shape={proba.shape} row-sum range={proba.sum(1).min()}-{proba.sum(1).max()}")
    y = np.asarray(y)
    if y.ndim != 1 or len(y) != proba.shape[0]:
        raise ValueError(f"labels must be 1D with one entry per probability row; labels shape={y.shape} probabilities shape={proba.shape}")
    if y.dtype == bool or not np.all(np.isfinite(y.astype(float))) or not np.all(y == np.floor(y.astype(float))):
        raise ValueError("labels must be integer class indices")
    y = y.astype(int)
    if y.min() < 0 or y.max() >= proba.shape[1]:
        raise ValueError(f"labels must lie in [0, {proba.shape[1]}); range={y.min()}-{y.max()}")
    return y, proba

def expected_calibration_error(y, proba, bins=10):
    if isinstance(bins, bool) or not isinstance(bins, (int, np.integer)) or bins < 1:
        raise ValueError(f"bins must be a positive integer; got {bins!r}")
    y, proba = _validate(y, proba)
    conf=proba.max(1); pred=proba.argmax(1); correct=(pred==y).astype(float)
    edges=np.linspace(0,1,bins+1); ece=0.0; rows=[]
    for i in range(bins):
        m=(conf>edges[i])&(conf<=edges[i+1]) if i else (conf>=edges[i])&(conf<=edges[i+1])
        if m.sum():
            gap=abs(correct[m].mean()-conf[m].mean()); ece += m.mean()*gap
            rows.append({"bin":i,"n":int(m.sum()),"mean_confidence":float(conf[m].mean()),"accuracy":float(correct[m].mean())})
    return float(ece), rows

def multiclass_brier(y, proba):
    y, proba = _validate(y, proba)
    one=np.eye(proba.shape[1])[y]
    return float(np.mean(np.sum((proba-one)**2,axis=1)))

def classification_metrics(y, proba):
    y, proba = _validate(y, proba)
    pred=proba.argmax(1); conf=proba.max(1); entropy=-(proba*np.log(np.clip(proba,1e-15,1))).sum(1)
    error=(pred!=y).astype(int)
    ece,cal=expected_calibration_error(y,proba)
    out={"accuracy":float(accuracy_score(y,pred)),"balanced_accuracy":float(balanced_accuracy_score(y,pred)),
    "macro_f1":float(f1_score(y,pred,average="macro",zero_division=0)),
    "log_loss":float(log_loss(y,proba,labels=list(range(proba.shape[1])))),
    "brier":multiclass_brier(y,proba),"ece":ece,"mean_confidence":float(conf.mean()),
    "mean_entropy":float(entropy.mean()),"calibration_bins":cal}
    if len(np.unique(error))==2:
        out["error_detection_auroc_confidence"]=float(roc_auc_score(error,-conf))
        out["error_detection_auprc_confidence"]=float(average_precision_score(error,-conf))
        out["error_detection_auroc_entropy"]=float(roc_auc_score(error,entropy))
    for coverage in (0.5,0.8,0.9,0.95):
        k=max(1,int(round(coverage*len(y)))); idx=np.argsort(-conf)[:k]
        out[f"selective_accuracy_at_{coverage:.2f}_coverage"]=float((pred[idx]==y[idx]).mean())
    return out
