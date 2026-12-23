#!/usr/bin/env python3
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from cellboundary.data import load_pbmc3k
if __name__=="__main__":
    root=Path(__file__).resolve().parents[1]
    X,y,meta,genes,ids,manifest=load_pbmc3k(root/"data/raw")
    print(json.dumps(manifest,indent=2))
    print(X.shape, sorted(set(y)))
