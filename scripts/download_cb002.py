#!/usr/bin/env python3
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellboundary.kang import load_kang_control
if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    X, y, meta, names, ids, manifest = load_kang_control(root / "data/raw/cb002")
    print(json.dumps(manifest, indent=2))
    print(X.shape, sorted(set(y)), sorted(set(meta["donor"])))
