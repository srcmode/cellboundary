import hashlib, io, json, os, re, stat, tarfile, urllib.request
from pathlib import Path
import h5py, numpy as np, pandas as pd
from scipy import sparse
from scipy.io import mmread

RAW_URL="https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"
RAW_FALLBACKS=["https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz","https://s3-us-west-2.amazonaws.com/10x.files/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz"]
LABEL_URL="https://cellxgene-example-data.czi.technology/pbmc3k.h5ad"
LABEL_FALLBACKS=["https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad","https://figshare.com/ndownloader/files/40067737"]

def sha256(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    return h.hexdigest()

PBMC3K_RAW_SHA256 = "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5"
PBMC3K_LABEL_SHA256 = "0db367b991dd95809732b218539ede489bea99113807f62ebd7ccc970025fe38"
# Caps sit above the recorded file sizes in the experiment
# manifests. A larger body is a different file, not this dataset.
PBMC3K_RAW_MAX_BYTES = 32 * 1024 * 1024
PBMC3K_LABEL_MAX_BYTES = 64 * 1024 * 1024
_MAX_TAR_MEMBER_BYTES = 512 * 1024 * 1024


def _check_pin_and_cap(expected_sha256, max_bytes):
    if expected_sha256 is not None and not re.fullmatch(
            r"[0-9a-f]{64}", expected_sha256):
        raise ValueError("expected_sha256 must be 64 lower case hex characters")
    if max_bytes is not None and (
            isinstance(max_bytes, bool) or not isinstance(max_bytes, int)
            or max_bytes <= 0):
        raise ValueError("max_bytes must be a positive integer")


def download(url, path, fallbacks=(), expected_sha256=None, max_bytes=None):
    """Download one research file, refusing changed or oversized bytes.

    A cached file is only trusted when it is a regular file within
    the size cap and, where a pin is supplied, its hash matches the
    pin. A mismatch fails closed instead of trusting non empty
    bytes. Downloaded bytes are streamed to a part file, hashed
    while streaming, and renamed only after the body is complete,
    within the cap, and matching the pin. A fallback may still
    supply the pinned bytes after a primary mismatch.
    """
    _check_pin_and_cap(expected_sha256, max_bytes)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() or path.is_symlink():
        if path.is_symlink() or not path.is_file():
            raise RuntimeError(f"cached download is not a regular file: {path.name}")
        size = path.stat().st_size
        if size > 0:
            if max_bytes is not None and size > max_bytes:
                raise RuntimeError(
                    f"cached file {path.name} is {size} bytes, above the "
                    f"{max_bytes} byte cap. Refusing to trust it.")
            if expected_sha256 is not None and sha256(path) != expected_sha256:
                raise RuntimeError(
                    f"cached file {path.name} does not match the pinned "
                    "SHA-256. Refusing to trust it. Remove it and "
                    "download again from the recorded source.")
            sidecar = path.with_suffix(path.suffix + ".url")
            recorded = ""
            if sidecar.is_file() and not sidecar.is_symlink():
                with open(sidecar, "rb") as handle:
                    recorded = handle.read(4097).decode(
                        "utf-8", "replace").strip()
                if len(recorded) > 4096:
                    recorded = ""
            download.last_url = recorded or url
            return path
    part = path.with_name(path.name + ".part")
    errors = []
    for candidate in (url, *fallbacks):
        try:
            request = urllib.request.Request(
                candidate,
                headers={"User-Agent": "CellBoundary research downloader"})
            written = 0
            digest = hashlib.sha256()
            with urllib.request.urlopen(request, timeout=120) as response, \
                    open(part, "wb") as handle:
                expected_length = response.headers.get("Content-Length")
                try:
                    expected_bytes = (
                        int(expected_length)
                        if expected_length is not None else None)
                except (TypeError, ValueError):
                    expected_bytes = None
                if max_bytes is not None and expected_bytes is not None \
                        and expected_bytes > max_bytes:
                    raise IOError(
                        f"body of {expected_bytes} bytes exceeds the "
                        f"{max_bytes} byte cap")
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    written += len(chunk)
                    if max_bytes is not None and written > max_bytes:
                        raise IOError(
                            f"body exceeds the {max_bytes} byte cap")
                    digest.update(chunk)
                    handle.write(chunk)
            if written == 0:
                raise IOError("empty response body")
            if expected_bytes is not None and written != expected_bytes:
                raise IOError(
                    f"truncated body {written} of {expected_bytes} bytes")
            if expected_sha256 is not None \
                    and digest.hexdigest() != expected_sha256:
                raise IOError(
                    "SHA-256 does not match the pinned digest. "
                    "Refusing the downloaded bytes.")
            os.replace(part, path)
            download.last_url = candidate
            sidecar = path.with_suffix(path.suffix + ".url")
            sidecar_part = sidecar.with_name(sidecar.name + ".part")
            sidecar_part.write_text(candidate + "\n")
            os.replace(sidecar_part, sidecar)
            return path
        except Exception as error:
            errors.append(f"{candidate}: {error}")
            part.unlink(missing_ok=True)
    raise RuntimeError("Download failed: " + " | ".join(errors))


def read_tar_member_bounded(tar_file, name, max_bytes=_MAX_TAR_MEMBER_BYTES):
    """Read one tar member with its uncompressed size capped first."""
    info = tar_file.getmember(name)
    if not info.isfile():
        raise ValueError(f"{name} is not a regular file member")
    if info.size < 0 or info.size > max_bytes:
        raise ValueError(
            f"tar member {name} is {info.size} bytes, above the "
            f"{max_bytes} byte cap")
    stream = tar_file.extractfile(info)
    if stream is None:
        raise ValueError(f"Expected readable file member {name}")
    data = stream.read(max_bytes + 1)
    if len(data) > max_bytes or len(data) != info.size:
        raise ValueError(f"tar member {name} size does not match its header")
    return data

def _require_unique_nonblank(values,name):
    values=list(values)
    if not values: raise ValueError(f"{name} must not be empty")
    if any(not isinstance(v,str) or not v.strip() for v in values):
        raise ValueError(f"{name} must contain only non blank strings")
    if len(set(values))!=len(values):
        raise ValueError(f"{name} must be unique")
    return values

def _decode_categories(categories,codes):
    cats=_require_unique_nonblank([str(c) for c in categories],"label categories")
    arr=np.asarray(codes)
    if arr.ndim!=1: raise ValueError("label codes must be one dimensional")
    if arr.dtype==bool or not np.issubdtype(arr.dtype,np.integer):
        raise ValueError("label codes must be integers")
    if arr.size and (int(arr.min())<0 or int(arr.max())>=len(cats)):
        raise ValueError("label codes out of range for categories")
    return np.array([cats[int(c)] for c in arr])

def _require_valid_counts(matrix):
    values=np.asarray(matrix.data)
    if values.size and (not np.isfinite(values).all() or bool((values<0).any())):
        raise ValueError("count matrix must contain only finite non negative values")

def load_pbmc3k(data_dir):
    data_dir=Path(data_dir)
    raw=download(RAW_URL,data_dir/"pbmc3k_filtered_gene_bc_matrices.tar.gz",RAW_FALLBACKS,expected_sha256=PBMC3K_RAW_SHA256,max_bytes=PBMC3K_RAW_MAX_BYTES); raw_url_used=getattr(download,"last_url",RAW_URL)
    labels_file=download(LABEL_URL,data_dir/"pbmc3k_cellxgene_example.h5ad",LABEL_FALLBACKS,expected_sha256=PBMC3K_LABEL_SHA256,max_bytes=PBMC3K_LABEL_MAX_BYTES); label_url_used=getattr(download,"last_url",LABEL_URL)
    with tarfile.open(raw,"r:gz") as tf:
        names=tf.getnames()
        def member(suffix):
            hits=[n for n in names if n.endswith(suffix)]
            if len(hits)!=1: raise ValueError(f"Expected one {suffix}, found {hits}")
            return read_tar_member_bounded(tf, hits[0])
        matrix=mmread(io.BytesIO(member("matrix.mtx"))).tocsr().T.tocsr()  # cells x genes
        barcodes=[x.decode().strip() for x in member("barcodes.tsv").splitlines() if x.strip()]
        gene_rows=[x.decode().strip().split("\t") for x in member("genes.tsv").splitlines() if x.strip()]
    gene_ids=[r[0] for r in gene_rows]; gene_names=[r[1] if len(r)>1 else r[0] for r in gene_rows]
    _require_unique_nonblank(barcodes,"raw barcodes")
    _require_unique_nonblank(gene_ids,"gene ids")
    if any(not name.strip() for name in gene_names): raise ValueError("gene names must not be blank")
    _require_valid_counts(matrix)
    if matrix.shape!=(len(barcodes),len(gene_names)): raise ValueError(f"Matrix/barcode/gene mismatch {matrix.shape} {len(barcodes)} {len(gene_names)}")
    with h5py.File(labels_file,"r") as h:
        def decode(arr): return [x.decode() if isinstance(x,bytes) else str(x) for x in arr]
        obs=h["obs"]
        if isinstance(obs,h5py.Dataset) and obs.dtype.names:
            # Legacy AnnData structured-array layout used by CELLxGENE example.
            arr=obs[:]; label_barcodes=decode(arr["index"])
            cats=decode(h["uns/louvain_categories"][:]); labels=_decode_categories(cats,arr["louvain"])
            obs_cols={k:np.asarray(arr[k]) for k in arr.dtype.names if k not in ("index","louvain")}
        else:
            if "_index" in obs: label_barcodes=decode(obs["_index"][:])
            elif "index" in obs: label_barcodes=decode(obs["index"][:])
            else: raise KeyError(f"No obs index; keys={list(obs.keys())}")
            lou=obs["louvain"]
            if isinstance(lou,h5py.Group):
                cats=decode(lou["categories"][:]); labels=_decode_categories(cats,lou["codes"][:])
            else:
                labels=np.array(decode(lou[:]))
                if labels.ndim!=1 or any(not str(x).strip() for x in labels):
                    raise ValueError("labels must be one dimensional and non blank")
            obs_cols={k:np.asarray(obs[k][:]) for k in obs.keys() if isinstance(obs[k],h5py.Dataset) and obs[k].shape==(len(label_barcodes),)}
    _require_unique_nonblank(label_barcodes,"label barcodes")
    if len(labels)!=len(label_barcodes):
        raise ValueError("label count does not match label barcodes")
    pos={b:i for i,b in enumerate(barcodes)}
    keep=[i for i,b in enumerate(label_barcodes) if b in pos]
    if not keep: raise ValueError("no labelled barcodes match the raw matrix")
    rows=[pos[label_barcodes[i]] for i in keep]
    X=matrix[rows].tocsr(); y=labels[keep]; kept_barcodes=[label_barcodes[i] for i in keep]
    meta=pd.DataFrame({"barcode":kept_barcodes,"label":y})
    for k,v in obs_cols.items():
        if k not in ("_index","index","louvain"):
            try: meta[k]=v[keep]
            except Exception: pass
    meta["n_counts_raw"]=np.asarray(X.sum(1)).ravel()
    meta["n_genes_raw"]=(X>0).sum(1).A1 if hasattr((X>0).sum(1),"A1") else np.asarray((X>0).sum(1)).ravel()
    manifest={"raw_url":raw_url_used,"raw_primary_url":RAW_URL,"raw_fallback_urls":RAW_FALLBACKS,"label_url":label_url_used,"label_primary_url":LABEL_URL,"label_fallback_urls":LABEL_FALLBACKS,"raw_file":raw.name,"label_file":labels_file.name,
      "raw_sha256":sha256(raw),"label_sha256":sha256(labels_file),"raw_bytes":raw.stat().st_size,"label_bytes":labels_file.stat().st_size,
      "raw_cells":len(barcodes),"raw_genes":len(gene_names),"labelled_cells_in_h5ad":len(label_barcodes),"matched_cells":len(keep),
      "label_counts":pd.Series(y).value_counts().sort_index().to_dict()}
    return X,y,meta,gene_names,gene_ids,manifest
