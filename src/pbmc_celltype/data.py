"""Download and load the two public datasets used in the project.

* PBMC 3k (10x Genomics, Chromium v1): training data.
* pbmcsca (Ding et al. 2020, Nature Biotechnology): the same kind of cells
  measured with 7 different technologies, with the authors' cell-type labels.
  Used only for testing.
"""
from __future__ import annotations

import tarfile
import urllib.request
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

PBMC3K_URL = (
    "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/"
    "pbmc3k_filtered_gene_bc_matrices.tar.gz"
)
PBMC10K_URL = (
    "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/"
    "pbmc_10k_v3_filtered_feature_bc_matrix.h5"
)
PBMCSCA_URL = "https://seurat.nygenome.org/src/contrib/pbmcsca.SeuratData_3.0.0.tar.gz"

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


def _download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        print(f"downloading {url}")
        tmp = dest.with_suffix(dest.suffix + ".part")
        # The 10x server refuses Python's default user agent.
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; pbmc-celltype)"})
        with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
        tmp.rename(dest)
    return dest


def _safe_extract(tar_path: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tar_path) as tf:
        tf.extractall(out_dir, filter="data")


def load_pbmc3k(data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Raw counts of the 10x PBMC 3k sample (2,700 cells)."""
    tar_path = _download(PBMC3K_URL, data_dir / "pbmc3k.tar.gz")
    mtx_dir = data_dir / "pbmc3k" / "filtered_gene_bc_matrices" / "hg19"
    if not mtx_dir.exists():
        _safe_extract(tar_path, data_dir / "pbmc3k")
    adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols")
    adata.var_names_make_unique()
    return adata


def load_pbmc10k(data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Raw counts of the 10x PBMC 10k sample (Chromium v3, ~11,800 cells)."""
    path = _download(PBMC10K_URL, data_dir / "pbmc10k_v3.h5")
    adata = sc.read_10x_h5(path)
    adata.var_names_make_unique()
    return adata


def _dgc_to_csr(m) -> sp.csr_matrix:
    """Convert an R dgCMatrix (genes x cells) read by `rdata` to cells x genes CSR."""
    n_rows, n_cols = (int(v) for v in m.Dim)
    csc = sp.csc_matrix(
        (np.asarray(m.x, dtype=np.float32), np.asarray(m.i), np.asarray(m.p)),
        shape=(n_rows, n_cols),
    )
    return csc.T.tocsr()


def load_pbmcsca(data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Ding et al. multi-technology PBMC benchmark with the authors' labels.

    The first call converts the R data package to `data/pbmcsca.h5ad`;
    later calls read that file.
    """
    h5ad = data_dir / "pbmcsca.h5ad"
    if h5ad.exists():
        return ad.read_h5ad(h5ad)

    import rdata  # only needed for the one-time conversion

    tar_path = _download(PBMCSCA_URL, data_dir / "pbmcsca.SeuratData_3.0.0.tar.gz")
    rda = data_dir / "pbmcsca" / "pbmcsca.SeuratData" / "data" / "pbmcsca.rda"
    if not rda.exists():
        _safe_extract(tar_path, data_dir / "pbmcsca")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = rdata.conversion.convert(rdata.parser.parse_file(rda))["pbmcsca"]
    counts = obj.assays["RNA"].counts
    genes = [str(g) for g in counts.Dimnames[0]]
    cells = [str(c) for c in counts.Dimnames[1]]
    meta = obj.__dict__["meta.data"].copy()
    meta.index = meta.index.astype(str)
    meta.columns = [str(c) for c in meta.columns]
    meta = meta.loc[cells, ["CellType", "Method", "Experiment", "nGene", "nUMI"]]
    for col in ("CellType", "Method", "Experiment"):
        meta[col] = meta[col].astype(str).astype("category")
    adata = ad.AnnData(X=_dgc_to_csr(counts), obs=meta, var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    adata.write_h5ad(h5ad, compression="gzip")
    return adata
