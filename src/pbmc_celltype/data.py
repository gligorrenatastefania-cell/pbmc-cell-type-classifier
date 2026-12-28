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


# Extra 10x Genomics PBMC samples used to study the effect of more donors/samples.
EXTRA_10X = {
    "pbmc6k_v1": "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc6k/pbmc6k_filtered_gene_bc_matrices.tar.gz",
    "pbmc8k_v2": "https://cf.10xgenomics.com/samples/cell-exp/2.1.0/pbmc8k/pbmc8k_filtered_gene_bc_matrices.tar.gz",
    "pbmc5k_v3": "https://cf.10xgenomics.com/samples/cell-exp/3.0.2/5k_pbmc_v3/5k_pbmc_v3_filtered_feature_bc_matrix.h5",
}


def load_10x_sample(name: str, data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Raw counts of one of the extra 10x PBMC samples in EXTRA_10X."""
    url = EXTRA_10X[name]
    if url.endswith(".h5"):
        adata = sc.read_10x_h5(_download(url, data_dir / f"{name}.h5"))
    else:
        tar_path = _download(url, data_dir / f"{name}.tar.gz")
        out = data_dir / name
        if not out.exists():
            _safe_extract(tar_path, out)
        mtx_dir = next(p.parent for p in out.rglob("matrix.mtx"))
        adata = sc.read_10x_mtx(mtx_dir, var_names="gene_symbols")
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


def _load_seuratdata(package: str, version: str, meta_cols: list[str],
                     data_dir: Path) -> ad.AnnData:
    """Convert a SeuratData R package (Seurat v3 object) to AnnData, once."""
    h5ad = data_dir / f"{package}.h5ad"
    if h5ad.exists():
        return ad.read_h5ad(h5ad)

    import rdata  # only needed for the one-time conversion

    url = f"https://seurat.nygenome.org/src/contrib/{package}.SeuratData_{version}.tar.gz"
    tar_path = _download(url, data_dir / f"{package}.SeuratData_{version}.tar.gz")
    rda = data_dir / package / f"{package}.SeuratData" / "data" / f"{package}.rda"
    if not rda.exists():
        _safe_extract(tar_path, data_dir / package)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obj = rdata.conversion.convert(rdata.parser.parse_file(rda))[package]
    counts = obj.assays["RNA"].counts
    genes = [str(g) for g in counts.Dimnames[0]]
    cells = [str(c) for c in counts.Dimnames[1]]
    meta = obj.__dict__["meta.data"].copy()
    meta.index = meta.index.astype(str)
    meta.columns = [str(c) for c in meta.columns]
    meta = meta.loc[cells, meta_cols]
    for col in meta.columns:
        if not pd.api.types.is_numeric_dtype(meta[col]):
            meta[col] = meta[col].astype(str).astype("category")
    adata = ad.AnnData(X=_dgc_to_csr(counts), obs=meta, var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    adata.write_h5ad(h5ad, compression="gzip")
    return adata


def load_pbmcsca(data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Ding et al. multi-technology PBMC benchmark with the authors' labels."""
    return _load_seuratdata("pbmcsca", "3.0.0",
                            ["CellType", "Method", "Experiment", "nGene", "nUMI"], data_dir)


def load_ifnb(data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Kang et al. 2018: PBMCs from 8 lupus patients, untreated (CTRL) or stimulated
    with interferon-beta (STIM), with the Seurat team's cell-type labels."""
    return _load_seuratdata("ifnb", "3.1.0", ["stim", "seurat_annotations"], data_dir)


HAO_GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
HAO_FILES = {
    "matrix": f"{HAO_GEO}/samples/GSM5008nnn/GSM5008740/suppl/GSM5008740_RNA_5P-matrix.mtx.gz",
    "features": f"{HAO_GEO}/samples/GSM5008nnn/GSM5008740/suppl/GSM5008740_RNA_5P-features.tsv.gz",
    "barcodes": f"{HAO_GEO}/samples/GSM5008nnn/GSM5008740/suppl/GSM5008740_RNA_5P-barcodes.tsv.gz",
    "meta": f"{HAO_GEO}/series/GSE164nnn/GSE164378/suppl/GSE164378_sc.meta.data_5P.csv.gz",
}


def load_hao5p(data_dir: Path = DATA_DIR) -> ad.AnnData:
    """Hao et al. 2021 (Cell), 5' part: 49,147 blood cells from 8 healthy donors.

    The authors labelled every cell using its RNA *and* 228 surface proteins measured
    with antibodies (CITE-seq), at three levels of detail (`celltype.l1/l2/l3`).
    Raw RNA counts come from GEO GSE164378.
    """
    cache = data_dir / "hao5p.h5ad"
    if cache.exists():
        return ad.read_h5ad(cache)
    folder = data_dir / "hao5p"
    paths = {k: _download(u, folder / u.rsplit("/", 1)[1]) for k, u in HAO_FILES.items()}
    from scipy.io import mmread
    counts = sp.csr_matrix(mmread(str(paths["matrix"])).T.tocsr(), dtype=np.float32)
    genes = pd.read_csv(paths["features"], header=None, sep="\t")[0].astype(str).values
    cells = pd.read_csv(paths["barcodes"], header=None, sep="\t")[0].astype(str).values
    meta = pd.read_csv(paths["meta"], index_col=0)
    adata = ad.AnnData(counts, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    adata = adata[adata.obs_names.isin(meta.index)].copy()
    cols = ["donor", "time", "celltype.l1", "celltype.l2", "celltype.l3"]
    adata.obs = meta.loc[adata.obs_names, cols].astype(str)
    adata.write_h5ad(cache, compression="gzip")
    return adata
