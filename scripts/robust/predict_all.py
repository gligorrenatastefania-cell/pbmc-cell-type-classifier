"""Run every compared classifier on one data set. No protein value is read here.

Usage: python scripts/robust/predict_all.py FOLDER NAME MONACO_TPM.txt.gz TENX_FEATURES.h5 CELLTYPIST_MODEL.pkl
Writes FOLDER/NAME.pred: one row per cell; for each model the name, the stated confidence and, if it has one, the call with "Unknown".
The Monaco table is GSE107011; the 10x file only translates its Ensembl numbers into gene symbols.
"""
import json
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(Path(__file__).parent)]
warnings.filterwarnings("ignore")

from train import logits, softmax  # noqa: E402
from pbmc_celltype.predictor import Predictor  # noqa: E402

CD4, CD8, B, MONO, MONO16, NK, DC = ["CD4+ T cell", "CD8+ T cell", "B cell", "CD14+ monocyte", "CD16+ monocyte", "Natural killer cell", "Dendritic cell"]
OTHER_T, OTHER = "Other T cell", "Other"
V052 = {"Cytotoxic T cell": CD8, "Megakaryocyte": OTHER}
CELLTYPIST = {
    CD4: ["Follicular helper T cells", "Memory CD4+ cytotoxic T cells", "Regulatory T cells", "Tcm/Naive helper T cells", "Tem/Effector helper T cells",
          "Tem/Effector helper T cells PD1+", "Treg(diff)", "Type 1 helper T cells", "Type 17 helper T cells"],
    CD8: ["CD8a/a", "CD8a/b(entry)", "MAIT cells", "Tcm/Naive cytotoxic T cells", "Tem/Temra cytotoxic T cells", "Tem/Trm cytotoxic T cells", "Trm cytotoxic T cells"],
    OTHER_T: ["CRTAM+ gamma-delta T cells", "Cycling T cells", "Cycling gamma-delta T cells", "Double-negative thymocytes", "Double-positive thymocytes",
              "NKT cells", "T(agonist)", "gamma-delta T cells"],
    B: ["Age-associated B cells", "B cells", "Cycling B cells", "Follicular B cells", "Germinal center B cells", "Memory B cells", "Naive B cells",
        "Plasma cells", "Plasmablasts", "Proliferative germinal center B cells", "Transitional B cells"],
    NK: ["CD16+ NK cells", "CD16- NK cells", "Cycling NK cells", "NK cells", "Transitional NK"],
    MONO: ["Classical monocytes", "Cycling monocytes", "Mono-mac", "Monocytes", "Macrophages", "Intermediate macrophages", "Erythrophagocytic macrophages"],
    MONO16: ["Non-classical monocytes"],
    DC: ["Cycling DCs", "DC", "DC precursor", "DC1", "DC2", "DC3", "Migratory DCs", "Transitional DC", "pDC", "pDC precursor"],
}
MONACO = {
    CD4: ["TFH", "Treg", "Th1", "Th1/Th17", "Th17", "Th2", "CD4_naive", "CD4_TE"], CD8: ["CD8_naive", "CD8_CM", "CD8_EM", "CD8_TE", "MAIT"],
    OTHER_T: ["VD2+", "VD2-"], B: ["B_naive", "B_NSM", "B_Ex", "B_SM", "Plasmablasts"], MONO: ["C_mono"], MONO16: ["I_mono", "NC_mono"],
    NK: ["NK"], DC: ["pDC", "mDC"], OTHER: ["Progenitor", "Neutrophils", "Basophils"],
}


def flip(table):
    return {name: t for t, names in table.items() for name in names}


def monaco(tpm, tenx):
    t = pd.read_csv(tpm, sep="\t", index_col=0)
    with h5py.File(tenx) as f:
        g = f["matrix/features"]
        symbol = dict(zip(g["id"][:].astype(str), g["name"][:].astype(str)))
    t.index = [symbol.get(i.split(".")[0]) for i in t.index]
    t = t[t.index.notna() & ~t.index.duplicated()]
    t = t[[c for c in t if not c.endswith("_PBMC")]]
    return np.log2(t + 1), [c.split("_", 1)[1] for c in t]


def small_clusters(b):
    """Many small groups of similar cells for CellTypist's voting: its own recipe and resolutions, with a plain
    nearest-neighbour graph (the pinned scanpy and scipy versions fail together on sets above about 8,000 cells)."""
    import scanpy as sc
    from sklearn.neighbors import kneighbors_graph
    b = b.copy()
    sc.pp.highly_variable_genes(b, n_top_genes=2500)
    b = b[:, b.var.highly_variable].copy()
    sc.pp.scale(b, max_value=10)
    sc.pp.pca(b, n_comps=50)
    g = kneighbors_graph(b.obsm["X_pca"], 10, n_jobs=1)
    size = np.searchsorted([5000, 20000, 40000, 100000, 200000], b.n_obs, side="right")
    sc.tl.leiden(b, resolution=[5, 10, 15, 20, 25, 30][size], adjacency=sp.csr_matrix(g + g.T), flavor="igraph", n_iterations=2, directed=False)
    return b.obs.leiden.astype(str).to_numpy()


def main(folder, name, tpm, tenx, model):
    import celltypist
    a = ad.read_h5ad(Path(folder) / f"{name}.h5ad")
    a.X = sp.csr_matrix(a.X).astype(np.float32)
    a.obs_names = a.obs_names.astype(str)
    a.var_names_make_unique()
    out = pd.DataFrame(index=a.obs_names)

    r = Predictor.load("part2").predict(a)
    out["v0.5.2"], out["v0.5.2|conf"], out["v0.5.2|call"] = [r.cell_type.replace(V052), r.confidence, r.call.replace(V052)]

    x = sp.csr_matrix(sp.diags(1e4 / np.maximum(np.asarray(a.X.sum(1)).ravel(), 1)).astype(np.float32) @ a.X)
    x.data = np.log1p(x.data)
    for kind, title in (("variable", "all-gene model"), ("stable", "stable-gene model")):
        m = json.loads((ROOT / "models" / "robust" / f"{kind}.json").read_text())
        w = np.load(ROOT / "models" / "robust" / f"{kind}.npz")
        at = a.var_names.get_indexer(m["genes"])
        z = logits({"coef": w["coef"][:, at >= 0], "intercept": w["intercept"]}, x[:, at[at >= 0]])
        p = softmax(z / m["temperature"])
        out[title] = np.array(m["classes"], object)[p.argmax(1)]
        out[f"{title}|conf"] = p.max(1)
        out[f"{title}|call"] = np.where(p.max(1) >= m["threshold"], out[title], "Unknown")
        out[f"{title}|genes found"] = (at >= 0).mean()

    b = ad.AnnData(x, obs=a.obs[[]].copy(), var=pd.DataFrame(index=a.var_names))
    names = flip(CELLTYPIST)
    for title, vote in (("CellTypist", False), ("CellTypist, voting", True)):
        r = celltypist.annotate(b, model=model, majority_voting=vote, over_clustering=small_clusters(b) if vote else None)
        got = r.predicted_labels["majority_voting" if vote else "predicted_labels"].astype(str)
        out[title] = got.map(names).fillna(OTHER).to_numpy()
        if not vote:
            top = r.probability_matrix.max(1).to_numpy()
            out[f"{title}|conf"], out[f"{title}|call"] = top, np.where(top >= 0.5, out[title], "Unknown")

    ref, labels = monaco(tpm, tenx)
    genes = list(ref.index[ref.index.isin(a.var_names)])
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        sp.save_npz(tmp / "x.npz", sp.csr_matrix(x[:, a.var_names.get_indexer(genes)]), compressed=False)
        np.save(tmp / "ref.npy", ref.loc[genes].to_numpy(float))
        (tmp / "names.json").write_text(json.dumps({"genes": genes, "labels": labels}))
        subprocess.run([sys.executable, str(Path(__file__).with_name("run_singler.py")), str(tmp)], check=True)
        out["SingleR"] = pd.Series(json.loads((tmp / "labels.json").read_text())).map(flip(MONACO)).to_numpy()
    out.to_pickle(Path(folder) / f"{name}.pred")
    print(name, out.shape, out.iloc[:, 0].size, {c: out[c].isna().sum() for c in out if out[c].isna().any()})


if __name__ == "__main__":
    main(*sys.argv[1:6])
