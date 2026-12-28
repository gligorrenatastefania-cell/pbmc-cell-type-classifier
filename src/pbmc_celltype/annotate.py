"""Quality control, clustering and marker-based labelling of the training sample.

The labels follow the cell-type names of the Ding et al. benchmark so that the
classifier can be scored on it directly.
"""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

SEED = 0

# Canonical markers used to name clusters (and later compared with what the model learns).
LINEAGE_MARKERS: dict[str, list[str]] = {
    "T cell": ["CD3D", "CD3E", "IL7R"],
    "Natural killer cell": ["GNLY", "NKG7", "KLRD1"],
    "B cell": ["MS4A1", "CD79A", "CD79B"],
    "CD14+ monocyte": ["CD14", "LYZ", "S100A8"],
    "CD16+ monocyte": ["FCGR3A", "MS4A7", "LST1"],
    "Dendritic cell": ["FCER1A", "CLEC10A", "CD1C"],
    "Megakaryocyte": ["PPBP", "PF4", "GP9"],
}
T_SUBSET_MARKERS: dict[str, list[str]] = {
    "CD4+ T cell": ["IL7R", "CCR7", "LDHB"],
    "Cytotoxic T cell": ["CD8A", "CD8B", "NKG7", "GZMA", "CCL5"],
}
CANONICAL_MARKERS: dict[str, list[str]] = {
    "B cell": LINEAGE_MARKERS["B cell"],
    "CD14+ monocyte": LINEAGE_MARKERS["CD14+ monocyte"],
    "CD16+ monocyte": LINEAGE_MARKERS["CD16+ monocyte"],
    "CD4+ T cell": ["CD3D", "IL7R", "CCR7", "CD4"],
    "Cytotoxic T cell": ["CD3D", "CD8A", "CD8B", "GZMK"],
    "Natural killer cell": LINEAGE_MARKERS["Natural killer cell"],
    "Dendritic cell": LINEAGE_MARKERS["Dendritic cell"],
    "Megakaryocyte": LINEAGE_MARKERS["Megakaryocyte"],
}
CELL_TYPES = list(CANONICAL_MARKERS)


def qc_filter(adata: ad.AnnData, max_genes: int = 2500, max_mt: float = 5) -> ad.AnnData:
    """Standard PBMC filters; defaults (200-2500 detected genes, <5% mitochondrial
    reads) suit the shallow PBMC 3k sample."""
    adata = adata.copy()
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    keep = (
        (adata.obs.n_genes_by_counts > 200)
        & (adata.obs.n_genes_by_counts < max_genes)
        & (adata.obs.pct_counts_mt < max_mt)
    )
    adata = adata[keep].copy()
    sc.pp.filter_genes(adata, min_cells=3)
    return adata


def log_normalize(adata: ad.AnnData) -> ad.AnnData:
    """Counts per 10,000 then log1p; raw counts are kept in layers['counts']."""
    adata = adata.copy()
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


def _embed_and_cluster(adata: ad.AnnData, resolution: float, key: str) -> ad.AnnData:
    work = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(work, max_value=10)
    sc.tl.pca(work, n_comps=50, random_state=SEED)
    # Exact neighbours (sklearn): reproducible, and avoids a pynndescent/scipy
    # incompatibility on samples above ~4,000 cells.
    sc.pp.neighbors(work, n_pcs=40, random_state=SEED, transformer="sklearn")
    sc.tl.leiden(work, resolution=resolution, key_added=key, random_state=SEED,
                 flavor="igraph", n_iterations=2, directed=False)
    return work


def _score(adata: ad.AnnData, groups: pd.Series, markers: dict[str, list[str]]) -> pd.DataFrame:
    """Mean expression of each marker set per group, z-scored across cells first."""
    cols = {}
    for name, genes in markers.items():
        genes = [g for g in genes if g in adata.var_names]
        cols[name] = np.asarray(adata[:, genes].X.mean(axis=1)).ravel()
    per_cell = pd.DataFrame(cols, index=adata.obs_names)
    per_cell = (per_cell - per_cell.mean()) / per_cell.std()
    return per_cell.groupby(groups.values, observed=True).mean()


def annotate(adata: ad.AnnData, drop_ambiguous: bool = False) -> tuple[ad.AnnData, dict]:
    """Cluster the cells and name every cluster from canonical markers.

    With `drop_ambiguous`, used for the larger PBMC 10k sample, two kinds of
    cluster are labelled "Excluded" instead: plasmacytoid dendritic cells (kept
    out of training so that they stay an unseen type for the "I don't know"
    test) and clusters scoring high for two lineages at once (likely doublets).

    Returns the labelled AnnData (log-normalised, with UMAP) and a dict with the
    cluster-level marker scores, for the report.
    """
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    work = _embed_and_cluster(adata, resolution=1.2, key="cluster")
    sc.tl.umap(work, random_state=SEED)
    adata.obsm["X_umap"] = work.obsm["X_umap"]
    adata.obs["cluster"] = work.obs["cluster"].values

    lineage_scores = _score(adata, adata.obs["cluster"], LINEAGE_MARKERS)
    lineage = lineage_scores.idxmax(axis=1)
    # Cytotoxic T cells share NK genes (GNLY, NKG7); a cluster with clear CD3
    # expression is called T even when its NK score is higher.
    lineage[(lineage == "Natural killer cell") & (lineage_scores["T cell"] > 0)] = "T cell"
    labels = adata.obs["cluster"].map(lineage).astype(str)
    excluded: dict[str, str] = {}
    if drop_ambiguous:
        # pDC cluster: most of its cells express the pDC-specific receptor LILRA4.
        lilra4 = (np.asarray((adata[:, "LILRA4"].X > 0).todense()).ravel()
                  if "LILRA4" in adata.var_names else np.zeros(adata.n_obs, bool))
        pdc_share = pd.Series(lilra4).groupby(adata.obs["cluster"].values, observed=True).mean()
        # Lineages that legitimately share markers (NKT-like cells, intermediate
        # monocytes, monocyte/DC) are not treated as doublets.
        related = [{"T cell", "Natural killer cell"}, {"CD14+ monocyte", "CD16+ monocyte"},
                   {"CD14+ monocyte", "Dendritic cell"}, {"CD16+ monocyte", "Dendritic cell"}]
        for cl in lineage_scores.index:
            ranked = lineage_scores.loc[cl].sort_values(ascending=False)
            pair = set(ranked.index[:2])
            if pdc_share.get(cl, 0) > 0.5:
                excluded[cl] = "plasmacytoid dendritic cells"
            elif ranked.iloc[1] > 0.8 and pair not in related:
                excluded[cl] = "two lineages at once (likely doublets)"
        labels[adata.obs["cluster"].isin(list(excluded)).values] = "Excluded"

    # T cells: re-cluster on their own, then split helper vs cytotoxic.
    t_mask = (labels == "T cell").values
    t = adata[t_mask].copy()
    sc.pp.highly_variable_genes(t, n_top_genes=2000)
    t_work = _embed_and_cluster(t, resolution=1.0, key="t_cluster")
    t_scores = _score(t, t_work.obs["t_cluster"], T_SUBSET_MARKERS)
    # Most T cells in blood are helper cells; a sub-cluster is called cytotoxic
    # only when its cytotoxic score clearly stands out (z > 0.3).
    t_call = pd.Series(np.where(t_scores["Cytotoxic T cell"] > 0.3, "Cytotoxic T cell",
                                "CD4+ T cell"), index=t_scores.index)
    labels.loc[t.obs_names] = t_work.obs["t_cluster"].map(t_call).astype(str).values

    adata.obs["cell_type"] = pd.Categorical(labels, categories=CELL_TYPES + ["Excluded"])
    if not drop_ambiguous:
        adata.obs["cell_type"] = adata.obs["cell_type"].cat.remove_unused_categories()
    report = {"lineage_scores": lineage_scores, "t_subset_scores": t_scores,
              "excluded_clusters": excluded}
    return adata, report


# Finer subtypes, found by re-clustering each parent type on its own.
FINE_MARKERS: dict[str, dict[str, list[str]]] = {
    "CD4+ T cell": {"CD4 naive T": ["CCR7", "SELL", "LEF1", "TCF7"],
                    "CD4 memory T": ["S100A4", "ANXA1", "GPR183", "IL7R"],
                    "Regulatory T": ["FOXP3", "IL2RA", "CTLA4", "RTKN2"]},
    "Cytotoxic T cell": {"CD8 naive T": ["CCR7", "SELL", "LEF1", "CD8B"],
                         "CD8 effector/memory T": ["GZMH", "GZMB", "GZMK", "NKG7"]},
    "B cell": {"B naive": ["IGHD", "TCL1A", "FCER2", "IL4R"],
               "B memory": ["CD27", "AIM2", "TNFRSF13B", "IGHA1"]},
}
# Rare subtypes are only called when their markers clearly stand out.
RARE_SUBTYPES = {"Regulatory T"}


def annotate_fine(adata: ad.AnnData) -> tuple[pd.Series, dict]:
    """Split T and B cells of an `annotate`d sample into finer subtypes.

    Each parent type is re-clustered on its own; every sub-cluster gets the subtype
    whose markers score highest (a rare subtype needs a z-score above 1).
    Other cell types keep their broad label.
    """
    fine = adata.obs["cell_type"].astype(str).copy()
    scores = {}
    for parent, subtypes in FINE_MARKERS.items():
        part = adata[adata.obs["cell_type"] == parent].copy()
        sc.pp.highly_variable_genes(part, n_top_genes=2000)
        work = part[:, part.var["highly_variable"]].copy()
        sc.pp.scale(work, max_value=10)
        sc.tl.pca(work, n_comps=30, random_state=SEED)
        sc.pp.neighbors(work, n_pcs=20, random_state=SEED, transformer="sklearn")
        sc.tl.leiden(work, resolution=1.5, key_added="sub", random_state=SEED,
                     flavor="igraph", n_iterations=2, directed=False)
        s = _score(part, work.obs["sub"], subtypes)

        def call(row):
            for rare in RARE_SUBTYPES & set(row.index):
                if row[rare] > 1.0:
                    return rare
            return row.drop(list(RARE_SUBTYPES & set(row.index))).idxmax()

        calls = s.apply(call, axis=1)
        fine.loc[part.obs_names] = work.obs["sub"].map(calls).astype(str).values
        scores[parent] = s
    return fine, scores
