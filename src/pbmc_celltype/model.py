"""The classifier: logistic regression on log-normalised expression."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import normalize as _rownorm

SEED = 0


def feature_matrix(adata: ad.AnnData, genes: list[str]) -> sp.csr_matrix:
    """Log-normalised expression for `genes`, zero for genes the dataset lacks.

    Works on raw counts: normalises each cell to 10,000 counts over *all* its
    genes, then log1p, then keeps the requested columns.
    """
    x = adata.X if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    x = x.astype(np.float64)  # float32 made training stop early, at a point that varied by processor
    totals = np.asarray(x.sum(axis=1)).ravel()
    totals[totals == 0] = 1
    x = sp.diags(1e4 / totals) @ x
    x.data = np.log1p(x.data)
    x = sp.csr_matrix(x)
    index = pd.Index(adata.var_names)
    pos = index.get_indexer(genes)
    present = np.where(pos >= 0)[0]
    out = sp.csr_matrix(x[:, pos[present]])
    full = sp.csr_matrix((out.data, present[out.indices], out.indptr), shape=(adata.n_obs, len(genes)))
    return full


def make_classifier(C: float = 0.1) -> LogisticRegression:
    # The tight tolerance makes the fit reach its unique optimum, so results do not
    # depend on the computer.
    return LogisticRegression(C=C, tol=1e-6, max_iter=3000, class_weight="balanced", random_state=SEED)


def select_genes(train_counts: ad.AnnData, test_gene_names: list[str], n_top: int = 2000) -> list[str]:
    """Highly variable genes of the training sample that also exist in the test data."""
    tmp = train_counts.copy()
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=n_top)
    shared = set(test_gene_names)
    return [g for g in tmp.var_names[tmp.var["highly_variable"]] if g in shared]
