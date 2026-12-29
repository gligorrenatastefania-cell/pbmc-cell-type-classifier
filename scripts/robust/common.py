"""Shared pieces: loading cohorts, normalisation, scores per person."""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

TYPES = ["CD4+ T cell", "CD8+ T cell", "B cell", "CD14+ monocyte", "CD16+ monocyte", "Natural killer cell", "Dendritic cell"]
COHORT = {"hao3": "Hao", "ms": "GSE144744", "pso1": "GSE194315", "pso5": "GSE194315", "covid": "Stephenson"}
MIN_CELLS = 20        # protein-named cells of a type needed in a person
MIN_TYPES = 3


def load(folder, name):
    """Named cells of one data set: log-normalised expression and a table with truth, donor, disease, cohort."""
    a = ad.read_h5ad(Path(folder) / f"{name}.h5ad")
    truth = pd.read_pickle(Path(folder) / f"{name}.plab").loc[a.obs_names]
    x = sp.csr_matrix(a.X)
    keep = truth.notna().to_numpy() & (np.diff(x.indptr) >= 200)
    x = x[keep].astype(np.float32)
    x = sp.csr_matrix(sp.diags(1e4 / np.asarray(x.sum(1)).ravel()).astype(np.float32) @ x)
    x.data = np.log1p(x.data)
    obs = pd.DataFrame({"truth": truth[keep].to_numpy(), "donor": a.obs.donor.astype(str)[keep].to_numpy(),
                        "disease": a.obs.disease.astype(str)[keep].to_numpy(), "cohort": COHORT.get(name, name)})
    return x, obs, pd.Index(a.var_names)


def balanced_accuracy(truth, given, donor, merge_t=False):
    """Per person: share right within each type, averaged over the types with enough cells."""
    d = pd.DataFrame({"t": np.asarray(truth, object), "g": np.asarray(given, object), "d": np.asarray(donor, object)})
    if merge_t:
        d[["t", "g"]] = d[["t", "g"]].replace({"CD4+ T cell": "T cell", "CD8+ T cell": "T cell"})
    d["ok"] = d.t == d.g
    r = d.groupby(["d", "t"]).ok.agg(["mean", "size"]).reset_index()
    r = r[r["size"] >= MIN_CELLS]
    r = r.groupby("d")["mean"].agg(["mean", "size"])
    return r["mean"][r["size"] >= MIN_TYPES]
