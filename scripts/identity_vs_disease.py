"""Cell identity vs. disease: the test fixed in protocols/identity_vs_disease.md.

    python scripts/identity_vs_disease.py cohort <file.h5ad> <out.json>   # one study
    python scripts/identity_vs_disease.py pool <out.json> ...             # H1 over several studies
"""
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pbmc_celltype.external import LABEL_MAP  # noqa: E402
from pbmc_celltype.predictor import Predictor  # noqa: E402

CD4, CYT, B, MONO, NK = TYPES = ["CD4+ T cell", "Cytotoxic T cell", "B cell", "CD14+ monocyte",
                                 "Natural killer cell"]
EXTRA = {
    CD4: ["T-helper 22 cell", "T follicular helper cell", "regulatory T cell",
          "CD4-positive, alpha-beta cytotoxic T cell", "activated CD4-positive, alpha-beta T cell",
          "activated CD4-positive, alpha-beta T cell, human"],
    CYT: ["effector memory CD8-positive, alpha-beta T cell", "activated CD8-positive, alpha-beta T cell",
          "activated CD8-positive, alpha-beta T cell, human"],
    B: ["immature B cell", "transitional stage B cell", "unswitched memory B cell", "mature B cell"],
}
LABELS = LABEL_MAP | {label: ours for ours, labels in EXTRA.items() for label in labels}
MONO_GENES = ["LILRA5", "CEACAM4", "LILRB4", "MTARC1", "STAC3", "FFAR2", "FPR1", "FCGR1BP", "STAB1",
              "TCN2", "MXD1", "ADM", "RNASE2"]
MIN_CELLS, MIN_GENES, N_BOOT = 20, 200, 2000


def interval(values):
    return [round(float(v), 4) for v in np.nanpercentile(values, [2.5, 97.5])]


def two_groups(table, rng):
    """Resample donors within patients and within healthy donors."""
    for part in (True, False):
        t = table.xs(part, level="patient")
        yield t.iloc[rng.integers(0, len(t), len(t))]


def accuracy_difference(patients, healthy):
    return float(np.nanmean(patients.mean() - healthy.mean()))


def expression(adata, obs):
    """log2 counts per million (+10) of each donor and cell type, all its cells summed."""
    groups = obs.groupby(["patient", "donor_id", "type"], observed=True).indices
    groups = {k: v for k, v in groups.items() if len(v) >= MIN_CELLS}
    x = np.vstack([np.asarray(adata.X[v].sum(axis=0)).ravel() for v in groups.values()])
    index = pd.MultiIndex.from_tuples(groups, names=["patient", "donor_id", "type"])
    return pd.DataFrame(np.log2(x / x.sum(axis=1, keepdims=True) * 1e6 + 10), index, adata.var_names)


def contrast(expr, genes):
    """Per donor: a gene in its own type minus the same gene in its rival type."""
    parts = []
    for (own, rival), g in genes.groupby(["type", "rival"]):
        a, b = (expr.xs(t, level="type")[g.index] for t in (own, rival))
        parts.append(a - b.reindex(a.index))
    return pd.concat(parts, axis=1).sort_index()


def cohort(path, out):
    adata = ad.read_h5ad(path)
    adata.X = sp.csr_matrix(adata.X)
    pred = Predictor.load("part2").predict(adata)
    obs = adata.obs[["donor_id"]].astype(str)
    obs["patient"] = (adata.obs["disease"].astype(str) != "normal").to_numpy()
    obs["type"] = adata.obs["cell_type"].astype(str).map(LABELS).to_numpy()
    obs["right"] = (pred["cell_type"].to_numpy() == obs["type"].to_numpy()).astype(float)
    use = obs["type"].isin(TYPES).to_numpy() & (np.diff(adata.X.indptr) >= MIN_GENES)
    adata, obs = adata[use].copy(), obs[use]
    rng = np.random.default_rng(0)

    # H1: accuracy
    acc = obs.groupby(["patient", "donor_id", "type"], observed=True)["right"].agg(["mean", "size"])
    acc = acc[acc["size"] >= MIN_CELLS]["mean"].unstack()
    healthy, patients = acc.xs(False, level="patient"), acc.xs(True, level="patient")
    boot = [accuracy_difference(*two_groups(acc, rng)) for _ in range(N_BOOT)]

    # H2: identity genes
    genes = pd.read_csv(ROOT / "protocols" / "identity_genes.csv", index_col="gene")
    genes = genes[genes.index.isin(adata.var_names)]
    expr = expression(adata, obs)
    c = contrast(expr, genes)
    shift = c.xs(True, level="patient").mean() - c.xs(False, level="patient").mean()

    # H3: monocyte genes against the other monocyte identity genes
    mono = c[genes.index[genes["type"] == MONO]].dropna(how="all")
    ours = mono.columns.isin(MONO_GENES)

    def score(p, h):
        s = (p.mean() - h.mean()).to_numpy()
        return float(np.nanmean(s[ours]) - np.nanmean(s[~ours]))

    mono_boot = [score(*two_groups(mono, rng)) for _ in range(N_BOOT)]
    result = {
        "patients": len(patients), "healthy_donors": len(healthy), "cells": len(obs),
        "median_genes": float(np.median(np.diff(adata.X.indptr))),
        "accuracy_healthy": round(float(healthy.mean().mean()), 4),
        "accuracy_patients": round(float(patients.mean().mean()), 4),
        "difference": round(accuracy_difference(patients, healthy), 4), "difference_ci": interval(boot),
        "difference_by_type": (patients.mean() - healthy.mean()).round(4).to_dict(),
        "identity_genes": len(shift), "identity_genes_halved": round(float((shift < -1).mean()), 4),
        "halved_by_type": (shift < -1).groupby(genes["type"]).mean().round(4).to_dict(),
        "monocyte_score": round(score(mono.xs(True, level="patient"), mono.xs(False, level="patient")), 4),
        "monocyte_score_ci": interval(mono_boot),
        "monocyte_genes": shift[[g for g in MONO_GENES if g in shift.index]].round(3).to_dict(),
        "boot": [round(b, 5) for b in boot],
        "shift": shift.round(3).to_dict(),
    }
    Path(out).write_text(json.dumps(result))
    print(Path(path).stem, json.dumps({k: v for k, v in result.items() if k not in ("boot", "shift")}, indent=1))


def pool(paths):
    r = [json.loads(Path(p).read_text()) for p in paths]
    boot = np.mean([x["boot"] for x in r], axis=0)
    healthy = [x["accuracy_healthy"] for x in r]
    print(json.dumps({"studies": len(r), "difference": round(float(np.mean([x["difference"] for x in r])), 4),
                      "difference_ci": interval(boot), "healthy_min": min(healthy), "healthy_max": max(healthy),
                      "healthy_sd": round(float(np.std(healthy, ddof=1)), 4)}))


if __name__ == "__main__":
    pool(sys.argv[2:]) if sys.argv[1] == "pool" else cohort(*sys.argv[2:4])
