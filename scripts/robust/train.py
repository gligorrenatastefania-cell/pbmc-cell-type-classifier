"""Train the all-gene and the stable-gene model on the development cohorts (protocols/disease_robust_identity.md).

Usage: python scripts/robust/train.py FOLDER        FOLDER holds <name>.h5ad and <name>.plab of the development sets
Writes results/robust/development.json and the two frozen models into models/robust/.
"""
import json
import sys
import warnings
from itertools import product
from pathlib import Path

import anndata as ad
import joblib
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.optimize import minimize_scalar
from sklearn.linear_model import LogisticRegression

from common import COHORT, TYPES, balanced_accuracy, load

ROOT = Path(__file__).resolve().parents[2]
SIZES, CS, CAP = (200, 500, 1000, 2000), (0.001, 0.01, 0.1), 800   # CAP: cells per cohort and type used for training
warnings.filterwarnings("ignore")


def stability(x, obs, genes):
    """Variance between type averages over the variance between people within a type."""
    rows, types = [], []
    linear = x.copy()
    linear.data = np.expm1(linear.data)
    for (_, t), i in obs.groupby(["donor", "truth"]).indices.items():
        if len(i) >= 10:
            v = np.asarray(linear[i].mean(0)).ravel()
            rows.append(np.log2(v * 100 + 10))
            types.append(t)
    e = pd.DataFrame(rows, columns=genes)
    g = e.groupby(np.array(types))
    return (g.mean().var() / (g.var().mean() + 0.01)).sort_values(ascending=False)


def variable(x, obs, genes):
    a = ad.AnnData(x, obs=obs[["cohort"]].astype("category").reset_index(drop=True), var=pd.DataFrame(index=genes))
    a.obs_names = a.obs_names.astype(str)
    h = sc.pp.highly_variable_genes(a, n_top_genes=max(SIZES), batch_key="cohort", inplace=False)
    h.index = genes
    h = h.sort_values(["highly_variable_nbatches", "dispersions_norm"], ascending=False)
    return pd.Series(range(len(h), 0, -1), index=h.index)


def sample(obs, seed=0):
    rng = np.random.default_rng(seed)
    groups = obs.groupby(["cohort", "truth"]).indices.values()
    return np.sort(np.concatenate([rng.permutation(i)[:CAP] for i in groups]))


def fit(x, obs, C):
    x = np.asarray(x.todense(), np.float32)
    mean, sd = x.mean(0), x.std(0) + 0.05
    size = obs.groupby(["cohort", "truth"]).truth.transform("size")
    w = 1 / size.to_numpy()
    m = LogisticRegression(C=C, max_iter=500, tol=1e-4).fit((x - mean) / sd, obs.truth, sample_weight=w * len(w) / w.sum())
    coef = m.coef_ / sd
    return {"classes": list(m.classes_), "coef": coef, "intercept": m.intercept_ - coef @ mean}


def logits(model, x):
    return np.asarray(x @ model["coef"].T) + model["intercept"]


def softmax(z):
    z = np.exp(z - z.max(1, keepdims=True))
    return z / z.sum(1, keepdims=True)


def one_fold(held, x, obs, genes):
    """Choose genes and fit without cohort `held`, then score its people."""
    tr, te = np.flatnonzero(obs.cohort != held), np.flatnonzero(obs.cohort == held)
    ot = obs.iloc[tr].reset_index(drop=True)
    pick = sample(ot)
    rank = {"stable": stability(x[tr], ot, genes), "variable": variable(x[tr][pick], ot.iloc[pick], genes)}
    out = []
    for kind, k in product(rank, SIZES):
        g = genes.get_indexer(rank[kind].index[:k])
        xt, xe = x[tr][pick][:, g], x[te][:, g]
        for C in CS:
            z = logits(m := fit(xt, ot.iloc[pick].reset_index(drop=True), C), xe)
            given = np.array(m["classes"])[z.argmax(1)]
            out.append(dict(kind=kind, k=k, C=C, held=held, z=z, te=te, classes=m["classes"],
                            score=balanced_accuracy(obs.truth.iloc[te], given, obs.donor.iloc[te]),
                            score_t=balanced_accuracy(obs.truth.iloc[te], given, obs.donor.iloc[te], True)))
    return out


def calibrate(runs, obs):
    """One temperature, and the lowest cut-off with 95% correct among named cells; each cohort and person counts the same."""
    z = np.vstack([r["z"] for r in runs])
    o = obs.iloc[np.concatenate([r["te"] for r in runs])]
    classes = runs[0]["classes"]
    y = pd.Index(classes).get_indexer(o.truth)
    w = 1 / o.groupby("donor").truth.transform("size") / o.cohort.map(o.groupby("cohort").donor.nunique())
    w = (w / w.sum()).to_numpy()
    loss = lambda t: -(w * np.log(softmax(z / t)[np.arange(len(y)), y] + 1e-12)).sum()
    t = float(minimize_scalar(loss, bounds=(0.2, 10), method="bounded").x)
    p = softmax(z / t)
    top, ok = p.max(1), p.argmax(1) == y
    order = np.argsort(-top)
    share = np.cumsum((w * ok)[order]) / np.cumsum(w[order])
    good = np.flatnonzero(share >= 0.95)
    cut = float(top[order][good[-1]]) if len(good) else 1.0
    return t, cut, float((w * ok).sum()), float(w[top >= cut].sum())


def main(folder):
    parts = [load(folder, n) for n in COHORT]
    genes = parts[0][2]
    for p in parts[1:]:
        genes = genes[genes.isin(p[2])]
    genes = genes[~genes.duplicated()]
    x = sp.vstack([p[0][:, p[2].get_indexer(genes)] for p in parts]).tocsr()
    obs = pd.concat([p[1] for p in parts], ignore_index=True)
    obs["donor"] = obs.cohort + "|" + obs.donor
    print(x.shape, obs.groupby("cohort").donor.nunique().to_dict(), flush=True)
    runs = sum(joblib.Parallel(4, max_nbytes="1M", inner_max_num_threads=1)(joblib.delayed(one_fold)(h, x, obs, genes) for h in obs.cohort.unique()), [])
    table = pd.DataFrame([{k: r[k] for k in ("kind", "k", "C", "held")} | {"score": r["score"].mean(), "score_t": r["score_t"].mean()} for r in runs])
    mean = table.groupby(["kind", "k", "C"])[["score", "score_t"]].mean()
    print(mean.round(4).to_string())
    pick = sample(obs)
    rank = {"stable": stability(x, obs, genes), "variable": variable(x[pick], obs.iloc[pick], genes)}
    (ROOT / "models" / "robust").mkdir(parents=True, exist_ok=True)
    (ROOT / "results" / "robust").mkdir(parents=True, exist_ok=True)
    report = {"genes in all cohorts": len(genes), "people": obs.groupby("cohort").donor.nunique().to_dict(), "cells": len(obs),
              "grid": table.round(4).to_dict("records"), "chosen": {}}
    for kind in rank:
        k, C = mean.loc[kind].score.idxmax()
        best = [r for r in runs if (r["kind"], r["k"], r["C"]) == (kind, k, C)]
        t, cut, acc, named = calibrate(best, obs)
        g = list(rank[kind].index[:k])
        m = fit(x[pick][:, genes.get_indexer(g)], obs.iloc[pick].reset_index(drop=True), C)
        np.savez_compressed(ROOT / "models" / "robust" / f"{kind}.npz", coef=m["coef"].astype(np.float32), intercept=m["intercept"].astype(np.float32))
        (ROOT / "models" / "robust" / f"{kind}.json").write_text(json.dumps(
            {"classes": m["classes"], "temperature": t, "threshold": cut, "genes": g}, indent=0) + "\n")
        report["chosen"][kind] = {"genes": int(k), "C": float(C), "temperature": t, "threshold": cut, "accuracy, all named": acc,
                                  "share given a name": named, "left-out cohort": {r["held"]: [r["score"].mean(), r["score_t"].mean()] for r in best}}
        pd.concat([r["score"] for r in best]).rename(kind).to_csv(Path(folder) / f"loco_{kind}.csv")
    report["genes shared by the two lists"] = len(set(rank["stable"].index[:report["chosen"]["stable"]["genes"]]) & set(rank["variable"].index[:report["chosen"]["variable"]["genes"]]))
    (ROOT / "results" / "robust" / "development.json").write_text(json.dumps(report, indent=1, default=float) + "\n")
    print(json.dumps(report["chosen"], indent=1, default=float), report["genes shared by the two lists"])


if __name__ == "__main__":
    main(sys.argv[1])
