"""Where receptor, protein and classifier disagree, and how many of those cells look like two cells stuck together.

Usage: python scripts/receptors/discordant.py FOLDER OUT.json      (after load.py and predict_all.py)
Descriptive: none of this enters the verdict.
"""
import json
import sys
from pathlib import Path

import anndata as ad
import joblib
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import receptor as rc  # noqa: E402
from score import COHORTS, FIRST, MODELS, activation_extremes, contrast, lineage, read, recalls, score  # noqa: E402

GENES = ["CD3D", "CD3E", "CD8A", "CD8B", "CD4", "MS4A1", "CD79A", "LYZ", "S100A8", "NKG7", "GNLY", "NCAM1", "KLRF1", "MZB1", "SDC1", "TNFRSF17", "MKI67", "HBB", "PPBP"]


def one_library(files, lib):
    """Doublet score of every cell of a library (Scrublet), and marker RNA."""
    import scanpy as sc
    if not hasattr(sp.csr_array, "getnnz"):          # this scanpy still calls a method that newer scipy arrays dropped
        sp.csr_array.getnnz = lambda x, axis=None: x.nnz if axis is None else x.count_nonzero(axis=axis) if axis == 0 else np.diff(x.indptr)
    a = ad.concat([(x := ad.read_h5ad(f, backed="r"))[x.obs.library == lib].to_memory() for f in files])
    have = [g for g in GENES if g in a.var_names]
    seen = pd.DataFrame((a[:, have].X > 0).toarray(), index=a.obs_names, columns=have)
    a.X = sp.csr_matrix(a.X, dtype=np.float32)      # Scrublet needs the matrix class, not the array class
    if a.n_obs >= 200:
        sc.pp.filter_genes(a, min_cells=3)
        sc.pp.scrublet(a, threshold=0.25, random_state=0, verbose=False)
        seen["doublet_score"] = a.obs.doublet_score
        seen["doublet_rank"] = a.obs.doublet_score.rank(pct=True)
    return seen


def describe(d, group):
    t = d.groupby(group).agg(cells=("genes", "size"), people=("person", "nunique"), genes=("genes", "median"), rna_molecules=("umis", "median"), protein_molecules=("protein_counts", "median"),
                             receptor_molecules=("receptor_umis", "median"), doublet_score=("doublet_score", "median"), top_tenth_by_doublet_score=("in_top", "mean"), two_lineage_proteins=("mixed", "mean"))
    return t.round(4).reset_index().to_dict("records")


def main(folder, out):
    d = read(folder, False)
    kept = Path(folder) / "doublets.pkl"
    if not kept.exists():
        jobs = [(sorted(Path(folder).glob(f"{c}?.h5ad")), lib) for c, title in COHORTS.items() for lib in d.library[d.cohort == title].unique()]
        pd.concat(joblib.Parallel(4)(joblib.delayed(one_library)(*j) for j in jobs)).to_pickle(kept)
    d = d.join(pd.read_pickle(kept))
    d["in_top"] = d.doublet_rank > .9
    p = d[["p_CD3", "p_CD19", "p_CD14", "p_CD33"]].astype(float)
    readable = p.p_CD3.notna() & p.p_CD19.notna()
    d["mixed"] = (((p.p_CD3 > .9) & (p.p_CD19 > .9)) | ((p.p_CD3 > .9) & (p[["p_CD14", "p_CD33"]].max(axis=1) > .9)) | ((p.p_CD19 > .9) & (p[["p_CD14", "p_CD33"]].max(axis=1) > .9))).astype(float).where(readable)
    f = d[d.date.isin(FIRST)].copy()
    f["protein"] = lineage(f.truth.fillna("unnamed"))
    report = {"cells": len(d), "receptor state, all dates": d.groupby("cohort").receptor.value_counts().unstack(fill_value=0).to_dict("index")}

    # receptor against protein. "No receptor detected" is listed only to show how often receptors are missed.
    named = f[f.cohort != COHORTS["rag"]]
    report["protein name by receptor"] = {c: pd.crosstab(g.truth.fillna("unnamed"), g.receptor).to_dict("index") for c, g in named.groupby("cohort")}
    agree = {}
    for c, g in named.groupby("cohort"):
        s = g[g.receptor.isin([rc.T, rc.B])]
        agree[c] = {k: x.protein.value_counts(normalize=True).round(4).to_dict() for k, x in s.groupby("receptor")}
    report["protein lineage of confirmed cells"] = agree

    # three-way
    three = {}
    s = f[f.receptor.isin([rc.T, rc.B])]
    for m in MODELS:
        ok_m = lineage(s[m]) == s.receptor
        ok_p = np.select([s.protein == "unnamed", s.protein == s.receptor], ["protein gives no name", "protein agrees"], "protein disagrees")
        three[m] = pd.crosstab([s.cohort, s.receptor], [ok_p, np.where(ok_m, "model agrees", "model disagrees")])
        three[m].columns = [" / ".join(k) for k in three[m]]
        three[m] = {" / ".join(k): v for k, v in three[m].to_dict("index").items()}
    report["three-way agreement"] = three
    report["what confirmed cells are called"] = {m: {" / ".join(k): v for k, v in pd.crosstab([s.cohort, s.receptor], s[m]).to_dict("index").items()} for m in MODELS}

    # does a detected receptor track sequencing depth? (why a missing one proves nothing)
    t = named[named.truth.isin(["CD4+ T cell", "CD8+ T cell", "B cell"])]
    depth = t.groupby(["cohort", "library"]).umis.rank(pct=True)
    any_chain = np.where(t.protein == rc.T, t.tcr_chains > 0, t.bcr_chains > 0)
    report["receptor found in protein-named cells, by RNA depth"] = {" / ".join(map(str, k)): round(v, 4) for k, v in pd.Series(any_chain, index=t.index).groupby(
        [t.cohort, t.protein, np.ceil(depth * 4).astype(int).map("quarter {}".format)]).mean().items()}

    # discordant cells
    s = s.assign(model=np.where(lineage(s["stable-gene model"]) == s.receptor, "model agrees with receptor", "model disagrees"),
                 allwrong=np.logical_and.reduce([lineage(s[m]) != s.receptor for m in MODELS]))
    report["new model against receptor"] = describe(s, ["cohort", "receptor", "model"])
    report["every classifier against the receptor"] = {" / ".join(k): v for k, v in s.groupby(["cohort", "receptor"]).allwrong.agg(["sum", "mean"]).round(4).to_dict("index").items()}
    report["protein against receptor"] = describe(s[s.cohort != COHORTS["rag"]], ["cohort", "receptor", "protein"])
    report["states"] = describe(f, ["cohort", "receptor"])
    have = [g for g in GENES if g in s]
    wrong = s[(s.model == "model disagrees")]
    report["marker RNA, cells the new model names against the receptor"] = wrong.groupby(["cohort", "receptor", "stable-gene model"])[have].mean().assign(
        cells=wrong.groupby(["cohort", "receptor", "stable-gene model"]).size()).round(3).reset_index().to_dict("records")
    clash = s[(s.protein != "unnamed") & (s.protein != s.receptor)]
    report["marker RNA, cells the proteins name against the receptor"] = clash.groupby(["cohort", "receptor", "protein"])[have].mean().assign(
        cells=clash.groupby(["cohort", "receptor", "protein"]).size(), people=clash.groupby(["cohort", "receptor", "protein"]).person.nunique()).round(3).reset_index().to_dict("records")
    report["marker RNA, confirmed cells named right by all"] = s[(s.model == "model agrees with receptor") & (s.protein == s.receptor)].groupby(["cohort", "receptor"])[have].mean().round(3).reset_index().to_dict("records")
    clones = d[d.receptor == rc.B].groupby(["cohort", "person", "clone"]).size()
    report["largest B-cell clones"] = {" / ".join(k[:2]) + f" / {i}": int(n) for i, (k, n) in enumerate(clones.sort_values(ascending=False).head(8).items())}
    big = clones[clones >= 20].reset_index()[["person", "clone"]].assign(big=True)
    x = clash[clash.receptor == rc.B].merge(big, on=["person", "clone"], how="left")
    report["protein NK cells with a B-cell receptor"] = {"cells": int((x.protein == "Natural killer cell").sum()), "in a clone of 20 or more": int((x.big.eq(True) & (x.protein == "Natural killer cell")).sum()),
                                                         "by person": x[x.protein == "Natural killer cell"].person.value_counts().to_dict()}
    both = f[f.receptor == rc.BOTH]
    report["cells with receptors of two lineages"] = {"cells": len(both), "called by new model": both["stable-gene model"].value_counts().to_dict(), "Unknown by new model": int((both["stable-gene model|call"] == "Unknown").sum()),
                                                      "protein name": both.truth.fillna("unnamed").value_counts().to_dict()}
    s["no doublet sign"] = ~s.in_top.astype(bool) & ~(s.mixed == 1)
    clean = {}
    for m in MODELS:
        ok = lineage(s[m]) == s.receptor
        clean[m] = {" / ".join(k): {"all": round(ok[g].mean(), 4), "without doublet signs": round(ok[g][s.loc[g, "no doublet sign"]].mean(), 4)} for k, g in s.groupby(["cohort", "receptor"]).groups.items()}
    report["share right with and without cells that look like doublets"] = clean
    # Post hoc: do the activation contrast and the lineage score survive once cells that look like doublets are gone?
    rng = np.random.default_rng(0)
    single = d[~d.in_top.astype(bool) & ~(d.mixed == 1)]
    report["post hoc, activated minus resting without doublet signs"] = contrast(single, activation_extremes(d).reindex(single.index), rng)
    x = single[single.date.isin(FIRST)]
    size = f[f.receptor == rc.B].groupby(["person", "clone"]).genes.transform("size").reindex(x.index)
    report["post hoc, E1 without doublet signs and expanded B-cell clones"] = score(recalls(x[~(size >= 10)], "receptor", [rc.T, rc.B], 20)[0], [rc.T, rc.B], rng)
    Path(out).write_text(json.dumps(report, indent=1, default=str) + "\n")
    print(json.dumps(report, indent=0, default=str))


if __name__ == "__main__":
    main(*sys.argv[1:3])
