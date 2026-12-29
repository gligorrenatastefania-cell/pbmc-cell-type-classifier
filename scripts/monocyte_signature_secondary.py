"""Secondary analyses of the CD14+ monocyte signature in autoimmune disease.

Usage: monocyte_signature_secondary.py expression.csv.gz donors.csv gene_sets.json out.json
The rules are in protocols/monocyte_signature_autoimmune.md; none of these results can rescue the main test.
"""
import json
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

import monocyte_signature as m

WANG = "GSE135779 GSE157278 GSE138266 GSE198616 GSE231794 GSE194315 GSE185857 GSE207633".split()
# steroids at sampling, from the sample table of GSE207633 (1 = on steroids)
STEROID = {"Inactive_593": 0, "Inactive_594": 0, "Inactive_641": 1, "Inactive_812": 0, "Inactive_353": 0,
           "Active_704": 0, "Active_794": 1, "Active_673": 0, "Active_1056": 1, "Active_805": 1,
           "Active_1295": 0, "Active_1087": 1}


def short(r):
    return {k: r[k] for k in ("effect", "ci", "tau", "p", "k")}


def scores(X, sets):
    ref = m.reference_genes(X.columns)
    base = X[ref].mean(axis=1)
    T = pd.DataFrame({"signature": m.score(X, m.GENES, ref),
                      "signature without RNASE2": m.score(X, [g for g in m.GENES if g != "RNASE2"], ref)})
    for name, genes in sets.items():
        T[name] = X[[g for g in genes if g in X and g not in m.GENES]].mean(axis=1) - base
    T["S100 minus HLA"] = X[["S100A8", "S100A9", "S100A12"]].mean(axis=1) - X[["HLA-DRA", "HLA-DRB1", "CD74"]].mean(axis=1)
    return T


def covariates(N):
    out = {}
    for cv in ["age", "sex", "chem", "genes", "mt", "cells"]:
        q = N[N[cv].notna()].copy()
        q["ill"] = (q.disease != "control").astype(int)
        q["block"] = q.study + q["arm"]
        q = q[q.groupby("block").ill.transform("nunique") > 1]
        a = smf.ols("signature ~ ill + C(block)", q).fit(cov_type="HC3")
        b = smf.ols(f"signature ~ ill + C(block) + {'C(' + cv + ')' if cv in ('sex', 'chem') else cv}", q).fit(cov_type="HC3")
        own = [i for i in b.params.index if cv in i]
        out[cv] = dict(donors=len(q), studies=int(q.study.nunique()), ill_before=a.params["ill"],
                       ci_before=a.conf_int().loc["ill"].tolist(), ill_after=b.params["ill"],
                       ci_after=b.conf_int().loc["ill"].tolist(), covariate=b.params[own[0]], covariate_p=b.pvalues[own[0]])
    return out


def genes(X, M):
    """Every CD14+ monocyte identity gene: shared across studies, or changed in one disease only."""
    ref = m.reference_genes(X.columns)
    names = ref + [g for g in m.GENES if g in X]
    V = X.loc[M.index, names].sub(X.loc[M.index, ref].mean(axis=1), axis=0)
    shared, hits = {}, {}
    for g in names:
        ok = V[g].dropna().index
        if not len(ok):
            continue
        c = m.contrasts(V.loc[ok, g], M.loc[ok])
        if not len(c):
            continue
        b = m.by_study(c)
        if len(b) >= 12:
            shared[g] = short(m.combine(b.effect, b["var"]))
    for (st, arm), d in M.groupby(["study", "arm"]):
        ctl = V.loc[d.index[d.disease == "control"]]
        for gr, y in d[d.disease != "control"].groupby("group"):
            if len(y) < 3 or len(ctl) < 3:
                continue
            x = V.loc[y.index]
            p = pd.Series(stats.ttest_ind(x, ctl, equal_var=False).pvalue, index=names).dropna()
            e = (x.mean() - ctl.mean())[p.index]
            hits[(y.disease.iloc[0], st, gr)] = e[(stats.false_discovery_control(p) < .05) & (e.abs() > .5)]
    G = pd.DataFrame(shared).T
    G["fdr"] = stats.false_discovery_control(G.p.astype(float))
    by = {}
    for (dis, _, _), e in hits.items():
        by.setdefault(dis, {}).update(e.to_dict())
    count = pd.Series([g for d in by.values() for g in d]).value_counts()
    return G, {"tested": len(G), "shared at 5% FDR": int((G.fdr < .05).sum()), "p below 0.01": int((G.p < .01).sum()),
               "expected below 0.01 by chance": len(G) * .01, "smallest FDR": float(G.fdr.min()),
               "genes changed per disease (5% FDR, more than 0.5 log2)": {
                   d: {"total": len(v), "in no other disease": sum(count[g] == 1 for g in v),
                       "largest": dict(sorted(v.items(), key=lambda i: -abs(i[1]))[:8])} for d, v in by.items()},
               "genes changed in 3 or more diseases": count[count >= 3].to_dict()}


def main():
    X = pd.read_csv(sys.argv[1], index_col=0)
    D = pd.read_csv(sys.argv[2], index_col=0)
    sets = json.load(open(sys.argv[3]))
    M = D[D.main]
    T = scores(X, sets)
    N = T.join(D).loc[M.index]
    out = {"known signatures": {k: short(m.meta(T.loc[M.index, k], M)[1]) for k in T}}
    out["genes in common with the 12"] = {k: sorted(set(v) & set(m.GENES)) for k, v in sets.items()}
    block = N.study + "|" + N["arm"] + "|" + N.group
    adj = {}
    for k in [c for c in T if not c.startswith("signature")]:
        x, y = (N[c] - N[c].groupby(block).transform("mean") for c in (k, "signature"))
        b = (x * y).sum() / (x * x).sum()
        adj[k] = dict(correlation=float(np.corrcoef(x, y)[0, 1]), **short(m.meta(N.signature - b * N[k], M)[1]))
    out["signature after adjusting for"] = adj
    out["covariates"] = covariates(N)
    sub = {"without lupus": M[M.disease != "lupus"], "without GSE138266 (controls not healthy)": M[M.study != "GSE138266"],
           "without Kawasaki and systemic juvenile arthritis": M[~M.disease.isin(["Kawasaki", "systemic juvenile arthritis"])],
           "cohorts of Wang 2025": M[M.study.isin(WANG)], "other cohorts": M[~M.study.isin(WANG)],
           "with ulcerative colitis": D[D.main | (D.study == "GSE125527")]}
    sub.update({"leave out " + s: M[M.study != s] for s in sorted(M.study.unique())})
    out["subsets"] = {k: short(m.meta(T.loc[d.index, "signature"], d)[1]) for k, d in sub.items()}
    out["Wang module 1, by cohort source"] = {k: short(m.meta(T.loc[sub[k].index, "Wang_module1"], sub[k])[1]) for k in ("cohorts of Wang 2025", "other cohorts")}
    A = T.join(D)
    z = A[A.study == "GSE207633"]
    on = z.index.str.split("|").str[1].map(STEROID)
    out["systemic juvenile arthritis, steroids"] = {f"{g}, {'on' if s else 'off'} steroids": dict(mean=v.signature.mean(), n=len(v))
        for (g, s), v in z.groupby(["group", on])} | {"healthy": dict(mean=z[z.disease == "control"].signature.mean(), n=5)}
    pairs = {}
    for st, a, b, pat in (("GSE168732", "Kawasaki", "Kawasaki after IVIG", r"Patient (\d+)"),
                          ("GSE227835", "Seronegative MG pre-treatment", "Seronegative MG post-treatment", r"_(\d+)$")):
        q = A[(A.study == st)].assign(p=lambda d: d.index.str.extract(pat, expand=False))
        w = q[q.group.isin([a, b])].pivot(index="p", columns="group", values="signature")
        t = stats.ttest_1samp((w[b] - w[a]).dropna(), 0)
        pairs[b] = dict(change=float((w[b] - w[a]).mean()), ci=list(t.confidence_interval()), p=t.pvalue, n=int(len(w)),
                        controls=q[q.disease == "control"].signature.mean(), before=w[a].mean(), after=w[b].mean())
    out["same patients before and after treatment"] = pairs
    G, out["all monocyte identity genes"] = genes(X, M)
    json.dump(out, open(sys.argv[4], "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=lambda v: round(float(v), 3)))


if __name__ == "__main__":
    main()
