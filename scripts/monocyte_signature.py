"""The test fixed in protocols/monocyte_signature_autoimmune.md, from one table of donors.

    python scripts/monocyte_signature.py <monocyte_pseudobulk.csv.gz> <donors.csv> <out.json>

The first table has one row per donor and one column per gene: log2(counts per million + 10) of the
donor's CD14+ monocytes. The second gives study, contrast group and disease of each donor.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
GENES = ["LILRA5", "CEACAM4", "LILRB4", "MTARC1", "STAC3", "FFAR2", "FPR1", "STAB1", "TCN2", "MXD1", "ADM",
         "RNASE2"]


def reference_genes(columns):
    g = pd.read_csv(ROOT / "protocols" / "identity_genes.csv")
    g = g[(g["type"] == "CD14+ monocyte") & g["gene"].isin(columns)]["gene"]
    return [x for x in g if x not in GENES and not x.startswith("FCGR1BP")]


def score(expr, genes, reference):
    genes = [g for g in genes if g in expr]
    return expr[genes].mean(axis=1, skipna=True) - expr[reference].mean(axis=1, skipna=True)


def effect(p, c):
    """Difference of means, its variance, Welch 95% interval and Hedges' g."""
    d, vp, vc = p.mean() - c.mean(), p.var(ddof=1) / len(p), c.var(ddof=1) / len(c)
    v = vp + vc
    df = v**2 / (vp**2 / (len(p) - 1) + vc**2 / (len(c) - 1))
    half = stats.t.ppf(0.975, df) * v**0.5
    s = (((len(p) - 1) * p.var(ddof=1) + (len(c) - 1) * c.var(ddof=1)) / (len(p) + len(c) - 2)) ** 0.5
    j = 1 - 3 / (4 * (len(p) + len(c)) - 9)
    return {"effect": d, "var": v, "ci": [d - half, d + half], "g": j * d / s, "n": [len(p), len(c)]}


def combine(d, v):
    """Random effects: Paule-Mandel between-study variance, Hartung-Knapp interval."""
    d, v = np.asarray(d, float), np.asarray(v, float)
    k = len(d)

    def q(t):
        w = 1 / (v + t)
        return (w * (d - (w * d).sum() / w.sum()) ** 2).sum() - (k - 1)

    tau2 = 0.0 if q(0) <= 0 else optimize.brentq(q, 0, 1e3)
    w = 1 / (v + tau2)
    mu = (w * d).sum() / w.sum()
    se = max((w * (d - mu) ** 2).sum() / (k - 1) / w.sum(), 1 / w.sum()) ** 0.5  # never narrower than the plain one
    half = stats.t.ppf(0.975, k - 1) * se
    return {"effect": mu, "ci": [mu - half, mu + half], "tau": tau2**0.5, "p": 2 * stats.t.sf(abs(mu / se), k - 1),
            "k": k}


def contrasts(s, donors):
    rows = []
    for (study, arm), x in donors.groupby(["study", "arm"]):
        control = s[x.index[x["disease"] == "control"]].dropna()
        for (disease, group), y in x[x["disease"] != "control"].groupby(["disease", "group"]):
            patients = s[y.index].dropna()
            if len(patients) >= 3 and len(control) >= 3:
                rows.append({"study": study, "arm": arm, "disease": disease, "group": group, **effect(patients, control)})
    return pd.DataFrame(rows)


def by_study(c):
    """Contrasts of one study share controls: average effect, average variance (no gain from repetition)."""
    return c.groupby("study")[["effect", "var"]].mean()


def meta(s, donors):
    c = contrasts(s, donors)
    b = by_study(c)
    return c, combine(b["effect"], b["var"])


def main(expr_file, donor_file, out):
    expr = pd.read_csv(expr_file, index_col=0)
    donors = pd.read_csv(donor_file, index_col=0)
    donors = donors[donors["main"]]
    expr = expr.loc[donors.index]
    ref = reference_genes(expr.columns)
    s = score(expr, GENES, ref)
    c, m = meta(s, donors)
    disease = c.groupby("disease")["effect"].mean()
    _, m11 = meta(score(expr, [g for g in GENES if g != "RNASE2"], ref), donors)

    # random sets with similar expression: each gene replaced by one of its 30 nearest neighbours
    rng = np.random.default_rng(0)
    level = expr.mean()
    near = {g: (level[ref] - level[g]).abs().nsmallest(30).index.to_numpy() for g in GENES}
    random_effects = []
    for _ in range(1000):
        chosen = set()
        for g in GENES:
            pool = [x for x in near[g] if x not in chosen]
            chosen.add(rng.choice(pool))
        rest = [x for x in ref if x not in chosen]
        random_effects.append(meta(score(expr, sorted(chosen), rest), donors)[1]["effect"])
    beaten = float(np.mean(np.array(random_effects) < m["effect"]))

    genes = {}
    for g in GENES:
        try:
            genes[g] = meta(expr[g] - expr[ref].mean(axis=1), donors)[1]
        except (KeyError, ValueError):
            genes[g] = None
    rules = {"combined interval above 0": bool(m["ci"][0] > 0), "at least 70% of diseases above 0": bool((disease > 0).mean() >= 0.7),
             "holds without RNASE2": bool(m11["ci"][0] > 0), "beats 95% of random sets": bool(beaten >= 0.95)}
    result = {"rules": rules, "combined": m, "without_RNASE2": m11, "diseases": disease.to_dict(),
              "share_of_diseases_above_0": float((disease > 0).mean()), "random_sets_beaten": beaten,
              "contrasts": c.drop(columns="var").to_dict("records"), "genes": genes}
    Path(out).write_text(json.dumps(result, indent=1, default=lambda v: round(float(v), 4)))
    print(json.dumps({k: v for k, v in result.items() if k not in ("contrasts", "genes")}, indent=1, default=float))
    print(c.drop(columns=["var"]).round(2).to_string())
    print(pd.DataFrame({g: {"effect": x["effect"], "lo": x["ci"][0], "hi": x["ci"][1]} for g, x in genes.items() if x}).T.round(2))


if __name__ == "__main__":
    main(*sys.argv[1:4])
