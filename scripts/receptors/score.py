"""Score the frozen classifiers against receptors (protocols/receptor_validation.md).

Usage: python scripts/receptors/score.py FOLDER OUT.json [--masked]
FOLDER holds <cohort>.cells from load.py and <cohort><n>.pred from scripts/robust/predict_all.py. With --masked the predictions made without
receptor genes are used. Also writes OUT.people.csv, one row per person, class and model.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import receptor as rc  # noqa: E402

COHORTS = {"oesophagus": "Oesophageal cancer", "myeloma": "Myeloma", "rag": "RAG deficiency and healthy"}
FIRST = ["pre", "leukapheresis", "one"]                # the one sample per person of the main analysis
MODELS = ["stable-gene model", "all-gene model", "v0.5.2", "CellTypist", "CellTypist, voting", "SingleR"]
NEW, CONTROL, OLD = MODELS[0], MODELS[1], MODELS[2:]
CD4, CD8 = "CD4+ T cell", "CD8+ T cell"
T_NAMES = [CD4, CD8, "Other T cell"]
DRAWS = 10000


def read(folder, masked):
    rows = []
    for c, title in COHORTS.items():
        cells = pd.read_pickle(Path(folder) / f"{c}.cells")
        pred = pd.concat([pd.read_pickle(f) for f in sorted(Path(folder).glob(f"{c}?{'-masked' if masked else ''}.pred"))])
        assert len(pred) == len(cells) and pred.index.is_unique
        rows.append(cells.join(pred).assign(cohort=title))
    d = pd.concat(rows)
    d["sample"] = d.person                              # person + date
    d["person"] = d.cohort + "|" + d.donor.astype(str)
    d["clone_type"] = rc.clone_truth(d)                 # other members of the clone may come from any date of the same person
    return d


def lineage(names):
    return names.where(~names.isin(T_NAMES), rc.T)


def right(d, truth, model, kind):
    """Which cells a model names correctly; kind says how "Unknown" is treated. Cells it does not answer are NaN when they are to be left out."""
    name = d[model]
    call = d[f"{model}|call"] if f"{model}|call" in d else name
    if kind == "Unknown is an error":
        name = call
    ok = ((lineage(name) if truth == "receptor" else name) == d[truth]).astype(float)
    return ok.where(call != "Unknown") if kind == "only named cells" else ok


def recalls(d, truth, classes, least, models=MODELS, kind="every cell"):
    """Share right per person and class: rows person and class, columns models. Too few cells: missing."""
    d = d[d[truth].isin(classes)]
    ok = pd.DataFrame({m: right(d, truth, m, kind) for m in models})
    g = ok.groupby([d.cohort, d.person, d[truth]])
    return g.mean().where(g.count() >= least), g.size()


def cube(r, classes):
    """{cohort: array people x classes x models}, people without any class left out."""
    out = {}
    for c in COHORTS.values():
        if c not in r.index.get_level_values(0):
            continue
        x = r.loc[c]
        people = x.index.get_level_values(0).unique()
        a = np.stack([x.xs(k, level=1).reindex(people).to_numpy() if k in x.index.get_level_values(1) else np.full((len(people), x.shape[1]), np.nan) for k in classes], 1)
        a = a[~np.isnan(a).all((1, 2))]
        if len(a) and not np.isnan(np.nanmean(a, 0)).any():      # every class must be there
            out[c] = a
    return out


def score(r, classes, rng):
    """Mean of classes, each a mean over people; then over cohorts. Differences with intervals from drawing people within cohort."""
    import warnings
    warnings.simplefilter("ignore", RuntimeWarning)
    data = cube(r, classes)
    value = {c: np.nanmean(a, 0).mean(0) for c, a in data.items()}
    out = {"people": {c: [int((~np.isnan(a[:, k, 0])).sum()) for k in range(len(classes))] for c, a in data.items()},
           "classes": classes, "by class": {c: {m: dict(zip(classes, np.nanmean(a, 0)[:, j].round(5).tolist())) for j, m in enumerate(r.columns)} for c, a in data.items()},
           "score": {c: dict(zip(r.columns, v.round(5).tolist())) for c, v in value.items()}}
    if not data:
        return out
    j0 = list(r.columns).index(NEW)
    draws = []
    for a in data.values():
        x = a[:, :, [j0]] - a
        k = rng.integers(0, len(x), (DRAWS, len(x)))
        draws.append(np.stack([np.nanmean(x[k, i], axis=1) for i in range(len(classes))]).mean(0))
    d = np.nanmean(draws, axis=0) if len(draws) > 1 else draws[0]
    out["stable-gene model minus"] = {m: {"difference": float(np.mean([v[j0] - v[j] for v in value.values()])), "ci": np.nanpercentile(d[:, j], [2.5, 97.5]).round(5).tolist(),
                                          "by cohort": {c: float(v[j0] - v[j]) for c, v in value.items()}} for j, m in enumerate(r.columns) if m != NEW}
    return out


def kappa(d, rng):
    """Agreement of the CD4/CD8 name inside clones beyond chance; no protein is used."""
    d = d[(d.receptor == rc.T) & d.clone.notna()]
    out = {}
    for c, g in d.groupby("cohort"):
        out[c] = {}
        for m in MODELS:
            s = g[g[m].isin([CD4, CD8])]
            t = (s[m] == CD8).groupby([s.person, s.clone]).agg(["sum", "size"])
            t = t[t["size"] >= 2]
            k, n = t["sum"], t["size"]
            seen = 1 - (k * (k - 1) + (n - k) * (n - k - 1)) / (n * (n - 1))
            p = (k / n).groupby(level=0).transform("mean")
            by = pd.DataFrame({"seen": seen, "chance": 2 * p * (1 - p)}).groupby(level=0).sum().to_numpy()
            draw = by[rng.integers(0, len(by), (DRAWS, len(by)))].sum(1)
            out[c][m] = {"kappa": float(1 - by[:, 0].sum() / by[:, 1].sum()), "ci": np.nanpercentile(1 - draw[:, 0] / draw[:, 1], [2.5, 97.5]).round(4).tolist(), "clones": len(t), "people": len(by)}
    return out


def verdict(e1, e2):
    out = {}
    for m in OLD:
        a, b = e1["stable-gene model minus"][m], e2.get("stable-gene model minus", {}).get(m)
        out[m] = {"CD4/CD8 better (E2)": bool(b and b["ci"][0] > 0 and min(b["by cohort"].values()) > 0), "lineage not worse by a point (E1)": a["ci"][0] > -0.01, "lineage better (E1)": a["ci"][0] > 0}
        out[m]["biological advantage"] = out[m]["CD4/CD8 better (E2)"] and out[m]["lineage not worse by a point (E1)"]
    return out


def activated(d):
    """True: activated, False: resting, missing: neither or not readable. Same cut-offs as the name markers."""
    def p(m):
        return d[f"act_{m}"] if f"act_{m}" in d else pd.Series(np.nan, index=d.index)
    both = np.minimum(p("HLADR"), p("CD38"))
    t = pd.concat([both, p("CD69"), p("CD71")], axis=1).max(axis=1)
    b = pd.concat([p("CD69"), p("CD71"), p("CD86")], axis=1).max(axis=1)
    x = t.where(d.receptor == rc.T, b.where(d.receptor == rc.B))
    return pd.Series(np.select([x > .9, x < .1], [1.0, 0.0], np.nan), index=d.index)


def activation_extremes(d):
    """Top against bottom fifth of the average activation-protein level, ranked inside each sample and confirmed lineage."""
    cols = [f"clr_{m}" for m in ("HLADR", "CD38", "CD69", "CD71") if f"clr_{m}" in d]
    key = [d["sample"], d.library, d.receptor]
    z = d[cols].sub(d[cols].groupby(key).transform("mean")).div(d[cols].groupby(key).transform("std"))
    r = z.mean(axis=1).groupby([d["sample"], d.receptor]).rank(pct=True)
    return pd.Series(np.select([r > .8, r <= .2], [1.0, 0.0], np.nan), index=d.index)


def contrast(d, flag, rng, least=10):
    """Share right in flagged minus other cells of the same person, class by class."""
    out = {}
    for truth, classes in (("receptor", [rc.T, rc.B]), ("clone_type", [CD4, CD8])):
        for c, g in d.groupby("cohort"):
            for k in classes:
                s = g[(g[truth] == k) & flag.reindex(g.index).notna()]
                f = flag.reindex(s.index)
                ok = pd.DataFrame({m: right(s, truth, m, "every cell") for m in MODELS})
                n = ok[NEW].groupby([s.person, f]).size().unstack().reindex(columns=[0.0, 1.0])
                keep = n.index[(n >= least).all(axis=1)]
                if len(keep) < 3:
                    continue
                v = ok.groupby([s.person, f]).mean()
                on, off = v.xs(1.0, level=1).loc[keep], v.xs(0.0, level=1).loc[keep]
                i = rng.integers(0, len(keep), (DRAWS, len(keep)))
                out[f"{c}, {k}"] = {"people": len(keep), "cells": n.loc[keep].sum().astype(int).tolist(), **{m: {
                    "activated": float(on[m].mean()), "resting": float(off[m].mean()), "difference": float((on[m] - off[m]).mean()),
                    "ci": np.percentile((on[m] - off[m]).to_numpy()[i].mean(1), [2.5, 97.5]).round(4).tolist()} for m in MODELS}}
    return out


def patients_vs_healthy(d, rng):
    r, _ = recalls(d[d.cohort == COHORTS["rag"]], "receptor", [rc.T, rc.B], 20)
    ill = d.drop_duplicates("person").set_index("person").disease != "healthy"
    out = {}
    for k in (rc.T, rc.B):
        x = r.xs(k, level=2).droplevel(0).dropna(how="all")
        a, b = x[ill.reindex(x.index)], x[~ill.reindex(x.index)]
        i, j = rng.integers(0, len(a), (DRAWS, len(a))), rng.integers(0, len(b), (DRAWS, len(b)))
        out[k] = {"patients": len(a), "healthy": len(b), **{m: {"patients": float(a[m].mean()), "healthy": float(b[m].mean()), "ci of the difference": np.percentile(
            a[m].to_numpy()[i].mean(1) - b[m].to_numpy()[j].mean(1), [2.5, 97.5]).round(4).tolist()} for m in MODELS}}
    return out


def main(folder, out, masked=False):
    rng = np.random.default_rng(0)
    d = read(folder, masked)
    first = d[d.date.isin(FIRST)]
    report = {"receptor genes": "removed" if masked else "kept"}
    e1 = {"main": (first, "receptor", "every cell"), "after Unknown, only named cells": (first, "receptor", "only named cells"), "after Unknown, counted as an error": (first, "receptor", "Unknown is an error"),
          "cells the protein rules left unnamed": (first[first.truth.isna()], "receptor", "every cell"), "cells the protein rules named": (first[first.truth.notna()], "receptor", "every cell"),
          "one lineage, any chain": (first.assign(loose=np.where((first.tcr_chains > 0) & (first.bcr_chains == 0), rc.T, np.where((first.bcr_chains > 0) & (first.tcr_chains == 0), rc.B, None))), "loose", "every cell"),
          "all dates": (d.assign(person=d.person), "receptor", "every cell")}
    report["E1"] = {}
    for title, (x, truth, kind) in e1.items():
        x = x.assign(receptor=x[truth]) if truth == "loose" else x
        r, n = recalls(x, "receptor", [rc.T, rc.B], 20, kind=kind)
        report["E1"][title] = score(r, [rc.T, rc.B], rng)
        report["E1"][title]["cells"] = n.groupby(level=[0, 2]).sum().unstack().to_dict("index")
        if title == "main":
            people = [r.stack().rename("share right").reset_index().set_axis(["cohort", "person", "class", "model", "share right"], axis=1).assign(measure="E1")]
    # Written after the main result was seen: B-cell clones of 10 or more cells in one sample are tumour or plasma-cell clones, which only some models know.
    size = first[first.receptor == rc.B].groupby(["person", "clone"]).genes.transform("size").reindex(first.index)
    r, n = recalls(first[~(size >= 10)], "receptor", [rc.T, rc.B], 20)
    report["E1"]["post hoc, without expanded B-cell clones"] = score(r, [rc.T, rc.B], rng) | {"cells": n.groupby(level=[0, 2]).sum().unstack().to_dict("index")}
    e2 = {"main": (first, "every cell"), "after Unknown, only named cells": (first, "only named cells"), "after Unknown, counted as an error": (first, "Unknown is an error"),
          "cells the protein rules left unnamed": (first[first.truth.isna()], "every cell"), "all dates": (d, "every cell")}
    report["E2"] = {}
    for title, (x, kind) in e2.items():
        r, n = recalls(x, "clone_type", [CD4, CD8], 10, kind=kind)
        report["E2"][title] = score(r, [CD4, CD8], rng)
        report["E2"][title]["cells"] = n.groupby(level=[0, 2]).sum().unstack().to_dict("index")
        if title == "main":
            people.append(r.stack().rename("share right").reset_index().set_axis(["cohort", "person", "class", "model", "share right"], axis=1).assign(measure="E2"))
    report["E2"]["without cells called Other T cell"] = {}
    for m in OLD:
        x = first[first[m] != "Other T cell"]
        r, _ = recalls(x, "clone_type", [CD4, CD8], 10, models=[NEW, m])
        report["E2"]["without cells called Other T cell"][m] = score(r, [CD4, CD8], rng).get("stable-gene model minus", {}).get(m)
    report["E3"] = kappa(first, rng)
    report["verdict"] = verdict(report["E1"]["main"], report["E2"]["main"])
    report["activated minus resting, clear marker"] = contrast(d, activated(d), rng)
    report["activated minus resting, top against bottom fifth"] = contrast(d, activation_extremes(d), rng)
    report["RAG patients against healthy"] = patients_vs_healthy(first, rng)
    Path(out).write_text(json.dumps(report, indent=1) + "\n")
    pd.concat(people).round(5).to_csv(Path(out).with_suffix(".people.csv"), index=False)
    for e in ("E1", "E2"):
        for t, v in report[e].items():
            if "score" in v:
                print(f"\n{e} {t}", v["people"], v["cells"])
                print(pd.DataFrame(v["score"]).round(3).T.to_string())
                print({m: (round(100 * x["difference"], 1), (100 * np.array(x["ci"])).round(1).tolist()) for m, x in v.get("stable-gene model minus", {}).items()})
    print(json.dumps(report["verdict"], indent=0))


if __name__ == "__main__":
    main(*sys.argv[1:3], masked="--masked" in sys.argv)
