"""Score all classifiers against the protein names (protocols/disease_robust_identity.md).

Usage: python scripts/robust/score.py FOLDER OUT.json NAME[,NAME...]:COHORT[:apart] ...
Each NAME needs FOLDER/NAME.plab (protein names), NAME.pred (predictions) and NAME.obs (donor, disease; "healthy" for controls).
Cohorts marked "apart" are described but take no part in the tests. "ICU control" is neither patient nor healthy.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from common import balanced_accuracy

MODELS = ["v0.5.2", "CellTypist", "CellTypist, voting", "SingleR", "all-gene model", "stable-gene model"]
NEW, CONTROL, OLD = "stable-gene model", "all-gene model", MODELS[:4]
DRAWS = 10000


def read(folder, names, cohort):
    rows = []
    for n in names.split(","):
        obs, truth, pred = (pd.read_pickle(Path(folder) / f"{n}.{e}") for e in ("obs", "plab", "pred"))
        d = pd.concat([obs[["donor", "disease"]].astype(str), truth.rename("truth"), pred], axis=1)
        rows.append(d)
    d = pd.concat(rows)
    d["cohort"] = cohort
    d["sick"] = d.disease != "healthy"
    d["person"] = cohort + "|" + d.donor + np.where(d.sick, "", "|healthy")   # malaria volunteers appear in both groups
    return d


def ece(conf, ok, bins=10):
    b = np.minimum((conf * bins).astype(int), bins - 1)
    t = pd.DataFrame({"b": b, "c": conf, "o": ok}).groupby("b").agg(c=("c", "mean"), o=("o", "mean"), n=("c", "size"))
    return float((t.n * (t.c - t.o).abs()).sum() / t.n.sum())


def person_table(d, merge_t=False):
    named = d[d.truth.notna()]
    return pd.DataFrame({m: balanced_accuracy(named.truth, named[m], named.person, merge_t) for m in MODELS})


def boot(values, people, cohorts, rng):
    """Mean over cohorts of the mean over people, resampling people inside each cohort."""
    est, draws = [], []
    for c in cohorts:
        v = values[(people.cohort == c).to_numpy()].dropna().to_numpy()
        est.append(v.mean())
        draws.append(v[rng.integers(0, len(v), (DRAWS, len(v)))].mean(1))
    draws = np.mean(draws, axis=0)
    return {"difference": float(np.mean(est)), "ci": np.percentile(draws, [2.5, 97.5]).tolist(), "by cohort": dict(zip(cohorts, map(float, est)))}


def drop(values, people, cohorts, rng):
    """Patients minus healthy people inside each cohort, then averaged."""
    est, draws, used = [], [], []
    for c in cohorts:
        a, b = (values[((people.cohort == c) & (people.sick == s)).to_numpy()].dropna().to_numpy() for s in (True, False))
        if len(a) < 3 or len(b) < 3:
            continue
        used.append(c)
        est.append(a.mean() - b.mean())
        draws.append(a[rng.integers(0, len(a), (DRAWS, len(a)))].mean(1) - b[rng.integers(0, len(b), (DRAWS, len(b)))].mean(1))
    return {"patients minus healthy": float(np.mean(est)), "ci": np.percentile(np.mean(draws, axis=0), [2.5, 97.5]).tolist(), "by cohort": dict(zip(used, map(float, est)))}


def group_report(d):
    """Unknown share, accuracy of named cells and calibration: per person, then averaged."""
    out = {}
    named = d[d.truth.notna()]
    for m in MODELS:
        r = {}
        for merge in (False, True):
            r["balanced accuracy" + (", T cells as one" if merge else "")] = float(balanced_accuracy(named.truth, named[m], named.person, merge).mean())
        ok = (named[m] == named.truth)
        by = named.person
        r["accuracy, all scored cells"] = float(ok.groupby(by).mean().mean())
        if f"{m}|call" in named:
            unk = named[f"{m}|call"] == "Unknown"
            r["Unknown share"] = float(unk.groupby(by).mean().mean())
            r["Unknown share, all cells"] = float((d[f"{m}|call"] == "Unknown").groupby(d.person).mean().mean())
            r["accuracy when named"] = float(ok[~unk].groupby(by[~unk]).mean().mean())
            conf = named[f"{m}|conf"]
            r["stated minus true, named cells"] = float((conf[~unk] - ok[~unk]).groupby(by[~unk]).mean().mean())
            r["calibration error"] = float(np.mean([ece(conf[i].to_numpy(float), ok[i].to_numpy(float)) for _, i in named.groupby("person").groups.items()])) if named.index.is_unique else None
        out[m] = r
    return out


def errors(d, m):
    named = d[d.truth.notna()]
    t = pd.crosstab([named.person, named.truth], named[m])
    t = t[t.sum(1) >= 20]
    t = t.div(t.sum(1), axis=0).groupby("truth").mean()
    return json.loads(t.round(4).to_json(orient="index"))


def main(folder, out, *specs):
    rng = np.random.default_rng(0)
    specs = [s.split(":") for s in specs]
    d = pd.concat([read(folder, *s[:2]) for s in specs])
    d.index = np.arange(len(d))
    report = {"cohorts": {}, "by disease": {}, "errors": {}}
    d["group"] = np.where(d.disease == "ICU control", "ICU controls", np.where(d.sick, "patients", "healthy"))
    for (c, s), g in d.groupby(["cohort", "group"]):
        key = f"{c}, {s}"
        report["cohorts"][key] = {"people": int(g.person.nunique()), "cells": len(g), "named by protein": float(g.truth.notna().mean()),
                                  "types": g.truth.value_counts().to_dict(), "models": group_report(g)}
        report["errors"][key] = {m: errors(g, m) for m in MODELS}
    for merge, title in ((False, "7 types"), (True, "T cells as one")):
        t = person_table(d, merge)
        people = d.drop_duplicates("person").set_index("person")[["cohort", "sick", "disease"]].loc[t.index]
        others = (people.disease == "ICU control").to_numpy()
        if not merge:
            t.join(people).round(5).to_csv(Path(out).with_suffix(".people.csv"))
            report["by disease"] = json.loads(t.join(people).groupby(["cohort", "disease"])[MODELS].agg(["mean", "size"]).stack(0, future_stack=True)
                                              .round(4).reset_index().to_json(orient="records"))
        primary = [s[1] for s in specs if len(s) == 2]
        t, people = t[~others], people[~others]
        sick = people.sick.to_numpy()
        test = {m: boot((t[NEW] - t[m])[sick], people[sick], primary, rng) for m in OLD + [CONTROL]}
        wins = {m: r["ci"][0] > 0 and min(r["by cohort"].values()) > 0 for m, r in test.items()}
        report[title] = {"stable-gene model minus": test, "wins": wins, "beats every existing classifier": all(wins[m] for m in OLD),
                         "stable genes help": wins[CONTROL],
                         "all-gene model minus": {m: boot((t[CONTROL] - t[m])[sick], people[sick], primary, rng) for m in OLD},
                         "effect of disease": {m: drop(t[m], people, primary, rng) for m in MODELS}}
    Path(out).write_text(json.dumps(report, indent=1) + "\n")
    print(pd.DataFrame({k: {m: v["models"][m]["balanced accuracy"] for m in MODELS} for k, v in report["cohorts"].items()}).round(3).to_string())
    for title in ("7 types", "T cells as one"):
        r = report[title]
        print(title, {m: (round(v["difference"], 3), np.round(v["ci"], 3).tolist()) for m, v in r["stable-gene model minus"].items()}, r["wins"])
        print("  disease effect", {m: (round(v["patients minus healthy"], 3), np.round(v["ci"], 3).tolist()) for m, v in r["effect of disease"].items()})


if __name__ == "__main__":
    main(*sys.argv[1:])
