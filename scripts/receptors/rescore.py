"""Three corrections to the published test on sepsis and infections. No model, name or cell changes.

1. "Other T cell" (gamma-delta, dividing and NKT cells of CellTypist and SingleR) counts as a T cell when all T cells are one type.
2. Accuracy before and after the "Unknown" option, and at the same share of cells answered.
3. Effect of disease when the same volunteer gives a healthy and an ill sample.

Usage: python scripts/receptors/rescore.py CELLS.csv.gz OUT.json      (CELLS: one row per cell with truth and predictions)
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "robust"))
from common import MIN_CELLS, MIN_TYPES  # noqa: E402

MODELS = ["stable-gene model", "all-gene model", "v0.5.2", "CellTypist", "CellTypist, voting", "SingleR"]
NEW = MODELS[0]
T_NAMES = ["CD4+ T cell", "CD8+ T cell", "Other T cell"]
DRAWS = 10000


def one_t(names):
    return names.where(~names.isin(T_NAMES), "T cell")


def per_person(d, model, merge=False, answered=None):
    """Balanced accuracy per sample. `answered`: only these cells count, and a type still needs 20 of them."""
    t, g = d.truth, d[model]
    if merge:
        t, g = one_t(t), one_t(g)
    f = pd.DataFrame({"p": d["sample"], "t": t, "ok": t == g})
    if answered is not None:
        f = f[answered]
    r = f.groupby(["p", "t"]).ok.agg(["mean", "size"]).reset_index()
    r = r[r["size"] >= MIN_CELLS].groupby("p")["mean"].agg(["mean", "size"])
    return r["mean"][r["size"] >= MIN_TYPES]


def interval(draws):
    return np.percentile(draws, [2.5, 97.5]).round(5).tolist()


def advantage(table, info, rng):
    """New model minus each other one in patients: mean over people, then over cohorts; bootstrap of people within cohort."""
    out = {}
    for m in MODELS[1:]:
        est, draws = {}, []
        for c in sorted(info.cohort.unique()):
            v = (table[NEW] - table[m])[(info.cohort == c) & info.sick].dropna().to_numpy()
            est[c] = float(v.mean())
            draws.append(v[rng.integers(0, len(v), (DRAWS, len(v)))].mean(1))
        out[m] = {"difference": float(np.mean(list(est.values()))), "ci": interval(np.mean(draws, axis=0)), "by cohort": est}
    return out


def disease_effect(v, info, rng):
    """Patients minus healthy per cohort, averaged. People are drawn, not samples: a volunteer brings both of theirs along."""
    f = info.assign(v=v).dropna(subset="v")
    est, draws, clustered = {}, [], []
    for c, g in f.groupby("cohort"):
        s = g.pivot_table(index="participant", columns="sick", values="v")      # one row per human being, up to two samples
        ill, well = s[True].to_numpy(), s[False].to_numpy()
        est[c] = float(np.nanmean(ill) - np.nanmean(well))
        a, b = ill[~np.isnan(ill)], well[~np.isnan(well)]
        draws.append(a[rng.integers(0, len(a), (DRAWS, len(a)))].mean(1) - b[rng.integers(0, len(b), (DRAWS, len(b)))].mean(1))
        # three strata keep each draw balanced: ill only, healthy only, both
        kind = np.where(np.isnan(well), 0, np.where(np.isnan(ill), 1, 2))
        pick = np.hstack([np.flatnonzero(kind == k)[rng.integers(0, (kind == k).sum(), (DRAWS, (kind == k).sum()))] for k in np.unique(kind)])
        clustered.append(np.nanmean(ill[pick], axis=1) - np.nanmean(well[pick], axis=1))
    return {"difference": float(np.mean(list(est.values()))), "by cohort": est,
            "ci, samples as independent (as published)": interval(np.mean(draws, axis=0)),
            "ci, people drawn with all their samples": interval(np.mean(clustered, axis=0))}


def mixed_model(v, info):
    import statsmodels.formula.api as smf
    f = info.assign(v=v).dropna(subset="v")
    f = f.assign(ill=f.sick.astype(int))
    warnings.simplefilter("ignore")      # with four repeated people the person term can sit at its limit
    r = smf.mixedlm("v ~ ill + C(cohort)", f, groups=f.participant).fit(reml=True)
    return {"difference": float(r.params["ill"]), "ci": r.conf_int().loc["ill"].round(5).tolist(), "samples": len(f), "people": int(f.participant.nunique())}


def main(cells, out):
    rng = np.random.default_rng(0)
    d = pd.read_csv(cells, low_memory=False)
    d = d[d.cohort.isin(["Sepsis", "Infections"]) & (d.disease != "ICU control") & d.truth.notna()].reset_index(drop=True)
    d["donor"] = d.donor.astype(str)
    d["sick"] = d.disease != "healthy"
    d["participant"] = d.cohort + "|" + d.donor
    d["sample"] = d.participant + np.where(d.sick, "|ill", "|healthy")
    info = d.drop_duplicates("sample").set_index("sample")[["cohort", "sick", "participant", "disease"]].sort_index()
    group = info.cohort + ", " + np.where(info.sick, "patients", "healthy")
    twice = info.participant[info.participant.duplicated()].tolist()
    report = {"people": int(info.participant.nunique()), "samples": len(info), "people with a healthy and an ill sample": twice}

    # 1. T cells as one type
    old = pd.DataFrame({m: per_person(d.assign(**{m: d[m].replace("Other T cell", "Other T cell (wrong)")}), m, True) for m in MODELS}).reindex(info.index)
    new = pd.DataFrame({m: per_person(d, m, True) for m in MODELS}).reindex(info.index)
    seven = pd.DataFrame({m: per_person(d, m) for m in MODELS}).reindex(info.index)
    report["T cells as one"] = {
        "before the correction": {"accuracy": old.groupby(group).mean().round(5).to_dict(), "advantage": advantage(old, info, rng)},
        "corrected": {"accuracy": new.groupby(group).mean().round(5).to_dict(), "advantage": advantage(new, info, rng)}}
    report["7 types"] = {"accuracy": seven.groupby(group).mean().round(5).to_dict()}

    # 2. before and after Unknown
    unk = {}
    for m in MODELS:
        if f"{m}|call" not in d:
            unk[m] = "no Unknown option in this run"
            continue
        named = d[f"{m}|call"] != "Unknown"
        d["with unknown"] = d[m].where(named, "Unknown")
        rank = d.groupby("sample")[f"{m}|conf"].rank(pct=True, ascending=False)
        rows = {"before: every cell gets a name": seven[m],
                "after: only cells that got a name": per_person(d, m, answered=named).reindex(info.index),
                "after: Unknown counted as an error": per_person(d, "with unknown").reindex(info.index),
                "share of cells named": named.groupby(d["sample"]).mean().reindex(info.index),
                "surest 90% of each sample": per_person(d, m, answered=rank <= .9).reindex(info.index),
                "surest 80% of each sample": per_person(d, m, answered=rank <= .8).reindex(info.index)}
        unk[m] = {k: v.groupby(group).mean().round(5).to_dict() for k, v in rows.items()}
    report["Unknown"] = unk

    # 3. effect of disease
    effect = {}
    for title, table in (("7 types", seven), ("T cells as one", new)):
        effect[title] = {}
        for m in MODELS:
            pair = info.assign(v=table[m]).pivot_table(index="participant", columns="sick", values="v").dropna()
            once = ~(info.participant.isin(twice) & info.sick)        # volunteers counted only as healthy
            effect[title][m] = {**disease_effect(table[m], info, rng), "mixed model with a term per person": mixed_model(table[m], info),
                                "volunteers used only as healthy": disease_effect(table[m][once], info[once], rng),
                                "same volunteer, ill minus healthy": (pair[True] - pair[False]).round(5).to_dict()}
    report["effect of disease"] = effect
    Path(out).write_text(json.dumps(report, indent=1) + "\n")
    print(new.groupby(group).mean().round(3).T.to_string())
    for k in ("before the correction", "corrected"):
        print(k, {m: (round(100 * v["difference"], 1), (100 * np.array(v["ci"])).round(1).tolist()) for m, v in report["T cells as one"][k]["advantage"].items()})
    for m, v in unk.items():
        print(m, pd.DataFrame(v).round(3).to_string() if isinstance(v, dict) else v)
    for t in effect:
        for m, v in effect[t].items():
            print(t, m, *[(round(100 * x["difference"], 1), (100 * np.array(x.get("ci") or x["ci, people drawn with all their samples"])).round(1).tolist())
                          for x in (v, v["mixed model with a term per person"], v["volunteers used only as healthy"])],
                  (100 * np.array(v["ci, samples as independent (as published)"])).round(1).tolist(), [round(100 * x, 1) for x in v["same volunteer, ill minus healthy"].values()])


if __name__ == "__main__":
    main(*sys.argv[1:3])
