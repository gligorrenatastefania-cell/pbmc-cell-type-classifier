"""The disease-robust test: protein rules, scoring and the frozen models. No download needed."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "robust"))

import protein_labels as pl  # noqa: E402
from common import balanced_accuracy  # noqa: E402
from score import MODELS, boot, ece  # noqa: E402

PANEL = ["CD3", "CD4", "CD8", "CD19", "CD56", "CD16", "CD14", "CD33", "CD64", "CD11b", "CD11c", "CD1c", "HLA-DR", "CD123", "CD303"]
HIGH = {
    pl.CD4: ["CD3", "CD4"], pl.CD8: ["CD3", "CD8"], pl.B: ["CD19", "HLA-DR"], pl.NK: ["CD56", "CD16"],
    pl.MONO: ["CD14", "CD33", "CD64", "CD11b", "CD11c", "HLA-DR"], pl.MONO16: ["CD16", "CD11c", "HLA-DR", "CD33"], pl.DC: ["CD1c", "CD11c", "HLA-DR"],
}


def invented(seed=0, n=300):
    rng = np.random.default_rng(seed)
    truth = np.repeat(list(HIGH), n)
    counts = pd.DataFrame(rng.poisson(6, (len(truth), len(PANEL))), columns=PANEL)
    for t, markers in HIGH.items():
        counts.loc[truth == t, markers] += rng.poisson(200, (n, len(markers)))
    return counts, truth


def test_rules_find_invented_cells():
    counts, truth = invented()
    given, _, _ = pl.label(counts.to_numpy(), PANEL, np.repeat("one", len(counts)))
    named = pd.notna(given)
    assert named.mean() > 0.9
    assert (given[named] == truth[named]).mean() > 0.99


def test_double_positive_and_empty_cells_stay_unnamed():
    counts, truth = invented()
    counts.loc[:49, "CD19"] += 200          # T cell stuck to a B cell
    counts.loc[50:99] = 0                   # no protein measured
    given, _, _ = pl.label(counts.to_numpy(), PANEL, np.repeat("one", len(counts)))
    assert pd.isna(given[:100]).all()


def test_no_cd3_means_no_names():
    counts, _ = invented()
    counts = counts.drop(columns="CD3")
    given, _, _ = pl.label(counts.to_numpy(), list(counts), np.repeat("one", len(counts)))
    assert pd.isna(given).all()


def test_marker_names():
    assert [pl.clean(n) for n in ("ADT-CD3", "AB_CD19", "CD303|BDCA-2", "CD11c")] == ["CD3", "CD19", "CD303", "CD11C"]


def test_balanced_accuracy_counts_types_equally():
    truth = ["B cell"] * 100 + ["CD4+ T cell"] * 20 + ["CD8+ T cell"] * 20 + ["Dendritic cell"] * 5
    given = ["B cell"] * 100 + ["CD8+ T cell"] * 20 + ["CD8+ T cell"] * 20 + ["B cell"] * 5
    assert np.isclose(balanced_accuracy(truth, given, ["x"] * 145)["x"], 2 / 3)      # 5 dendritic cells are too few
    assert balanced_accuracy(truth, given, ["x"] * 145, merge_t=True).empty          # only two types left


def test_calibration_and_bootstrap():
    assert np.isclose(ece(np.array([0.95] * 100), np.array([1] * 95 + [0] * 5)), 0)
    people = pd.DataFrame({"cohort": ["a"] * 10 + ["b"] * 40})
    r = boot(pd.Series([0.1] * 10 + [0.3] * 40), people, ["a", "b"], np.random.default_rng(0))
    assert np.isclose(r["difference"], 0.2) and np.allclose(r["ci"], 0.2)


def test_frozen_models_are_complete():
    for kind in ("stable", "variable"):
        meta = json.loads((ROOT / "models" / "robust" / f"{kind}.json").read_text())
        w = np.load(ROOT / "models" / "robust" / f"{kind}.npz")
        assert w["coef"].shape == (len(meta["classes"]), len(meta["genes"])) and np.isfinite(w["coef"]).all()
        assert sorted(meta["classes"]) == sorted(pl.TYPES)


def test_reported_verdict_follows_from_the_people_table():
    r = json.loads((ROOT / "results" / "robust" / "final_test.json").read_text())
    t = pd.read_csv(ROOT / "results" / "robust" / "final_test.people.csv")
    t = t[t.sick & (t.disease != "ICU control") & t.cohort.isin(["Sepsis", "Infections"])]
    for m in MODELS[:5]:
        d = (t["stable-gene model"] - t[m]).groupby(t.cohort).mean()
        assert np.isclose(d.mean(), r["7 types"]["stable-gene model minus"][m]["difference"], atol=1e-4)
    assert r["7 types"]["beats every existing classifier"] and r["T cells as one"]["beats every existing classifier"]
    assert not r["T cells as one"]["stable genes help"]
