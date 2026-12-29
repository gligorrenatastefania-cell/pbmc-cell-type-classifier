# %% [markdown]
# # Part 5: does the per-sample correction hold up on new patients?
#
# In Part 4 a simple per-sample correction lifted accuracy on one set of lupus patients
# from 62% to 88%. But the idea was chosen while looking at that very dataset, and one
# dataset can mislead. This notebook repeats the test on **73 patients and 43 healthy donors
# from five other studies**, never used in this project.
#
# The rules (datasets, cell-type matching, one correction per donor, how success is judged)
# were written down **before any result was seen**: see `protocols/external_patients.md`.
# All five datasets are reported.
#
# **Correction made after the first run.** In v0.5.0 this test used the models of v0.4.1
# exactly as they were, as the rules asked. Later it turned out that their training had
# stopped before reaching its final solution (see the README), so both models were trained
# again, to the end, and the same test was repeated with the same rules and the same cells.
# The first run's verdicts were: helps (lupus), hurts (COVID-19, Wilk), unclear (the other three).
#
# Data: CELLxGENE Census, downloaded with `scripts/fetch_external.py`.

# %%
import json
import logging
import os
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
logging.disable(logging.WARNING)
ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src"))
os.environ.setdefault("CELLTYPIST_FOLDER", str(ROOT / "data" / "celltypist"))

import anndata as ad
import celltypist
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr

from pbmc_celltype import evaluate as ev
from pbmc_celltype.external import DATASETS, LABEL_MAP, LEFT_OUT
from pbmc_celltype.predictor import Predictor

sc.settings.verbosity = 0
plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
PDC = "Plasmacytoid dendritic cell"
plain, corrected = Predictor.load("part2"), Predictor.load("part4")

tables = []
for name in DATASETS:
    a = ad.read_h5ad(ROOT / "data" / "external" / f"{name}.h5ad")
    cells = a.obs[["donor_id", "disease", "cell_type"]].astype(str)
    cells["dataset"] = name
    cells["truth"] = cells["cell_type"].map(LABEL_MAP).fillna(LEFT_OUT)
    p = plain.predict(a)
    c = corrected.predict(a, samples=cells["donor_id"].values)
    cells["plain"], cells["plain_call"] = p["cell_type"], p["call"]
    cells["corrected"], cells["corrected_call"] = c["cell_type"], c["call"]
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    ct = celltypist.annotate(a, model="Immune_All_Low.pkl", majority_voting=False)
    cells["celltypist"] = ev.map_celltypist(ct.predicted_labels["predicted_labels"].astype(str)).values
    tables.append(cells)
cells = pd.concat(tables)
scored = cells[~cells["truth"].isin([LEFT_OUT, PDC])].copy()
for m in ("plain", "corrected", "celltypist"):
    scored[f"{m}_ok"] = scored[m] == scored["truth"]
print(f"{len(cells):,} cells, {len(scored):,} with one of the model's 8 types")

# %% [markdown]
# ## Accuracy per person
#
# Accuracy is computed for each donor and then averaged, so every person counts equally.
# The interval shows how much the average gain could vary with a different choice of people
# (95% bootstrap). The correction is confirmed only if the whole interval is above zero.

# %%
donors = scored.groupby(["dataset", "disease", "donor_id"]).agg(
    cells=("truth", "size"), plain=("plain_ok", "mean"), corrected=("corrected_ok", "mean"),
    celltypist=("celltypist_ok", "mean")).reset_index()
donors["largest_type"] = [
    g["truth"].value_counts(normalize=True).iloc[0]
    for _, g in scored.groupby(["dataset", "disease", "donor_id"])]
donors = donors[donors["cells"] >= 200].copy()
donors["gain"] = donors["corrected"] - donors["plain"]
donors["group"] = np.where(donors["disease"] == "normal", "healthy", "patients")


def interval(gain):
    draws = np.random.default_rng(0).choice(gain, (10000, len(gain))).mean(axis=1)
    return np.quantile(draws, [0.025, 0.975])


rows = {}
for name in DATASETS:
    for group in ("patients", "healthy"):
        d = donors[(donors["dataset"] == name) & (donors["group"] == group)]
        q = scored[(scored["dataset"] == name) & ((scored["disease"] == "normal") == (group == "healthy"))]
        low, high = interval(d["gain"].to_numpy())
        verdict = "helps" if low > 0 else "hurts" if high < 0 else "unclear"
        rows[(DATASETS[name][1], group)] = {
            "people": len(d), "without correction": d["plain"].mean(),
            "with correction": d["corrected"].mean(), "CellTypist": d["celltypist"].mean(),
            "gain": d["gain"].mean(), "gain low": low, "gain high": high,
            "people improved": int((d["gain"] > 0).sum()), "verdict": verdict,
            "balanced, without": q.groupby("truth")["plain_ok"].mean().mean(),
            "balanced, with": q.groupby("truth")["corrected_ok"].mean().mean(),
            "Unknown, without": (q["plain_call"] == "Unknown").mean(),
            "Unknown, with": (q["corrected_call"] == "Unknown").mean(),
            "kept accuracy, without": q["plain_ok"][q["plain_call"] != "Unknown"].mean(),
            "kept accuracy, with": q["corrected_ok"][q["corrected_call"] != "Unknown"].mean(),
        }
result = pd.DataFrame(rows).T
result.iloc[:, :9]

# %%
result.iloc[:, 9:].astype(float).round(3)

# %%
fig, axes = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"wspace": 0.3, "width_ratios": [1, 1]})
pat = result.xs("patients", level=1)
ypos = np.arange(len(pat))
colors = pat["verdict"].map({"helps": "#7aa874", "hurts": "#c0504d", "unclear": "#8c8c8c"})
gain, low, high = (100 * pat[k].astype(float).to_numpy() for k in ("gain", "gain low", "gain high"))
for i in ypos:
    axes[0].plot([low[i], high[i]], [i, i], color=colors.iloc[i], lw=3)
    axes[0].plot(gain[i], i, "o", color=colors.iloc[i], ms=9)
axes[0].axvline(0, color="black", lw=0.8)
axes[0].set_yticks(ypos, [f"{n} ({k})" for n, k in zip(pat.index, pat["people"])])
axes[0].invert_yaxis()
axes[0].set_xlabel("Change in accuracy with the correction (points)")
axes[0].set_title("Patients: gain and 95% interval")
axes[1].axhline(0, color="black", lw=0.8)
for group, color in (("patients", "#d08c3c"), ("healthy", "#3b6ea5")):
    d = donors[donors["group"] == group]
    axes[1].scatter(100 * d["largest_type"], 100 * d["gain"], s=22, alpha=0.75, color=color, label=group)
axes[1].set_xlabel("Share of the most common cell type in the sample (%)")
axes[1].set_ylabel("Change in accuracy (points)")
axes[1].set_title("Each person: unusual samples can lose a lot")
axes[1].legend(frameon=False)
plt.savefig(ROOT / "results" / "figures" / "16_external_patients.png")
plt.show()

# %% [markdown]
# ## Who loses most?
#
# This part was decided **after** seeing the results, so it is a clue, not a pre-planned
# test. The people who lose most often have a sample dominated by one cell type. Is that the
# reason? Across all people the link is weak (rank correlation below), so a direct
# experiment is made: in each lupus-study sample, other cells are removed at random until
# 80% of the sample is one chosen type. The **same remaining cells** are then
# scored with the average taken from the full sample and from the lopsided one.

# %%
rho, pval = spearmanr(donors["largest_type"], donors["gain"])
print(f"rank correlation between 'share of the most common type' and gain: {rho:.2f} (p = {pval:.2g})")
donors.sort_values("gain").head(6)[["dataset", "disease", "largest_type", "plain", "corrected", "gain"]].round(2)

# %%
a = ad.read_h5ad(ROOT / "data" / "external" / "lupus.h5ad")
c = cells[cells["dataset"] == "lupus"]
rng = np.random.default_rng(0)
trials = []
for kind in ("B cell", "Natural killer cell", "CD14+ monocyte", "CD4+ T cell"):
    for donor in sorted(c["donor_id"].unique()):
        mine = np.where((c["donor_id"] == donor).values)[0]
        is_kind = (c["truth"].values[mine] == kind)
        if is_kind.sum() < 100:
            continue
        others = rng.choice(mine[~is_kind], min((~is_kind).sum(), is_kind.sum() // 4), replace=False)
        rows_kept = np.sort(np.concatenate([mine[is_kind], others]))
        t = c["truth"].values[rows_kept]
        ok = ~np.isin(t, [LEFT_OUT, PDC])
        lopsided = corrected.predict(a[rows_kept])["cell_type"].values
        trials.append({"80% of the sample is": kind,
                       "no correction": (c["plain"].values[rows_kept] == t)[ok].mean(),
                       "average from full sample": (c["corrected"].values[rows_kept] == t)[ok].mean(),
                       "average from lopsided sample": (lopsided == t)[ok].mean()})
lopsided_table = pd.DataFrame(trials).groupby("80% of the sample is").agg("mean")
lopsided_table.insert(0, "people", pd.DataFrame(trials)["80% of the sample is"].value_counts())
lopsided_table.round(3)

# %%
per_type = scored.groupby(["dataset", "truth"])[["plain_ok", "corrected_ok", "celltypist_ok"]].mean()
per_type.round(2)

# %% [markdown]
# **What this shows.** The big gain of Part 4 does **not** hold for patients in general.
# The correction gives a small, consistent gain on a second lupus study and no clear change
# in the other four datasets.
#
# The experiment shows one real danger: when most cells in a sample are B cells or NK
# cells, the sample's average *is* that cell type, and subtracting it erases the very
# signal the model needs. With 80% B cells, accuracy on the same cells falls from 96% to
# 47%. This explains the worst cases, but not every loss. The check made in Part 4 missed
# it, because there cells were only *removed*, never made dominant.
#
# So the correction is **no longer the default**. The app and the command line use the
# plain Part 2 model; the corrected one stays available (`--model part4`) for samples
# with a usual mix of cells that look technically different from healthy 10x data.
#
# Two other points. In the rheumatoid arthritis study both this model and CellTypist do
# poorly, and almost no cell labelled "dendritic" by the authors is recognised by either. A later
# check (`results/robustness.json`) points to the data: 91% of these cells have fewer than 500
# detected genes, and accuracy rises from 60% (under 200 genes) to 88% (500 or more). And in juvenile dermatomyositis,
# where proteins helped to make the labels, naive CD8+ T cells are again called CD4+, the known limit from Part 4;
# CellTypist is clearly better there.

# %%
metrics = {"patients_and_healthy": {f"{a} / {b}": {k: (v if isinstance(v, (str, int)) else round(float(v), 4))
                                                   for k, v in r.items()} for (a, b), r in rows.items()},
           "largest_type_vs_gain": {"spearman": round(float(rho), 4)},
           "lopsided_samples": lopsided_table.astype(float).round(4).to_dict("index")}
(ROOT / "results" / "metrics_part5.json").write_text(json.dumps(metrics, indent=2))
donors.round(4).to_csv(ROOT / "results" / "external_patients_per_person.csv", index=False)
print("saved results/metrics_part5.json")
