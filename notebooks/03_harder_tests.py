# %% [markdown]
# # Part 3: harder tests
#
# Parts 1 and 2 tested the model on healthy blood. Real studies are rarely that clean.
# This notebook asks four harder questions:
#
# * **A. Blood from patients.** Does the model still work on cells from people with lupus,
#   before and after their cells are stimulated with interferon (a strong immune signal
#   that changes the activity of hundreds of genes)?
# * **B. Deep learning.** Does a popular deep-learning method (scANVI) beat the simple
#   logistic regression?
# * **C. Finer cell types.** Can the model separate subtypes, such as naive and memory
#   T cells, and how does that compare with CellTypist?
# * **D. More samples.** Is it better to train on one big sample or on several smaller
#   samples of the same total size?
#
# As before, every choice is made on training data only, and results that disappoint are
# reported like the others.

# %%
import json
import os
import sys
import warnings
import logging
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
import seaborn as sns
from sklearn.metrics import accuracy_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict

from pbmc_celltype import annotate as an
from pbmc_celltype import data, evaluate as ev, model as mdl
from pbmc_celltype.predictor import Predictor

RESULTS = ROOT / "results"
FIG = RESULTS / "figures"
sc.settings.verbosity = 0
plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
metrics: dict = {}

final = Predictor.load("part2")  # the Part 2 model (trained on PBMC 10k)
ding = data.load_pbmcsca()
ding_type = ding.obs["CellType"].astype(str).values
ding_known = np.isin(ding_type, an.CELL_TYPES)


def run_celltypist(counts: ad.AnnData) -> pd.Series:
    x = counts.copy()
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    res = celltypist.annotate(x, model="Immune_All_Low.pkl", majority_voting=False)
    return res.predicted_labels["predicted_labels"].astype(str)

# %% [markdown]
# ## A. Blood from patients with lupus
#
# Kang et al. (2018, *Nature Biotechnology*) measured blood cells from 8 patients with lupus
# (an autoimmune disease), split into two parts: one left untreated (**control**) and one
# stimulated with interferon-beta (**stimulated**). The Seurat team labelled the cells.
# Their labels are mapped to this model's 8 types; "activated T cells" and red blood cells
# have no clean match and are left out, and plasmacytoid dendritic cells are again the
# type the model has never seen.

# %%
kang = data.load_ifnb()
to_broad = {"B": "B cell", "B Activated": "B cell", "CD14 Mono": "CD14+ monocyte",
            "CD16 Mono": "CD16+ monocyte", "CD4 Memory T": "CD4+ T cell",
            "CD4 Naive T": "CD4+ T cell", "CD8 T": "Cytotoxic T cell", "DC": "Dendritic cell",
            "Mk": "Megakaryocyte", "NK": "Natural killer cell",
            "pDC": "Plasmacytoid dendritic cell"}
kang.obs["truth"] = kang.obs["seurat_annotations"].astype(str).map(to_broad).fillna("left out")
kang.obs["condition"] = kang.obs["stim"].astype(str).map({"CTRL": "control", "STIM": "stimulated"})
res = final.predict(kang)
kang.obs["pred"], kang.obs["call"] = res["cell_type"].values, res["call"].values
kang.obs["celltypist"] = ev.map_celltypist(run_celltypist(kang)).values
print(f"{kang.n_obs:,} cells; {res['genes_in_model_found'].iloc[0]} of the model's "
      f"{len(final.genes)} genes are in this dataset")

scored = kang.obs[kang.obs.truth.isin(an.CELL_TYPES)].copy()
scored["correct"] = scored.truth == scored.pred
scored["correct_ct"] = scored.truth == scored.celltypist
summary_a = scored.groupby("condition").apply(lambda d: pd.Series({
    "cells": len(d),
    "accuracy (this model)": d.correct.mean(),
    "accuracy (CellTypist)": d.correct_ct.mean(),
    "set aside as Unknown": (d.call == "Unknown").mean(),
    "accuracy on cells kept": d.correct[d.call != "Unknown"].mean(),
}))
pdc = kang.obs[kang.obs.truth == "Plasmacytoid dendritic cell"]
summary_a["unseen pDCs called Unknown"] = (pdc.call == "Unknown").groupby(pdc.condition).mean()
metrics["A_patients"] = summary_a.round(4).to_dict("index")
summary_a.round(3)

# %%
per_type = scored.pivot_table(index="truth", columns="condition", values="correct", aggfunc="mean")
metrics["A_patients_per_type"] = per_type.round(4).to_dict("index")
cm = pd.crosstab(scored.truth, scored.pred, normalize="index")
fig, axes = plt.subplots(1, 2, figsize=(16, 6), gridspec_kw={"width_ratios": [1, 1.6], "wspace": 0.45})
per_type.plot.barh(ax=axes[0], color=["#3b6ea5", "#d08c3c"])
axes[0].set_xlim(0, 1); axes[0].set_xlabel("Accuracy"); axes[0].set_ylabel("")
axes[0].legend(title="", loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False)
axes[0].set_title("Lupus patients: accuracy per cell type")
sns.heatmap(cm, annot=True, fmt=".2f", cmap="Blues", cbar=False, ax=axes[1])
axes[1].set_xlabel("Predicted"); axes[1].set_ylabel(""); axes[1].set_title("Where the errors go (both conditions)")
plt.savefig(FIG / "10_lupus_patients.png"); plt.show()

# %% [markdown]
# **What this shows.** On blood from lupus patients the model is clearly weaker than on
# healthy blood, and CellTypist drops even more. Stimulation with interferon is **not** the
# main problem: stimulated cells even score a little higher than control cells. The errors point to the
# sample itself. Many classical monocytes are called CD16+ monocytes, and many cytotoxic
# T cells, B cells, NK cells and megakaryocytes are called CD4+ T cells, the type the model falls back
# on when a cell carries little information. A model trained on healthy blood should be
# checked before it is used on patients.

# %% [markdown]
# ## B. Deep learning: scANVI
#
# scANVI (part of scvi-tools) is a neural network that learns a compact description of each
# cell from its raw counts and predicts cell types from it. It is widely used and often
# listed in job adverts. Here it is trained on the same PBMC 10k cells and labels as the
# final logistic regression, with the same genes, and tested on the same cells. Two ways of
# using it on new data are tried: applying the trained network directly, and the
# recommended "query" step (scArches), which first adapts the network to the new data.

# %%
import torch
import scvi

torch.set_num_threads(4)
scvi.settings.seed = 0
scvi.settings.dl_num_workers = 0

raw10k = an.qc_filter(data.load_pbmc10k(), max_genes=5000, max_mt=15)
lab10k, _ = an.annotate(an.log_normalize(raw10k), drop_ambiguous=True)
keep = (lab10k.obs["cell_type"] != "Excluded").values
raw10k, lab10k = raw10k[keep].copy(), lab10k[keep].copy()

genes = final.genes
reference = raw10k[:, genes].copy()
reference.obs["label"] = lab10k.obs["cell_type"].astype(str).values
scvi.model.SCVI.setup_anndata(reference)
vae = scvi.model.SCVI(reference, n_latent=20)
vae.train(max_epochs=100, enable_progress_bar=False)
scanvi = scvi.model.SCANVI.from_scvi_model(vae, unlabeled_category="Unknown", labels_key="label")
scanvi.train(max_epochs=20, n_samples_per_label=100, enable_progress_bar=False)

def scanvi_query(counts: ad.AnnData, adapt: bool) -> np.ndarray:
    q = counts[:, [g for g in genes if g in counts.var_names]].copy()
    q.obs["label"] = "Unknown"
    scvi.model.SCANVI.prepare_query_anndata(q, scanvi)
    if not adapt:
        return np.asarray(scanvi.predict(q))
    qm = scvi.model.SCANVI.load_query_data(q, scanvi)
    qm.train(max_epochs=50, plan_kwargs={"weight_decay": 0.0}, check_val_every_n_epoch=None,
             enable_progress_bar=False)
    return np.asarray(qm.predict())

lr_ding = final.predict(ding)["cell_type"].values
sv_ding = scanvi_query(ding, adapt=False)
sv_ding_adapted = scanvi_query(ding, adapt=True)
sv_kang = scanvi_query(kang, adapt=False)

methods = ding.obs["Method"].astype(str).values
comp_b = pd.DataFrame({
    "logistic regression": pd.Series(lr_ding[ding_known] == ding_type[ding_known]).groupby(methods[ding_known]).mean(),
    "scANVI": pd.Series(sv_ding[ding_known] == ding_type[ding_known]).groupby(methods[ding_known]).mean(),
    "scANVI + query step": pd.Series(sv_ding_adapted[ding_known] == ding_type[ding_known]).groupby(methods[ding_known]).mean(),
})
comp_b.loc["all technologies"] = [accuracy_score(ding_type[ding_known], p[ding_known])
                                  for p in (lr_ding, sv_ding, sv_ding_adapted)]
kang_rows = kang.obs.truth.isin(an.CELL_TYPES).values
comp_b.loc["lupus patients"] = [accuracy_score(kang.obs.truth[kang_rows], kang.obs.pred[kang_rows]),
                                accuracy_score(kang.obs.truth[kang_rows], sv_kang[kang_rows]), np.nan]
metrics["B_deep_learning"] = comp_b.round(4).to_dict("index")
comp_b.round(3)

# %%
fig, ax = plt.subplots(figsize=(9, 5.5))
comp_b.plot.barh(ax=ax, color=["#3b6ea5", "#7aa874", "#c9dcbf"])
ax.set_xlim(0.4, 1); ax.invert_yaxis(); ax.set_xlabel("Accuracy"); ax.set_ylabel("")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8, frameon=False)
ax.set_title("Simple model vs deep learning, same training data")
plt.savefig(FIG / "11_deep_learning.png"); plt.show()

# %% [markdown]
# **What this shows.** Applied directly, scANVI beats the logistic regression overall on
# the 7-technology benchmark (84% vs 80%), mostly thanks to Seq-Well, Drop-seq and inDrops,
# while it is behind on CEL-Seq2 and Smart-seq2. It is clearly better on the lupus patients
# (74% vs 62%). The price is a neural network and many minutes of training instead of seconds. The recommended query step makes it
# *worse* here, probably because it adapts the network to the new data without any labels
# to anchor it. The logistic regression stays the model of this project
# because every decision can be read gene by gene, not because it is the most accurate.

# %% [markdown]
# ## C. Finer cell types
#
# The 8 broad types hide important differences. Inside the PBMC 10k sample, T and B cells
# are re-clustered and split, with marker genes, into:
# naive and memory CD4+ T cells, regulatory T cells, naive and effector/memory CD8+ T cells,
# and naive and memory B cells. A model is trained on these 12 types.
#
# (MAIT cells were also tried, but no cluster stood out clearly enough to label them.)

# %%
fine_labels, fine_scores = an.annotate_fine(lab10k)
X10k = mdl.feature_matrix(raw10k, genes)
y_fine = np.asarray(fine_labels.astype(str), dtype=object)
cv = StratifiedKFold(5, shuffle=True, random_state=0)
cv_fine = cross_val_predict(mdl.make_classifier(0.1), X10k, y_fine, cv=cv, n_jobs=-1)
fine_model = mdl.make_classifier(0.1).fit(X10k, y_fine)
counts_fine = pd.Series(y_fine).value_counts()
cv_by_type = pd.Series(cv_fine == y_fine).groupby(y_fine).mean()
fine_table = pd.DataFrame({"cells": counts_fine, "cross-validated accuracy": cv_by_type})
metrics["C_fine_types"] = {"cv_accuracy": float((cv_fine == y_fine).mean()),
                           "per_type": fine_table.round(4).to_dict("index")}
fine_table.round(3)

# %% [markdown]
# **Outside check.** The lupus dataset labels CD4+ T cells as naive or memory, so that one
# split can be checked against labels made by someone else. CellTypist's matching labels
# are "Tcm/Naive helper T cells" (counted as naive) and the effector/memory helper types
# (counted as memory); this matching is imperfect, because CellTypist groups *central
# memory* cells with naive ones.

# %%
cd4 = kang[kang.obs["seurat_annotations"].isin(["CD4 Naive T", "CD4 Memory T"])].copy()
truth_cd4 = np.asarray(cd4.obs["seurat_annotations"].astype(str).map({"CD4 Naive T": "naive", "CD4 Memory T": "memory"}), dtype=object)
ours = fine_model.predict(mdl.feature_matrix(cd4, genes))
ours_cd4 = pd.Series(ours).map({"CD4 naive T": "naive", "CD4 memory T": "memory",
                                "Regulatory T": "memory"}).fillna("other").to_numpy(dtype=object)
ct_fine = run_celltypist(cd4)
ct_map = {"Tcm/Naive helper T cells": "naive", "Tem/Effector helper T cells": "memory",
          "Tem/Effector helper T cells PD1+": "memory", "Type 1 helper T cells": "memory",
          "Type 17 helper T cells": "memory", "Follicular helper T cells": "memory",
          "Regulatory T cells": "memory", "Treg(diff)": "memory",
          "Memory CD4+ cytotoxic T cells": "memory"}
ct_cd4 = ct_fine.map(ct_map).fillna("other").to_numpy(dtype=object)
naive_memory = pd.DataFrame({
    "this model": [accuracy_score(truth_cd4, ours_cd4),
                   (ours_cd4[truth_cd4 == "naive"] == "naive").mean(),
                   (ours_cd4[truth_cd4 == "memory"] == "memory").mean()],
    "CellTypist": [accuracy_score(truth_cd4, ct_cd4),
                   (ct_cd4[truth_cd4 == "naive"] == "naive").mean(),
                   (ct_cd4[truth_cd4 == "memory"] == "memory").mean()],
}, index=["accuracy", "naive cells called naive", "memory cells called memory"])
metrics["C_fine_types"]["cd4_naive_memory_lupus"] = naive_memory.round(4).to_dict("index")
naive_memory.round(3)

# %% [markdown]
# **What this shows.** Inside its own sample the fine model is accurate on most subtypes;
# naive CD8+ T cells, the smallest T-cell group, are the hardest.
# On someone else's labels, telling naive from memory CD4+ T cells is much harder for both
# tools, and the two tools fail in opposite directions (see the table). Fine subtypes
# form a continuum, and where to draw the line differs between labelling schemes, so
# fine-type results should always be checked against the labels of the study at hand.

# %% [markdown]
# ## D. One big sample or several smaller ones?
#
# 10x Genomics has published several blood samples measured with three chemistry versions
# (v1, v2, v3). Each is labelled with the Part 2 method, then models are trained on:
# each sample alone; four smaller samples pooled and randomly cut down to the size of
# PBMC 10k (three different random cuts); and all samples together. All are tested on the
# 7-technology benchmark. (10x does not say whether these samples come from different
# people, so "several samples" is not guaranteed to mean "several donors".)

# %%
samples = {
    "PBMC 3k (v1)": (data.load_pbmc3k, 2500, 5),
    "PBMC 6k (v1)": (lambda: data.load_10x_sample("pbmc6k_v1"), 2500, 5),
    "PBMC 8k (v2)": (lambda: data.load_10x_sample("pbmc8k_v2"), 3500, 10),
    "PBMC 5k (v3)": (lambda: data.load_10x_sample("pbmc5k_v3"), 5000, 15),
    "PBMC 10k (v3)": (data.load_pbmc10k, 5000, 15),
}
labelled = {}
for name, (loader, max_genes, max_mt) in samples.items():
    raw = an.qc_filter(loader(), max_genes=max_genes, max_mt=max_mt)
    lab, _ = an.annotate(an.log_normalize(raw), drop_ambiguous=True)
    keep = (lab.obs["cell_type"] != "Excluded").values
    labelled[name] = (raw[keep].copy(), lab.obs["cell_type"][keep].astype(str).values)


def train_and_test(names, n_cells=None, seed=0):
    raws = [labelled[n][0] for n in names]
    y = np.concatenate([labelled[n][1] for n in names])
    shared = sorted(set.intersection(*[set(r.var_names) for r in raws]))
    pooled = ad.concat([r[:, shared] for r in raws], join="inner")
    pooled.obs_names_make_unique()
    if n_cells and n_cells < pooled.n_obs:
        pick = np.random.default_rng(seed).choice(pooled.n_obs, n_cells, replace=False)
        pooled, y = pooled[pick].copy(), y[pick]
    g = mdl.select_genes(pooled, list(ding.var_names))
    clf = mdl.make_classifier(0.1).fit(mdl.feature_matrix(pooled, g), y)
    pred = clf.predict(mdl.feature_matrix(ding, g))
    return accuracy_score(ding_type[ding_known], pred[ding_known]), pooled.n_obs


rows = [{"training data": f"{n} alone", "cells": train_and_test([n])[1], "accuracy": train_and_test([n])[0]}
        for n in samples]
four = ["PBMC 3k (v1)", "PBMC 6k (v1)", "PBMC 8k (v2)", "PBMC 5k (v3)"]
size10k = len(labelled["PBMC 10k (v3)"][1])
for seed in range(3):
    acc, n = train_and_test(four, n_cells=size10k, seed=seed)
    rows.append({"training data": f"4 smaller samples, cut to PBMC 10k size (random cut {seed + 1})",
                 "cells": n, "accuracy": acc})
acc, n = train_and_test(four)
rows.append({"training data": "4 smaller samples, all cells", "cells": n, "accuracy": acc})
acc, n = train_and_test(list(samples))
rows.append({"training data": "all 5 samples", "cells": n, "accuracy": acc})
table_d = pd.DataFrame(rows).set_index("training data")
metrics["D_samples"] = table_d.round(4).to_dict("index")
table_d.round(3)

# %%
fig, ax = plt.subplots(figsize=(8, 5))
colors = ["#9cb9d9"] * 5 + ["#7aa874"] * 3 + ["#d08c3c"] * 2
ax.barh(table_d.index, table_d["accuracy"], color=colors)
ax.set_xlim(0.7, 0.9); ax.invert_yaxis(); ax.set_xlabel("Accuracy on the 7-technology benchmark")
ax.set_title("One big sample or several smaller ones?")
plt.savefig(FIG / "12_samples.png"); plt.show()

# %% [markdown]
# **What this shows.** Pooling four smaller samples, cut to the same number of cells,
# gives a model about as good as the single big PBMC 10k sample (78% to 80% against 80%):
# variety between samples is worth as much as size. Adding cells beyond that does not help further. The
# single samples differ a lot (from about 74% to 80%), so the choice of training sample
# matters more than its size.

# %%
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, float) and np.isnan(o):
        return None
    return o

(RESULTS / "metrics_part3.json").write_text(json.dumps(_clean(metrics), indent=2))
print("saved results/metrics_part3.json")
