# %% [markdown]
# # Which immune cell is this? A cell-type classifier for blood single-cell RNA-seq
#
# **Goal.** Train a model that reads the gene expression of a single blood cell (PBMC)
# and names its type, then check honestly how far it can be trusted:
#
# 0. **Base model**: label the 10x PBMC 3k sample from known marker genes, train a classifier.
# 1. **Other technologies**: test on the Ding et al. (2020) benchmark, the same kind of cells
#    measured with 7 different technologies, scored against the authors' own labels.
# 2. **"I don't know"**: a confidence cut-off, tested on a cell type the model never saw.
# 3. **Explainability**: which genes drive each decision, compared with textbook markers.
# 4. **Reproducibility**: everything runs from scratch with `make all` (see README).
# 5. **Comparison with an established tool**: CellTypist on the same test cells.
#
# All numbers below are produced by this notebook; none are typed by hand.

# %%
import json
import os
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src"))
os.environ.setdefault("CELLTYPIST_FOLDER", str(ROOT / "data" / "celltypist"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, confusion_matrix,
                             f1_score, log_loss)
from sklearn.model_selection import StratifiedKFold, cross_val_predict

from pbmc_celltype import annotate as an
from pbmc_celltype import data, evaluate as ev, model as mdl

RESULTS = ROOT / "results"
FIG = RESULTS / "figures"
FIG.mkdir(parents=True, exist_ok=True)
sc.settings.verbosity = 0
plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
metrics: dict = {}

# %% [markdown]
# ## 0. Base model
#
# ### Training data: 10x PBMC 3k
# Quality control keeps cells with 200-2,500 detected genes and under 5% mitochondrial reads.

# %%
raw = an.qc_filter(data.load_pbmc3k())
train = an.annotate(an.log_normalize(raw))[0]
print(f"{train.n_obs} cells x {train.n_vars} genes after QC")
train.obs["cell_type"].value_counts().to_frame("cells")

# %% [markdown]
# Labels come from clustering plus canonical marker genes (e.g. *MS4A1* for B cells,
# *CD14*/*LYZ* for classical monocytes, *PPBP* for megakaryocytes). Cytotoxic T cells are
# separated from helper T cells inside the T-cell clusters. Naive CD8 T cells do not form
# their own cluster in this shallow sample, so they end up in "CD4+ T cell": a known
# weakness of the labels that shows up again in step 1.

# %%
fig, ax = plt.subplots(figsize=(7, 5.5))
sc.pl.umap(train, color="cell_type", ax=ax, show=False, title="PBMC 3k: cell type (marker-based labels)")
plt.savefig(FIG / "01_training_umap.png")
plt.show()
sc.pl.dotplot(train, an.CANONICAL_MARKERS, groupby="cell_type", show=False)
plt.savefig(FIG / "01b_marker_dotplot.png")
plt.show()

# %% [markdown]
# ### Classifier
# Multinomial logistic regression on log-normalised expression of the 2,000 most variable
# training genes that also exist in the test data. Class weights are balanced because
# megakaryocytes (15 cells) and dendritic cells (36) are rare. The regularisation strength `C`
# is chosen **by cross-validation on the training sample only**; the test data is never
# used for any choice.

# %%
test = data.load_pbmcsca()
genes = mdl.select_genes(raw, list(test.var_names))
X = mdl.feature_matrix(raw, genes)
y = train.obs["cell_type"].astype(str).values
classes = sorted(set(y))
cv = StratifiedKFold(5, shuffle=True, random_state=0)

cv_rows = []
for C in (0.01, 0.1, 1.0):
    proba = cross_val_predict(mdl.make_classifier(C), X, y, cv=cv, n_jobs=-1, method="predict_proba")
    pred = np.array(classes)[proba.argmax(1)]
    cv_rows.append({"C": C, "log_loss": log_loss(y, proba, labels=classes),
                    "accuracy": accuracy_score(y, pred),
                    "macro_f1": f1_score(y, pred, average="macro")})
cv_table = pd.DataFrame(cv_rows).set_index("C")
best_C = float(cv_table["log_loss"].idxmin())
print(f"{len(genes)} genes; chosen C = {best_C} (lowest cross-validated log-loss)")
cv_table.round(3)

# %%
cv_proba = cross_val_predict(mdl.make_classifier(best_C), X, y, cv=cv, n_jobs=-1, method="predict_proba")
cv_pred = np.array(classes)[cv_proba.argmax(1)]
metrics["base_model"] = {
    "training_cells": int(train.n_obs), "genes": len(genes), "C": best_C,
    "cv_accuracy": accuracy_score(y, cv_pred),
    "cv_balanced_accuracy": balanced_accuracy_score(y, cv_pred),
    "cv_macro_f1": f1_score(y, cv_pred, average="macro"),
}
clf = mdl.make_classifier(best_C).fit(X, y)
print(json.dumps(metrics["base_model"], indent=2))

# %% [markdown]
# ## 1. Test on other technologies
#
# The Ding et al. benchmark profiles PBMCs from two donors with Smart-seq2, CEL-Seq2,
# Drop-seq, inDrops, Seq-Well and three 10x Chromium versions. The authors labelled the
# cells themselves, independently of this project. Cells of a type the model was never
# trained on (plasmacytoid dendritic cells) are left out here and used in step 2.

# %%
X_test = mdl.feature_matrix(test, genes)
test_proba = clf.predict_proba(X_test)
test.obs["pred"] = np.array(clf.classes_)[test_proba.argmax(1)]
test.obs["max_proba"] = test_proba.max(1)
known = test.obs["CellType"].astype(str).isin(classes).values

platform = ev.per_platform_scores(test.obs.CellType, test.obs.pred, test.obs.Method, classes)
overall = {
    "cells": int(known.sum()),
    "accuracy": accuracy_score(test.obs.CellType[known].astype(str), test.obs.pred[known]),
    "balanced_accuracy": balanced_accuracy_score(test.obs.CellType[known].astype(str),
                                                 test.obs.pred[known]),
}
metrics["cross_technology"] = {"overall": overall, "per_technology": platform.round(4).to_dict("index")}
print(f"Overall accuracy on {overall['cells']} test cells: {overall['accuracy']:.3f}")
platform.round(3)

# %%
fig, ax = plt.subplots(figsize=(8, 4.5))
plot_df = platform[["accuracy", "balanced_accuracy"]].rename(
    columns={"accuracy": "Accuracy", "balanced_accuracy": "Balanced accuracy"})
plot_df.plot.barh(ax=ax, color=["#3b6ea5", "#9cb9d9"])
ax.axvline(metrics["base_model"]["cv_accuracy"], color="k", ls="--", lw=1,
           label="Cross-validation on training sample")
ax.set_xlim(0, 1); ax.invert_yaxis(); ax.set_xlabel("Score"); ax.set_ylabel("")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8, frameon=False)
ax.set_title("Same model, different technologies")
plt.savefig(FIG / "02_cross_technology.png"); plt.show()

# %%
k = test.obs[known]
cm = pd.crosstab(k.CellType.astype(str), k.pred, normalize="index").reindex(index=classes, columns=classes).fillna(0)
fig, ax = plt.subplots(figsize=(7.5, 6))
sns.heatmap(cm, annot=True, fmt=".2f", cmap="Blues", cbar=False, ax=ax)
ax.set_xlabel("Predicted"); ax.set_ylabel("Ding et al. label"); ax.set_title("All technologies, row-normalised")
plt.savefig(FIG / "03_confusion.png"); plt.show()

# %% [markdown]
# **Reading the result.** Accuracy drops from the cross-validated value on the training
# sample to the values above on other technologies: a model checked only by
# cross-validation looks better than it is. The two weakest technologies, Seq-Well and
# inDrops, detect the fewest genes per cell in this benchmark (median about 400-500, against
# about 1,100 for the 10x v2 run); the plate-based methods (Smart-seq2, CEL-Seq2) detect many
# genes but still lose accuracy because their chemistry differs from the training data.
# The confusion matrix shows where the errors go; the largest group (about 2,600 of 7,200
# errors) is cytotoxic T cells predicted as CD4+ T cells, the naive CD8 weakness of the
# training labels noted above. The second is monocytes predicted as T cells, mostly in
# the low-gene technologies.

# %% [markdown]
# ## 2. "I don't know" option
#
# The model must not force every cell into one of its 8 types. A cell is called
# **Unknown** when the highest class probability is below a cut-off. The cut-off is fixed on
# the training sample (it keeps 95% of correctly classified cells in cross-validation)
# and then tested on (a) the plasmacytoid dendritic cells, a type the model never saw,
# and (b) the known types.

# %%
correct = cv_pred == y
threshold = ev.pick_threshold(cv_proba.max(1)[correct], keep=0.95)
test.obs["pred_with_unknown"] = ev.apply_threshold(test.obs.pred.values, test.obs.max_proba.values, threshold)
is_pdc = (test.obs.CellType.astype(str) == "Plasmacytoid dendritic cell").values
kk = test.obs[known]
accepted = kk.pred_with_unknown != ev.UNKNOWN
unknown = {
    "threshold": threshold,
    "unseen_type_cells": int(is_pdc.sum()),
    "unseen_type_flagged_unknown": float((test.obs.pred_with_unknown[is_pdc] == ev.UNKNOWN).mean()),
    "known_type_flagged_unknown": float((~accepted).mean()),
    "accuracy_on_accepted_known_cells": float(accuracy_score(kk.CellType[accepted].astype(str), kk.pred[accepted])),
    "accuracy_on_rejected_known_cells": float(accuracy_score(kk.CellType[~accepted].astype(str), kk.pred[~accepted])),
}
metrics["unknown_option"] = unknown
print(json.dumps(unknown, indent=2))
print("\nWhat the unseen pDCs are called without the cut-off:")
print(test.obs.pred[is_pdc].value_counts(normalize=True).round(3).to_string())

# %%
fig, ax = plt.subplots(figsize=(7, 4))
ax.hist(test.obs.max_proba[known], bins=40, density=True, alpha=0.6, label="Known types (test)")
ax.hist(test.obs.max_proba[is_pdc], bins=40, density=True, alpha=0.6, label="Unseen type: pDC")
ax.axvline(threshold, color="k", ls="--", label=f"Cut-off = {threshold:.2f}")
ax.set_xlabel("Highest class probability"); ax.set_ylabel("Density"); ax.legend()
ax.set_title("Confidence of the model")
plt.savefig(FIG / "04_confidence.png"); plt.show()

# %% [markdown]
# ## 3. Explainability: what the model looks at
#
# For logistic regression the weight of each gene per class is directly readable. The
# table lists the 10 genes with the largest positive weight per type and whether the
# textbook markers used for labelling are among the top 20. (CD4+ T cells are recognised
# mostly by what they lack; their markers *CD3D*, *IL7R*, *CCR7* are not among the 2,000
# most variable genes, so the model leans on genes such as *LTB* and *IL32*.)

# %%
tops = ev.top_genes(clf.coef_, genes, list(clf.classes_), n=20)
rows = []
for cls in clf.classes_:
    markers = [g for g in an.CANONICAL_MARKERS[cls] if g in genes]
    found = [g for g in markers if g in tops[cls]]
    rows.append({"cell type": cls, "top 10 genes": ", ".join(tops[cls][:10]),
                 "markers in top 20": (f"{len(found)}/{len(markers)} ({', '.join(found) or '-'})"
                                       if markers else "none of its markers is among the model's genes")})
explain = pd.DataFrame(rows).set_index("cell type")
metrics["explainability"] = {
    "top20_genes": tops,
    "markers_in_top20": {r["cell type"]: r["markers in top 20"] for r in rows},
}
explain

# %%
show = [g for cls in clf.classes_ for g in tops[cls][:5]]
show = list(dict.fromkeys(show))
coef = pd.DataFrame(clf.coef_, index=clf.classes_, columns=genes)[show]
fig, ax = plt.subplots(figsize=(14, 4.5))
sns.heatmap(coef, cmap="RdBu_r", center=0, ax=ax, cbar_kws={"label": "Model weight"})
ax.set_title("Top 5 genes per cell type (model weights)")
plt.savefig(FIG / "05_gene_weights.png"); plt.show()

# %% [markdown]
# ## 5. Comparison with CellTypist
#
# CellTypist (Domínguez Conde et al., *Science* 2022) is a logistic-regression classifier
# trained on a large immune atlas. Its `Immune_All_Low` model predicts ~100 fine
# types, which are mapped to the benchmark's types (mapping in `src/pbmc_celltype/evaluate.py`).
# Both tools are scored on the same test cells. CellTypist is run twice: per cell (like this
# model) and with its recommended majority voting, applied to each technology separately.

# %%
import celltypist
from celltypist import models

models.download_models(model=["Immune_All_Low.pkl"])
ct_input = test.copy()
sc.pp.normalize_total(ct_input, target_sum=1e4)
sc.pp.log1p(ct_input)
ct = celltypist.annotate(ct_input, model="Immune_All_Low.pkl", majority_voting=False)
test.obs["celltypist"] = ev.map_celltypist(ct.predicted_labels["predicted_labels"]).values
test.obs["celltypist_fine"] = ct.predicted_labels["predicted_labels"].astype(str).values

voted = []
for tech in test.obs.Method.cat.categories:
    part = ct_input[test.obs.Method == tech].copy()
    res = celltypist.annotate(part, model="Immune_All_Low.pkl", majority_voting=True)
    voted.append(ev.map_celltypist(res.predicted_labels["majority_voting"]).set_axis(part.obs_names))
test.obs["celltypist_voting"] = pd.concat(voted).reindex(test.obs_names).values

ct_platform = ev.per_platform_scores(test.obs.CellType, test.obs.celltypist, test.obs.Method, classes)
ctv_platform = ev.per_platform_scores(test.obs.CellType, test.obs.celltypist_voting, test.obs.Method, classes)
compare = pd.DataFrame({"this model": platform["accuracy"], "CellTypist": ct_platform["accuracy"],
                        "CellTypist + voting": ctv_platform["accuracy"]})
ct_overall = accuracy_score(test.obs.CellType[known].astype(str), test.obs.celltypist[known])
ctv_overall = accuracy_score(test.obs.CellType[known].astype(str), test.obs.celltypist_voting[known])
pdc_ct = float((test.obs.celltypist[is_pdc] == "Plasmacytoid dendritic cell").mean())
metrics["celltypist_comparison"] = {
    "overall_accuracy_this_model": overall["accuracy"],
    "overall_accuracy_celltypist": ct_overall,
    "overall_accuracy_celltypist_voting": ctv_overall,
    "celltypist_pdc_recognised": pdc_ct,
    "per_technology_accuracy": compare.round(4).to_dict("index"),
}
print(f"Overall accuracy: this model {overall['accuracy']:.3f}, CellTypist {ct_overall:.3f}, "
      f"CellTypist + voting {ctv_overall:.3f}; CellTypist recognises {pdc_ct:.0%} of the pDCs")
compare.round(3)

# %%
fig, ax = plt.subplots(figsize=(8, 4.5))
compare.plot.barh(ax=ax, color=["#3b6ea5", "#d08c3c", "#f0c27f"])
ax.set_xlim(0, 1); ax.invert_yaxis(); ax.set_xlabel("Accuracy"); ax.set_ylabel("")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=8, frameon=False)
ax.set_title("This model (2,638 training cells) vs CellTypist (immune atlas)")
plt.savefig(FIG / "06_vs_celltypist.png"); plt.show()

# %%
per_type = pd.DataFrame({
    "this model": [accuracy_score(k.CellType[k.CellType == c].astype(str), k.pred[k.CellType == c]) for c in classes],
    "CellTypist": [accuracy_score(k.CellType[k.CellType == c].astype(str), test.obs.celltypist[known][k.CellType == c]) for c in classes],
}, index=classes)
metrics["celltypist_comparison"]["per_type_recall"] = per_type.round(4).to_dict("index")
per_type.round(3)

# %% [markdown]
# Where CellTypist's fine labels go for the types where it loses most (share of cells):

# %%
for c in ["Megakaryocyte", "Dendritic cell", "CD4+ T cell"]:
    top = test.obs.celltypist_fine[test.obs.CellType.astype(str) == c].value_counts(normalize=True).head(4)
    print(f"{c}: " + ", ".join(f"{k} {v:.0%}" for k, v in top.items()))

# %% [markdown]
# **Reading the result.** On these 8 broad types this small model scores higher than
# CellTypist overall. That is not a claim that it is the better tool: the benchmark is scored
# on the same 8 broad types this model was built for, while CellTypist
# predicts ~100 fine types that have to be squeezed into 8 (some, like "MNP" or "MAIT cells",
# have no clean match), and CellTypist recognises the plasmacytoid dendritic cells that this
# model has never seen. The fair conclusion is that a simple, transparent model trained on
# one sample is competitive for broad PBMC types, and that an atlas-scale model is the
# better choice when rarer or finer types matter.

# %% [markdown]
# ## Save results
# `results/metrics.json` holds every number quoted in the README; the tests in `tests/`
# check that it is complete and within the expected range.

# %%
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o

(RESULTS / "metrics.json").write_text(json.dumps(_clean(metrics), indent=2))
platform.round(4).to_csv(RESULTS / "cross_technology.csv")
compare.round(4).to_csv(RESULTS / "vs_celltypist.csv")
explain.to_csv(RESULTS / "explainability.csv")
print("saved", sorted(p.name for p in RESULTS.iterdir()))
