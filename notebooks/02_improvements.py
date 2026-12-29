# %% [markdown]
# # Part 2: making the classifier better, and checking whether it really is
#
# Part 1 ([`pbmc_cell_types.ipynb`](pbmc_cell_types.ipynb)) built a first model and found its
# weak points. This notebook tries to fix them, one question at a time, and reports what
# worked **and what did not**:
#
# * **A. More training data.** Does a larger, deeper sample (10x PBMC 10k, ~10,600 cells)
#   fix the main error of Part 1 (cytotoxic T cells called helper T cells)?
# * **B. Training on several technologies.** If the model sees data from many lab
#   technologies, does it do better on a technology it has never seen?
# * **C. A better "I don't know".** Is "distance from anything seen in training" a better
#   way to spot unfamiliar cells than the model's own confidence?
# * **D. Final model** saved for the demo app.
#
# The test data is the same as in Part 1: the Ding et al. (2020) benchmark, where the same
# kind of blood cells were measured with 7 technologies and labelled by the authors.
# As before, no choice is made by looking at the test scores.

# %%
import json
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
sys.path.insert(0, str(ROOT / "src"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.metrics import accuracy_score, log_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict, train_test_split
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import normalize

from pbmc_celltype import annotate as an
from pbmc_celltype import data, evaluate as ev, model as mdl
from pbmc_celltype.predictor import Predictor

RESULTS = ROOT / "results"
FIG = RESULTS / "figures"
sc.settings.verbosity = 0
plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
part1 = json.loads((RESULTS / "metrics.json").read_text())
metrics: dict = {}

test = data.load_pbmcsca()
cell_type = test.obs["CellType"].astype(str).values
known = np.isin(cell_type, an.CELL_TYPES)
is_pdc = cell_type == "Plasmacytoid dendritic cell"
technology = test.obs["Method"].astype(str).values

# %% [markdown]
# ## A. More training data: the 10x PBMC 10k sample
#
# This sample has four times as many cells as PBMC 3k and was sequenced with a newer
# chemistry that detects more genes per cell, so the quality filters are adapted
# (up to 5,000 genes and 15% mitochondrial reads per cell). Labelling uses the same
# marker-based method as Part 1, with two additions that only matter for a larger sample:
#
# * plasmacytoid dendritic cells (pDCs) now form their own small cluster. They are left out
#   of training on purpose, so that they stay a cell type the model has never seen and can
#   still be used to test "I don't know" in section C;
# * a cluster that looks like two unrelated cell types at once (here B cell + monocyte)
#   is most likely made of *doublets*, two cells captured together, and is left out too.

# %%
raw10k = an.qc_filter(data.load_pbmc10k(), max_genes=5000, max_mt=15)
lab10k, report10k = an.annotate(an.log_normalize(raw10k), drop_ambiguous=True)
print(f"{lab10k.n_obs:,} cells after quality control")
print("Clusters left out:", {k: v for k, v in report10k["excluded_clusters"].items()})
keep = (lab10k.obs["cell_type"] != "Excluded").values
raw10k, y10k = raw10k[keep].copy(), lab10k.obs["cell_type"][keep].astype(str).values
pd.Series(y10k).value_counts().to_frame("cells used for training")

# %%
fig, ax = plt.subplots(figsize=(7, 5.5))
sc.pl.umap(lab10k, color="cell_type", ax=ax, show=False, title="PBMC 10k: cell type (marker-based labels)")
plt.savefig(FIG / "07_pbmc10k_umap.png"); plt.show()

# %% [markdown]
# Same classifier as Part 1 (logistic regression on the 2,000 most variable genes that the
# test data also has), with its one setting chosen by cross-validation on PBMC 10k only.

# %%
genes10k = mdl.select_genes(raw10k, list(test.var_names))
X10k = mdl.feature_matrix(raw10k, genes10k)
classes = sorted(set(y10k))
cv = StratifiedKFold(5, shuffle=True, random_state=0)
cv_loss = {}
for C in (0.01, 0.1, 1.0):
    p = cross_val_predict(mdl.make_classifier(C), X10k, y10k, cv=cv, n_jobs=-1, method="predict_proba")
    cv_loss[C] = log_loss(y10k, p, labels=classes)
best_C = min(cv_loss, key=cv_loss.get)
cv_proba = cross_val_predict(mdl.make_classifier(best_C), X10k, y10k, cv=cv, n_jobs=-1, method="predict_proba")
cv_pred = np.array(classes)[cv_proba.argmax(1)]
clf10k = mdl.make_classifier(best_C).fit(X10k, y10k)

X_test = mdl.feature_matrix(test, genes10k)
proba10k = clf10k.predict_proba(X_test)
pred10k = clf10k.classes_[proba10k.argmax(1)]
platform10k = ev.per_platform_scores(test.obs.CellType, pd.Series(pred10k, index=test.obs_names),
                                     test.obs.Method, an.CELL_TYPES)
overall10k = accuracy_score(cell_type[known], pred10k[known])
metrics["A_more_data"] = {
    "training_cells": int(len(y10k)), "genes": len(genes10k), "C": best_C,
    "cv_accuracy": accuracy_score(y10k, cv_pred),
    "test_accuracy": overall10k,
    "test_accuracy_pbmc3k_model": part1["cross_technology"]["overall"]["accuracy"],
    "per_technology_accuracy": platform10k["accuracy"].round(4).to_dict(),
}
compareA = pd.DataFrame({
    "PBMC 3k model (Part 1)": pd.Series({k: v["accuracy"] for k, v in
                                         part1["cross_technology"]["per_technology"].items()}),
    "PBMC 10k model": platform10k["accuracy"],
}).sort_values("PBMC 10k model", ascending=False)
print(f"Test accuracy, all technologies: {part1['cross_technology']['overall']['accuracy']:.3f} "
      f"(PBMC 3k model) -> {overall10k:.3f} (PBMC 10k model)")
compareA.round(3)

# %%
def error_counts(pred):
    d = pd.DataFrame({"true": cell_type[known], "predicted": pred[known]})
    d = d[d.true != d.predicted]
    return d.value_counts().rename("cells")

errors = pd.DataFrame({"PBMC 10k model": error_counts(pred10k)}).head(6)
metrics["A_more_data"]["top_errors"] = {f"{t} -> {p}": int(n) for (t, p), n in errors["PBMC 10k model"].items()}
errors

# %% [markdown]
# **What this shows.** More and deeper training data raises test accuracy on every
# technology. The biggest gain is on the hardest one, Seq-Well. The error of Part 1, cytotoxic T cells called helper
# T cells, is smaller, but some of it has turned into the opposite error (helper
# called cytotoxic). Errors now go both ways, which suggests the line
# between the two is simply fuzzy in shallow data and is drawn slightly differently by the
# marker rule used here and by the benchmark's authors.

# %% [markdown]
# ## B. Training on several technologies
#
# Here the model is trained on the benchmark itself, using the authors' labels: all
# technologies except one, then tested on the one left out. This is repeated 9 times, so
# that every technology is "the new one" once. Three versions are compared with the PBMC
# 10k model from section A:
#
# * **other technologies**: log-normalised expression, as everywhere else;
# * **other technologies, on/off genes**: each gene is only "detected" or "not detected",
#   an idea that could make low-depth technologies look more like the rest;
# * **other technologies + PBMC 10k** together.
#
# One caveat makes this test *easier* than real life: the benchmark has only two blood
# samples, so the left-out technology measured the same people as the training data.

# %%
rows = []
test_known = test[known].copy()
for tech in sorted(test_known.obs.Method.unique()):
    train_part = test_known[test_known.obs.Method != tech]
    test_mask = (test_known.obs.Method == tech).values
    held_out = test_known[test_mask]
    truth = held_out.obs.CellType.astype(str).values
    genes = mdl.select_genes(train_part, list(test.var_names))
    X_tr, X_te = mdl.feature_matrix(train_part, genes), mdl.feature_matrix(held_out, genes)
    y_tr = train_part.obs.CellType.astype(str).values
    row = {"technology": tech, "PBMC 10k model": accuracy_score(truth, pred10k[known][test_mask])}
    row["other technologies"] = accuracy_score(
        truth, mdl.make_classifier(best_C).fit(X_tr, y_tr).predict(X_te))
    on_off = lambda X: (X > 0).astype(np.float32)
    row["other technologies, on/off genes"] = accuracy_score(
        truth, mdl.make_classifier(best_C).fit(on_off(X_tr), y_tr).predict(on_off(X_te)))
    shared = [g for g in genes if g in set(raw10k.var_names)]
    X_both = sp.vstack([mdl.feature_matrix(train_part, shared), mdl.feature_matrix(raw10k, shared)]).tocsr()
    y_both = np.concatenate([y_tr, y10k])
    row["other technologies + PBMC 10k"] = accuracy_score(
        truth, mdl.make_classifier(best_C).fit(X_both, y_both).predict(mdl.feature_matrix(held_out, shared)))
    rows.append(row)
loto = pd.DataFrame(rows).set_index("technology")
loto.loc["average of 9"] = loto.mean()
metrics["B_several_technologies"] = loto.round(4).to_dict("index")
loto.round(3)

# %%
fig, ax = plt.subplots(figsize=(9, 5))
loto.drop(index="average of 9").plot.barh(ax=ax, color=["#3b6ea5", "#d08c3c", "#f0c27f", "#7aa874"])
ax.set_xlim(0.4, 1); ax.invert_yaxis(); ax.set_xlabel("Accuracy on the left-out technology"); ax.set_ylabel("")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=8, frameon=False)
ax.set_title("Does seeing many technologies help on a new one?")
plt.savefig(FIG / "08_leave_one_technology_out.png"); plt.show()

# %% [markdown]
# **What this shows.** Training on many technologies helps most where the single-sample
# model is weakest (Seq-Well, 55% to 75%) and costs accuracy on one 10x v2 run (95% to 87%).
# On average it is about 2 points better than the PBMC 10k model (83% vs 81%). But this
# comparison favours it: it learned from the same study it is tested on, with the same
# people and the same authors' labels. On/off genes and mixing both training sets do not
# add anything. The PBMC 10k model is kept because it never saw this study, so the
# benchmark stays an independent test for it.

# %% [markdown]
# ## C. A better "I don't know"?
#
# In Part 1 a cell was called **Unknown** when the model's highest probability was below
# a cut-off. An alternative idea: call a cell Unknown when it is **far from every training
# cell** (average distance to its 15 nearest training cells, in a 30-dimensional summary of
# the expression). Three versions of distance are tried and compared with the probability
# rule on the cells the model never saw (pDCs) against all the others.
#
# The score used is the **AUC**: the chance that a random pDC looks more "unknown" than a
# random known cell (1.0 = perfect, 0.5 = no better than a coin flip).

# %%
dense = X10k.toarray()
center = dense.mean(axis=0)
pca = PCA(30, svd_solver="covariance_eigh")  # exact, so the same on every computer
pca = pca.fit(dense - center)
Z_train = pca.transform(dense - center)
Z_test = pca.transform(X_test.toarray() - center)

confidence = proba10k.max(1)
nn_all = NearestNeighbors(n_neighbors=15).fit(Z_train)
dist_any = nn_all.kneighbors(Z_test)[0].mean(1)
dist_class = np.zeros(len(Z_test))
for c in clf10k.classes_:
    rows_c = pred10k == c
    if rows_c.any():
        nn_c = NearestNeighbors(n_neighbors=15).fit(Z_train[y10k == c])
        dist_class[rows_c] = nn_c.kneighbors(Z_test[rows_c])[0].mean(1)
dist_cos = NearestNeighbors(n_neighbors=15).fit(normalize(Z_train)).kneighbors(normalize(Z_test))[0].mean(1)

scored = known | is_pdc
auc = pd.Series({
    "Model confidence (Part 1 rule)": roc_auc_score(is_pdc[scored], -confidence[scored]),
    "Distance to nearest training cells": roc_auc_score(is_pdc[scored], dist_any[scored]),
    "Distance to training cells of the predicted type": roc_auc_score(is_pdc[scored], dist_class[scored]),
    "Distance by direction only (cosine)": roc_auc_score(is_pdc[scored], dist_cos[scored]),
}, name="AUC: pDC vs known cells").sort_values(ascending=False)
auc.round(3).to_frame()

# %% [markdown]
# To see what each rule does in practice, both main rules get a cut-off fixed on the
# training sample only (keep 95% of training cells: correctly classified cells in
# cross-validation for the confidence rule, a held-out 20% for the distance rule).

# %%
correct = cv_pred == y10k
conf_cut = ev.pick_threshold(cv_proba.max(1)[correct], keep=0.95)
fit_idx, val_idx = train_test_split(np.arange(len(y10k)), test_size=0.2, random_state=0, stratify=y10k)
val_dist = NearestNeighbors(n_neighbors=15).fit(Z_train[fit_idx]).kneighbors(Z_train[val_idx])[0].mean(1)
dist_cut = float(np.quantile(val_dist, 0.95))

def summary(flag):
    kept = known & ~flag
    return {"pDCs flagged Unknown": (flag[is_pdc]).mean(),
            "known cells flagged Unknown": (flag[known]).mean(),
            "accuracy on cells kept": accuracy_score(cell_type[kept], pred10k[kept])}

rules = pd.DataFrame({
    "Model confidence": summary(confidence < conf_cut),
    "Distance to training cells": summary(dist_any > dist_cut),
}).T
metrics["C_unknown"] = {"auc": auc.round(4).to_dict(), "confidence_cutoff": conf_cut,
                        "rules": rules.round(4).to_dict("index")}
rules.round(3)

# %%
flag_by_tech = pd.DataFrame({
    "Model confidence": pd.Series(confidence[known] < conf_cut).groupby(technology[known]).mean(),
    "Distance to training cells": pd.Series(dist_any[known] > dist_cut).groupby(technology[known]).mean(),
}).sort_values("Distance to training cells")
fig, ax = plt.subplots(figsize=(8, 4.5))
flag_by_tech.plot.barh(ax=ax, color=["#3b6ea5", "#d08c3c"])
ax.set_xlabel("Share of KNOWN cell types wrongly set aside as Unknown"); ax.set_ylabel("")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=8, frameon=False)
ax.set_title("Why the distance rule fails: other technologies look 'far' even for familiar cells")
plt.savefig(FIG / "09_unknown_rules.png"); plt.show()

# %% [markdown]
# **What this shows.** The distance idea does **not** work better here. Cells from another
# technology are measured differently, so even familiar cell types land "far" from the
# training cells. The distance rule then rejects most cells from Seq-Well or inDrops,
# whatever their type. The model's own confidence separates unseen cells better
# (highest AUC). With the PBMC 10k model it catches far more pDCs than the Part 1 model did,
# while setting aside a smaller share of the known cells. The confidence rule is kept.

# %% [markdown]
# ## D. Final model for the demo app
#
# The PBMC 10k model with the confidence cut-off is saved as plain numbers
# (`src/pbmc_celltype/model_files/`, no pickle) and used by `app/streamlit_app.py`.
# A check below confirms the saved copy gives the same answers as the model in memory.

# %%
final = Predictor(genes=genes10k, classes=list(clf10k.classes_), coef=clf10k.coef_.astype(np.float32),
                  intercept=clf10k.intercept_.astype(np.float32), threshold=conf_cut)
final.save("part2")
reloaded = Predictor.load("part2").predict(test)
same = (reloaded["cell_type"].values == pred10k).mean()
print(f"saved model agrees with the in-memory model on {same:.2%} of test cells")
assert same > 0.999

example = data.load_pbmc3k()
example = example[np.random.default_rng(0).choice(example.n_obs, 500, replace=False)].copy()
example.write_h5ad(ROOT / "app" / "example_pbmc_500cells.h5ad", compression="gzip")

metrics["D_final_model"] = {"agreement_saved_vs_memory": float(same), "threshold": conf_cut}

# %%
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    return o

(RESULTS / "metrics_part2.json").write_text(json.dumps(_clean(metrics), indent=2))
print(json.dumps(_clean({k: v for k, v in metrics.items() if k != "B_several_technologies"}), indent=1)[:3000])
