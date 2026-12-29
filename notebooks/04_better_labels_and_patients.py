# %% [markdown]
# # Part 4: better labels, and fixing the drop on patients
#
# Part 3 left three open problems. This notebook works on them:
#
# * **A. Better labels.** Until now the "true" cell types came from marker genes, that is,
#   from RNA, the same kind of data the model reads. Hao et al. (2021, *Cell*) labelled
#   blood cells using their RNA **and** 228 proteins on the cell surface, measured with
#   antibodies (CITE-seq). Those labels are a much stronger reference. What do they say
#   about the model, and does training on them help?
# * **B. Patients.** On lupus patients accuracy fell to about 62%. Can a simple correction
#   bring it back, and can the "I don't know" rule be made smarter?
# * **C. Why classical monocytes were called CD16+ monocytes** on the patients, gene by gene.
#
# The model saved at the end (`part4`) is optional: **Part 5 tested it on 73 new patients
# and the gain seen here did not hold in general**, so the app and the command line use
# the Part 2 model.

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

part2 = Predictor.load("part2")
genes = part2.genes


def run_celltypist(counts: ad.AnnData) -> pd.Series:
    x = counts.copy()
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    res = celltypist.annotate(x, model="Immune_All_Low.pkl", majority_voting=False)
    return res.predicted_labels["predicted_labels"].astype(str)


# The three test sets, with their labels mapped to the model's 8 types.
ding = data.load_pbmcsca()
ding_truth = ding.obs["CellType"].astype(str).values
ding_groups = (ding.obs["Method"].astype(str) + " | " + ding.obs["Experiment"].astype(str)).values
ding_method = ding.obs["Method"].astype(str).values

kang = data.load_ifnb()
KANG_MAP = {"B": "B cell", "B Activated": "B cell", "CD14 Mono": "CD14+ monocyte",
            "CD16 Mono": "CD16+ monocyte", "CD4 Memory T": "CD4+ T cell",
            "CD4 Naive T": "CD4+ T cell", "CD8 T": "Cytotoxic T cell", "DC": "Dendritic cell",
            "Mk": "Megakaryocyte", "NK": "Natural killer cell",
            "pDC": "Plasmacytoid dendritic cell"}
kang_truth = kang.obs["seurat_annotations"].astype(str).map(KANG_MAP).fillna("left out").values
kang_groups = kang.obs["stim"].astype(str).values

hao = data.load_hao5p()
HAO_MAP = {"CD14 Mono": "CD14+ monocyte", "CD16 Mono": "CD16+ monocyte",
           "CD4 Naive": "CD4+ T cell", "CD4 TCM": "CD4+ T cell", "CD4 TEM": "CD4+ T cell",
           "Treg": "CD4+ T cell", "CD8 Naive": "Cytotoxic T cell", "CD8 TCM": "Cytotoxic T cell",
           "CD8 TEM": "Cytotoxic T cell", "NK": "Natural killer cell",
           "NK_CD56bright": "Natural killer cell", "B naive": "B cell", "B intermediate": "B cell",
           "B memory": "B cell", "cDC1": "Dendritic cell", "cDC2": "Dendritic cell",
           "Platelet": "Megakaryocyte", "pDC": "Plasmacytoid dendritic cell"}
hao_l2 = hao.obs["celltype.l2"].astype(str).values
hao_truth = pd.Series(hao_l2).map(HAO_MAP).fillna("left out").values
hao_donor = hao.obs["donor"].astype(str).values
hao_groups = (hao.obs["donor"].astype(str) + " | day " + hao.obs["time"].astype(str)).values

tests = {"7 technologies (Ding)": (ding, ding_truth, ding_groups),
         "lupus patients (Kang)": (kang, kang_truth, kang_groups),
         "protein labels (Hao)": (hao, hao_truth, hao_groups)}
for name, (a, t, g) in tests.items():
    print(f"{name}: {a.n_obs:,} cells, {np.isin(t, an.CELL_TYPES).sum():,} with one of the 8 types, "
          f"{len(np.unique(g))} samples")

# %% [markdown]
# ## A. Labels made with proteins
#
# Hao et al. measured 49,147 blood cells from 8 healthy donors with 10x Genomics' 5' kit
# (a different kit from all training data so far). Unmatched types (MAIT, gamma-delta and
# other rare T cells, stem cells, plasmablasts, red blood cells) are left out; plasmacytoid
# dendritic cells are again the type the model has never seen.
#
# **A1. How do the Part 2 model and CellTypist do on these labels?**

# %%
res = part2.predict(hao)
hao_pred, hao_call = res["cell_type"].values, res["call"].values
hao_ct = ev.map_celltypist(run_celltypist(hao)).values
known = np.isin(hao_truth, an.CELL_TYPES)
pdc = hao_truth == "Plasmacytoid dendritic cell"
a1 = {
    "accuracy (this model)": accuracy_score(hao_truth[known], hao_pred[known]),
    "accuracy (CellTypist)": accuracy_score(hao_truth[known], hao_ct[known]),
    "set aside as Unknown": float((hao_call[known] == "Unknown").mean()),
    "accuracy on cells kept": float((hao_pred == hao_truth)[known & (hao_call != "Unknown")].mean()),
    "unseen pDCs called Unknown": float((hao_call[pdc] == "Unknown").mean()),
}
metrics["A1_protein_labels"] = {k: round(v, 4) for k, v in a1.items()}
pd.Series(a1).round(3)

# %%
detail = pd.crosstab(pd.Series(hao_l2[known], name="Hao label (RNA + proteins)"),
                     pd.Series(hao_pred[known], name="Predicted"), normalize="index")
t_rows = ["CD4 Naive", "CD4 TCM", "CD4 TEM", "Treg", "CD8 Naive", "CD8 TCM", "CD8 TEM"]
metrics["A1_t_cells"] = detail.loc[t_rows, ["CD4+ T cell", "Cytotoxic T cell"]].round(4).to_dict("index")
fig, ax = plt.subplots(figsize=(9, 7))
sns.heatmap(detail, annot=True, fmt=".2f", cmap="Blues", cbar=False, ax=ax)
ax.set_title("Hao labels (rows) vs this model (columns)")
plt.savefig(FIG / "13_protein_labels.png"); plt.show()

# %% [markdown]
# **What this shows.** On healthy blood from 8 new donors, measured with a new kit, the
# model is right about 9 times in 10, and CellTypist a little more often. The heatmap shows
# where the gap comes from. The model's class "Cytotoxic T cell" really means
# *T cells that kill*, because that is how its training labels were made (with killing
# genes such as GZMB and NKG7). Proteins show that this is not the same as *CD8+ T cells*:
# **naive CD8+ T cells, which have not started killing yet, are called CD4+ T cells**, and
# some effector-memory CD4+ T cells, which do kill, are called cytotoxic. The model learned
# the labelling rule it was given; the rule itself was the limit.
#
# **A2. Does training on protein-based labels help?** A model is trained on 4 of the Hao
# donors (P1 to P4) and tested on the other 4, on the 7 technologies and on the patients.
# Hao uses the 5' kit, so fewer genes are shared with the other sets.

# %%
train = np.isin(hao_donor, ["P1", "P2", "P3", "P4"]) & known
held_out = ~np.isin(hao_donor, ["P1", "P2", "P3", "P4"]) & known
shared = set(ding.var_names) & set(kang.var_names)
hao_genes = mdl.select_genes(hao[train], sorted(shared))
hao_model = mdl.make_classifier(0.1).fit(mdl.feature_matrix(hao[train], hao_genes), hao_truth[train])
print(f"{len(hao_genes)} genes")


def accuracy_on(predict, name):
    a, t, _ = tests[name]
    rows = np.isin(t, an.CELL_TYPES)
    if name.startswith("protein"):
        rows &= held_out
    return accuracy_score(t[rows], predict(a)[rows])


label_table = pd.DataFrame({
    "PBMC 10k, marker labels (Part 2)": {n: accuracy_on(lambda a: part2.predict(a)["cell_type"].values, n) for n in tests},
    "Hao donors P1-P4, protein labels": {n: accuracy_on(lambda a: hao_model.predict(mdl.feature_matrix(a, hao_genes)), n) for n in tests},
})
label_table.index = [n + (" (donors P5-P8)" if n.startswith("protein") else "") for n in label_table.index]
metrics["A2_training_labels"] = label_table.round(4).to_dict("index")
label_table.round(3)

# %% [markdown]
# **What this shows.** Training on protein-based labels helps a lot on the lupus patients
# and on held-out Hao donors, but **does worse on the 7-technology benchmark**, whose labels
# were made from RNA, like the Part 2 labels. Accuracy depends on whose definition of a
# cell type is used as the answer key. No single number is "the" accuracy of a model.
#
# **A3. Naive and memory cells.** In Part 3 the fine model called only 22% of the lupus
# patients' memory CD4+ T cells "memory". Here the Part 3 fine model (marker labels from
# PBMC 10k), a fine model trained on Hao's protein labels and CellTypist are compared on
# Hao's held-out donors and on the patients.

# %%
raw10k = an.qc_filter(data.load_pbmc10k(), max_genes=5000, max_mt=15)
lab10k, _ = an.annotate(an.log_normalize(raw10k), drop_ambiguous=True)
keep = (lab10k.obs["cell_type"] != "Excluded").values
raw10k, lab10k = raw10k[keep].copy(), lab10k[keep].copy()
y10k = lab10k.obs["cell_type"].astype(str).to_numpy(dtype=object)
X10k = mdl.feature_matrix(raw10k, genes)
fine10k = an.annotate_fine(lab10k)[0].astype(str).to_numpy(dtype=object)
fine_marker = mdl.make_classifier(0.1).fit(X10k, fine10k)

HAO_FINE = {"CD4 Naive": "CD4 naive T", "CD4 TCM": "CD4 memory T", "CD4 TEM": "CD4 memory T",
            "Treg": "Regulatory T", "CD8 Naive": "CD8 naive T", "CD8 TCM": "CD8 effector/memory T",
            "CD8 TEM": "CD8 effector/memory T", "B naive": "B naive", "B intermediate": "B memory",
            "B memory": "B memory"}
hao_fine = pd.Series(hao_l2).map(HAO_FINE).fillna(pd.Series(hao_truth)).values
fine_rows = train & np.isin(hao_l2, list(HAO_MAP))
fine_hao = mdl.make_classifier(0.1).fit(mdl.feature_matrix(hao[fine_rows], hao_genes), hao_fine[fine_rows])

ct_fine_map = {"Tcm/Naive helper T cells": "CD4 naive T", "Tem/Effector helper T cells": "CD4 memory T",
               "Tem/Effector helper T cells PD1+": "CD4 memory T", "Type 1 helper T cells": "CD4 memory T",
               "Type 17 helper T cells": "CD4 memory T", "Follicular helper T cells": "CD4 memory T",
               "Regulatory T cells": "Regulatory T", "Treg(diff)": "Regulatory T",
               "Memory CD4+ cytotoxic T cells": "CD4 memory T", "Naive B cells": "B naive",
               "Memory B cells": "B memory", "Tcm/Naive cytotoxic T cells": "CD8 naive T",
               "Tem/Temra cytotoxic T cells": "CD8 effector/memory T",
               "Tem/Trm cytotoxic T cells": "CD8 effector/memory T"}
subtypes = ["CD4 naive T", "CD4 memory T", "Regulatory T", "CD8 naive T", "CD8 effector/memory T",
            "B naive", "B memory"]
rows = held_out & np.isin(hao_fine, subtypes)
sub = hao[rows]
fine_preds = {
    "Part 3 fine model (marker labels)": fine_marker.predict(mdl.feature_matrix(sub, genes)),
    "fine model on Hao labels (P1-P4)": fine_hao.predict(mdl.feature_matrix(sub, hao_genes)),
    "CellTypist": run_celltypist(sub).map(ct_fine_map).fillna("other").values,
}
fine_table = pd.DataFrame({k: pd.Series(p == hao_fine[rows]).groupby(hao_fine[rows]).mean()
                           for k, p in fine_preds.items()}).loc[subtypes]
fine_table.loc["all 7 subtypes"] = [float((p == hao_fine[rows]).mean()) for p in fine_preds.values()]
metrics["A3_fine_on_hao"] = fine_table.round(4).to_dict("index")
fine_table.round(3)

# %%
cd4 = kang[kang.obs["seurat_annotations"].isin(["CD4 Naive T", "CD4 Memory T"])].copy()
truth_cd4 = cd4.obs["seurat_annotations"].astype(str).map({"CD4 Naive T": "naive", "CD4 Memory T": "memory"}).to_numpy(dtype=object)
to_nm = {"CD4 naive T": "naive", "CD4 memory T": "memory", "Regulatory T": "memory"}
nm_preds = {
    "Part 3 fine model (marker labels)": pd.Series(fine_marker.predict(mdl.feature_matrix(cd4, genes))).map(to_nm),
    "fine model on Hao labels (P1-P4)": pd.Series(fine_hao.predict(mdl.feature_matrix(cd4, hao_genes))).map(to_nm),
    "CellTypist": run_celltypist(cd4).map(ct_fine_map).map(to_nm),
}
nm_table = pd.DataFrame({k: [float((p.fillna("other").values == truth_cd4).mean()),
                             float((p.values[truth_cd4 == "naive"] == "naive").mean()),
                             float((p.values[truth_cd4 == "memory"] == "memory").mean())]
                         for k, p in nm_preds.items()},
                        index=["accuracy", "naive cells called naive", "memory cells called memory"])
metrics["A3_cd4_naive_memory_lupus"] = nm_table.round(4).to_dict("index")
nm_table.round(3)

# %% [markdown]
# **What this shows.** On Hao's own held-out donors, the model trained on Hao's labels
# separates the subtypes well, as expected. The Part 3 marker model gets almost no naive
# CD8+ T cells right, for the reason seen in A1: its labels put them with CD4+ T cells.
# CellTypist misses half of the memory CD4+ T cells. On the lupus patients, whose labels come from a
# third team, every tool draws the naive/memory line in a different place: the marker
# model calls almost everything naive, the Hao model leans the other way. Fine subtypes are
# a matter of definition as much as of data.

# %% [markdown]
# ## B. A simple correction for each sample
#
# Each blood sample has its own technical "accent": how the cells were handled, how deeply
# they were sequenced, and in patients, the disease itself. Part of that accent shifts the
# expression of every cell in the sample in the same direction. A simple correction removes
# it: **for every gene, subtract its average over all cells of the same sample**, in the
# training data and in the new data. The model then reads how a cell differs from the rest
# of its sample, rather than its raw values.
#
# "Sample" means: each technology and donor pair in Ding, each condition in Kang (the 8
# patients were pooled by the authors), and each donor and day in Hao.

# %%
def center(x: np.ndarray, groups: np.ndarray) -> np.ndarray:
    x = x.copy()
    for g in np.unique(groups):
        rows = groups == g
        x[rows] -= x[rows].mean(axis=0)
    return x


X10k_dense = X10k.toarray()
X10k_centered = center(X10k_dense, np.zeros(len(y10k)))
centered_model = mdl.make_classifier(0.1).fit(X10k_centered, y10k)
features = {n: mdl.feature_matrix(a, genes).toarray() for n, (a, _, _) in tests.items()}


def scores(pred, name):
    t = tests[name][1]
    rows = np.isin(t, an.CELL_TYPES)
    return accuracy_score(t[rows], pred[rows])


plain_pred = {n: part2.predict(tests[n][0])["cell_type"].values for n in tests}
centered_pred = {n: centered_model.predict(center(features[n], tests[n][2])) for n in tests}
centering_table = pd.DataFrame({
    "Part 2 model": {n: scores(plain_pred[n], n) for n in tests},
    "with per-sample correction": {n: scores(centered_pred[n], n) for n in tests},
})
metrics["B_correction"] = centering_table.round(4).to_dict("index")
centering_table.round(3)

# %%
kang_rows = np.isin(kang_truth, an.CELL_TYPES)
per_type_b = pd.DataFrame({
    "Part 2 model": pd.Series(plain_pred["lupus patients (Kang)"][kang_rows] == kang_truth[kang_rows]).groupby(kang_truth[kang_rows]).mean(),
    "with per-sample correction": pd.Series(centered_pred["lupus patients (Kang)"][kang_rows] == kang_truth[kang_rows]).groupby(kang_truth[kang_rows]).mean(),
})
metrics["B_correction_lupus_per_type"] = per_type_b.round(4).to_dict("index")
fig, axes = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"wspace": 0.55})
centering_table.plot.barh(ax=axes[0], color=["#9cb9d9", "#3b6ea5"])
axes[0].set_xlim(0.5, 1); axes[0].invert_yaxis(); axes[0].set_xlabel("Accuracy")
axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False)
axes[0].set_title("Effect of the per-sample correction")
per_type_b.plot.barh(ax=axes[1], color=["#9cb9d9", "#3b6ea5"], legend=False)
axes[1].set_xlim(0, 1); axes[1].invert_yaxis(); axes[1].set_xlabel("Accuracy")
axes[1].set_title("Lupus patients, per cell type")
plt.savefig(FIG / "14_per_sample_correction.png"); plt.show()

# %% [markdown]
# **Is the correction safe?** It depends on the mix of cells in a sample, so three checks
# are made on the patients: removing 80% of the monocytes, removing 80% of the T cells
# (both change the mix a lot), and using small random samples of 200, 500 and 1,000 cells.

# %%
rng = np.random.default_rng(0)
xk = features["lupus patients (Kang)"]
checks = {}
for label, types in [("80% of monocytes removed", ["CD14+ monocyte", "CD16+ monocyte"]),
                     ("80% of T cells removed", ["CD4+ T cell", "Cytotoxic T cell"])]:
    keep_rows = ~(np.isin(kang_truth, types) & (rng.random(len(kang_truth)) > 0.2))
    t, rows = kang_truth[keep_rows], kang_rows[keep_rows]
    checks[label] = {
        "Part 2 model": accuracy_score(t[rows], plain_pred["lupus patients (Kang)"][keep_rows][rows]),
        "with per-sample correction": accuracy_score(t[rows], centered_model.predict(center(xk[keep_rows], kang_groups[keep_rows]))[rows]),
    }
for n in (200, 500, 1000):
    accs = []
    for seed in range(5):
        pick = np.random.default_rng(seed).choice(len(kang_truth), n, replace=False)
        p = centered_model.predict(center(xk[pick], np.zeros(n)))
        accs.append(accuracy_score(kang_truth[pick][kang_rows[pick]], p[kang_rows[pick]]))
    checks[f"{n} random cells (5 draws, mean)"] = {"Part 2 model": np.nan, "with per-sample correction": float(np.mean(accs))}
check_table = pd.DataFrame(checks).T
metrics["B_correction_checks"] = check_table.round(4).to_dict("index")
check_table.round(3)

# %% [markdown]
# **What this shows.** The correction lifts accuracy on the lupus patients from about 62%
# to about 88%. It adds 3 points on the 7 technologies and changes nothing on Hao's donors. It still helps
# when the mix of cells is changed a lot, and it works on samples of a few hundred cells.
# Its limit: it assumes a sample is a normal mix of blood cells, so it should not be used on
# sorted cells (for example, a tube of only T cells).
#
# **Two other ideas that did not work** (kept here because negative results are results):
#
# 1. *Self-training*: predict the new sample, add the confident cells to the training data,
#    retrain. It did not move accuracy on the patients.
# 2. *A separate "I don't know" cut-off for each cell type* (the idea behind
#    class-conditional conformal prediction), instead of one cut-off for all.

# %%
xk_plain = features["lupus patients (Kang)"]
selftrained = np.empty(len(kang_truth), dtype=object)
plain_model = mdl.make_classifier(0.1).fit(X10k_dense, y10k)
for g in np.unique(kang_groups):
    rows = kang_groups == g
    proba = plain_model.predict_proba(xk_plain[rows])
    confident = proba.max(1) >= 0.9
    labels = plain_model.classes_[proba.argmax(1)]
    retrained = mdl.make_classifier(0.1).fit(np.vstack([X10k_dense, xk_plain[rows][confident]]),
                                             np.concatenate([y10k, labels[confident]]))
    selftrained[rows] = retrained.predict(xk_plain[rows])
metrics["B_self_training_lupus"] = {"Part 2 model": scores(plain_model.predict(xk_plain), "lupus patients (Kang)"),
                                    "self-training": scores(selftrained, "lupus patients (Kang)")}
pd.Series(metrics["B_self_training_lupus"]).round(3)

# %%
cv = StratifiedKFold(5, shuffle=True, random_state=0)
cv_proba = cross_val_predict(mdl.make_classifier(0.1), X10k_dense, y10k, cv=cv, n_jobs=-1, method="predict_proba")
classes = np.array(sorted(set(y10k)))
cv_pred, cv_max = classes[cv_proba.argmax(1)], cv_proba.max(1)
cv_ok = cv_pred == y10k
one_cut = ev.pick_threshold(cv_max[cv_ok], keep=0.95)
per_type_cut = {c: ev.pick_threshold(cv_max[cv_ok & (cv_pred == c)], keep=0.95) for c in classes}

rows_out = {}
for name in tests:
    t = tests[name][1]
    proba = plain_model.predict_proba(features[name])
    pred, top = plain_model.classes_[proba.argmax(1)], proba.max(1)
    known_rows = np.isin(t, an.CELL_TYPES)
    for rule, cut in [("one cut-off", np.full(len(t), one_cut)),
                      ("one cut-off per type", np.array([per_type_cut[c] for c in pred]))]:
        unk = top < cut
        rows_out[(name, rule)] = {
            "set aside": float(unk[known_rows].mean()),
            "accuracy on cells kept": float((pred == t)[known_rows & ~unk].mean()),
            "unseen pDCs flagged": float(unk[t == "Plasmacytoid dendritic cell"].mean()),
        }
cut_table = pd.DataFrame(rows_out).T
metrics["B_unknown_rules"] = {f"{a} / {b}": v for (a, b), v in pd.DataFrame(rows_out).round(4).to_dict().items()}
cut_table.round(3)

# %% [markdown]
# Per-type cut-offs are worse on every test set: they keep slightly less accurate cells
# and catch fewer of the unseen pDCs. One cut-off stays. (True conformal prediction would
# need labelled cells from each new sample, which a user does not have.)
#
# **The new saved model.** The per-sample correction is saved as a second model: `part4` is
# the Part 2 model retrained on corrected data, with its own "I don't know" cut-off chosen
# the same way (95% of correct cross-validated cells kept).

# %%
cv_proba_c = cross_val_predict(mdl.make_classifier(0.1), X10k_centered, y10k, cv=cv, n_jobs=-1, method="predict_proba")
cv_ok_c = classes[cv_proba_c.argmax(1)] == y10k
cut_c = ev.pick_threshold(cv_proba_c.max(1)[cv_ok_c], keep=0.95)
part4 = Predictor(genes=genes, classes=list(centered_model.classes_),
                  coef=centered_model.coef_.astype(np.float32),
                  intercept=centered_model.intercept_.astype(np.float32),
                  threshold=cut_c, per_sample_centering=True)
part4.save("part4")
reloaded = Predictor.load("part4")
final_rows = {}
for name, (a, t, g) in tests.items():
    r = reloaded.predict(a, samples=g)
    known_rows = np.isin(t, an.CELL_TYPES)
    final_rows[name] = {
        "accuracy": accuracy_score(t[known_rows], r["cell_type"].values[known_rows]),
        "set aside as Unknown": float((r["call"].values[known_rows] == "Unknown").mean()),
        "accuracy on cells kept": float((r["cell_type"].values == t)[known_rows & (r["call"].values != "Unknown")].mean()),
        "unseen pDCs called Unknown": float((r["call"].values[t == "Plasmacytoid dendritic cell"] == "Unknown").mean()),
    }
    if name.startswith("7"):
        final_rows[name]["per technology"] = pd.Series(r["cell_type"].values[known_rows] == t[known_rows]).groupby(ding_method[known_rows]).mean().round(4).to_dict()
same = (reloaded.predict(kang, samples=kang_groups)["cell_type"].values == centered_pred["lupus patients (Kang)"]).mean()
metrics["B_final_model"] = {"threshold": cut_c, "agreement_saved_vs_memory": float(same), "tests": final_rows}
print(f"cut-off {cut_c:.3f}; saved model agrees with the in-memory one on {same:.1%} of cells")
pd.DataFrame({k: {m: v for m, v in d.items() if m != "per technology"} for k, d in final_rows.items()}).T.round(3)

# %% [markdown]
# Compared with the Part 2 model (table in B), the corrected model sets aside more cells as
# "Unknown" on the 7 technologies (about 33% instead of 26%) and about the same share on
# the patients (about half), but the cells it keeps are right more often: about 93% instead
# of 87% on the 7 technologies, and about 97% instead of 83% on the patients. The cut-off
# can be changed in `src/pbmc_celltype/model_files/part4.json`.

# %% [markdown]
# ## C. Why classical monocytes were called CD16+ monocytes on the patients
#
# For a linear model, each gene's push towards one answer rather than another is simply
# (difference between the two classes' weights) x (the gene's value). Comparing the
# patients' classical (CD14+) monocytes with the training sample's classical monocytes
# shows which genes push them towards "CD16+ monocyte".

# %%
ci, cj = list(plain_model.classes_).index("CD14+ monocyte"), list(plain_model.classes_).index("CD16+ monocyte")
weight_diff = plain_model.coef_[cj] - plain_model.coef_[ci]
mono_kang = kang_truth == "CD14+ monocyte"
mono_10k = y10k == "CD14+ monocyte"
push = pd.Series(weight_diff * (xk_plain[mono_kang].mean(0) - X10k_dense[mono_10k].mean(0)), index=genes)
top_push = push.sort_values(ascending=False).head(12)
gene_table = pd.DataFrame({
    "push towards CD16+": top_push,
    "training CD14+ monocytes": [X10k_dense[mono_10k, genes.index(g)].mean() for g in top_push.index],
    "patients' CD14+ monocytes": [xk_plain[mono_kang, genes.index(g)].mean() for g in top_push.index],
    "training CD16+ monocytes": [X10k_dense[y10k == "CD16+ monocyte", genes.index(g)].mean() for g in top_push.index],
})
mono_called_16 = pd.Series(plain_pred["lupus patients (Kang)"][mono_kang] == "CD16+ monocyte").groupby(kang_groups[mono_kang]).mean()
metrics["C_monocytes"] = {"called_CD16_by_condition": mono_called_16.round(4).to_dict(),
                          "top_genes": gene_table.round(3).to_dict("index"),
                          "CD14_monocyte_accuracy": per_type_b.loc["CD14+ monocyte"].round(4).to_dict()}
fig, ax = plt.subplots(figsize=(7, 5))
top_push.iloc[::-1].plot.barh(ax=ax, color="#d08c3c")
ax.set_xlabel("Push towards 'CD16+ monocyte' (log-odds)")
ax.set_title("Genes that make patients' classical monocytes look like CD16+ ones")
plt.savefig(FIG / "15_monocyte_genes.png"); plt.show()
gene_table.round(2)

# %% [markdown]
# **What this shows.** Three shifts push the patients' classical monocytes towards the wrong
# class. (1) Their typical classical-monocyte genes (LYZ, S100A9, S100A12) are much *weaker*
# than in the training sample, and the model had learned that weak LYZ points to CD16+.
# (2) Stress genes switched on when cells are handled (FOS, DUSP1) are very strong in the
# training sample's monocytes and almost absent in the patients', so the model had partly
# learned "stressed monocyte" as "classical monocyte". (3) Interferon genes (ISG15, IFITM3)
# and FCGR3A, the gene for CD16 itself, are *stronger* than in healthy classical monocytes,
# even in the untreated cells. All three are shifts of the whole sample, which is exactly
# what the per-sample correction removes: with it, classical monocytes on the patients go
# from about 34% to about 91% correct.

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

(RESULTS / "metrics_part4.json").write_text(json.dumps(_clean(metrics), indent=2))
print("saved results/metrics_part4.json")
