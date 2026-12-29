"""Extra checks added in v0.5.2 after an outside review. Writes results/robustness.json.

1. genes:      does it matter that the model's genes had to exist in the 7-technology test set?
2. validation: does choosing the genes inside each cross-validation fold change the internal score?
3. confidence: when the model gives a name, how often is it right, on each outside dataset?
4. quality:    how good are the answers on cells with very few detected genes?

Needs the data of Parts 1 to 4 (make all) and of Part 5 (scripts/fetch_external.py).
"""
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.model_selection import StratifiedKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pbmc_celltype import annotate as an, data, model as mdl  # noqa: E402
from pbmc_celltype.external import DATASETS, HAO_MAP, LABEL_MAP  # noqa: E402
from pbmc_celltype.predictor import Predictor  # noqa: E402

warnings.filterwarnings("ignore")
sc.settings.verbosity = 0


def training_data():
    raw = an.qc_filter(data.load_pbmc10k(), max_genes=5000, max_mt=15)
    lab, _ = an.annotate(an.log_normalize(raw), drop_ambiguous=True)
    keep = (lab.obs["cell_type"] != "Excluded").values
    return raw[keep].copy(), lab.obs["cell_type"][keep].astype(str).values


def ding():
    a = data.load_pbmcsca()
    return a, a.obs["CellType"].astype(str).values


def check_genes(_=None):
    raw, y = training_data()
    test, truth = ding()
    known = np.isin(truth, an.CELL_TYPES)
    out = {}
    for name, allowed in (("genes shared with the test set (used model)", list(test.var_names)),
                          ("genes chosen from the training sample alone", list(raw.var_names))):
        genes = mdl.select_genes(raw, allowed)
        clf = mdl.make_classifier(0.1).fit(mdl.feature_matrix(raw, genes), y)
        pred = clf.predict(mdl.feature_matrix(test[known], genes))
        out[name] = {"genes": len(genes), "accuracy on 7 technologies": round(float((pred == truth[known]).mean()), 4)}
    return out


def check_validation(_=None):
    raw, y = training_data()
    fixed = Predictor.load("part2").genes
    allowed = list(ding()[0].var_names)
    right = {"genes chosen once, on all cells (used in Part 2)": [], "genes chosen again inside each fold": []}
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=0).split(np.zeros(len(y)), y):
        for name, genes in zip(right, (fixed, mdl.select_genes(raw[tr], allowed))):
            clf = mdl.make_classifier(0.1).fit(mdl.feature_matrix(raw[tr], genes), y[tr])
            right[name].append(clf.predict(mdl.feature_matrix(raw[te], genes)) == y[te])
    return {k: round(float(np.concatenate(v).mean()), 4) for k, v in right.items()}


def outside_sets():
    a, t = ding()
    yield "7 technologies (Ding)", a, t
    a = data.load_hao5p()
    yield "protein labels (Hao)", a, a.obs["celltype.l2"].astype(str).map(HAO_MAP).fillna("left out").values
    for key, (_, title, _doi) in DATASETS.items():
        a = ad.read_h5ad(ROOT / "data" / "external" / f"{key}.h5ad")
        yield title, a, a.obs["cell_type"].astype(str).map(LABEL_MAP).fillna("left out").values


def check_answers(_=None):
    model, conf, qual = Predictor.load("part2"), {}, {}
    for name, a, truth in outside_sets():
        res = model.predict(a)
        known = np.isin(truth, model.classes)
        d = pd.DataFrame({"ok": res["cell_type"].values == truth, "conf": res["confidence"].values,
                          "named": res["confidence"].values >= model.threshold, "final": res["call"].values != "Unknown", "genes": res["genes_detected"].values})[known]
        conf[name] = {"set aside as Unknown": round(float((~d.final).mean()), 4),
                      "mean stated confidence": round(float(d.conf[d.final].mean()), 4),
                      "really correct": round(float(d.ok[d.final].mean()), 4)}
        pdc = truth == "Plasmacytoid dendritic cell"
        if pdc.any():
            conf[name]["unseen pDCs called Unknown"] = round(float((res["call"].values[pdc] == "Unknown").mean()), 4)
        bins = pd.cut(d.genes, [-1, 199, 499, 999, np.inf],
                      labels=["under 200", "200-499", "500-999", "1000 or more"])
        qual[name] = {str(b): {"cells": int(len(g)), "accuracy": round(float(g.ok.mean()), 4),
                               "above the cut-off": int(g.named.sum()),
                               "accuracy above the cut-off": round(float(g.ok[g.named].mean()), 4) if g.named.any() else None}
                      for b, g in d.groupby(bins, observed=True)}
    return {"confidence": conf, "quality": qual}


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        genes, validation, answers = (pool.submit(f) for f in (check_genes, check_validation, check_answers))
        out = {"genes": genes.result(), "validation": validation.result(), **answers.result()}
    (ROOT / "results" / "robustness.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
