"""Scoring helpers for the five extensions of the base model."""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score

UNKNOWN = "Unknown"


def per_platform_scores(truth: pd.Series, pred: pd.Series, method: pd.Series,
                        known_types: list[str]) -> pd.DataFrame:
    """Accuracy, balanced accuracy and macro-F1 per technology.

    Only cells whose true type is one the model was trained on are scored.
    """
    df = pd.DataFrame({"truth": truth.astype(str), "pred": pred.astype(str),
                       "method": method.astype(str)})
    df = df[df.truth.isin(known_types)]
    rows = []
    for name, d in df.groupby("method"):
        rows.append({
            "technology": name,
            "cells": len(d),
            "accuracy": accuracy_score(d.truth, d.pred),
            "balanced_accuracy": balanced_accuracy_score(d.truth, d.pred),
            "macro_f1": f1_score(d.truth, d.pred, average="macro", labels=known_types,
                                 zero_division=0),
        })
    return pd.DataFrame(rows).set_index("technology").sort_values("accuracy", ascending=False)


def pick_threshold(max_proba_correct: np.ndarray, keep: float = 0.95) -> float:
    """Confidence cut-off that keeps `keep` of correctly classified training cells."""
    return float(np.quantile(max_proba_correct, 1 - keep))


def apply_threshold(pred: np.ndarray, max_proba: np.ndarray, threshold: float) -> np.ndarray:
    out = pred.astype(object).copy()
    out[max_proba < threshold] = UNKNOWN
    return out


def top_genes(coef: np.ndarray, genes: list[str], classes: list[str], n: int = 20) -> dict[str, list[str]]:
    """Genes with the largest positive weight for each class."""
    out = {}
    for k, cls in enumerate(classes):
        order = np.argsort(coef[k])[::-1][:n]
        out[cls] = [genes[i] for i in order]
    return out


# CellTypist "Immune_All_Low" labels -> the benchmark's cell types.
CELLTYPIST_MAP = {
    "B cell": ["Age-associated B cells", "B cells", "Memory B cells", "Naive B cells",
               "Transitional B cells", "Follicular B cells", "Germinal center B cells",
               "Cycling B cells", "Plasma cells", "Plasmablasts"],
    "CD14+ monocyte": ["Classical monocytes", "Monocytes", "Cycling monocytes"],
    "CD16+ monocyte": ["Non-classical monocytes"],
    "CD4+ T cell": ["Tcm/Naive helper T cells", "Tem/Effector helper T cells",
                    "Tem/Effector helper T cells PD1+", "Regulatory T cells", "Treg(diff)",
                    "Follicular helper T cells", "Type 1 helper T cells",
                    "Type 17 helper T cells", "Memory CD4+ cytotoxic T cells"],
    "Cytotoxic T cell": ["Tcm/Naive cytotoxic T cells", "Tem/Temra cytotoxic T cells",
                         "Tem/Trm cytotoxic T cells", "Trm cytotoxic T cells", "MAIT cells",
                         "gamma-delta T cells", "CRTAM+ gamma-delta T cells", "CD8a/a",
                         "CD8a/b(entry)", "NKT cells", "Cycling T cells"],
    "Natural killer cell": ["CD16+ NK cells", "CD16- NK cells", "NK cells", "Transitional NK",
                            "Cycling NK cells"],
    "Dendritic cell": ["DC", "DC1", "DC2", "DC3", "Migratory DCs", "Transitional DC"],
    "Megakaryocyte": ["Megakaryocytes/platelets"],
    "Plasmacytoid dendritic cell": ["pDC"],
}


def map_celltypist(labels: pd.Series) -> pd.Series:
    lookup = {fine: coarse for coarse, fines in CELLTYPIST_MAP.items() for fine in fines}
    return labels.astype(str).map(lookup).fillna("Other")
