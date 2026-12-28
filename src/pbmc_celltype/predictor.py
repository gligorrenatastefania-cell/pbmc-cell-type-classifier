"""A saved, dependency-light version of the final model, used by the demo app.

The model is stored as plain numbers (`model_files/model.npz`) and a small JSON file,
not as a pickle, so it can be inspected and loaded safely.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from .model import feature_matrix

MODEL_DIR = Path(__file__).resolve().parent / "model_files"


@dataclass
class Predictor:
    genes: list[str]
    classes: list[str]
    coef: np.ndarray          # classes x genes
    intercept: np.ndarray     # classes
    threshold: float          # below this top probability -> "Unknown"

    def save(self, model_dir: Path = MODEL_DIR) -> None:
        model_dir.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(model_dir / "model.npz", coef=self.coef, intercept=self.intercept)
        (model_dir / "model.json").write_text(json.dumps(
            {"genes": self.genes, "classes": self.classes, "threshold": self.threshold}, indent=1))

    @classmethod
    def load(cls, model_dir: Path = MODEL_DIR) -> "Predictor":
        meta = json.loads((model_dir / "model.json").read_text())
        arrays = np.load(model_dir / "model.npz")
        return cls(meta["genes"], meta["classes"], arrays["coef"], arrays["intercept"],
                   float(meta["threshold"]))

    def predict(self, counts: ad.AnnData) -> pd.DataFrame:
        """Per-cell prediction from raw counts (cells x genes, gene symbols)."""
        x = feature_matrix(counts, self.genes)
        logits = np.asarray(x @ self.coef.T) + self.intercept
        logits -= logits.max(axis=1, keepdims=True)
        proba = np.exp(logits)
        proba /= proba.sum(axis=1, keepdims=True)
        best = proba.argmax(axis=1)
        conf = proba.max(axis=1)
        label = np.array(self.classes, dtype=object)[best]
        out = pd.DataFrame({"cell_type": label, "confidence": conf.round(4)}, index=counts.obs_names)
        out["call"] = np.where(conf >= self.threshold, out["cell_type"], "Unknown")
        out["genes_in_model_found"] = int(pd.Index(counts.var_names).isin(self.genes).sum())
        return out
