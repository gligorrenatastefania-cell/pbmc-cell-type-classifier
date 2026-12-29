"""A saved, dependency-light version of the final model, used by the app and the CLI.

Each model is stored as plain numbers (`model_files/<name>.npz`) and a small JSON file,
not as a pickle, so it can be inspected and loaded safely.

* `part2` (default): the Part 2 model (trained on PBMC 10k).
* `part4`: the same training data with a per-sample correction: every gene's average
  over the cells of a sample is subtracted before predicting (Part 4). It helped on lupus
  patients but not on patients in general (Part 5), so it is optional.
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
DEFAULT_MODEL = "part2"


@dataclass
class Predictor:
    genes: list[str]
    classes: list[str]
    coef: np.ndarray          # classes x genes
    intercept: np.ndarray     # classes
    threshold: float          # below this top probability -> "Unknown"
    per_sample_centering: bool = False

    def save(self, name: str = DEFAULT_MODEL, model_dir: Path = MODEL_DIR) -> None:
        model_dir.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(model_dir / f"{name}.npz", coef=self.coef, intercept=self.intercept)
        (model_dir / f"{name}.json").write_text(json.dumps(
            {"genes": self.genes, "classes": self.classes, "threshold": self.threshold,
             "per_sample_centering": self.per_sample_centering}, indent=1))

    @classmethod
    def load(cls, name: str = DEFAULT_MODEL, model_dir: Path = MODEL_DIR) -> "Predictor":
        meta = json.loads((model_dir / f"{name}.json").read_text())
        arrays = np.load(model_dir / f"{name}.npz")
        return cls(meta["genes"], meta["classes"], arrays["coef"], arrays["intercept"],
                   float(meta["threshold"]), bool(meta.get("per_sample_centering", False)))

    def predict(self, counts: ad.AnnData, samples=None) -> pd.DataFrame:
        """Per-cell prediction from raw counts (cells x genes, gene symbols).

        `samples` (one value per cell) says which cells belong to the same sample; it is
        only used by a model with per-sample centering. By default all cells are treated
        as one sample.
        """
        x = feature_matrix(counts, self.genes)
        logits = np.asarray(x @ self.coef.T) + self.intercept
        if self.per_sample_centering:
            groups = np.zeros(counts.n_obs) if samples is None else np.asarray(samples)
            for g in pd.unique(groups):
                rows = np.where(groups == g)[0]
                mean = np.asarray(x[rows].mean(axis=0)).ravel()
                logits[rows] -= mean @ self.coef.T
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
