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
import scipy.sparse as sp

from .model import feature_matrix

MODEL_DIR = Path(__file__).resolve().parent / "model_files"
DEFAULT_MODEL = "part2"

# A cell with fewer detected genes than this is not named. It is the usual quality limit,
# the same one applied to the training cells, so the model never learned from such cells.
MIN_GENES_PER_CELL = 200
# A file must hold at least this share of the model's genes.
MIN_GENE_COVERAGE = 0.5
# Names shown to users. In blood samples this class is mostly platelets.
DISPLAY_NAMES = {"Megakaryocyte": "Platelet / megakaryocyte"}


class InputError(ValueError):
    """The file cannot be used; the message says why, in plain words."""


def check_counts(counts: ad.AnnData, genes: list[str]) -> None:
    """Refuse input that would give confident but meaningless answers."""
    if counts.n_obs == 0:
        raise InputError("The file has no cells.")
    found = int(pd.Index(counts.var_names).isin(genes).sum())
    if found < MIN_GENE_COVERAGE * len(genes):
        raise InputError(f"Only {found:,} of the model's {len(genes):,} genes are in the file (at least half "
                         "are needed). Check that genes are named with human gene symbols, such as CD3E.")
    values = np.asarray(counts.X.data if sp.issparse(counts.X) else counts.X).ravel()
    if not np.isfinite(values).all():
        raise InputError("The file has missing or infinite values. Raw counts are needed.")
    if (values < 0).any():
        raise InputError("The file has negative values, so it was scaled or corrected. Raw counts are needed.")
    if (values != np.round(values)).any():
        # Some methods give fractional counts, which is fine. Normalised data is recognised by
        # small values (log scale) or by the same total in every cell.
        totals = np.asarray(counts.X.sum(axis=1)).ravel()
        totals = totals[totals > 0]
        same_total = len(totals) > 1 and np.ptp(totals) < 1e-3 * totals.mean()
        if values.max() < 25 or same_total:
            raise InputError("The values look normalised or log-transformed. Raw counts are needed.")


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

        `call` is the final answer: a cell type, or "Unknown". `why_unknown` gives the reason:
        "poor quality" (too few genes detected), "ambiguous" (two types together reach the
        cut-off, see `second_type`) or "low confidence" (the evidence is spread wider).
        Raises InputError if the data cannot be used.
        """
        check_counts(counts, self.genes)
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
        n_genes = np.asarray((counts.X > 0).sum(axis=1)).ravel()
        poor = n_genes < MIN_GENES_PER_CELL
        unsure = conf < self.threshold
        rest = proba.copy()
        rest[np.arange(len(best)), best] = -1
        second = rest.argmax(axis=1)
        ambiguous = conf + rest.max(axis=1) >= self.threshold
        out["call"] = np.where(poor | unsure, "Unknown", out["cell_type"])
        out["why_unknown"] = np.select([poor, unsure & ambiguous, unsure],
                                       ["poor quality", "ambiguous", "low confidence"], default="")
        out["second_type"] = np.array(self.classes, dtype=object)[second]
        out["genes_detected"] = n_genes
        out["genes_in_model_found"] = int(pd.Index(counts.var_names).isin(self.genes).sum())
        return out
