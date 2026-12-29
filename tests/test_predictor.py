"""The saved model used by the demo app loads and gives sensible answers."""
from pathlib import Path

import anndata as ad
import numpy as np
import pytest

from pbmc_celltype.predictor import Predictor

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def result():
    model = Predictor.load()
    example = ad.read_h5ad(ROOT / "app" / "example_pbmc_500cells.h5ad")
    return model, model.predict(example)


def test_one_answer_per_cell(result):
    model, res = result
    assert len(res) == 500
    assert set(res["call"]) <= set(model.classes) | {"Unknown"}
    assert res["confidence"].between(0, 1).all()


def test_example_looks_like_blood(result):
    _, res = result
    calls = res["call"].value_counts(normalize=True)
    # T cells are the largest group in healthy blood; Unknown should stay a minority.
    assert calls.idxmax() == "CD4+ T cell"
    assert calls.get("Unknown", 0) < 0.3


def test_both_saved_models_load():
    assert not Predictor.load().per_sample_centering  # the plain model is the default
    assert not Predictor.load("part2").per_sample_centering
    assert Predictor.load("part4").per_sample_centering


def test_samples_are_corrected_separately():
    model = Predictor.load("part4")
    example = ad.read_h5ad(ROOT / "app" / "example_pbmc_500cells.h5ad")
    halves = np.where(np.arange(example.n_obs) < 250, "a", "b")
    together = model.predict(example, samples=halves)
    first = model.predict(example[:250])
    second = model.predict(example[250:])
    assert np.allclose(together["confidence"].values[:250], first["confidence"].values, atol=1e-4)
    assert np.allclose(together["confidence"].values[250:], second["confidence"].values, atol=1e-4)
