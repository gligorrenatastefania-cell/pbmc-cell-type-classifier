"""Bad input is refused, and cells without enough information are never named."""
import anndata as ad
import numpy as np
import pytest
import scipy.sparse as sp
from pathlib import Path

from pbmc_celltype.cli import main
from pbmc_celltype.predictor import MIN_GENES_PER_CELL, InputError, Predictor

EXAMPLE = Path(__file__).resolve().parents[1] / "app" / "example_pbmc_500cells.h5ad"


@pytest.fixture(scope="module")
def model():
    return Predictor.load()


@pytest.fixture()
def example():
    a = ad.read_h5ad(EXAMPLE)
    a.X = sp.csr_matrix(a.X, dtype=float)
    return a


@pytest.mark.parametrize("name", ["part2", "part4"])
def test_empty_cell_is_unknown(example, name):
    x = example.X.tolil()
    x[0] = 0
    example.X = x.tocsr()
    res = Predictor.load(name).predict(example)
    assert res["call"].iloc[0] == "Unknown"
    assert res["why_unknown"].iloc[0] == "poor quality"


def test_cell_with_few_genes_is_unknown(model, example):
    x = example.X.tolil()
    on = x[0].nonzero()[1]
    x[0, on[MIN_GENES_PER_CELL - 1:]] = 0  # leaves one gene fewer than the limit
    example.X = x.tocsr()
    res = model.predict(example)
    assert res["genes_detected"].iloc[0] == MIN_GENES_PER_CELL - 1
    assert res["call"].iloc[0] == "Unknown"


def test_every_unknown_has_a_reason_and_only_unknown(model, example):
    res = model.predict(example)
    assert ((res["call"] == "Unknown") == (res["why_unknown"] != "")).all()
    assert set(res["why_unknown"]) <= {"", "poor quality", "ambiguous", "low confidence"}
    assert (res["second_type"] != res["cell_type"]).all()


@pytest.mark.parametrize("bad, word", [(np.nan, "missing"), (np.inf, "infinite"), (-1.0, "negative")])
def test_impossible_values_are_refused(model, example, bad, word):
    example.X.data[0] = bad
    with pytest.raises(InputError, match=word):
        model.predict(example)


def test_normalised_data_is_refused(model, example):
    totals = np.asarray(example.X.sum(axis=1)).ravel()
    cpm = sp.csr_matrix(sp.diags(1e4 / totals) @ example.X)
    example.X = cpm
    with pytest.raises(InputError, match="normalised"):
        model.predict(example)
    example.X = cpm.log1p()
    with pytest.raises(InputError, match="normalised"):
        model.predict(example)


def test_fractional_counts_are_accepted(model, example):
    example.X.data = example.X.data + 0.25
    assert len(model.predict(example)) == example.n_obs


def test_wrong_gene_names_are_refused(model, example):
    example.var_names = [f"ENSG{i:011d}" for i in range(example.n_vars)]
    with pytest.raises(InputError, match="genes"):
        model.predict(example)


def test_no_cells_is_refused(model, example):
    with pytest.raises(InputError, match="no cells"):
        model.predict(example[:0])


def test_dense_and_sparse_input_agree(model, example):
    sparse = model.predict(example)
    example.X = example.X.toarray()
    assert model.predict(example).equals(sparse)


def test_command_line_reports_bad_input(example, tmp_path):
    example.X.data[0] = -1
    example.write_h5ad(tmp_path / "bad.h5ad")
    with pytest.raises(SystemExit, match="negative"):
        main(["predict", str(tmp_path / "bad.h5ad"), "-o", str(tmp_path / "out.csv")])
    assert not (tmp_path / "out.csv").exists()
