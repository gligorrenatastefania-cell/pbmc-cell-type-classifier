"""Fast checks of the building blocks; no downloads needed."""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from pbmc_celltype import annotate as an
from pbmc_celltype import evaluate as ev
from pbmc_celltype import model as mdl


def _toy():
    x = sp.csr_matrix(np.array([[10, 0, 30], [0, 5, 5]], dtype=np.float32))
    return ad.AnnData(X=x, var=pd.DataFrame(index=["A", "B", "C"]))


def test_feature_matrix_normalises_and_fills_missing_genes():
    out = mdl.feature_matrix(_toy(), ["C", "MISSING", "A"]).toarray()
    assert out.shape == (2, 3)
    assert np.allclose(out[:, 1], 0)  # gene absent from the data -> zeros
    assert np.isclose(out[0, 0], np.log1p(1e4 * 30 / 40))
    assert np.isclose(out[0, 2], np.log1p(1e4 * 10 / 40))


def test_threshold_keeps_requested_share():
    rng = np.random.default_rng(0)
    p = rng.uniform(0.5, 1, 10_000)
    t = ev.pick_threshold(p, keep=0.95)
    assert abs((p >= t).mean() - 0.95) < 0.01


def test_apply_threshold_marks_unknown():
    out = ev.apply_threshold(np.array(["B cell", "NK"]), np.array([0.9, 0.3]), 0.5)
    assert list(out) == ["B cell", ev.UNKNOWN]


def test_celltypist_map_covers_every_training_type():
    assert set(an.CELL_TYPES) <= set(ev.CELLTYPIST_MAP)
    mapped = ev.map_celltypist(pd.Series(["Classical monocytes", "pDC", "made-up label"]))
    assert list(mapped) == ["CD14+ monocyte", "Plasmacytoid dendritic cell", "Other"]


def test_top_genes_orders_by_weight():
    coef = np.array([[0.1, 2.0, -1.0], [3.0, 0.0, 1.0]])
    tops = ev.top_genes(coef, ["g1", "g2", "g3"], ["x", "y"], n=2)
    assert tops == {"x": ["g2", "g1"], "y": ["g1", "g3"]}
