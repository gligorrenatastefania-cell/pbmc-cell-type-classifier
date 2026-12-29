import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "scripts"))
import monocyte_signature as m  # noqa: E402


def test_score_is_mean_difference():
    x = pd.DataFrame({g: [2.0] for g in m.GENES} | {"REF1": [0.5], "REF2": [1.5]})
    assert m.score(x, m.GENES, ["REF1", "REF2"]).iloc[0] == pytest.approx(1.0)


def test_combine_agreeing_and_disagreeing_studies():
    same = m.combine(pd.Series([0.5, 0.5, 0.5, 0.5]), pd.Series([0.01] * 4))
    assert same["effect"] == pytest.approx(0.5)
    assert same["tau"] == pytest.approx(0, abs=1e-3)
    split = m.combine(pd.Series([1.0, -1.0, 1.0, -1.0]), pd.Series([0.01] * 4))
    assert split["ci"][0] < 0 < split["ci"][1] and split["tau"] > 0.5
    assert np.isclose(split["effect"], 0, atol=1e-6)
