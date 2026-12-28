"""Checks on the numbers produced by the notebook (results/metrics.json)."""
import json
from pathlib import Path

import pytest

METRICS = Path(__file__).resolve().parents[1] / "results" / "metrics.json"


@pytest.fixture(scope="module")
def m():
    if not METRICS.exists():
        pytest.skip("run `make notebook` first")
    return json.loads(METRICS.read_text())


def test_all_sections_present(m):
    assert {"base_model", "cross_technology", "unknown_option", "explainability",
            "celltypist_comparison"} <= set(m)


def test_base_model_beats_trivial_baseline(m):
    # Always predicting the largest class (CD4+ T cells) would score ~0.45.
    assert m["base_model"]["cv_accuracy"] > 0.9


def test_every_technology_scored(m):
    assert len(m["cross_technology"]["per_technology"]) == 9


def test_unknown_option_helps(m):
    u = m["unknown_option"]
    assert u["unseen_type_flagged_unknown"] > u["known_type_flagged_unknown"]
    assert u["accuracy_on_accepted_known_cells"] > u["accuracy_on_rejected_known_cells"]


METRICS2 = METRICS.parent / "metrics_part2.json"


def test_part2_more_data_helps():
    if not METRICS2.exists():
        pytest.skip("run `make notebook` first")
    m2 = __import__("json").loads(METRICS2.read_text())
    a = m2["A_more_data"]
    assert a["test_accuracy"] > a["test_accuracy_pbmc3k_model"]
    assert m2["D_final_model"]["agreement_saved_vs_memory"] > 0.999
