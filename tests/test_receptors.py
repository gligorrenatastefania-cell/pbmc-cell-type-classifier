"""Rules of the receptor test (scripts/receptors), on small made-up cells."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "receptors"))
import receptor as rc  # noqa: E402


def load_score():
    """scripts/robust also has a score.py, so this one is loaded by its path."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("receptor_score", ROOT / "scripts" / "receptors" / "score.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


score = load_score()


def chains(**cells):
    rows = [(cell, chain, chain + "V1", "J", f"{chain}{i}", 5) for cell, list_ in cells.items() for i, chain in enumerate(list_.split())]
    return pd.DataFrame(rows, columns=["barcode", "chain", "v_gene", "j_gene", "cdr3_nt", "umis"])


def test_states():
    c = chains(t="TRA TRB", t2="TRA TRA TRB", b="IGH IGK", both="TRA TRB IGH IGL", two_beta="TRA TRB TRB", half="TRB", mixed="TRA TRB IGK")
    got = rc.states(c, ["t", "t2", "b", "both", "two_beta", "half", "mixed", "empty"])
    assert got.receptor.tolist() == [rc.T, rc.T, rc.B, rc.BOTH, rc.EXCESS, rc.PARTIAL, rc.PARTIAL, rc.NONE]
    assert got.clone.notna().tolist() == [True] * 3 + [False] * 5


def test_only_trusted_chains_count(tmp_path):
    good = dict(barcode="a", is_cell=True, high_confidence=True, productive=True, chain="TRB", v_gene="V", j_gene="J", cdr3_nt="TGT", umis=2)
    bad = [{"productive": False}, {"productive": "None"}, {"high_confidence": False}, {"is_cell": False}, {"umis": 1}, {"cdr3_nt": "None"}, {"chain": "Multi"}]
    pd.DataFrame([good] + [good | b for b in bad]).to_csv(tmp_path / "c.csv", index=False)
    assert len(rc.read_contigs(tmp_path / "c.csv")) == 1


def test_clone_truth_ignores_the_cells_own_protein():
    d = pd.DataFrame({"receptor": rc.T, "person": "p", "clone": ["x"] * 4 + ["y"] * 2, "truth": ["CD8+ T cell"] * 3 + ["CD4+ T cell"] + ["CD4+ T cell"] * 2})
    got = rc.clone_truth(d)
    assert got[3] == "CD8+ T cell"                 # named CD4+ by its own protein, but its three sisters are CD8+
    assert got[:3].isna().all()                    # two CD8+ and one CD4+ sister: no 90% agreement
    assert got[4:].isna().all()                    # one sister is not enough


def test_receptor_genes():
    assert all(map(rc.is_receptor_gene, ["TRAC", "TRBV7-2", "TRDV1", "TRGC1", "IGHM", "IGHG1", "IGKC", "IGLV2-14", "IGHA1", "TRBC2"]))
    assert not any(map(rc.is_receptor_gene, ["TRAF1", "TRAT1", "IGHMBP2", "CD3D", "TRADD", "IGF1", "TRAP1", "TRBP"]))


def test_unknown_and_other_t():
    d = pd.DataFrame({"receptor": [rc.T] * 3 + [rc.B], "m": ["Other T cell", "CD4+ T cell", "B cell", "B cell"], "m|call": ["Other T cell", "Unknown", "B cell", "B cell"]})
    assert score.right(d, "receptor", "m", "every cell").tolist() == [1, 1, 0, 1]
    assert score.right(d, "receptor", "m", "Unknown is an error").tolist() == [1, 0, 0, 1]
    assert np.isnan(score.right(d, "receptor", "m", "only named cells")[1])


def test_verdict_in_the_report_follows_the_rule():
    for f in ("validation", "validation_without_receptor_genes"):
        r = json.loads((ROOT / "results" / "receptors" / f"{f}.json").read_text())
        assert score.verdict(r["E1"]["main"], r["E2"]["main"]) == r["verdict"]
        assert [m for m, v in r["verdict"].items() if v["biological advantage"]] == ["v0.5.2"]
