"""Read TCR and BCR tables and decide what the receptors of each cell prove (protocols/receptor_validation.md)."""
import re

import numpy as np
import pandas as pd

MIN_UMI = 2
T, B, BOTH, EXCESS, PARTIAL, NONE = "T cell", "B cell", "two lineages", "same-lineage excess", "partial", "no receptor detected"
RECEPTOR_GENE = re.compile(r"^(TR[ABGD](V|J|C|D\d)|IG[HKL](V|J|C|D\d)|IGH(M|D|E|EP\d|A\d|G\d|GP)$|IGLL5$).*")


def is_receptor_gene(name):
    return bool(RECEPTOR_GENE.match(name)) and not name.startswith("IGHMBP")


def read_contigs(path):
    """Counted chains only: real cell, high confidence, productive, with a CDR3, at least 2 molecules."""
    try:
        c = pd.read_csv(path)
    except (EOFError, pd.errors.EmptyDataError):      # some libraries of GSE234261 have empty files
        return None
    true = {m: c[m].astype(str).str.lower().eq("true") for m in ("is_cell", "high_confidence", "productive")}
    good = true["is_cell"] & true["high_confidence"] & true["productive"] & c.cdr3_nt.notna() & c.cdr3_nt.ne("None") & (c.umis >= MIN_UMI)
    return c.loc[good & c.chain.isin(["TRA", "TRB", "IGH", "IGK", "IGL"]), ["barcode", "chain", "v_gene", "j_gene", "cdr3_nt", "umis"]]


def states(contigs, cells):
    """One row per cell: what its receptors show, and a clone key for confirmed T and B cells."""
    n = contigs.groupby(["barcode", "chain"]).size().unstack(fill_value=0).reindex(columns=["TRA", "TRB", "IGH", "IGK", "IGL"], fill_value=0)
    n = n.reindex(cells, fill_value=0)
    a, b, h, light = n.TRA, n.TRB, n.IGH, n.IGK + n.IGL
    tcr, bcr = a + b, h + light
    state = np.select(
        [tcr + bcr == 0, (a >= 1) & (b >= 1) & (h >= 1) & (light >= 1),
         (bcr == 0) & (b == 1) & a.isin([1, 2]), (tcr == 0) & (h == 1) & light.isin([1, 2]),
         ((bcr == 0) & ((b >= 2) | (a >= 3))) | ((tcr == 0) & ((h >= 2) | (light >= 3)))],
        [NONE, BOTH, T, B, EXCESS], PARTIAL)
    c = contigs.sort_values(["barcode", "chain", "v_gene", "cdr3_nt"])
    key = (c.chain + ":" + c.v_gene.astype(str) + ":" + c.cdr3_nt).groupby(c.barcode).agg(";".join)
    out = pd.DataFrame({"receptor": state, "tcr_chains": tcr, "bcr_chains": bcr, "clone": key.reindex(n.index),
                        "receptor_umis": contigs.groupby("barcode").umis.sum().reindex(n.index).fillna(0).astype(int)}, index=n.index)
    out.loc[~out.receptor.isin([T, B]), "clone"] = None
    return out


def clone_truth(d, min_others=2, agree=0.9):
    """CD4+ or CD8+ of each confirmed T cell from the protein names of the OTHER members of its clone.

    d needs: receptor, person, clone, truth. The cell's own protein name plays no part."""
    t = d[(d.receptor == T) & d.clone.notna()]
    key = [t.person, t.clone]
    four, eight = (t.truth == "CD4+ T cell"), (t.truth == "CD8+ T cell")
    n4 = four.groupby(key).transform("sum") - four
    n8 = eight.groupby(key).transform("sum") - eight
    n = n4 + n8
    out = pd.Series(None, index=d.index, dtype=object)
    ok = n >= min_others
    out.loc[t.index[ok & (n4 >= agree * n)]] = "CD4+ T cell"
    out.loc[t.index[ok & (n8 >= agree * n)]] = "CD8+ T cell"
    return out
