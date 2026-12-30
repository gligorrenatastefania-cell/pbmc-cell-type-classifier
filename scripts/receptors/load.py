"""Turn the public files of one cohort into parts of about 20,000 cells, with protein names and receptor states.

Usage: python scripts/receptors/load.py oesophagus|myeloma|rag FILES_FOLDER OUT_FOLDER
Writes OUT/<cohort><n>.h5ad (RNA counts), <cohort><n>-masked.h5ad (the same without receptor genes) and <cohort>.cells (one row per cell).
The protein rules are those of scripts/robust/protein_labels.py, unchanged. No prediction is made here.
"""
import re
import sys
from pathlib import Path

import anndata as ad
import joblib
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path[:0] = [str(Path(__file__).parent), str(Path(__file__).resolve().parents[1] / "robust")]
import protein_labels as pl  # noqa: E402
import receptor as rc  # noqa: E402
from load_final import read_h5, read_mtx  # noqa: E402

PART = 20000
ACTIVATION = {"HLADR": pl.NAMES["HLADR"], "CD38": ["CD38"], "CD69": ["CD69"], "CD71": ["CD71"], "CD86": ["CD86"]}
MYELOMA = {"03": 7, "05": 11, "07": 6, "12": 14, "13": 1, "15": 9, "17": 13, "19": 8, "22": 10, "24": 12}      # library: patient, at leukapheresis


def tidy(name):
    """0034 anti-human CD3 -> CD3; CD3E_proteona -> CD3."""
    name = re.sub(r"^\d{4} (anti-\S+ )?", "", name)
    name = re.sub(r"\s*\(.*", "", name).strip()
    return name.replace("_proteona", "").replace("CD3E", "CD3")


def one_library(x, names, rna, barcodes, person, contigs, lib):
    """x: cells by features. person: table with donor and disease by barcode; other cells only help to set the protein cut-offs."""
    keep = np.diff(sp.csr_matrix(x[:, rna]).indptr) >= 200
    x, barcodes = x[keep], barcodes[keep]
    tag = np.array([bool(re.match(r"HTO|025\d |0260 ", n)) for n in names]) & ~rna
    p = pd.DataFrame(x[:, ~rna & ~tag].toarray(), columns=[tidy(n) for n in names[~rna & ~tag]])
    p = p.loc[:, ~p.columns.duplicated()]
    total = p.sum(axis=1).to_numpy()
    use = total >= pl.MIN_PROTEIN
    calls, report = pl.marker_calls(p.to_numpy(), list(p.columns), np.full(len(p), lib))
    logs = np.log1p(p.to_numpy(float))
    clr = logs - logs.mean(1, keepdims=True)
    cleaned = [pl.clean(c) for c in p.columns]
    act, act_report = pd.DataFrame(index=range(len(p))), []
    for m, options in ACTIVATION.items():
        at = next((cleaned.index(o) for o in options if o in cleaned), None)
        if at is not None:
            q, gap, share = pl.posterior(clr[use, at])
            act.loc[np.flatnonzero(use), f"act_{m}"] = q
            act.loc[np.flatnonzero(use), f"clr_{m}"] = clr[use, at]
            act_report.append((lib, m, gap, share))
    a = ad.AnnData(sp.csr_matrix(x[:, rna]).astype(np.int32), var=pd.DataFrame(index=names[rna]))
    a.var_names_make_unique()
    rec = rc.states(contigs, barcodes).reset_index(drop=True)
    obs = pd.concat([rec, act, person.reindex(barcodes).reset_index(drop=True)], axis=1)
    obs["library"], obs["barcode"], obs["protein_counts"], obs["enough_protein"] = lib, barcodes, total, use
    obs["genes"], obs["umis"] = np.diff(a.X.indptr), np.asarray(a.X.sum(1)).ravel()
    obs.index = a.obs_names = [f"{lib}:{b}" for b in barcodes]
    calls.index = obs.index
    return a, obs, calls, report, pd.DataFrame(act_report, columns=["library", "marker", "gap", "share"])


def contigs(*paths):
    got = [rc.read_contigs(p) for p in paths]
    print([Path(p).name[:40] for p, c in zip(paths, got) if c is None] or "", end="", flush=True)
    return pd.concat([c for c in got if c is not None])


def oesophagus(folder):
    who = pd.read_csv(folder / "eso_cells.csv.gz")

    def one(lane):
        x, names, rna, bar = read_mtx(folder / lane)
        keep = np.diff(sp.csr_matrix(x[:, rna]).indptr) >= 200
        return x[keep], names, rna, bar[keep]

    lanes = ["1A", "1B", "2A", "2B", "3A", "3B"]
    data = dict(zip(lanes, joblib.Parallel(3)(joblib.delayed(one)(k) for k in lanes)))
    # the table of cells names the sample but not the lane: a sample belongs to the pool that holds most of its cells;
    # a barcode that is a cell in both lanes of the pool cannot be placed and is dropped
    hits = pd.DataFrame({k: who["sample"][who.cb.isin(v[3])].value_counts() for k, v in data.items()}).fillna(0)
    pool = (hits["1A"] + hits["1B"]).to_frame("1").assign(**{"2": hits["2A"] + hits["2B"], "3": hits["3A"] + hits["3B"]}).idxmax(axis=1)
    print(hits.astype(int).assign(pool=pool).to_string())
    jobs = []
    for k in lanes:
        other = data[k[0] + ("B" if k[1] == "A" else "A")][3]
        w = who[who["sample"].map(pool).eq(k[0]) & who.cb.isin(data[k][3]) & ~who.cb.isin(other)]
        w = w[~w.cb.duplicated(keep=False)].set_index("cb")
        person = pd.DataFrame({"donor": "O" + w["sample"].str[:2], "date": w["sample"].str[3:], "disease": "oesophageal cancer"})
        jobs.append((*data[k], person, contigs(*sorted(folder.glob(f"*pool-{k}_?CR_*"))), "O" + k))
    return jobs


def myeloma(folder):
    jobs = []
    for lib, patient in MYELOMA.items():
        x, names, rna, bar = read_mtx(str(folder / lib))
        person = pd.DataFrame({"donor": f"M{patient:02d}", "date": "leukapheresis", "disease": "myeloma"}, index=bar)
        jobs.append((x, names, rna, bar, person, contigs(*sorted(folder.glob(f"*2A_{lib}_filtered*"))), "M" + lib))
    return jobs


def rag(folder):
    jobs = []
    for i in range(1, 9):
        here = folder / f"RAG_CITE_rerun_multi5P0{i}/outs/multi"
        x, names, rna, bar = read_h5(here / "count/raw_feature_bc_matrix.h5")
        d = pd.read_csv(folder / f"demuxlet/RAG_CITE_multi5P0{i}/demuxed.best", sep="\t").set_index("BARCODE")
        d = d[(d["DROPLET.TYPE"] == "SNG") & (d["BEST.LLK"] < -9.21034)]                # the authors' own limit
        keep = np.diff(sp.csr_matrix(x[:, rna]).indptr) >= 200
        number = d["SNG.BEST.GUESS"].str[1:].astype(int)
        person = pd.DataFrame({"donor": d["SNG.BEST.GUESS"], "date": "one", "disease": np.where(number <= 12, "RAG deficiency", "healthy")}, index=d.index)
        jobs.append((x[keep], names, rna, bar[keep], person, contigs(here / "vdj_t/all_contig_annotations.csv", here / "vdj_b/all_contig_annotations.csv"), f"R{i}"))
    return jobs


def main(cohort, folder, out):
    folder, out = Path(folder), Path(out)
    out.mkdir(exist_ok=True)
    jobs = {"oesophagus": oesophagus, "myeloma": myeloma, "rag": rag}[cohort](folder)
    done = joblib.Parallel(4)(joblib.delayed(one_library)(*j) for j in jobs)
    del jobs
    report, act_report = (pd.concat([d[i] for d in done]) for i in (3, 4))
    obs, calls = (pd.concat([d[i] for d in done]) for i in (1, 2))
    truth, usable = pl.apply_rules(calls.reset_index(drop=True), report)
    obs["truth"] = np.where(obs.enough_protein, truth, None)
    for m in ("CD3", "CD19", "CD14", "CD33"):
        obs[f"p_{m}"] = calls[m] if m in usable else np.nan
    readable = act_report.assign(ok=act_report.gap >= pl.MIN_GAP).groupby("marker").ok.mean()
    for m in ACTIVATION:
        if f"act_{m}" in obs and readable[m] < 0.5:
            obs[f"act_{m}"] = np.nan
    pd.concat([report, act_report.assign(marker="activation " + act_report.marker)]).to_csv(out / f"{cohort}.markers.csv", index=False)
    a = ad.concat([d[0] for d in done])
    use = obs.donor.notna().to_numpy()
    a, obs = a[use].copy(), obs[use]
    obs["person"] = obs.donor + "|" + obs.date
    parts = np.array_split(np.random.default_rng(1).permutation(a.n_obs), int(np.ceil(a.n_obs / PART)))
    receptor_genes = np.array([rc.is_receptor_gene(g) for g in a.var_names])
    for i, k in enumerate(parts):
        b = a[np.sort(k)].copy()
        b.obs = obs.loc[b.obs_names, ["donor", "disease", "library"]].astype(str)
        b.write_h5ad(out / f"{cohort}{i}.h5ad")
        b[:, ~receptor_genes].copy().write_h5ad(out / f"{cohort}{i}-masked.h5ad")
    obs.to_pickle(out / f"{cohort}.cells")
    print("\n", cohort, "cells", len(obs), "parts", len(parts), "receptor genes", receptor_genes.sum(), "\nmarkers used", usable, "\nactivation gap ok", readable.round(2).to_dict())
    print("named by protein", round(obs.truth.notna().mean(), 3))
    print(pd.crosstab(obs.truth.fillna("unnamed"), obs.receptor).to_string())
    print(pd.crosstab([obs.disease, obs.person], obs.receptor).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:4])
