"""Turn the public files of the locked test cohorts into the common format, with protein names.

Usage: python scripts/robust/load_final.py sepsis|infection|trisomy8 FILES_FOLDER OUT_FOLDER
Writes OUT/<cohort><n>.h5ad (RNA counts), .plab (protein names) and .obs (donor, disease), about 20,000 cells per part.
Protein names use all cells of a library; afterwards at most 2,500 cells per person are kept, drawn at random (seed 0).
No prediction is made here.
"""
import gzip
import re
import sys
from pathlib import Path

import anndata as ad
import h5py
import joblib
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import protein_labels as pl  # noqa: E402

PER_PERSON, PART = 2500, 20000


def tidy(name):
    """Antibody name without the supplier's code: C0034-CD3, CD3_TotalSeqC -> CD3."""
    return re.sub(r"^C\d{4}-", "", name).removesuffix("_TotalSeqC")


def read_h5(path):
    with h5py.File(path) as f:
        m = f["matrix"]
        x = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]).T.tocsr()
        g = m["features"]
        return x, g["name"][:].astype(str), g["feature_type"][:].astype(str) == "Gene Expression", m["barcodes"][:].astype(str)


def read_mtx(prefix):
    f = pd.read_csv(f"{prefix}.features.tsv.gz", sep="\t", header=None)
    b = pd.read_csv(f"{prefix}.barcodes.tsv.gz", header=None)[0].to_numpy(str)
    with gzip.open(f"{prefix}.matrix.mtx.gz") as h:
        x = sp.csr_matrix(scipy.io.mmread(h)).T.tocsr()
    return x, f[1].to_numpy(str), (f[2] == "Gene Expression").to_numpy(), b


def split(x, names, rna, lib, bar):
    """RNA and protein tables of one library, cells with at least 200 genes."""
    keep = np.diff(sp.csr_matrix(x[:, rna]).indptr) >= 200
    a = ad.AnnData(sp.csr_matrix(x[keep][:, rna]).astype(np.int32), obs=pd.DataFrame(index=[f"{lib}:{b}" for b in bar[keep]]), var=pd.DataFrame(index=names[rna]))
    a.var_names_make_unique()
    p = pd.DataFrame(x[keep][:, ~rna].toarray(), index=a.obs_names, columns=[tidy(n) for n in names[~rna]])
    a.obs["library"] = lib
    return a, p


def hashtag_owner(tags, pairs):
    """Person of each cell: exactly the two hashtags of that person are positive. Others are doublets or empty."""
    on = np.column_stack([pl.posterior(np.log1p(tags[c].to_numpy(float)))[0] > 0.5 for c in tags])
    owner = np.full(len(tags), None, object)
    for person, pair in pairs.items():
        owner[(on == np.isin(tags.columns, pair)).all(1)] = person
    return owner


def sepsis(folder):
    files = sorted(Path(folder, "sep").glob("*.matrix.mtx.gz"))

    def one(f):
        prefix = str(f).removesuffix(".matrix.mtx.gz")
        name = Path(prefix).name.split("_", 1)[1]
        a, p = split(*(lambda r: (r[0], r[1], r[2]))(r := read_mtx(prefix)), name, r[3])
        a.obs["donor"], a.obs["disease"] = name, {"HC": "healthy", "IC": "ICU control"}.get(name[:2], "sepsis")
        return a, p
    return joblib.Parallel(4)(joblib.delayed(one)(f) for f in files)


def infection(folder):
    s = pd.read_csv(Path(folder, "GSE202150_ADRA03_meta_samples.txt.gz")).set_index("Sample")
    m = pd.read_csv(Path(folder, "GSE202150_ADRA03_meta_samples_additional.csv.gz"), index_col=0)

    def one(f):
        lane = re.search(r"IOF\d_\d", f.name)[0]
        a, p = split(*(r := read_h5(f))[:3], lane, r[3])
        here = s[s.Libraries.str.contains("ADRA03_" + lane, regex=False)]
        pairs = {n: re.findall(r"HTO-\d", t) for n, t in here["Hashing BC"].items()}
        tags = [c for c in p if c.startswith("HTO")]
        who = pd.Series(hashtag_owner(p[tags], pairs), index=a.obs_names)
        info = m.reindex(who)
        a.obs["donor"] = info.Subject.astype(str).to_numpy()
        well = (info.Pathogen == "Healthy Control") | ((info.Pathogen == "Malaria") & (info.Timepoint == "pre-infection"))
        a.obs["disease"] = np.where(well, "healthy", np.where(info.Timepoint == "acute", info.Pathogen.astype(str), "left out"))
        a.obs.loc[who.isna().to_numpy(), "disease"] = "no owner"
        return a, p.drop(columns=tags)
    return joblib.Parallel(4)(joblib.delayed(one)(f) for f in sorted(Path(folder, "inf").glob("*.h5")))


def trisomy8(folder):
    def one(f):
        name = re.search(r"(HV|TRIAD)-\d+", f.name)[0]
        a, p = split(*(r := read_h5(f))[:3], name, r[3])
        a.obs["donor"], a.obs["disease"] = name, "healthy" if name.startswith("HV") else "trisomy 8"
        return a, p
    return [one(f) for f in sorted(Path(folder, "t8").glob("*.h5"))]


def main(cohort, folder, out):
    sets = {"sepsis": sepsis, "infection": infection, "trisomy8": trisomy8}[cohort](folder)
    names = [c for c in sets[0][1] if all(c in p for _, p in sets)]
    names = list(dict.fromkeys(names))
    sets = [(a, p.loc[:, ~p.columns.duplicated()]) for a, p in sets]
    calls = joblib.Parallel(4)(joblib.delayed(pl.marker_calls)(p[names].to_numpy(), names, a.obs.library) for a, p in sets)
    report = pd.concat([r for _, r in calls])
    truth, usable = pl.apply_rules(pd.concat([c for c, _ in calls], ignore_index=True), report)
    report.to_csv(Path(out, f"{cohort}.markers.csv"), index=False)
    obs = pd.concat([a.obs for a, _ in sets])
    enough = np.concatenate([p[names].sum(axis=1) >= pl.MIN_PROTEIN for _, p in sets])
    obs["truth"] = truth
    use = enough & ~obs.disease.isin(["left out", "no owner"]).to_numpy()
    print(cohort, "cells", len(obs), "used", use.sum(), "named by protein", round(obs.truth[use].notna().mean(), 3), "usable markers", usable)
    order = np.random.default_rng(0).permutation(np.flatnonzero(use))
    person = (obs.donor + "|" + obs.disease).to_numpy()[order]
    keep = np.sort(order[pd.Series(person).groupby(person).cumcount().to_numpy() < PER_PERSON])
    start = np.cumsum([0] + [a.n_obs for a, _ in sets])
    a = ad.concat([s[0][keep[(keep >= b) & (keep < e)] - b].copy() for s, b, e in zip(sets, start, start[1:])])
    parts = np.array_split(np.random.default_rng(1).permutation(a.n_obs), int(np.ceil(a.n_obs / PART)))
    for i, k in enumerate(parts):
        b = a[np.sort(k)].copy()
        full = obs.loc[b.obs_names]
        b.obs = full[["donor", "disease", "library"]].astype(str)
        b.write_h5ad(Path(out, f"{cohort}{i}.h5ad"))
        full.truth.to_pickle(Path(out, f"{cohort}{i}.plab"))
        b.obs.to_pickle(Path(out, f"{cohort}{i}.obs"))
    print(obs[use].groupby("disease").donor.nunique().to_dict(), "kept", len(keep), "parts", len(parts))


if __name__ == "__main__":
    main(*sys.argv[1:4])
