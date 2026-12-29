"""Build the development cohorts from the public files.

Usage: python scripts/robust/load_development.py hao3|ms|pso1|pso5|covid RAW_FOLDER OUT_FOLDER
RAW_FOLDER is filled by scripts/robust/fetch.sh. Writes OUT/<name>.h5ad (RNA counts; proteins in obsm["adt"]), .obs and .plab.
A random sample of cells per person is taken (seed 0): 800 for Hao, 400 for GSE144744, 150 per library for GSE194315, 350 for Stephenson.
"""
import subprocess
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import protein_labels as pl  # noqa: E402


def pick(donors, n, rng):
    """Up to n random cells of each donor; None = leave the cell out."""
    s = pd.Series(np.arange(len(donors)), index=np.asarray(donors, object))
    s = s[pd.notna(s.index)]
    return np.sort(np.concatenate([rng.choice(v, min(n, len(v)), replace=False) for _, v in s.groupby(level=0)]))


def read_columns(command, keep, n_rows, n_cols):
    """Read a Matrix Market stream (features x cells), keeping only the cells in `keep`."""
    p = subprocess.Popen(command, stdout=subprocess.PIPE, bufsize=1 << 24, shell=isinstance(command, str))
    place = np.full(n_cols + 1, -1)
    place[keep + 1] = np.arange(len(keep))
    while (line := p.stdout.readline()).startswith(b"%"):
        pass
    assert tuple(map(int, line.split()))[:2] == (n_rows, n_cols)
    parts = []
    for d in pd.read_csv(p.stdout, sep=" ", header=None, chunksize=20_000_000, dtype={0: np.int32, 1: np.int32, 2: np.float32}):
        c = place[d[1].to_numpy()]
        k = c >= 0
        parts.append((c[k], d[0].to_numpy()[k] - 1, d[2].to_numpy()[k]))
    c, g, v = map(np.concatenate, zip(*parts))
    return sp.csr_matrix((v, (c, g)), shape=(len(keep), n_rows), dtype=np.float32)


def add_duplicates(x, names):
    names = pd.Index([str(n) for n in names])
    unique = names.unique()
    m = sp.csr_matrix((np.ones(len(names), np.float32), (np.arange(len(names)), unique.get_indexer(names))))
    return sp.csr_matrix(x @ m), unique


def save(out, name, x, genes, obs, proteins, protein_names):
    x, genes = add_duplicates(x, genes)
    a = ad.AnnData(x, obs=obs.reset_index(drop=True).astype(str), var=pd.DataFrame(index=genes))
    a.obs_names = [f"{name}_{i}" for i in range(a.n_obs)]
    a.obsm["adt"] = np.asarray(proteins.todense() if sp.issparse(proteins) else proteins, np.float32)
    a.uns["adt_names"] = np.array([str(p) for p in protein_names])
    a = a[np.diff(a.X.indptr) >= 200].copy()
    truth, report, usable = pl.label(a.obsm["adt"], list(a.uns["adt_names"]), a.obs.library)
    a.write_h5ad(Path(out) / f"{name}.h5ad", compression="lzf")
    a.obs[["donor", "disease", "library", "author"]].to_pickle(Path(out) / f"{name}.obs")
    pd.Series(truth, index=a.obs_names).to_pickle(Path(out) / f"{name}.plab")
    report.to_csv(Path(out) / f"{name}.markers.csv", index=False)
    print(name, a.shape, "named by protein", round(pd.notna(pd.Series(truth)).mean(), 3), a.obs.groupby("disease").donor.nunique().to_dict())


def hao(raw, out):
    d = raw / "GSE164378"
    rna, adt = d / "GSM5008737_RNA_3P", d / "GSM5008738_ADT_3P"
    meta = pd.read_csv(d / "GSE164378_sc.meta.data_3P.csv.gz", index_col=0)
    cells = pd.read_csv(f"{rna}-barcodes.tsv.gz", header=None)[0]
    assert (pd.read_csv(f"{adt}-barcodes.tsv.gz", header=None)[0].to_numpy() == cells.to_numpy()).all()
    meta = meta.reindex(cells)
    keep = pick(np.where(meta.time == 0, meta.donor, None), 800, np.random.default_rng(0))     # before vaccination only
    genes = pd.read_csv(f"{rna}-features.tsv.gz", sep="\t", header=None)[1]
    prot = pd.read_csv(f"{adt}-features.tsv.gz", sep="\t", header=None)[0]
    o = meta.iloc[keep]
    save(out, "hao3", read_columns(["zcat", f"{rna}-matrix.mtx.gz"], keep, len(genes), len(cells)), genes,
         pd.DataFrame({"donor": o.donor.to_numpy(), "disease": "healthy", "library": o.lane.to_numpy(), "author": o["celltype.l2"].to_numpy()}),
         read_columns(["zcat", f"{adt}-matrix.mtx.gz"], keep, len(prot), len(cells)), prot)


def ms(raw, out):
    d = raw / "GSE144744"

    def names(kind, file, column):
        t = subprocess.run(["tar", "xzOf", d / f"GSE144744_{kind}_counts.tar.gz", f"{kind}_counts/{file}"], capture_output=True, check=True).stdout.decode()
        return [line.split("\t")[column] for line in t.split("\n") if line]

    cells, genes, cells_p, prot = names("RNA", "barcodes.tsv", 0), names("RNA", "genes.tsv", 1), names("ADT", "barcodes.tsv", 0), names("ADT", "genes.tsv", 0)
    meta = pd.read_csv(d / "GSE144744_metadata_per_cell.csv.gz", low_memory=False).set_index("cell_names").reindex(cells)
    ok = pd.Index(cells).isin(cells_p) & meta.donor.notna() & (meta["group"] != "MS1_nat")     # same patients before treatment are kept
    keep = pick(np.where(ok, meta["sample"], None), 400, np.random.default_rng(0))
    x = read_columns(["tar", "xzOf", d / "GSE144744_RNA_counts.tar.gz", "RNA_counts/matrix.mtx"], keep, len(genes), len(cells))
    at = pd.Index(cells_p).get_indexer(np.array(cells)[keep])
    order = np.argsort(at)
    p = read_columns(["tar", "xzOf", d / "GSE144744_ADT_counts.tar.gz", "ADT_counts/matrix.mtx"], at[order], len(prot), len(cells_p))[np.argsort(order)]
    o = meta.iloc[keep]
    save(out, "ms", x, genes, pd.DataFrame({"donor": o.donor.to_numpy(), "disease": np.where(o["group"].str.startswith("HI"), "healthy", "multiple sclerosis"),
                                            "library": o.sample_10X.to_numpy(), "author": o.basictype.to_numpy()}), p, prot)


def psoriasis(raw, out, name):
    """Runs 1-4 (pso1; run 1 has no antibodies) and 5-7 (pso5) have different antibody panels, so they are separate sets of one cohort."""
    d = raw / "GSE194315"
    meta = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(d.glob("*CellMeta*"))]).drop_duplicates("CellName").set_index("CellName")
    meta = meta[meta.DemuxletDropletType == "SNG"]
    xs, ps, os_, genes = [], [], [], None
    for f in sorted(d.glob(f"PBMC-0[{RUNS[name]}]*matrix.mtx.gz")):
        stem = str(f).removesuffix("matrix.mtx.gz")
        lib = Path(stem).name[:-1]
        feat = pd.read_csv(stem + "features.tsv.gz", sep="\t", header=None)
        rna = (feat[2] == "Gene Expression").to_numpy()
        cells = [lib + "_" + b.split("-")[0] for b in pd.read_csv(stem + "barcodes.tsv.gz", header=None)[0]]
        m = meta.reindex(cells)
        if rna.all() or m.Subject.isna().all():
            continue
        rng, who, keep = np.random.default_rng(sum(map(ord, lib))), m.Subject.to_numpy(object), []
        for s in pd.unique(who[pd.notna(who)]):
            i = np.flatnonzero(who == s)
            keep.append(rng.choice(i, min(150, len(i)), replace=False))
        keep = np.sort(np.concatenate(keep))
        x = read_columns(["zcat", str(f)], keep, len(feat), len(cells))
        xr, g = add_duplicates(x[:, rna], feat[1][rna])
        xp, pn = add_duplicates(x[:, ~rna], feat[1][~rna])
        assert genes is None or (g == genes).all()
        genes = g
        xs.append(xr)
        ps.append(pd.DataFrame(xp.toarray(), columns=pn))
        os_.append(m.iloc[keep].assign(lib=lib))
    o, p = pd.concat(os_), pd.concat(ps)
    save(out, name, sp.vstack(xs), genes, pd.DataFrame({"donor": o.Subject.to_numpy(), "disease": o.Status.replace({"Healthy": "healthy"}).to_numpy(),
                                                        "library": o.lib.to_numpy(), "author": o.CellType.to_numpy()}), p.to_numpy(), p.columns)


def stephenson(raw, out):
    f = h5py.File(raw / "covid_portal_210320_with_raw.h5ad")
    cats = f["obs/__categories"]
    col = lambda k: np.array([v.decode() for v in cats[k][:]], object)[f["obs/" + k][:]]  # noqa: E731
    o = pd.DataFrame({k: col(k) for k in ("patient_id", "sample_id", "Status", "Collection_Day", "initial_clustering")})
    first = o.sort_values(["patient_id", "Collection_Day", "sample_id"]).groupby("patient_id").sample_id.first()
    ok = o.Status.isin(["Covid", "Healthy", "Non_covid"]) & (o.sample_id.to_numpy() == first.reindex(o.patient_id).to_numpy())
    keep = pick(np.where(ok, o.patient_id, None), 350, np.random.default_rng(0))
    g = f["layers/raw"]
    ip, blocks = g["indptr"][:].astype(np.int64), []
    names = np.array([v.decode() for v in f["var/_index"][:]], object)
    for a in range(0, len(ip) - 1, 20000):
        b = min(a + 20000, len(ip) - 1)
        k = keep[(keep >= a) & (keep < b)]
        if len(k):
            s = slice(ip[a], ip[b])
            blocks.append(sp.csr_matrix((g["data"][s], g["indices"][s], ip[a:b + 1] - ip[a]), shape=(b - a, len(names)))[k - a])
    x = sp.vstack(blocks).tocsr()
    kind = np.array([v.decode() for v in f["var/__categories/feature_types"][:]], object)[f["var/feature_types"][:]]
    rna, q = kind == "Gene Expression", o.iloc[keep]
    save(out, "covid", x[:, rna], names[rna], pd.DataFrame({
        "donor": q.patient_id.to_numpy(), "disease": q.Status.replace({"Healthy": "healthy", "Covid": "COVID-19", "Non_covid": "other respiratory"}).to_numpy(),
        "library": q.sample_id.to_numpy(), "author": q.initial_clustering.to_numpy()}), x[:, ~rna], names[~rna])


RUNS = {"pso1": "1234", "pso5": "567"}

if __name__ == "__main__":
    name, raw, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
    {"hao3": hao, "ms": ms, "covid": stephenson}.get(name, lambda r, o: psoriasis(r, o, name))(raw, out)
