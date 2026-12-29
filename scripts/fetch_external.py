"""Download the five patient datasets of Part 5 (about 224,000 cells) from CELLxGENE Census.

    pip install -r requirements-external.txt
    python scripts/fetch_external.py [name ...]

Donors and cells are chosen at random with a fixed seed, following
protocols/external_patients.md: up to 2,000 cells per donor, and for the very large
lupus study 20 patients and 10 healthy donors.
"""
import os
import sys
from pathlib import Path
from urllib.parse import urlparse

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import tiledbsoma

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "pbmc_celltype"))
from external import CENSUS_VERSION, DATASETS  # noqa: E402  (standalone file, no heavy imports)

OUT = ROOT / "data" / "external"
URI = f"s3://cellxgene-census-public-us-west-2/cell-census/{CENSUS_VERSION}/soma/"


def open_census():
    config = {"vfs.s3.region": "us-west-2", "vfs.s3.no_sign_request": "true",
              "soma.init_buffer_bytes": str(256 * 1024**2)}
    proxy = os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy")
    if proxy:
        p = urlparse(proxy)
        config |= {"vfs.s3.proxy_host": p.hostname, "vfs.s3.proxy_port": str(p.port),
                   "vfs.s3.proxy_scheme": p.scheme}
    if os.environ.get("SSL_CERT_FILE"):
        config["vfs.s3.ca_file"] = os.environ["SSL_CERT_FILE"]
    return tiledbsoma.open(URI, context=tiledbsoma.SOMATileDBContext(tiledb_config=config))


def choose_cells(obs: pd.DataFrame, name: str) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    if name == "lupus":
        donors = []
        for disease, n in (("systemic lupus erythematosus", 20), ("normal", 10)):
            pool = sorted(obs.loc[obs["disease"] == disease, "donor_id"].unique())
            donors += list(rng.choice(pool, n, replace=False))
        obs = obs[obs["donor_id"].isin(donors)]
    obs = obs.sort_values("soma_joinid").reset_index(drop=True)
    rows = [rng.choice(ix, min(2000, len(ix)), replace=False)
            for ix in obs.groupby("donor_id").indices.values()]
    return obs.iloc[np.sort(np.concatenate(rows))]


def fetch(census, name: str) -> None:
    dest = OUT / f"{name}.h5ad"
    if dest.exists():
        return
    human = census["census_data"]["homo_sapiens"]
    columns = ["soma_joinid", "donor_id", "disease", "cell_type", "assay"]
    obs = human.obs.read(value_filter=f"tissue == 'blood' and dataset_id == '{DATASETS[name][0]}'",
                         column_names=columns).concat().to_pandas()
    obs[columns[1:]] = obs[columns[1:]].astype(str)
    obs = choose_cells(obs[columns], name)
    ids = obs["soma_joinid"].to_numpy()
    rna = human.ms["RNA"]
    var = rna.var.read(column_names=["soma_joinid", "feature_name"]).concat().to_pandas()
    position, r, c, v = pd.Index(ids), [], [], []
    for table in rna.X["raw"].read((ids,)).tables():
        r.append(position.get_indexer(table["soma_dim_0"].to_numpy()).astype(np.int32))
        c.append(table["soma_dim_1"].to_numpy().astype(np.int32))
        v.append(table["soma_data"].to_numpy().astype(np.float32))
    x = sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))),
                      shape=(len(ids), len(var)))
    used = np.asarray(x.sum(axis=0)).ravel() > 0
    adata = ad.AnnData(x[:, used], obs=obs.set_index(obs["soma_joinid"].astype(str)).drop(columns="soma_joinid"),
                       var=pd.DataFrame(index=var["feature_name"].astype(str).to_numpy()[used]))
    adata.obs.index.name = None
    adata.var_names_make_unique()
    OUT.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(dest, compression="gzip")
    print(f"{name}: {adata.n_obs:,} cells, {adata.obs['donor_id'].nunique()} donors", flush=True)


if __name__ == "__main__":
    with open_census() as census:
        for dataset in sys.argv[1:] or DATASETS:
            fetch(census, dataset)
