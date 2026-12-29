"""Download the six cohorts of protocols/identity_vs_disease.md into data/identity/.

    python scripts/fetch_identity_cohorts.py [name ...]     # about 1 minute and up to 6 GB of memory each

Up to 30 random donors per disease group and 1,000 random cells per donor (seed 0).
"""
import sys

import fetch_external as base
import numpy as np

DATASETS = {
    "combat": "ebc2e1ff-c8f9-466a-acf4-9d291afaf8b3",
    "stephenson": "c7775e88-49bf-4ba2-a03b-93f00447c958",
    "ifnab": "01ad3cd7-3929-4654-84c0-6db05bd5fd59",
    "schulte": "5e717147-0f75-4de1-8bd2-6fda01b8d75f",
    "arun": "59b69042-47c2-47fd-ad03-d21beb99818f",
    "hiv": "3241c34f-581a-4de3-81fe-28e3de182680",
}


def choose_cells(obs, name):
    rng, keep = np.random.default_rng(0), []
    for disease in sorted(obs["disease"].unique()):
        pool = sorted(obs.loc[obs["disease"] == disease, "donor_id"].unique())
        keep += list(rng.choice(pool, min(30, len(pool)), replace=False))
    obs = obs[obs["donor_id"].isin(keep)].sort_values("soma_joinid").reset_index(drop=True)
    rows = [rng.choice(ix, min(1000, len(ix)), replace=False)
            for ix in obs.groupby("donor_id").indices.values()]
    return obs.iloc[np.sort(np.concatenate(rows))]


if __name__ == "__main__":
    base.DATASETS = {name: (i,) for name, i in DATASETS.items()}
    base.OUT = base.ROOT / "data" / "identity"
    base.choose_cells = choose_cells
    with base.open_census() as census:
        for dataset in sys.argv[1:] or DATASETS:
            base.fetch(census, dataset)
