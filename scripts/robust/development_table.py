"""Development cohorts: existing classifiers against the two new models, each new model scored on a cohort it was not trained on.

Usage: python scripts/robust/development_table.py FOLDER       adds "comparison" to results/robust/development.json
"""
import json
import sys
from pathlib import Path

import pandas as pd

from common import COHORT
from score import OLD, group_report, person_table, read

OUT = Path(__file__).resolve().parents[2] / "results" / "robust" / "development.json"


def main(folder):
    d = pd.concat([read(folder, n, c) for n, c in COHORT.items()])
    d.index = range(len(d))
    t = person_table(d)[OLD]
    for kind, title in (("variable", "all-gene model"), ("stable", "stable-gene model")):
        t[title] = pd.read_csv(Path(folder) / f"loco_{kind}.csv", index_col=0)[kind]
    people = d.drop_duplicates("person").set_index("person")[["cohort", "sick"]].loc[t.index]
    g = t.join(people).groupby(["cohort", "sick"])
    table = g.mean().join(g.size().rename("people")).reset_index()
    table["sick"] = table.sick.map({True: "patients", False: "healthy"})
    print(table.round(3).to_string())
    v = {f"{c}, {'patients' if s else 'healthy'}": group_report(x)["v0.5.2"] for (c, s), x in d.groupby(["cohort", "sick"])}
    print(pd.DataFrame(v).round(3).to_string())
    r = json.loads(OUT.read_text())
    r["comparison (new models: cohort left out of training)"] = table.round(4).to_dict("records")
    r["v0.5.2 in detail"] = v
    OUT.write_text(json.dumps(r, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
