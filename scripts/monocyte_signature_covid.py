"""The 12-gene score in respiratory infections, with the definition used for the autoimmune test.

Usage: python scripts/monocyte_signature_covid.py covid_mono.csv.gz covid_donors.csv autoimmune_mono.csv.gz
The tables hold one row per donor (classical monocytes added up, log2 counts per million + 10). Writes the
key "COVID-19, same definition" into results/monocyte_signature.json.
"""
import json
import sys
from pathlib import Path

import pandas as pd

import monocyte_signature as m

RESULT = Path(__file__).resolve().parents[1] / "results" / "monocyte_signature.json"


def main(expression, donors, autoimmune):
    x = pd.read_csv(expression, index_col=0)
    d = pd.read_csv(donors, index_col=0)
    genes = pd.read_csv(autoimmune, index_col=0, nrows=0).columns
    reference = [g for g in m.reference_genes(x.columns) if g in genes]
    out = {}
    for name, signature in (("12 genes", m.GENES), ("without RNASE2", [g for g in m.GENES if g != "RNASE2"])):
        s = m.score(x, signature, reference)
        main_rows = d[d.main & d.disease.isin(["control", "COVID-19"])]
        rest = main_rows[main_rows.study != "schulte"]
        out[name] = {
            "COVID-19 combined": m.meta(s.loc[main_rows.index], main_rows)[1],
            "COVID-19 without Schulte": m.meta(s.loc[rest.index], rest)[1],
            "contrasts": json.loads(m.contrasts(s, d).drop(columns="cells", errors="ignore").to_json(orient="records")),
        }
    result = json.loads(RESULT.read_text())
    result["COVID-19, same definition"] = out
    RESULT.write_text(json.dumps(result, indent=1, default=float) + "\n")
    for name, r in out.items():
        print(name, r["COVID-19 combined"], r["COVID-19 without Schulte"])


if __name__ == "__main__":
    main(*sys.argv[1:4])
