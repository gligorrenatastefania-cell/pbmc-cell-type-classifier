"""Demo: upload a blood single-cell RNA-seq file and get a cell type for every cell.

Run locally with:  streamlit run app/streamlit_app.py
"""
import sys
import tempfile
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pbmc_celltype.predictor import Predictor  # noqa: E402

EXAMPLE = ROOT / "app" / "example_pbmc_500cells.h5ad"

st.set_page_config(page_title="Which immune cell is this?", layout="wide")
st.title("Which immune cell is this?")
st.markdown(
    "Upload single-cell RNA-seq data from **human blood (PBMC)** and the model names the "
    "type of every cell: B cell, CD4+ T cell, cytotoxic T cell, NK cell, two kinds of "
    "monocyte, dendritic cell or megakaryocyte. When it is not confident it answers "
    "**Unknown** instead of guessing.\n\n"
    "Accepted files: a 10x Genomics `.h5` file (filtered matrix) or an AnnData `.h5ad` file "
    "with **raw counts** and gene symbols, holding **one whole blood sample** (the model "
    "corrects for each sample's overall profile, so sorted cells are not suitable). "
    "Data is processed in memory and not stored."
)


@st.cache_resource
def load_model() -> Predictor:
    return Predictor.load()


def read_upload(upload) -> ad.AnnData:
    suffix = Path(upload.name).suffix.lower()
    with tempfile.NamedTemporaryFile(suffix=suffix) as tmp:
        tmp.write(upload.getbuffer())
        tmp.flush()
        if suffix == ".h5":
            adata = sc.read_10x_h5(tmp.name)
        elif suffix == ".h5ad":
            adata = ad.read_h5ad(tmp.name)
        else:
            raise ValueError("Please upload a .h5 or .h5ad file.")
    adata.var_names_make_unique()
    return adata


model = load_model()
upload = st.file_uploader("Your file", type=["h5", "h5ad"])
use_example = st.button("Or try an example: 500 cells from the 10x PBMC 3k sample")

adata = None
if upload is not None:
    try:
        adata = read_upload(upload)
    except Exception as err:  # shown to the user, not raised
        st.error(f"Could not read the file: {err}")
elif use_example:
    adata = ad.read_h5ad(EXAMPLE)

if adata is not None:
    result = model.predict(adata)
    found = int(result["genes_in_model_found"].iloc[0])
    st.write(f"**{adata.n_obs:,} cells** read; {found:,} of the model's {len(model.genes):,} genes "
             "found in the file.")
    if found < 0.5 * len(model.genes):
        st.warning("Fewer than half of the model's genes are in this file. Check that genes are "
                   "named with human gene symbols (e.g. CD3E, MS4A1) and that it holds raw counts.")
    counts = result["call"].value_counts().rename("cells").to_frame()
    counts["share"] = (counts["cells"] / counts["cells"].sum()).map("{:.1%}".format)
    left, right = st.columns([1, 1])
    left.subheader("Cells per type")
    left.dataframe(counts)
    right.subheader("How sure is the model?")
    right.bar_chart(pd.cut(result["confidence"], [0, .5, .7, .84, .95, 1.0]).value_counts().sort_index()
                    .rename(index=str))
    st.subheader("Per-cell result")
    st.dataframe(result.drop(columns="genes_in_model_found").head(500))
    st.download_button("Download all predictions (CSV)",
                       result.drop(columns="genes_in_model_found").to_csv().encode(),
                       file_name="cell_type_predictions.csv")

st.caption("Model: logistic regression trained on the 10x Genomics PBMC 10k sample, "
           "with a per-sample correction. "
           "Details and honest limits: see the project README.")
