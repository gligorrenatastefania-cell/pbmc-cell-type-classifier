"""Demo: upload a blood single-cell RNA-seq file and get a cell type for every cell.

Run locally with:  streamlit run app/streamlit_app.py
"""
import sys
import tempfile
from pathlib import Path

import altair as alt
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pbmc_celltype.predictor import DISPLAY_NAMES, MIN_GENES_PER_CELL, InputError, Predictor  # noqa: E402

EXAMPLE = ROOT / "app" / "example_pbmc_500cells.h5ad"

# For each cell type: its fixed color, what it does, and genes typically active in it.
CELL_TYPES = {
    "CD4+ T cell": ("#257de0", "The coordinator. It recognises a threat and directs other immune "
                    "cells. In practice this class means T cells that do not kill: naive CD8+ T "
                    "cells look very similar and are usually placed here too.",
                    "CD3D, IL7R, CCR7"),
    "Cytotoxic T cell": ("#f47230", "The trained killer. It destroys cells infected by a virus and "
                         "some cancer cells. The model recognises it by its killing genes, so a few "
                         "CD4+ T cells that kill are placed here too.", "CD3D, CD8A, GZMA, NKG7"),
    "Natural killer cell": ("#00b894", "The fast killer. It attacks abnormal cells without having "
                            "met them before.", "GNLY, NKG7, KLRD1"),
    "B cell": ("#f2a600", "The antibody maker. Once activated, it can turn into a cell that "
               "releases antibodies.", "MS4A1, CD79A, CD79B"),
    "CD14+ monocyte": ("#ee7fac", "The classical monocyte. It swallows microbes and can enter "
                       "tissue, where it may become a macrophage.", "CD14, LYZ, S100A8"),
    "CD16+ monocyte": ("#008a17", "The patrolling monocyte. It moves along the vessel wall and "
                       "looks for damage. Cells between the two monocyte types also carry CD16.", "FCGR3A, MS4A7, LST1"),
    "Dendritic cell": ("#6a4ce2", "The messenger. It shows pieces of microbes to T cells, which "
                       "starts a targeted response. The model learned the most common blood type "
                       "(conventional, mostly cDC2), not plasmacytoid dendritic cells.", "FCER1A, CLEC10A, CD1C"),
    "Platelet / megakaryocyte": ("#ec4647", "Platelets are small cell fragments that help blood clot. The "
                                 "large cells that make them, megakaryocytes, live mostly in the bone marrow.", "PPBP, PF4, GP9"),
    "Unknown": ("#9a9a9a", "The model is not sure enough to give a name. The cell may be of a type "
                "it never learned, be of poor quality, or lie between two types.", ""),
}

st.set_page_config(page_title="Which immune cell is this?", layout="wide")
st.title("Which immune cell is this?")
st.markdown(
    "Upload single-cell RNA-seq data from **human blood (PBMC)** and the model names the "
    "type of every cell: B cell, CD4+ T cell, cytotoxic T cell, NK cell, two kinds of "
    "monocyte, dendritic cell or megakaryocyte. When it is not confident it answers "
    "**Unknown** instead of guessing.\n\n"
    "Accepted files: a 10x Genomics `.h5` file (filtered matrix) or an AnnData `.h5ad` file "
    "with **raw counts** and gene symbols. "
    "Your file is used only for this analysis: the server keeps it in memory while the page is open, "
    "writes it to a temporary file to read it, and deletes that file at once."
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


def type_chart(calls: pd.Series) -> alt.LayerChart:
    """Horizontal bars, one per cell type, each type always in its own color."""
    counts = calls.value_counts().rename_axis("type").reset_index(name="cells")
    counts["share"] = counts["cells"] / counts["cells"].sum()
    counts["label"] = counts["share"].map("{:.1%}".format)
    order = [t for t in counts["type"] if t != "Unknown"] + ["Unknown"]
    base = alt.Chart(counts).encode(
        y=alt.Y("type:N", sort=order, title=None,
                axis=alt.Axis(labelLimit=200, ticks=False, domain=False, labelFontSize=14)),
        x=alt.X("share:Q", title=None, axis=None, scale=alt.Scale(domain=[0, counts["share"].max() * 1.15])),
        tooltip=[alt.Tooltip("type:N", title="Cell type"), alt.Tooltip("cells:Q", title="Cells", format=","),
                 alt.Tooltip("share:Q", title="Share", format=".1%")])
    bars = base.mark_bar(size=22, cornerRadiusEnd=4).encode(
        color=alt.Color("type:N", legend=None, scale=alt.Scale(
            domain=list(CELL_TYPES), range=[c for c, _, _ in CELL_TYPES.values()])))
    labels = base.mark_text(align="left", dx=6, fontSize=14).encode(text="label:N")
    return (bars + labels).properties(height=36 * len(counts) + 10)


def confidence_chart(result: pd.DataFrame, threshold: float) -> alt.LayerChart:
    """Histogram of the model's confidence, split at the "Unknown" cut-off."""
    names = ["Unknown", "Named"]
    left_edge = np.minimum(np.floor(result["confidence"] / 0.05 + 1e-9) * 0.05, 0.95).round(2)
    bins = (pd.DataFrame({"start": left_edge.values,
                          "answer": np.where(result["call"] == "Unknown", *names)})
            .value_counts().rename("cells").reset_index())
    bins["end"] = bins["start"] + 0.05
    bins["range"] = [f"{a:.0%} to {b:.0%}" for a, b in zip(bins["start"], bins["end"])]
    low = min(0.3, float(bins["start"].min()))
    x_scale = alt.Scale(domain=[low, 1.0], nice=False)
    bars = alt.Chart(bins).mark_bar(binSpacing=2).encode(
        x=alt.X("start:Q", bin="binned", scale=x_scale, title="Confidence in the most likely type",
                axis=alt.Axis(format=".0%", grid=False, tickCount=8)),
        x2="end:Q",
        y=alt.Y("cells:Q", title="Cells", stack=True, axis=alt.Axis(tickCount=5)),
        color=alt.Color("answer:N", title=None, legend=alt.Legend(orient="top"),
                        scale=alt.Scale(domain=names, range=["#9a9a9a", "#3f4a5a"])),
        order=alt.Order("answer:N", sort="descending"),
        tooltip=[alt.Tooltip("range:N", title="Confidence"), alt.Tooltip("answer:N", title="Answer"),
                 alt.Tooltip("cells:Q", title="Cells", format=",")])
    cut = pd.DataFrame({"x": [threshold], "text": [f"Cut-off for Unknown: {threshold:.0%}"]})
    rule = alt.Chart(cut).mark_rule(strokeDash=[6, 4], strokeWidth=1.5, color="#6b6b6b").encode(
        x=alt.X("x:Q", scale=x_scale))
    text = alt.Chart(cut).mark_text(align="right", dx=-8, dy=8, fontSize=13, baseline="top").encode(
        x=alt.X("x:Q", scale=x_scale), y=alt.value(0), text="text:N")
    return (bars + rule + text).properties(height=334)


def type_guide(present: set[str]) -> None:
    """One short explanation per cell type, in the same colors as the chart."""
    columns = st.columns(3)
    for i, (name, (color, text, genes)) in enumerate(CELL_TYPES.items()):
        genes_line = f"<br><small>Typical genes: <i>{genes}</i></small>" if genes else ""
        absent = "" if not present or name in present else " <small>(not found in this file)</small>"
        columns[i % 3].markdown(
            f"<div style='border-left:5px solid {color};padding:2px 0 2px 12px;margin-bottom:18px'>"
            f"<b>{name}</b>{absent}<br>{text}{genes_line}</div>", unsafe_allow_html=True)


model = load_model()
upload = st.file_uploader("Your file", type=["h5", "h5ad"],
                          on_change=lambda: st.session_state.update(example=False))
st.button("Or try an example: 500 cells from the 10x PBMC 3k sample",
          on_click=lambda: st.session_state.update(example=True))

adata = None
if st.session_state.get("example"):
    adata = ad.read_h5ad(EXAMPLE)
elif upload is not None:
    try:
        adata = read_upload(upload)
    except Exception as err:  # shown to the user, not raised
        st.error(f"Could not read the file: {err}")

present: set[str] = set()
if adata is not None:
    try:
        result = model.predict(adata).replace(DISPLAY_NAMES)
    except InputError as err:
        st.error(str(err))
        adata = None

if adata is not None:
    present = set(result["call"])
    found = int(result["genes_in_model_found"].iloc[0])
    unknown = int((result["call"] == "Unknown").sum())
    boxes = st.columns(4)
    boxes[0].metric("Cells read", f"{adata.n_obs:,}")
    boxes[1].metric("Cells named", f"{adata.n_obs - unknown:,}")
    boxes[2].metric("Unknown", f"{unknown:,}")
    boxes[3].metric("Model genes found", f"{found:,} of {len(model.genes):,}")

    left, right = st.columns(2, gap="large")
    left.subheader("Which cells are in the sample?")
    left.altair_chart(type_chart(result["call"]))
    right.subheader("How sure is the model?")
    right.altair_chart(confidence_chart(result, model.threshold))
    right.caption(f"Cells to the left of the dashed line are called Unknown. This confidence is the model's own "
                  "score, not the chance of being right: on data from other labs, named cells were "
                  "right 82% to 93% of the time. "
                  f"Cells with fewer than {MIN_GENES_PER_CELL} detected genes are Unknown at any confidence.")
    if unknown:
        why = result["why_unknown"].value_counts()
        meaning = {"ambiguous": "two types are both plausible",
                   "low confidence": "the evidence points to no type clearly",
                   "poor quality": f"fewer than {MIN_GENES_PER_CELL} genes were detected in the cell"}
        left.markdown("**Why Unknown?**  \n" + "  \n".join(
            f"{why[k]:,} {k}: {text}" for k, text in meaning.items() if k in why))

st.subheader("What each cell type does")
type_guide(present)

if adata is not None:
    st.subheader("Result for each cell")
    table = result.drop(columns="genes_in_model_found")
    st.dataframe(table.head(500).rename_axis("cell").rename(columns={
        "cell_type": "most likely type", "call": "final answer",
        "why_unknown": "why Unknown", "second_type": "second most likely", "genes_detected": "genes detected"}),
        column_order=["final answer", "why Unknown", "confidence", "most likely type",
                      "second most likely", "genes detected"])
    if len(table) > 500:
        st.caption("The first 500 cells are shown; the download has all of them.")
    st.download_button("Download all predictions (CSV)", table.to_csv().encode(),
                       file_name="cell_type_predictions.csv")

st.caption("Model: logistic regression trained on the 10x Genomics PBMC 10k sample. "
           "Details and honest limits: see the "
           "[project README](https://github.com/gligorrenatastefania-cell/pbmc-cell-type-classifier). "
           "Research demo, not a medical tool.")
