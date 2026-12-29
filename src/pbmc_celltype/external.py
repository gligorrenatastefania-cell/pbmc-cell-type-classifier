"""Five patient datasets used only for the external check (Part 5).

All come from CELLxGENE Census 2025-01-30 (raw counts, the original authors' labels).
`scripts/fetch_external.py` downloads them into `data/external/`.
"""
from __future__ import annotations

CENSUS_VERSION = "2025-01-30"
LEFT_OUT = "left out"

# short name -> (CELLxGENE dataset id, readable name, publication)
DATASETS = {
    "lupus": ("218acb0f-9f2f-4f76-b90b-15a4b7c7f629",
        "Lupus (Perez 2022)", "10.1126/science.abf1970"),
    "jdm": ("a199ca73-035d-44e2-9893-4c493151db21",
        "Juvenile dermatomyositis (CITE-seq)", "10.1172/jci.insight.176963"),
    "ra": ("d18736c3-6292-4379-919a-d6d973204c87",
        "Rheumatoid arthritis", "10.1172/jci.insight.178499"),
    "covid_wilk": ("456e8b9b-f872-488b-871d-94534090a865",
        "COVID-19 (Wilk 2020)", "10.1038/s41591-020-0944-y"),
    "covid_flu_lee": ("de2c780c-1747-40bd-9ccf-9588ec186cee",
        "COVID-19 and influenza (Lee 2020)", "10.1126/sciimmunol.abd1554"),
}

# this project's cell type -> the authors' labels counted as that type
LABELS = {
    "CD4+ T cell": [
        "CD4-positive, alpha-beta T cell",
        "naive thymus-derived CD4-positive, alpha-beta T cell",
        "effector CD4-positive, alpha-beta T cell",
        "CD4-positive, CD25-positive, alpha-beta regulatory T cell",
        "central memory CD4-positive, alpha-beta T cell",
        "effector memory CD4-positive, alpha-beta T cell",
        "CD4-positive, alpha-beta memory T cell",
        "CD4-positive helper T cell",
    ],
    "Cytotoxic T cell": [
        "CD8-positive, alpha-beta T cell",
        "naive thymus-derived CD8-positive, alpha-beta T cell",
        "effector CD8-positive, alpha-beta T cell",
        "CD8-positive, alpha-beta memory T cell",
        "effector memory CD8-positive, alpha-beta T cell, terminally differentiated",
    ],
    "B cell": [
        "B cell",
        "naive B cell",
        "memory B cell",
        "class switched memory B cell",
        "IgG-negative class switched memory B cell",
        "IgG memory B cell",
    ],
    "CD14+ monocyte": [
        "classical monocyte",
        "CD14-positive, CD16-negative classical monocyte",
        "CD14-positive monocyte",
    ],
    "CD16+ monocyte": [
        "non-classical monocyte",
        "CD14-low, CD16-positive monocyte",
    ],
    "Natural killer cell": [
        "natural killer cell",
        "CD16-positive, CD56-dim natural killer cell, human",
        "CD16-negative, CD56-bright natural killer cell, human",
    ],
    "Dendritic cell": [
        "conventional dendritic cell",
        "myeloid dendritic cell",
        "dendritic cell",
    ],
    "Megakaryocyte": [
        "platelet",
    ],
    "Plasmacytoid dendritic cell": [
        "plasmacytoid dendritic cell",
    ],
}
LABEL_MAP = {label: ours for ours, labels in LABELS.items() for label in labels}

# Hao et al. 2021 (Part 4): the authors' fine labels -> this project's 8 types
HAO_MAP = {"CD14 Mono": "CD14+ monocyte", "CD16 Mono": "CD16+ monocyte",
           "CD4 Naive": "CD4+ T cell", "CD4 TCM": "CD4+ T cell", "CD4 TEM": "CD4+ T cell",
           "Treg": "CD4+ T cell", "CD8 Naive": "Cytotoxic T cell", "CD8 TCM": "Cytotoxic T cell",
           "CD8 TEM": "Cytotoxic T cell", "NK": "Natural killer cell",
           "NK_CD56bright": "Natural killer cell", "B naive": "B cell", "B intermediate": "B cell",
           "B memory": "B cell", "cDC1": "Dendritic cell", "cDC2": "Dendritic cell",
           "Platelet": "Megakaryocyte", "pDC": "Plasmacytoid dendritic cell"}
