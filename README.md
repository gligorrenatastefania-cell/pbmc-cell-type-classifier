# Which immune cell is this?

A cell-type classifier for human blood single-cell RNA-seq (PBMC), tested the way it would be
used in practice: on other labs' data, from other technologies, with an honest "I don't know".

![Accuracy per technology](results/figures/02_cross_technology.png)

## Summary

| Question | Result |
|---|---|
| How well does it classify cells like the ones it was trained on? | **96.6%** accuracy (5-fold cross-validation, 2,638 cells, 8 types) |
| How well on 30,811 cells from another study, measured with 7 technologies? | **76.0%** overall; from **93%** (10x Chromium v2) down to **48%** (Seq-Well) |
| Can it say "I don't know" for a cell type it never saw? | Flags **65%** of plasmacytoid dendritic cells as Unknown; accuracy on the cells it keeps rises to **84.8%** |
| Does it use biologically sensible genes? | Yes: textbook markers (*MS4A1*, *CD79A*, *LYZ*, *FCGR3A*, *GNLY*, *PPBP*...) are among the top-weighted genes of their type |
| How does it compare with CellTypist? | On these 8 broad types: **76.0%** vs **69.3%** (CellTypist per cell) and **71.5%** (CellTypist with majority voting). CellTypist recognises 89% of the cell type this model has never seen |

All numbers come from [`results/metrics.json`](results/metrics.json), which the notebook writes.

## Data

| Role | Dataset | Labels |
|---|---|---|
| Training | [10x Genomics PBMC 3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) (Chromium v1, 2,700 cells) | Made here: clustering + canonical marker genes |
| Test | Ding et al. 2020, *Nature Biotechnology* 38:737 ([GEO GSE132044](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132044)), via the `pbmcsca` SeuratData package: PBMCs profiled with Smart-seq2, CEL-Seq2, Drop-seq, inDrops, Seq-Well and 10x Chromium v2/v3 | The authors' own labels, independent of this project |

The data is downloaded automatically and is not stored in this repository.

## Method

0. **Base model.** Quality control (200-2,500 genes, <5% mitochondrial reads), clustering
   (Leiden), and cluster naming from canonical markers. T cells are re-clustered to separate
   helper from cytotoxic cells. A multinomial logistic regression is trained on log-normalised
   expression of 1,949 highly variable genes, with balanced class weights. Its regularisation
   is chosen by cross-validation on the training sample only: the test data is never used for
   any choice.
1. **Other technologies.** The trained model is applied unchanged to the Ding et al. cells and
   scored per technology against the authors' labels.
2. **"I don't know".** A cell is called *Unknown* when the model's highest class probability is
   below a cut-off (0.84) fixed on the training sample. It is tested on plasmacytoid dendritic
   cells, a type absent from the training data.
3. **Explainability.** The per-gene weights of each class are compared with the markers used
   for labelling ([`results/explainability.csv`](results/explainability.csv)).
4. **Reproducibility.** One command reruns everything from the raw public files; versions
   are pinned; CI reruns the full analysis and checks every number (see below).
5. **Comparison with CellTypist** (`Immune_All_Low` model), per cell and with majority voting,
   with its ~100 fine labels mapped to the 8 broad types.

## Findings and limits

- **Cross-validation overstates real performance.** 96.6% inside one sample becomes 76% across
  technologies. Seq-Well and inDrops, which detect the fewest genes per cell, are the hardest.
- **The main error is a labelling limit, not a modelling one.** About 2,800 of 7,400 errors are
  cytotoxic T cells called CD4+ T cells: naive CD8 T cells do not form their own cluster in the
  small training sample, so they were labelled as CD4+ T cells.
- **The confidence cut-off has a price.** It catches 65% of the unseen cell type but also sets
  aside 30% of known cells, mostly the ones it would have got wrong (55% accuracy on the
  rejected cells against 85% on the kept ones).
- **Beating CellTypist here is not a general claim.** The benchmark is scored on exactly the 8
  broad types this model was built for, while CellTypist predicts ~100 fine types, some without
  a clean match (e.g. "MNP", "MAIT cells"). CellTypist is the better tool when rare or fine
  types matter: it recognised 89% of the plasmacytoid dendritic cells.

| Technology | This model | CellTypist | CellTypist + voting |
|---|---|---|---|
| 10x Chromium (v2) | 0.929 | 0.824 | 0.846 |
| 10x Chromium (v2) A | 0.866 | 0.683 | 0.697 |
| 10x Chromium (v3) | 0.856 | 0.764 | 0.831 |
| 10x Chromium (v2) B | 0.815 | 0.665 | 0.725 |
| Smart-seq2 | 0.800 | 0.768 | 0.816 |
| Drop-seq | 0.769 | 0.736 | 0.696 |
| CEL-Seq2 | 0.761 | 0.582 | 0.711 |
| inDrops | 0.694 | 0.672 | 0.715 |
| Seq-Well | 0.481 | 0.513 | 0.520 |

![Confidence](results/figures/04_confidence.png)

## Reproduce

```bash
python -m venv .venv && source .venv/bin/activate
make install      # pinned versions, Python 3.13
make all          # downloads ~70 MB, runs the notebook (~3 min), runs the tests
```

The analysis lives in [`notebooks/pbmc_cell_types.ipynb`](notebooks/pbmc_cell_types.ipynb)
(paired with `notebooks/pbmc_cell_types.py` for readable diffs); reusable code is in
[`src/pbmc_celltype/`](src/pbmc_celltype). On every push, GitHub Actions runs the unit tests,
then reruns the whole analysis from the public data and fails if any number in
`results/metrics.json` changes by more than 2%. A from-scratch run in a clean environment
reproduced all 98 numbers exactly. On GitHub's machines everything matches except CellTypist's
majority-voting scores, which moved by up to 2.5 points on two technologies: majority voting
re-clusters the cells internally and that step depends on the CPU, so CI allows 5% there.

```
├── notebooks/            analysis notebook (executed, with outputs)
├── src/pbmc_celltype/    data download, labelling, model, evaluation
├── results/              metrics.json, tables, figures
├── tests/                unit tests and checks on the results
├── scripts/              compare_metrics.py (used by CI)
└── .github/workflows/    CI
```

## License

All rights reserved; see [LICENSE](LICENSE). The repository is public for viewing only.
