# Which immune cell is this?

**A machine-learning model that looks at the genes active in a single blood cell and says
what kind of immune cell it is, tested honestly on data from other labs and other
technologies, with an "I don't know" answer when it is unsure.**

![Accuracy per technology](results/figures/02_cross_technology.png)

## In plain words

Blood contains many kinds of immune cells: T cells, B cells, natural killer (NK) cells,
monocytes and others. Each kind switches on a typical set of genes. A technique called
**single-cell RNA sequencing** measures, for thousands of individual cells, how active
each of ~20,000 genes is. Labs use it to study diseases, vaccines and drug responses, and
almost every such study starts with the same question: *which cell is which?*

Doing this by hand is slow and subjective. This project trains a model to do it
automatically, then asks the questions that matter before anyone should trust it:

1. Does it still work on **data from another lab, measured with another technology**?
2. Does it admit when it **does not know**, instead of guessing?
3. Does it decide for **biologically sensible reasons**?
4. Can anyone **re-run everything** and get the same numbers?
5. How does it compare with an **established tool** (CellTypist)?
6. Can it be made better, and which ideas do **not** work?

## Results at a glance

| Question | Answer |
|---|---|
| Accuracy on cells like the training ones | **97-98%** (cross-validation) |
| Accuracy on 30,811 cells from another study, 7 technologies | **76%** with the first model, **83%** with the improved one; from 95% (10x Chromium) down to 65% (Seq-Well) |
| "I don't know" for a cell type never seen in training | The improved model sets aside **90%** of those cells; on the cells it keeps, accuracy is **91%** |
| Sensible reasons? | Yes: the genes it relies on most include the textbook markers of each cell type |
| Reproducible? | One command rebuilds everything from public data; an automatic check reruns it on every change |
| Versus CellTypist (on these 8 broad types) | First model 76% vs CellTypist 69-72%; but CellTypist recognises rare types this model cannot |
| Ideas that did **not** help | Training on many technologies (same average); a distance-based "I don't know" (worse) |

Every number in this README is produced by the notebooks and stored in
[`results/metrics.json`](results/metrics.json) and
[`results/metrics_part2.json`](results/metrics_part2.json); none is typed by hand.

## Try it

A small web app lets you upload your own data and get a cell type for every cell, with a
confidence score and a downloadable table:

```bash
pip install -r app/requirements.txt
streamlit run app/streamlit_app.py
```

The app includes an example file (500 cells), so it can be tried without any data.

## The data

| Role | Dataset | Who labelled the cells |
|---|---|---|
| Training, first model | [10x Genomics PBMC 3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz): 2,700 blood cells from one healthy donor | This project, from known marker genes |
| Training, improved model | [10x Genomics PBMC 10k (v3)](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5): ~11,800 cells, newer chemistry | This project, same method |
| Test | Ding et al. 2020, *Nature Biotechnology* 38:737 ([GEO GSE132044](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132044)): blood cells measured with 7 technologies (Smart-seq2, CEL-Seq2, Drop-seq, inDrops, Seq-Well, 10x Chromium v2 and v3) | The study's own authors, independently of this project |

All data is public and is downloaded automatically; none is stored in this repository.

## How it works

**Part 1** ([notebook](notebooks/pbmc_cell_types.ipynb)):

1. **Clean the data.** Remove damaged or empty cells: too few or too many genes detected,
   or too many mitochondrial reads (a sign of a broken cell).
2. **Label the training cells.** Group similar cells into clusters and name each cluster
   from well-known marker genes (for example *MS4A1* for B cells, *LYZ* for monocytes).
3. **Train the model.** A logistic regression learns, for each cell type, how much each
   of ~2,000 informative genes counts for or against it. Its one setting is chosen using the
   training data only, so the test data never influences the model.
4. **Test on other technologies**, scored against the authors' labels.
5. **"I don't know".** If the model's confidence is below a cut-off fixed on the training
   data, the cell is called *Unknown*. Tested on plasmacytoid dendritic cells, a cell type
   deliberately absent from training.
6. **Explain.** List the genes with the largest weight for each type and compare them with
   textbook markers.
7. **Compare with CellTypist**, a published classifier trained on a large immune atlas.

**Part 2** ([notebook](notebooks/02_improvements.ipynb)) tries three improvements and
keeps only what works:

- **More training data** (PBMC 10k): test accuracy rises from 76% to 83%, on every
  technology, most on the hardest one (Seq-Well: 48% to 65%). **Kept.**
- **Training on many technologies** (each technology left out in turn): helps the weakest
  technologies (Seq-Well 65% to 75%) but hurts others (10x v2: 95% to 87%); the average is
  unchanged at about 83%. **Not kept.**
- **"I don't know" based on distance** from the training cells: worse than the model's own
  confidence (AUC 0.74 vs 0.87), because cells from another technology look "far" even
  when their type is familiar. **Not kept.**

The improved model is saved as plain numbers in [`models/`](models) and used by the app.

## What I learned (and the limits)

- **Testing on the same kind of data flatters a model.** 97% inside one sample became 76%
  on other technologies. Only an outside test shows how a model will really be used.
- **Data quality beat model complexity.** A larger, deeper training sample did more than
  any modelling trick.
- **The main errors are at fuzzy biological borders,** mostly helper vs cytotoxic T cells,
  where even expert labels disagree.
- **"I don't know" has a price.** It also sets aside about a quarter of the familiar cells.
  These are harder cells (the model would have got about 60% of them right, against 91% for
  the cells it keeps), but many of them were classifiable.
- **Beating CellTypist here is not a general claim.** The test uses exactly the 8 broad
  types this model was built for, while CellTypist predicts ~100 detailed types that had
  to be grouped. CellTypist is the better choice when rare or detailed types matter.
- **Two donors only.** The test data comes from two blood samples; results on other
  people, diseases or tissues are not known.

## Glossary

| Term | Meaning |
|---|---|
| PBMC | Peripheral blood mononuclear cells: the immune cells in a blood sample (T, B, NK cells, monocytes, dendritic cells) |
| Single-cell RNA-seq | A lab technique that measures which genes are active in each individual cell |
| Technology / platform | The specific lab method used (10x Chromium, Smart-seq2, Drop-seq, ...). Each captures genes differently |
| Marker gene | A gene that is active mainly in one cell type and is used to recognise it |
| Cluster | A group of cells with similar gene activity, found automatically |
| Logistic regression | A simple, transparent model that adds up weighted evidence from each gene and turns it into a probability for each cell type |
| Cross-validation | Testing a model on parts of the training data it did not learn from; useful, but optimistic |
| Accuracy | Share of cells given the correct type |
| Balanced accuracy | Accuracy averaged over cell types, so rare types count as much as common ones |
| AUC | How well a score separates two groups: 1.0 perfect, 0.5 no better than chance |
| Doublet | Two cells accidentally measured as one; they look like a mix of two cell types |

## Reproduce

```bash
python -m venv .venv && source .venv/bin/activate
make install      # exact package versions, Python 3.13
make all          # downloads ~110 MB of public data, runs both notebooks (~10 min) and the tests
```

On every change pushed to GitHub, an automatic check (GitHub Actions) runs the tests, then
re-runs the whole analysis from the public data and fails if any result moves by more than
2%. The one exception is CellTypist's majority-voting scores, allowed 5%: that step groups
cells internally in a way that depends on the computer's processor, and moved by up to 2.5
points on GitHub's machines.

```
├── notebooks/            Part 1 and Part 2 (executed, with all outputs)
├── src/pbmc_celltype/    data download, labelling, model, evaluation, saved predictor
├── models/               the final model as plain numbers (used by the app)
├── app/                  the web app and its example file
├── results/              all numbers (metrics*.json), tables and figures
├── tests/                automatic checks
└── .github/workflows/    the automatic re-run on every change
```

## License

All rights reserved; see [LICENSE](LICENSE). This repository is public for viewing only.
The example file in `app/` is a 500-cell subset of the 10x Genomics PBMC 3k dataset.
