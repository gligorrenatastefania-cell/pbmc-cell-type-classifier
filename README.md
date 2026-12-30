# Which immune cell is this?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25743570.svg)](https://doi.org/10.5281/zenodo.25743570)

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
7. Does it hold up on **patients**, against **deep learning**, on **finer cell types**?
8. What do **labels measured with proteins** say, and can the drop on patients be **fixed**?
9. Does that fix **survive a test on new patients**?

## Results at a glance

| Question | Answer |
|---|---|
| Accuracy on cells like the training ones | **97-98%** (cross-validation) |
| Accuracy on 30,811 cells from another study, 7 technologies | **77%** with the first model, **80%** with the improved one; from 95% (10x Chromium) down to 55% (Seq-Well) |
| "I don't know" for a cell type never seen in training | The improved model sets aside **86%** of those cells; on the cells it keeps, accuracy is **87%** |
| Sensible reasons? | Yes: the genes it relies on most include the textbook markers of each cell type |
| Reproducible? | One command rebuilds everything from public data; an automatic check reruns it on every change |
| Versus CellTypist (on these 8 broad types) | First model 77% vs CellTypist 69-71%; but CellTypist recognises rare types this model cannot |
| Ideas that did **not** help | A distance-based "I don't know" (worse); self-training on the new sample (no change); a separate cut-off per cell type (worse) |
| Blood from lupus patients (Kang 2018) | Clearly harder: about **59–65%** for this model and **51–52%** for CellTypist; interferon stimulation is not the main cause |
| Deep learning (scANVI) | Better on the 7 technologies (**84%** vs **80%**) and on the lupus patients (**74%** vs **62%**), but much slower and harder to explain |
| Finer cell types (12) | **95.0%** inside the training sample; separating naive from memory CD4+ T cells on another study's labels is hard for both tools |
| One big sample or several smaller ones? | Four smaller samples pooled to the same size do about as well (**78–80%** vs **80%**) |
| Labels made with proteins (Hao 2021, 8 new donors, 49,147 cells) | **89.4%** (CellTypist **92.8%**); the model's "cytotoxic T cell" turns out to mean *T cells that kill*, so naive CD8+ T cells are called CD4+ |
| A simple correction for each sample | Looked excellent on those lupus patients (**62%** to **88%**), but **did not hold up on 73 new patients** from five other studies: it helped clearly in one and made no clear difference in four. Not used by default |
| Accuracy on those 73 new patients (default model) | **80–86%** in four studies, **72%** in the fifth (CellTypist: 80–93% and 73%) |
| Patients with diseases never seen in training, judged by surface proteins (63 people with sepsis or acute infections) | This model **82%**, CellTypist **86%**, a new research model **90%**. Every one of them loses 4 to 6 points compared with healthy people ([results](protocols/disease_robust_identity_results.md)) |

Every number in this README is produced by the notebooks and stored in
[`results/metrics.json`](results/metrics.json),
[`results/metrics_part2.json`](results/metrics_part2.json),
[`results/metrics_part3.json`](results/metrics_part3.json),
[`results/metrics_part4.json`](results/metrics_part4.json) and
[`results/metrics_part5.json`](results/metrics_part5.json).

## Try it

**From the command line**, after installing the package:

```bash
pip install git+https://github.com/gligorrenatastefania-cell/pbmc-cell-type-classifier
pbmc-celltype predict my_sample_filtered_feature_bc_matrix.h5 -o cell_types.csv
```

The input can be a 10x Genomics `.h5` file, a 10x folder (`matrix.mtx`, `genes.tsv`,
`barcodes.tsv`) or an AnnData `.h5ad` file with raw counts. The output has, for every cell,
the predicted type, the model's confidence, the final call (the type, or *Unknown*) and, for an
*Unknown* cell, the reason: *poor quality* (fewer than 200 genes detected), *ambiguous* (two types
are both plausible) or *low confidence*. Files with normalised, negative or missing values, or with
fewer than half of the model's genes, are refused with an explanation.

An optional model, `--model part4`, corrects each sample separately. Use it only on whole
blood samples with a usual mix of cells, never on sorted cells, and compare it with the default:
it helps on some datasets and fails when one cell type fills the sample (Part 5). If an `.h5ad` file holds several
samples, say which column tells them apart: `--sample-column donor`.

**In a web app** that lets you upload a file and download the result:

```bash
pip install -r app/requirements.txt
streamlit run app/streamlit_app.py
```

The app includes an example file (500 cells), so it can be tried without any data.

![The web app on the example file](docs/app_screenshot.png)

## The data

| Role | Dataset | Who labelled the cells |
|---|---|---|
| Training, first model | [10x Genomics PBMC 3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz): 2,700 blood cells from one healthy donor | This project, from known marker genes |
| Training, improved model | [10x Genomics PBMC 10k (v3)](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5): ~11,800 cells, newer chemistry | This project, same method |
| Training, sample comparison | Three more 10x Genomics blood samples: [PBMC 6k (v1)](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc6k/pbmc6k_filtered_gene_bc_matrices.tar.gz), [PBMC 8k (v2)](https://cf.10xgenomics.com/samples/cell-exp/2.1.0/pbmc8k/pbmc8k_filtered_gene_bc_matrices.tar.gz), [PBMC 5k (v3)](https://cf.10xgenomics.com/samples/cell-exp/3.0.2/5k_pbmc_v3/5k_pbmc_v3_filtered_feature_bc_matrix.h5). 10x Genomics states that the 3k and 6k samples come from the same donor | This project, same method |
| Test, patients | Kang et al. 2018, *Nature Biotechnology* 36:89 ([GEO GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)), via the `ifnb` SeuratData package: blood cells from 8 lupus patients, untreated and stimulated with interferon-beta | The Seurat team |
| Test, new patients (Part 5) | Five studies from [CELLxGENE Census](https://chanzuckerberg.github.io/cellxgene-census/) 2025-01-30, 73 patients and 43 healthy donors: lupus ([Perez 2022](https://doi.org/10.1126/science.abf1970)), [juvenile dermatomyositis](https://doi.org/10.1172/jci.insight.176963), [rheumatoid arthritis](https://doi.org/10.1172/jci.insight.178499), COVID-19 ([Wilk 2020](https://doi.org/10.1038/s41591-020-0944-y)), COVID-19 and influenza ([Lee 2020](https://doi.org/10.1126/sciimmunol.abd1554)) | Each study's own authors |
| Test, protein-based labels | Hao et al. 2021, *Cell* 184:3573 ([GEO GSE164378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378), 5' part): 49,147 blood cells from 8 healthy donors, measured with 10x Genomics' 5' kit together with 228 surface proteins (CITE-seq) | The study's authors, using RNA **and** proteins |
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

- **More training data** (PBMC 10k): test accuracy rises from 77% to 80%, mostly
  on Seq-Well, Drop-seq and inDrops (4 to 6 points each). **Kept.**
- **Training on many technologies** (each technology left out in turn): helps the weakest
  technologies (Seq-Well 55% to 75%) but hurts others (10x v2: 95% to 87%). The average is
  2 points higher (83% vs 81%), but this model learned from the same study it is tested on.
  **Not kept**, so that the test stays independent.
- **"I don't know" based on distance** from the training cells: worse than the model's own
  confidence (AUC 0.73 vs 0.86), because cells from another technology look "far" even
  when their type is familiar. **Not kept.**

The improved model is saved as plain numbers in
[`src/pbmc_celltype/model_files/`](src/pbmc_celltype/model_files) (`part2`).

**Part 3** ([notebook](notebooks/03_harder_tests.ipynb)) runs four harder tests:

- **Patients.** On blood from lupus patients accuracy drops to about 59–65% (CellTypist:
  51–52%). Interferon-stimulated cells do not score lower than untreated ones, so the problem is
  the samples, not the stimulation. Classical monocytes are often called CD16+ monocytes, and
  low-information cells fall back to "CD4+ T cell".
- **Deep learning.** scANVI, trained on the same cells and genes, does better than the simple
  model on the 7 technologies (84% vs 80%) and on the patients (74% vs 62%), at the cost of
  a neural network and much longer training. The simple model is kept because every decision
  can be read gene by gene. Its recommended query step
  (scArches) made it worse here (74.6% on the 7 technologies).
- **Finer types.** 12 types, including naive and memory T and B cells and regulatory T cells:
  95.0% in cross-validation. On another study's labels, telling naive from memory CD4+ T
  cells is hard for both tools (67.5% for this model, 58.5% for CellTypist), and they err
  in opposite directions. MAIT cells could not be labelled reliably and were dropped.
- **Samples.** Four smaller samples pooled and cut to the size of PBMC 10k reach 78.4–80.2%
  (three random cuts) against 79.7% for PBMC 10k alone; single samples range from 73.9%
  to 79.7%.

**Part 4** ([notebook](notebooks/04_better_labels_and_patients.ipynb)) works on what
Part 3 left open:

- **Labels made with proteins.** On Hao et al.'s 8 donors, labelled with RNA and 228
  surface proteins, the model is right on 89.4% of cells (CellTypist 92.8%). The errors are
  instructive: the model's "cytotoxic T cell" class was defined by killing genes, so 94% of
  naive CD8+ T cells (which do not kill yet) are called CD4+, and a quarter of effector-memory
  CD4+ T cells (which do) are called cytotoxic. The model learned exactly the rule it was
  given; **the labels were the limit**.
- **Training on protein-based labels** (4 Hao donors) raises accuracy on held-out Hao
  donors (91% to 96%) and on the lupus patients (62% to 87%), but not on the
  7 technologies (80% vs 79%), whose labels were made from RNA. Accuracy depends on whose
  definition of a cell type is used as the answer key. On fine subtypes, the Hao-trained
  model gets 89% of 7 T and B subtypes right on held-out donors, against 75% for the Part 3
  model and 78% for CellTypist.
- **A correction for each sample.** For every gene, its average over the cells of the same
  sample is subtracted, in training and in new data, so the model reads how a cell differs
  from the rest of its sample. On lupus patients accuracy rises from **62% to 88%**; on the
  7 technologies from 80% to 83%; on Hao's healthy donors it does not change (89.4% vs 89.7%). It still helps
  when 80% of the monocytes or of the T cells are removed, and works on samples of 200
  cells. It assumes a normal mix of blood cells, so it is not meant for sorted cells.
  **Saved as an optional model (`part4`), not the default: see Part 5.**
- **Two ideas that did not work:** self-training on the new sample (no change) and a
  separate "I don't know" cut-off per cell type (worse on all three test sets).
- **Why classical monocytes looked like CD16+ ones on the patients:** their typical genes
  (LYZ, S100A9, S100A12) were weaker, handling-stress genes (FOS, DUSP1) that were strong in
  the training sample were nearly absent, and interferon genes and FCGR3A (the gene for CD16)
  were stronger. All are whole-sample shifts; with the correction these cells go from 34% to
  91% correct.

**Part 5** ([notebook](notebooks/05_external_patients.ipynb)) checks the correction on
patients it has never seen. The idea had been chosen while looking at one lupus dataset, so
the rules of this test were [written down first](protocols/external_patients.md) and all results
are reported:

| Patients (number) | Without correction | With correction | CellTypist | Verdict |
|---|---|---|---|---|
| Lupus, Perez 2022 (20) | 85.7% | 89.3% | 88.6% | helps |
| Rheumatoid arthritis (18) | 71.7% | 71.2% | 72.8% | unclear |
| COVID-19 and influenza, Lee 2020 (13) | 85.0% | 85.1% | 86.3% | unclear |
| Juvenile dermatomyositis (15) | 84.6% | 83.4% | 93.3% | unclear |
| COVID-19, Wilk 2020 (7) | 80.0% | 81.5% | 79.9% | unclear |

- **The big gain did not hold.** Only the second lupus study improves clearly, and by 4 points
  instead of 26. The default model is therefore the plain one.
- **One reason, shown by experiment:** if one cell type fills the sample, the sample's
  average *is* that type, and subtracting it erases the signal. When samples were made 80% B
  cells, accuracy on the same cells fell from 96% to 47%.
- **Rheumatoid arthritis is hard for both tools, mostly because its cells carry little
  information**: 91% of them have fewer than 500 detected genes. The model is right on 60% of
  cells with under 200 genes, 73% with 200 to 499 and 88% with 500 or more (checked after the
  results were known).
- **These numbers replace those of v0.5.0** (see [Correction](#correction-in-v051) below). The same
  rules and cells were used, with both models trained to the end.

![New patients](results/figures/16_external_patients.png)

## Correction in v0.5.1

Up to v0.5.0 the training of the models stopped a little too early: the numerical search for
the best weights gave up before reaching its final answer, at a point that depended on the
computer's processor. The automatic check on GitHub exposed it, when the same code gave
slightly different numbers on different machines.

The search now runs to the end (double precision, tolerance 1e-6) and gives the same answer
on the processor types tested. All parts were re-run. The uncomfortable part: stopping early
had **helped** the main model by accident, so its honest scores are lower (7 technologies:
83% before, 80% now; first lupus patients: 69% before, 62% now), and scANVI now beats it on
both. The setting was not re-tuned to
win the points back, because that would mean tuning on the test data. The per-sample
correction (Part 4) barely moved. In Part 5 one verdict changed: "hurts" became "unclear" for
the COVID-19 patients of Wilk 2020.

## Added in v0.5.2 after an outside review

- **An empty cell used to be called a CD4+ T cell with 99.95% confidence.** With no gene
  detected, only the model's built-in preference for the most common type was left. Cells with
  fewer than 200 detected genes, the usual quality limit, are now always *Unknown*, and
  unsuitable files are refused. The accuracy figures in this README count every cell and do not
  depend on this change. The share of *Unknown* grew: from 26% to 30% on the 7 technologies and
  from 24% to 43% in the rheumatoid arthritis study, where many cells carry few genes; it barely changed
  elsewhere. Cells that do get a name are now right more often in both (87% to 89%; 79% to 82%).
- **The model is too sure of itself on data from other labs.** When it names a cell, its average
  confidence is 98–99%, but it is right 82% to 93% of the time, depending on the study. Its confidence
  is good for ranking cells, not as a probability.
- **The choice of genes did not flatter the results.** The model uses only genes that the
  7-technology test set also measures. Choosing genes without looking at that set gives 79.1%
  instead of 79.7%. Choosing them again inside each cross-validation fold leaves the internal
  score at 98.5%.

The numbers are in [`results/robustness.json`](results/robustness.json), from
[`scripts/check_robustness.py`](scripts/check_robustness.py).

## Research branch: naming cells correctly in people who are ill

The question, the rules and the test patients were [fixed in advance](protocols/disease_robust_identity.md). True names came from
proteins on the cell surface, never from a prediction. Two new models were trained on 254 people (healthy, multiple sclerosis,
psoriatic disease, COVID-19), then tested once on patients with sepsis and seven acute infections.

* Judged by proteins, the new model did better than this project's classifier, CellTypist and SingleR in both test cohorts.
* Judged by **T- and B-cell receptors**, which neither the training nor the naming rules used, [that general advantage was not
  confirmed](protocols/receptor_validation_results.md) (3 new cohorts, 33 people, two of the cohorts cancer). At telling T from B cells the models are level.
  The one gain that held, on killer-like CD4+ T cells, rests on two people.
* Choosing *stable* genes, the original idea, made practically no difference.
* All models did worse in patients than in healthy people, though the size of the drop is uncertain.
* It names only seven cell types and mistakes plasma cells for dendritic cells, so it is a research result, not a replacement for the installed model.

[Full results, limits and related work](protocols/disease_robust_identity_results.md). An earlier question on the same branch, whether
12 monocyte genes mark autoimmune disease in general, was [answered with no](protocols/monocyte_signature_autoimmune_results.md).

## What I learned (and the limits)

- **Testing on the same kind of data flatters a model.** 97% inside one sample became 77%
  on other technologies. Only an outside test shows how a model will really be used.
- **More training data helped, but only a little** (77% to 80%). For the same training cells,
  a neural network gained more.
- **The main errors are at fuzzy biological borders,** mostly helper vs cytotoxic T cells,
  where even expert labels disagree.
- **"I don't know" has a price.** It also sets aside about a quarter of the familiar cells.
  These are harder cells (the model would have got about 59% of them right, against 87% for
  the cells it keeps), but many of them were classifiable.
- **Beating CellTypist here is not a general claim.** The test uses exactly the 8 broad
  types this model was built for, while CellTypist predicts ~100 detailed types that had
  to be grouped. CellTypist is the better choice when rare or detailed types matter.
- **Healthy is not sick.** On lupus patients both tools lose a lot of accuracy. A model must
  be checked on the kind of samples it will be used on.
- **Accuracy is not everything.** scANVI scored higher on other technologies and on patients,
  but takes far longer to train and cannot say which genes decided. With the per-sample
  correction the simple model overtook it on that lupus set (88%), a gain that mostly did not
  repeat on new patients.
- **"Accuracy" depends on the answer key.** The same model scores differently against
  RNA-based and protein-based labels, because the labs define some cell types differently.
- **One good result is not proof.** The per-sample correction gained 26 points on one set
  of patients and passed several checks there, yet failed to hold on five new sets. Only
  the test with rules fixed in advance showed it.
- **Check that training has finished.** A result can depend on where the computer happened to
  stop. Re-running everything on other machines is what revealed it.
- **No untouched test set is left.** The 7 technologies and the first lupus patients guided
  choices in Parts 2 to 4, and the five patient studies have now been used twice. A future model needs
  new data for its final test.
- **The internal score is optimistic by design.** All training cells come from one person, and
  their labels come from the same genes the model reads. The outside tests are the ones to trust.
- **Still a research model.** The tests cover eight studies of healthy people and patients, but only blood,
  and only a few diseases. It is not a medical tool.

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
| Interferon | A signalling protein the body releases against viruses; it switches on hundreds of genes in immune cells |
| Lupus | An autoimmune disease in which the immune system attacks the body's own tissues |
| Naive / memory cell | A T or B cell that has not yet met its target / one that has, and responds faster the next time |
| scANVI | A deep-learning (neural network) method for single-cell data that can predict cell types |
| CITE-seq | A technique that measures, in the same cell, gene activity (RNA) and surface proteins (with antibodies tagged with DNA barcodes) |
| Per-sample correction | Subtracting each gene's average over a sample, so that what is left is how each cell differs from the rest of its sample |

## Reproduce

```bash
python -m venv .venv && source .venv/bin/activate
make install      # exact package versions, Python 3.13
make all          # downloads ~420 MB of public data, runs notebooks 1 to 4 and the tests (about 1 hour on 4 CPUs, mostly scANVI training)
```

Part 5 needs one extra download (about 224,000 cells, a few minutes), with its own small
environment, so it is not part of `make all`:

```bash
python -m venv .venv-ext && .venv-ext/bin/pip install -r requirements-external.txt
.venv-ext/bin/python scripts/fetch_external.py
make external
```

The disease-robust test needs about 20 GB of downloads, 30 GB of disk and 16 GB of memory:

```bash
pip install -r requirements-robust.txt
make robust-data      # public files, protein names
make robust           # training, all classifiers, scores
```

It uses two files that `make all` downloads (PBMC 10k and the CellTypist model). It is not part of the automatic check because of its size;
the check does run its unit tests, including one that recomputes the published differences from the table of people.

On every change pushed to GitHub, an automatic check (GitHub Actions) runs the tests, then
re-runs Parts 1 to 5 from the public data and fails if any result moves by more than
2%. Two exceptions are allowed 5%, because they still depend on the computer's processor:
CellTypist's majority-voting scores (moved by up to 2.5 points on GitHub's machines) and
scANVI (neural-network training).

```
├── notebooks/            Parts 1 to 5 (executed, with all outputs)
├── src/pbmc_celltype/    data download, labelling, model, evaluation, saved model, command line
├── app/                  the web app and its example file
├── pyproject.toml        makes the project installable with pip
├── results/              all numbers (metrics*.json), tables and figures
├── tests/                automatic checks
└── .github/workflows/    the automatic re-run on every change
```

## How to cite

Gligor, R. (2026). *Which immune cell is this? A tested, explainable PBMC cell-type
classifier.* Zenodo. https://doi.org/10.5281/zenodo.25743570

This DOI always leads to the newest archived version. GitHub also shows a
"Cite this repository" button, based on [CITATION.cff](CITATION.cff).

## License

All rights reserved; see [LICENSE](LICENSE). This repository is public for viewing only.

The example file in `app/` is an exception: it is a random selection of 500 cells from the 10x
Genomics dataset *3k PBMCs from a Healthy Donor*, converted to AnnData, and stays under that
dataset's licence, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
