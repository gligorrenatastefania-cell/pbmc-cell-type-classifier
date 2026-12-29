# Protocol: naming immune cells correctly in people who are ill

Fixed on 2026-12-29, **before** any new model was trained and before any expression or protein value of the final test
cohorts was downloaded. Only their public descriptions (sample names, diseases, antibody lists) had been read.
Later changes are listed at the end, with the reason. This is not a diagnostic study and looks for no biomarker.

## Questions

1. How well does the released classifier (v0.5.2, unchanged) name blood cells of patients, compared with healthy people?
2. Does a model built on *stable identity genes* name cells of patients with a disease it never saw better than existing
   classifiers do?

## The reference: proteins only

True identity comes from surface proteins measured on the same cells (CITE-seq). No RNA value and no prediction is used.
Rules: `scripts/robust/protein_labels.py`. In short: per capture library, each antibody (centred log ratio) is split into
background and signal by a two-part Gaussian mixture; above 90% = positive, below 10% = negative.
A marker is used only if the two parts lie at least 2.4 standard deviations apart in at least half of the libraries.

| Name | Positive | Clearly negative | Must not be positive |
|---|---|---|---|
| CD4+ T cell | CD3, CD4 | CD8 | CD19, most myeloid markers |
| CD8+ T cell | CD3, CD8 | CD4 | CD19, most myeloid markers |
| B cell | CD19 | CD3 | CD56, most myeloid markers |
| Natural killer cell | CD56 | CD3 | CD19, CD4, CD123, most myeloid markers |
| CD14+ monocyte | more than half of CD33, CD64, CD11b, CD14 (CD14 itself if readable) | CD3 | CD19, CD56, CD16, CD1c |
| CD16+ monocyte | CD16, CD11c and one of CD33, CD64, CD11b, CD14, HLA-DR | CD3 | CD19, CD56, CD1c |
| Dendritic cell | CD1c, CD11c, HLA-DR; or CD123 with CD303 or CD304 | CD3 | CD19, CD56, CD16, CD14, most myeloid markers |

Cells that fit no rule, or two, stay unnamed. They are not scored, and their share is reported: the scored cells are the clear
ones, so accuracy is probably higher than over all cells. The rules were tuned on the development cohorts, where they were compared with the
authors' labels and with marker RNA. They are frozen now.

If a cohort's panel cannot give a type, that type is not scored there. A cohort where fewer than 25% of cells can be named is
reported as unusable.

## Development cohorts (may be looked at freely)

| Cohort | People |
|---|---|
| Hao 2021, GSE164378, 3' part | 8 healthy |
| GSE144744 | 21 healthy, 21 multiple sclerosis |
| GSE194315 (two parts, one cohort) | healthy, psoriasis, psoriatic arthritis, axial spondyloarthritis |
| Stephenson 2021, E-MTAB-10026 | 23 healthy, 90 COVID-19, 5 other respiratory disease |

The Hao 5' part was considered and dropped: its CD3, CD16 and CD56 antibodies do not separate.

## Final test cohorts (locked; opened once, for all models together)

| Cohort | People | Use |
|---|---|---|
| GSE279451 | sepsis; intensive-care and healthy controls | primary |
| GSE202150 | acute infections: dengue, malaria, tuberculosis, West Nile, Lyme, CMV, BK virus; healthy or pre-infection samples | primary |
| GSE272583 | autoinflammatory disease with trisomy 8; healthy | primary |
| GSE189050 | lupus; healthy. T and NK cells were removed in the laboratory (CD2 depletion) | secondary, B and myeloid cells only |

None of these diseases is in the development cohorts. One sample per person: the first in time during illness for patients.
Later samples of the same person are left out of every main figure. All cells with at least 200 genes and 100 protein counts are used;
doublets marked by the authors' hashtags are removed.

## Models compared

1. **v0.5.2**, unchanged. Its class "Cytotoxic T cell" is compared with CD8+ T cells, though it was meant for killing T cells
   only. Naive CD8+ T cells are therefore a known mismatch, so every result is also given with all T cells as one type.
2. **CellTypist** `Immune_All_Low`, names mapped to the table above by a list written before the test.
3. **SingleR** with a public sorted-cell blood reference (Monaco), if it can be installed; otherwise a nearest-profile
   method, named as such.
4. **All-gene model**: logistic regression trained on the protein names of the development cohorts, genes chosen
   the usual way (most variable).
5. **Stable-gene model**: the same training cells and method; only the genes differ.

Model 4 matters: without it, a gain of model 5 could simply come from more donors.

### Stable identity genes

From development cohorts only. Every person's cells of one type are added up (at least 10 cells). For each gene:
stability = variance between the type averages, divided by the average variance between people within a type. People of all cohorts and
diseases are pooled, so a gene that moves with disease, or with the laboratory, scores low. The top K genes are kept.

### Choices made on the development cohorts

K in {200, 500, 1000, 2000} and regularisation C in {0.001, 0.01, 0.1}, for models 4 and 5 separately, by leaving out one whole cohort at a time
(gene choice repeated inside). Highest mean balanced accuracy wins. Training uses equal weight per cohort and type.
Confidence is recalibrated with one temperature, and the "Unknown" cut-off is the lowest that gives 95% correct among named cells, both from the
left-out-cohort predictions.

## What is measured

Per person, then averaged over people within a cohort, then over cohorts:

* **Accuracy**: share of correct names within each type, averaged over types ("balanced accuracy"), without the Unknown option.
  Types with at least 20 protein-named cells in that person, at least 3 such types.
* **Unknown share**, and accuracy among the cells that did get a name.
* **Errors by cell type**: full table of true against given names.
* **Calibration**: stated confidence minus share correct, and expected calibration error (10 bins). Models without
  probabilities are left out.

Patients and healthy people are always shown apart, and so is each disease.

## Decision rules

* **Primary**: model 5 is better than existing classifiers if, in patients of the three primary cohorts, its balanced accuracy beats
  *each* of models 1-3, with the 95% interval of the paired difference above 0 (10,000 bootstrap draws of patients within
  cohort), and the difference is positive in all three cohorts.
* The same must hold with all T cells as one type. If only the 7-type comparison is won, the gain is one of
  definition and training labels, and is described as such.
* **Stable genes help** only if model 5 beats model 4 by the same rule. Otherwise the gain, if any, is credited to donors and labels.
* **Robust to disease**: difference between patients and healthy people, with interval, for each model. "Not detected" is not
  "absent": a drop is called small only if the interval excludes a loss of more than 5 points.
* Everything is reported, including failures. No model, gene list, gate or cut-off changes after the test cohorts are opened.

## Known limits, stated in advance

The scored cells are the clear ones. Platelets, red cells, progenitors, gamma-delta T cells and dividing cells have no protein name here. The trisomy 8 cohort
has 6 patients. Development includes COVID-19, and two test cohorts are infections: "unseen disease", not "unseen kind of disease".
Published classifiers may have seen related diseases in training.

## Changes after this version

**2026-12-30, after development, before any expression or protein value of the test cohorts was read.** Only file structure
(antibody names, cell counts, sample sheets) had been seen by then.

1. **GSE189050 (lupus) leaves the test.** Its antibody list has no CD3, and the fixed rules need CD3 for every type. It was a secondary cohort;
   the primary comparison does not change.
2. **CellTypist is also run with its majority voting**, as a separate competitor that must be beaten too. This makes the test harder.
3. **SingleR**: the Monaco reference comes from the original GEO deposit (GSE107011), because the packaged copy could not be reached.
4. **Who counts as what.** Sepsis: 32 patients; 3 healthy; the 5 intensive-care patients without sepsis are neither, and are shown apart.
   Infections: the sample the authors call "acute"; healthy = two healthy donors and the malaria volunteers before infection (they
   also appear among the patients, a month later). Kidney-transplant patients before BK virus are left out, as are all recovery samples.
5. **At most 2,500 cells per person**, drawn at random after the protein rules were applied to all cells.
   In the infection cohort a cell belongs to a person only if exactly that person's two hashtags are positive.
6. Training used at most 800 cells per cohort and type.
7. The chosen settings and both models are frozen in `models/robust/` and `results/robust/development.json`, in the same commit as this note.

**2026-12-30, after the protein rules were applied to the test cohorts, before any prediction was scored.**

8. **GSE272583 (trisomy 8) is unusable by the rule fixed above**: proteins name 23.6% of its cells, below the limit of 25%. It is shown apart
   and takes no part in the tests. The primary comparison rests on two cohorts, so "positive in all three" becomes "positive in both".
9. In the sepsis cohort dendritic cells cannot be named (CD123, CD304 and HLA-DR do not separate), so that type is not scored there.
10. Scoring fix: malaria volunteers count once as healthy and once as patients instead of being merged.
