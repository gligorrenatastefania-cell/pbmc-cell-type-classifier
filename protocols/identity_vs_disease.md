# Cell identity vs. disease: rules fixed before looking at the new cohorts (2026-12-29)

## The question

A classifier trained on healthy blood makes more mistakes in some patient studies than in others.
Is the **disease** to blame (it changes the genes that say what a cell is), or the **study**
(another laboratory, technology and labelling)?

## What we already saw (exploration, so it proves nothing by itself)

In the five patient studies of Part 5, each compared with *its own* healthy donors:

* Accuracy (average of the five main cell types) in patients minus healthy donors: -1.5 points
  on average (95% interval -4.8 to +1.9). Healthy donors alone range from 60% to 87% between studies.
* Of 927 genes that mark a main cell type in healthy donors, only one (ARHGAP24, B cells) became
  clearly weaker in all six disease comparisons.
* Thirteen CD14+ monocyte genes became stronger in at least five of the six comparisons.

## New data (CELLxGENE Census 2025-01-30, never used in this project)

| Short name | Study | Census dataset id |
|---|---|---|
| combat | COMBAT blood atlas: COVID-19, influenza | ebc2e1ff-c8f9-466a-acf4-9d291afaf8b3 |
| stephenson | Stephenson 2021: COVID-19, other respiratory disease | c7775e88-49bf-4ba2-a03b-93f00447c958 |
| ifnab | Interferon autoantibody study: COVID-19, other respiratory disease | 01ad3cd7-3929-4654-84c0-6db05bd5fd59 |
| schulte | Schulte-Schrepping 2020: COVID-19 | 5e717147-0f75-4de1-8bd2-6fda01b8d75f |
| arun | Arunachalam 2020: COVID-19 | 59b69042-47c2-47fd-ad03-d21beb99818f |
| hiv | HIV with visceral leishmaniasis (only 2 healthy donors: described, not tested) | 3241c34f-581a-4de3-81fe-28e3de182680 |

Before writing these rules we looked only at the names of the cell labels, donor counts and the
median number of genes per cell. Up to 30 random donors per disease group and 1,000 random cells per
donor (seed 0). Cells with fewer than 200 genes are not used. The model is the saved default
`part2`, unchanged. A donor counts for a cell type if it has at least 20 cells of it.

Labels added to the existing mapping: CD4+ T = "T-helper 22 cell", "T follicular helper cell",
"regulatory T cell", "CD4-positive, alpha-beta cytotoxic T cell", "activated CD4-positive, alpha-beta
T cell(, human)"; cytotoxic T = "effector memory CD8-positive, alpha-beta T cell", "activated
CD8-positive, alpha-beta T cell(, human)"; B = "immature B cell", "transitional stage B cell",
"unswitched memory B cell", "mature B cell". Everything else unclear is left out.

## Three claims, and what would make each one fail

**H1. Disease itself costs little accuracy.** Per study: accuracy per cell type, averaged over
donors, patients minus healthy, averaged over the five main types; then the simple average of the five
studies. *Confirmed* if the 95% bootstrap interval (donors resampled within study and group, 2,000
times) lies inside -5 to +5 points. *Refuted* if it lies entirely outside. Otherwise *undecided*.

**H2. Identity genes stay identity genes.** For the 927 genes in `identity_genes.csv`: strength =
log2 expression in the gene's own type minus the fixed rival type, per donor (all cells of a type
summed, counts per million, +10). *Confirmed* if in every one of the five studies fewer than 10% of
the genes lose more than half of their contrast against the rival (shift below -1).

**H3. A shared monocyte response.** LILRA5, CEACAM4, LILRB4, MTARC1, STAC3, FFAR2, FPR1, FCGR1BP,
STAB1, TCN2, MXD1, ADM and RNASE2 in CD14+ monocytes. Score per study = average shift of the genes that
are present, minus the average shift of all other CD14+ monocyte identity genes. *Confirmed* if the 95% interval
is above 0 in at least four of the five studies. Per-gene results are reported too.

## Known limits, stated in advance

* The new cohorts are nearly all infections. They can confirm nothing about autoimmune disease.
* The authors' labels come mostly from the same RNA. If disease confuses the authors as it confuses
  the model, H1 will look better than the truth.
* All results are reported whatever the outcome.
