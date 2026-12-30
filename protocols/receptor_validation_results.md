# Are the new model's names biologically right? Results of the receptor test

Protocol: [receptor_validation.md](receptor_validation.md), committed before the data were read (7b807f7). Receptor rules and scoring code were committed before any
prediction was opened (89a96c4, da97856). No model was trained or changed. All numbers: [validation.json](../results/receptors/validation.json),
[the same without receptor genes](../results/receptors/validation_without_receptor_genes.json), [discordant.json](../results/receptors/discordant.json),
[one row per person](../results/receptors/validation.people.csv).

## In short

* **The new model's general advantage is not confirmed by receptors.** At telling T cells from B cells it is level with v0.5.2, CellTypist and SingleR: no difference is clearly above zero.
  Without receptor genes, SingleR is slightly but clearly better, and v0.5.2 slightly worse.
* **One narrow advantage is confirmed: CD4+ T cells that behave like killer cells.** Their clones prove they are CD4+. The new model names about half of them correctly; v0.5.2 and CellTypist name
  none and call them CD8+ or cytotoxic. But this rests on **79 cells from 2 people**, both with myeloma, and the all-gene model does just as well.
* By the fixed rule, "biological advantage" is met against v0.5.2 only, and not against CellTypist or SingleR. Because of the two people, we read even that as a lead, not as proof.
* So a good part of the advantage measured earlier probably came from sharing the judge's naming rules, above all on the CD4+/CD8+ border.
* Receptors also exposed two real faults: **the new model does not know plasma cells** (it calls them dendritic cells), and **the protein rules call CD56+ myeloma cells "NK cells"**.
* Most T cells that the new model seems to get wrong look like two cells stuck together.

## 1. The cohorts

| Cohort | People scored | Confirmed T cells | Confirmed B cells | Protein names |
|---|---|---|---|---|
| Oesophageal cancer (GSE244746), before treatment | 6 patients | 355 | 557 | yes |
| Multiple myeloma (GSE234261), at leukapheresis | 10 patients | 7,391 | 1,442 | yes |
| RAG deficiency (GSE274284) | 11 patients, 6 healthy | 4,653 | 5,891 | no, CD3 antibody too weak |

A person counts for a class with at least 20 confirmed cells. **A cell without a detected receptor is never counted, for or against.** This matters: among myeloma cells that proteins call T cells, a
receptor chain was found in 18% of the quarter with the least RNA and in 92% of the quarter with the most.

## 2. T cell or B cell (E1)

Share named correctly, mean of the two classes, then of people.

| Model | Oesophageal cancer | Myeloma | RAG and healthy | New model minus this one, points (95% interval) | Same, without receptor genes |
|---|---|---|---|---|---|
| **Stable-gene (new)** | 95.5% | 83.9% | 97.5% | | |
| All-gene (new, control) | 94.5% | 83.7% | 98.1% | +0.2 (-0.2 to +0.6) | +0.1 (-0.2 to +0.4) |
| v0.5.2 | 95.7% | 85.0% | 96.3% | -0.0 (-0.6 to +0.5) | **+1.6 (+0.8 to +2.6)** |
| CellTypist | 94.9% | 86.3% | 96.2% | -0.2 (-2.9 to +1.7) | +0.1 (-2.4 to +1.7) |
| CellTypist, voting | 94.1% | 89.0% | 97.1% | -1.1 (-3.8 to +1.0) | -0.6 (-3.0 to +1.2) |
| SingleR | 96.1% | 85.1% | 98.3% | -0.9 (-2.9 to +0.4) | **-1.8 (-3.8 to -0.5)** |

The two new models have no working receptor gene among their inputs; the others do, which helps v0.5.2 here.

**In cells the protein rules could not name**, where agreement with the training rules is impossible, the new model shows no advantage either: -0.1 over v0.5.2 (-0.9 to +0.6), +0.4 over
CellTypist (-3.1 to +3.2), -2.8 over voting (-6.2 to +0.1), +0.8 over SingleR (-0.7 to +2.8).

**Why myeloma is low.** In two patients nearly all confirmed B cells belong to one clone: 144 of 161 cells in M01, 86 of 87 in M06. In M01 it is a clone of plasma cells, most likely the tumour. CellTypist and SingleR
know plasma cells; the new model names 18% of M01's B cells correctly and v0.5.2 23%, against 91% for CellTypist. In M06 the cells carry monocyte RNA as well, and every model fails.
Without expanded B-cell clones (10 cells or more; *decided after seeing the result*), myeloma rises to 92.8% for the new model, which is then +1.4 over CellTypist (+0.7 to +2.2) and level with the other three.

## 3. CD4+ or CD8+, through the clone (E2)

A cell's type comes from the proteins of its *sister* cells, never from its own. Only myeloma has enough large clones.

| Model | CD4+ (79 cells, **2 people**) | CD8+ (3,157 cells, 9 people) | Mean | New model minus this one (95% interval) |
|---|---|---|---|---|
| **Stable-gene (new)** | 52.0% | 94.7% | 73.3% | |
| All-gene (new, control) | 52.4% | 94.4% | 73.4% | -0.0 (-1.9 to +1.8) |
| v0.5.2 | 0.0% | 95.7% | 47.8% | +25.5 (+20.5 to +30.5) |
| CellTypist | 0.0% | 92.0% | 46.0% | +27.3 (+21.9 to +32.9) |
| CellTypist, voting | 0.0% | 89.2% | 44.6% | +28.7 (+22.2 to +35.6) |
| SingleR | 38.9% | 74.2% | 56.5% | +16.8 (+8.5 to +25.1) |

* Nearly the whole difference is the CD4+ column. On CD8+ cells, v0.5.2 is as good.
* CD4+ T cells with large clones in blood are mostly killer-like. v0.5.2 and CellTypist name T cells by what they do ("cytotoxic"), which we then count as CD8+. So their 0% is partly **a different
  definition**, not only an error.
* SingleR loses mostly by answering "Other T cell". Without those cells the difference shrinks to +5.1 (+1.3 to +9.0).
* The intervals look narrow because only two people can be drawn for CD4+. **They understate the true uncertainty.**
* In cells the protein rules left unnamed, CD4+ cannot be scored (12 cells). The question is open exactly where it matters most.

**Without any protein (E3)**: do sister cells get the same CD4/CD8 name? Agreement beyond chance (1 = always) in myeloma, 10 people: CellTypist 0.93, new model 0.84, voting 0.84, v0.5.2 0.80, SingleR 0.74.
In the RAG cohort: all-gene 0.75, new model 0.70, v0.5.2 0.70, voting 0.65, CellTypist 0.62, SingleR 0.61. The intervals overlap widely: no winner. The oesophagus cohort has too few clones.

## 4. Verdict by the fixed rules

| New model against | CD4/CD8 better | T/B not worse by a point | Biological advantage | Same without receptor genes |
|---|---|---|---|---|
| v0.5.2 | yes | yes | **met** (2 people for CD4+) | met |
| CellTypist | yes | not shown | not met | not met |
| CellTypist, voting | yes | not shown | not met | not met |
| SingleR | yes | not shown | not met | not met, and worse at T/B |

"Not shown" means the interval is too wide or reaches below -1 point. It does not mean the new model was shown to be worse, except against SingleR without receptor genes.

## 5. Before and after "Unknown"

T or B (E1), oesophageal cancer / myeloma / RAG and healthy:

| Model | Every cell | Only cells that got a name | Unknown counted as an error |
|---|---|---|---|
| **Stable-gene** | 95.5 / 83.9 / 97.5% | 98.5 / 86.0 / 98.5% | 87.4 / 80.7 / 92.8% |
| All-gene | 94.5 / 83.7 / 98.1% | 97.6 / 85.8 / 99.2% | 85.7 / 80.0 / 91.4% |
| v0.5.2 | 95.7 / 85.0 / 96.3% | 98.7 / 88.6 / 98.4% | 77.4 / 74.6 / 73.9% |
| CellTypist | 94.9 / 86.3 / 96.2% | 98.1 / 87.1 / 97.5% | 71.5 / 77.8 / 62.5% |

Voting and SingleR gave no "Unknown" in this run. The new model leaves far fewer cells unnamed for nearly the same accuracy. That is a practical gain, but it depends on how each cut-off was set, and does not show better biology.
Among named cells v0.5.2 is slightly ahead (new model -0.9, -1.6 to -0.3).

## 6. Receptor, protein and classifier side by side

* **Proteins and receptors rarely contradict each other.** Of confirmed T cells, proteins gave another lineage to 0.3% in myeloma and none in oesophageal cancer. Of confirmed B cells, 10% in myeloma and 1.4% in
  oesophageal cancer. They often gave no name at all (23 to 46%).
* **Where they do, the proteins can be wrong.** 118 myeloma cells named "NK cell" by protein carry a B-cell receptor; 102 come from patient M01. They contain plasma-cell RNA (MZB1 98%, TNFRSF17 86%)
  and NCAM1, the gene of CD56 (64%), but almost no killer-cell RNA (NKG7 3%). They are CD56+ plasma cells, very likely myeloma. The rules read CD56 without CD3 or CD19 as "NK cell".

## 7. The cells the new model names against the receptor

| | Cells | Genes per cell | In the top tenth of the doublet score | Proteins of two lineages |
|---|---|---|---|---|
| Myeloma T cells, right | 6,987 | 1,914 | 7% | 3% |
| Myeloma T cells, **wrong** | 404 | 3,540 | **85%** | **50%** |
| RAG T cells, right | 4,606 | 1,269 | 7% | not readable |
| RAG T cells, **wrong** | 47 | 2,421 | **79%** | not readable |
| Myeloma B cells, right | 1,122 | 1,771 | 13% | 6% |
| Myeloma B cells, **wrong** | 320 | 2,477 | 27% | 17% |

* **T cells**: mostly called monocytes. They carry CD3 *and* monocyte RNA. The likeliest explanation is a T cell and a monocyte in one droplet; platforms like this always produce some. All six
  classifiers contradict the receptor in 276 of the 7,391 cells.
* **B cells**: a different story. In myeloma, about half are the plasma cells above and most others carry monocyte RNA. In all three cohorts the new model sends plasma cells to "dendritic cell" (MZB1 in 57 to 93% of those cells). It was never taught plasma cells.
* **Receptors of both lineages**: 37 cells. 21 are called B cells; the new model refuses to name 10 of them.
* Without cells that look like doublets, the new model is right on 99.2% of myeloma T cells instead of 94.5%, and other models gain the same. Without them and without expanded B-cell clones
  (*decided after seeing the result*), all models reach 96 to 99%: the new one is ahead of CellTypist by 1.0 (+0.3 to +1.8) and **behind SingleR by 0.6 (0.3 to 0.9)**. T against B is then almost too easy to separate the models.

A doublet score is itself computed from RNA, so it is a sign, not proof.

## 8. Activated against resting cells

Activation markers were hard to read. The planned comparison worked for one group only, oesophageal cancer B cells (5 people): new model 80.9% in activated and 87.8% in resting cells (difference -10.2 to -3.9), v0.5.2 82.2% and 91.4%, CellTypist
88.9% and 89.5%. The second version compares the top and bottom fifth of activation protein within each sample.

| T cells, most against least activated | New model | v0.5.2 | CellTypist | SingleR |
|---|---|---|---|---|
| Myeloma, 10 people | 86.5 against 98.5% | 86.7 against 98.6% | 77.7 against 97.3% | 80.8 against 97.4% |
| Myeloma, without doublet signs | **99.3 against 98.9%** | 99.6 against 99.0% | 90.6 against 98.3% | 98.7 against 98.5% |
| Oesophageal cancer, 6 people | 98.1 against 99.3% | 95.0 against 100% | 85.8 against 96.8% | 96.6 against 99.3% |
| Oesophageal cancer, without doublet signs | 100 against 99.2% | 98.3 against 100% | 87.7 against 98.3% | 100 against 99.6% |

* At first sight every model fails on activated T cells. **Most of that is doublets**: a T cell stuck to a monocyte carries the monocyte's HLA-DR and looks activated. Without them (*decided after seeing the result*) the drop vanishes for the
  new model and for SingleR.
* CellTypist does lose about 8 to 11 points on activated T cells, even then.
* B cells show little or no loss with activation in the second version.

## 9. Patients against healthy people

RAG cohort, 7 patients and 6 healthy people with enough T cells. T cells: new model 96.2% against 99.5% (difference -6.1 to -0.8); every model except SingleR shows a clear drop of 2 to 5 points. B cells (4 patients, 6 healthy):
95.7% against 98.2%, not clear. The drop in patients seen in the earlier test appears again with a judge that uses no antibody, but the groups are small and doublets were not taken out here.

## 10. Limits

* E2 borrows its CD4+/CD8+ names from the proteins of sister cells. It is independent of the scored cell's own protein, **not of proteins altogether**.
* Receptors say nothing about monocytes, NK cells or dendritic cells, which make up much of the earlier advantage's table. For those, no independent judge has been used.
* Confirmed cells are the ones with more RNA, so all accuracies are probably optimistic.
* Three cohorts, 33 people, mostly cancer and one rare immune disease. No large autoimmune cohort: the one found is kept locked.
* Sections 2 (without clones), 7 (last point) and 8 (without doublets) contain analyses chosen after seeing results. They explain; they do not prove.
* The protocol promised discordant cells against concordant cells of the same person. The table pools the people of a cohort instead.
* Only targeted searches were made for earlier work. Using clones to check cell names is not new in itself ([Li 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC7253294/) removed "NK cells" that had a TCR). No originality is claimed.

## 11. Before any new model

The [final test set](receptor_validation.md) stays closed: GSE354725 (at risk of rheumatoid arthritis) and GSE334503 with GSE333960 and GSE333955 (antibody deficiency and healthy). The three cohorts above are now used and may guide development.
What they suggest, to be fixed in a new protocol first:

1. Add plasma cells as a type, and correct the NK rule of the proteins (CD56+ cells with plasma-cell markers are not NK cells).
2. Collect CD4+ killer-like clones from more people. This decides whether the one confirmed advantage is real.
3. Mark doublets before naming cells, for every model alike.
