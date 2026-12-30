# Protocol: are the new model's names biologically right? A test with T- and B-cell receptors

Fixed on 2026-12-30, **before** any expression value, protein value or receptor sequence of the cohorts below was read. Only public
descriptions had been read: sample sheets, antibody lists, file names and sizes, one table saying which cell belongs to which patient, and the column names of one receptor file.
**No model is trained or changed.** All models are the frozen ones of [disease_robust_identity.md](disease_robust_identity.md).

## The question

The new models learned from protein-based names and were judged by names made with the same rules. Does their advantage survive a judge
that neither the training nor the rules ever used?

A T cell cuts and joins its receptor genes (TCR) once in its life, a B cell its antibody genes (BCR). The joined sequence is read from its own library.
A productive receptor is therefore evidence of lineage that depends on no antibody, cut-off or cluster. All daughters of
one T cell carry the same receptor and, once mature, are nearly always all CD4+ or all CD8+.

## Cohorts

All have RNA, surface proteins, TCR and BCR from the same blood cells. None was used before in this project. Found among 384 GEO series
(search in `scripts/receptors/search_geo.py`, 2026-12-30).

| Cohort | Kind | People | Used here |
|---|---|---|---|
| GSE244746 | cancer (oesophagus or its junction with the stomach) | 6 patients, 3 to 4 dates | sample before treatment; later dates only as a check |
| GSE234261 | cancer (multiple myeloma) | 10 patients | blood taken at leukapheresis; after CAR T cells and bone marrow left out |
| GSE274284 | inherited immune deficiency (RAG1/RAG2), several with autoimmunity | patients and healthy controls | unsorted blood only (8 libraries) |

**New final test set, locked.** It is not downloaded or read in this study, and is kept for the next model:

| Cohort | Kind | Size |
|---|---|---|
| GSE354725 | autoimmune: people at risk of rheumatoid arthritis, some of whom develop it | 70 libraries, RNA + 130 proteins + TCR + BCR |
| GSE334503 with GSE333960 and GSE333955 | antibody deficiency (CVID, SAD) and healthy | 30 people, two dates, same four measurements |

Known gaps of the locked set: the first has no healthy group, and its libraries do not say which two come from the same person (shared receptors can tell);
the second does not say publicly who is ill.

## Which receptors count

A chain counts if the software marks it as a real cell, high confidence, productive, with a CDR3, and at least 2 molecules (UMI) support it.

* **Receptor-confirmed T cell**: exactly one TRB and one or two TRA chains, and no counted BCR chain.
* **Receptor-confirmed B cell**: exactly one IGH and one or two light chains, and no counted TCR chain.
* **Two lineages**: a full TCR pair and a full BCR pair. Possible doublet, not scored, studied apart.
* **Same-lineage excess** (two TRB or two IGH, or three or more light/alpha chains): possible doublet or true double receptor, not scored, studied apart.
* **Partial**: anything else with a counted chain. Not scored.
* **No receptor detected**: *says nothing*. Such a cell is never counted as "not T" or "not B", and no model gains or loses by it.

The kits read alpha-beta TCR only: gamma-delta T cells appear as "no receptor detected". NK cells and monocytes cannot be confirmed this way.

## Measures

Cells need at least 200 genes. Values are computed per person, then averaged over people, then over cohorts.

**E1, lineage.** Share of confirmed T cells named as any T cell ("Other T cell" included), and of confirmed B cells named B cell; a person counts for a
class with at least 20 such cells. E1 is the mean of the two classes.

**E2, CD4+ or CD8+, through the clone.** Clone = same person, same V genes and CDR3 nucleotides of TRA and TRB. A confirmed T cell gets its clone's type if
at least two *other* members have a protein name CD4+ or CD8+ and at least 90% of them agree. The cell's own protein is ignored. E2 is the mean of the CD4+
and CD8+ shares named correctly; a person counts for a class with at least 10 such cells. "Other T cell" is not a CD4/CD8 answer and counts as wrong here;
results without those cells are given too.

**E3, no protein at all.** Do cells of the same clone get the same CD4/CD8 name more often than chance (kappa)? Clones of 2 or more, each clone weighs the same.
Necessary, not sufficient: a model that splits T cells by some other inherited trait would also score well.

**E1 and E2 in cells the protein rules left unnamed.** Here agreement with the training rules is impossible, so this subgroup speaks most directly to the question.

## Rules for the verdict

Difference = stable-gene model minus another classifier (v0.5.2, CellTypist, CellTypist with voting, SingleR), 95% interval from 10,000 draws of people within cohort, the average over cohorts.

* **Biological advantage confirmed** over a classifier: on E2 the interval is above 0 and the difference positive in every cohort that can be scored; and on E1 the lower end is
  above -1 point.
* **Lineage advantage**: on E1 the interval is above 0. If all models are near 100% on E1, this is reported as "too easy to separate the models".
* The same must hold after **removing all receptor genes** (TRA, TRB, TRG, TRD, IGH, IGK, IGL segments and constant genes) from the RNA table, for every model alike. Those genes are among the
  models' inputs, so without this check the receptor would partly judge itself.
* The all-gene model is compared too, but it is not a competitor: it shares the training names.
* With few people, "not shown" is not "shown absent". Every result is given, including failures.

## Further analyses, described but not used for the verdict

1. **Before and after Unknown**: E1 and E2 for all cells, for cells that got a name, and with Unknown counted as wrong.
2. **Three-way agreement**: receptor, protein name and each classifier, cell by cell; also how often the protein rules contradict the receptor.
3. **Discordant cells**: genes, molecules, both-lineage receptors, both-lineage proteins (CD3 with CD19; CD3 with CD14 or CD33) and simulated-doublet score (Scrublet), against
   concordant cells of the same person and type.
4. **Activated against resting**, by protein: T cells positive for HLA-DR and CD38 together, or CD69, or CD71; B cells positive for CD69, CD71 or CD86; resting = clearly negative for all that can be read.
   Same mixture rule as the name markers. Difference per person.
5. **Patients against healthy people** in GSE274284, on E1, one sample per person.

## Corrections to the earlier test, made in the same step

Sepsis and infections were already opened; nothing there is a new test. "Other T cell" is now counted as a T cell when all T cells are one type; accuracy is given before and after Unknown; the
effect of disease takes into account that four malaria volunteers gave both a healthy and an ill sample. Code: `scripts/receptors/rescore.py`, results: `results/receptors/earlier_test_corrected.json`.

## Changes after this version

**2026-12-30, after the receptors and protein names were computed, before any classifier was run on these cohorts.**

1. **GSE274284 has no protein names.** Its CD3 antibody does not separate well enough (distance 2.0 to 2.3; the fixed rules ask for 2.4 in half of the libraries), and every rule needs CD3. The rules are not
   loosened. The cohort serves E1 and the comparison of patients with healthy people, which need receptors only; E2 rests on the two cancer cohorts.
2. **Added check: one lineage, any chain.** With 2 molecules asked for, many cells have a single counted chain (oesophagus: 2,986 of about 9,700 protein-named CD4+ T cells, against 577 confirmed).
   E1 is therefore also given for cells with at least one counted chain of one lineage and none of the other. It does not replace E1.
3. **Neither new model has a receptor gene among its inputs** (stable-gene model none of 1,000; all-gene model one inactive segment of 2,000), because one training cohort does not list them.
   Its competitors do use them. In the main comparison the receptor therefore favours the competitors, if anyone. The run without receptor genes stays part of the rule.
4. GSE274284 was published without receptor genes in its RNA table, so its two runs are practically the same.
5. In GSE244746 a barcode seen as a cell in both lanes of a pool cannot be placed and is dropped.
6. **Activated against resting, second version.** Few activation markers separate clearly (oesophagus: CD71 and CD86; RAG cohort: CD71; myeloma: none that the rule for T cells can use). The contrast is
   therefore also made between the top and the bottom fifth of the average level of HLA-DR, CD38, CD69 and CD71, ranked inside each sample and lineage.
7. Other members of a clone may come from any date of the same person. A clone is a property of the person.
8. The scoring code (`scripts/receptors/score.py`) was committed with this note, while the classifiers were still running and before any of their output was opened.
