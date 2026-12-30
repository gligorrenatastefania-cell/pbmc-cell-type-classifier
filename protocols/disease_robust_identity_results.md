# Naming immune cells in patients: results

Protocol: [disease_robust_identity.md](disease_robust_identity.md), committed before any model was trained (063ea31). Models, competitors and
scoring were frozen (b7fa146) before the test cohorts were opened. All numbers:
[development.json](../results/robust/development.json), [final_test.json](../results/robust/final_test.json), one row per person in
[final_test.people.csv](../results/robust/final_test.people.csv).

> **Corrected on 2026-12-30.** (1) With all T cells as one type, "Other T cell" was wrongly counted as an error. Corrected, the advantage over SingleR is **+1.2 (0.7 to 1.8), not +4.0**, and
> over CellTypist +1.9 (1.2 to 2.7), not +2.1. (2) Four malaria volunteers gave both a healthy and an ill sample. Taking that into account, the drop in patients is -3.8 (-6.3 to -1.0) for the new model,
> but three of these four show almost no drop within the same person, so "no model is robust" is **less certain** than written below. (3) Judged by receptors, the general advantage
> [was not confirmed](receptor_validation_results.md). Numbers: [earlier_test_corrected.json](../results/receptors/earlier_test_corrected.json).

## In short

* In patients with diseases it never saw (32 with sepsis, 32 with acute infections), the new model names cells better than v0.5.2,
  CellTypist (with and without voting) and SingleR. **The primary criterion was met.**
* **The idea of stable genes is not what made the difference.** The same model with ordinarily chosen genes does practically as well (0.4 points apart).
  The gain comes from training on 254 people in 4 cohorts with protein-based names, or from using the same naming rules; this test cannot tell which.
* **No model is robust to disease.** All of them, the new ones included, lose about 4 to 6 points in patients compared with healthy people.
* One of the three primary cohorts (trisomy 8) turned out unusable, so the evidence rests on two.

## 1. The main result

Balanced accuracy: share right within each cell type, averaged over types, then over people. True names come from surface proteins only.

| Model | Sepsis, 32 patients | Infections, 31 patients | Healthy (3 + 6 people) | New model better by (95% interval) |
|---|---|---|---|---|
| **Stable-gene model** (new) | **89.1%** | **91.4%** | 93.9%, 94.1% | |
| All-gene model (new, control) | 88.6% | 91.1% | 93.7%, 94.0% | +0.4 (+0.2 to +0.6) |
| CellTypist | 85.2% | 86.8% | 88.0%, 92.3% | +4.2 (+3.6 to +4.9) |
| CellTypist, voting | 84.3% | 85.4% | 90.5%, 91.2% | +5.4 (+4.6 to +6.2) |
| SingleR (Monaco) | 85.1% | 80.7% | 87.3%, 86.8% | +7.4 (+6.5 to +8.2) |
| v0.5.2, unchanged | 82.5% | 81.8% | 88.7%, 86.1% | +8.1 (+7.3 to +8.9) |

One infection patient had too few named cells to be scored. The advantage is positive in both cohorts and in all seven infections.

**With all T cells as one type**, the fairer comparison for v0.5.2, the advantage shrinks but holds: +2.9 over v0.5.2 (2.3 to 3.6), +2.1 over CellTypist
(1.3 to 2.8), +2.9 over CellTypist with voting (2.0 to 3.8), +4.0 over SingleR (3.2 to 4.9). *(Corrected: +1.9 over CellTypist, +1.2 over SingleR; see the note at the top.)* About half or more of the gain is therefore about telling CD4+ from CD8+ T cells.

**Stable against ordinary genes**: +0.4 points on 7 types, +0.1 (-0.1 to +0.3) with T cells as one. The second condition fails, so by the fixed rule
stable genes are **not** shown to help. In a full repeat even the first difference vanished (section 5). The one practical plus: 1,000 genes instead of 2,000 for the same accuracy.

## 2. v0.5.2 in patients

| | Balanced accuracy | T cells as one | Unknown | Right when it gives a name | Stated confidence too high by |
|---|---|---|---|---|---|
| Sepsis patients | 82.5% | 85.9% | 13.7% | 88.9% | 10 points |
| Infection patients | 81.8% | 88.1% | 14.7% | 83.8% | 15 points |
| Healthy, sepsis study | 88.7% | 91.7% | 10.6% | 92.3% | 7 points |
| Healthy, infection study | 86.1% | 92.3% | 7.1% | 87.4% | 12 points |
| COVID-19 and other respiratory (development) | 80.0% | 84.9% | 16.6% | 84.9% | 14 points |
| Multiple sclerosis (development) | 80.5% | 95.3% | 15.2% | 89.3% | 10 points |
| Psoriatic disease (development) | 86.2% | 96.5% | 8.1% | 89.4% | 10 points |

* **Unknown** goes up in patients: 14-15% against 7-11% of the scored cells. The model does notice part of the difficulty.
* **Errors by type** (sepsis / infections): B cells 95 / 98% right, CD14+ monocytes 90 / 87%, CD16+ monocytes 86 / 84%, CD4+ T cells 85 / 92%, CD8+ T cells 80 / 62%,
  NK cells 61 / 73%. The main error is CD8+ T cells called CD4+ (18 / 37%): v0.5.2 only learned "killing" T cells, so resting CD8+ cells look like CD4+ to it.
* **Calibration** is poor everywhere, among patients and healthy people: about 99% stated, 84-92% true.

## 3. The new model

* **Unknown**: 4.7% of scored cells in sepsis, 7.1% in infections. Right when it gives a name: 93.4% and 92.0%. The cut-off was set for 95%, so **it falls slightly short in patients**.
* **Calibration**: stated confidence matches reality on average (0.1 points or less off in patients); typical error per person 4 to 7 points, against 11 to 16 for v0.5.2 and 12 to 16 for CellTypist.
* **Weakest type**: NK cells, 73% right in sepsis. There, 19% are called monocytes, by every model alike. Many of these cells do contain monocyte RNA, so
  two cells stuck together, or a wrong protein name, are as likely as a model error.
* It names seven types only. **Platelets, red cells and progenitors would get a wrong name**, so it does not replace v0.5.2 as a tool yet.

## 4. Is any model robust to disease?

Patients minus healthy people of the same study, averaged over the two cohorts:

| Model | Difference in points (95% interval) |
|---|---|
| Stable-gene | -3.8 (-6.6 to -0.7) |
| All-gene | -4.0 (-6.8 to -1.0) |
| CellTypist | -4.1 (-6.9 to -1.4) |
| SingleR | -4.2 (-7.0 to -1.2) |
| v0.5.2 | -5.3 (-8.7 to -1.7) |
| CellTypist, voting | -6.0 (-8.7 to -3.0) |

Every interval lies below zero and reaches beyond -5, so the drop is neither absent nor provably small. The new model makes fewer errors in both groups; it does not close the gap.
Only 9 healthy people stand behind this comparison, and part of the drop may come from poorer samples or poorer protein signal in the very ill.
In the development cohorts, by contrast, patients and healthy people of the same study differ by about 3 points or less for every model.

## 5. How far to trust this

* **The new models learned from names made by the same rules that judge them.** The competitors did not. Part of the advantage may be agreement on where a type begins and ends.
* The scored cells are the clear ones: 38% of cells in sepsis patients, 78% in infection patients. Accuracy over all cells is unknown and probably lower.
* The protein names were checked against marker RNA: of the cells named CD8+ T, 83% (sepsis) and 65% (infections) show CD8B RNA, against 1% of the CD4+ T cells.
* **Trisomy 8 (9 people)**: proteins named 23.6% of cells, under the fixed limit of 25%. Every model scores 51 to 64% there, which points to the reference, not to the models. Left out, as decided beforehand.
* **GSE189050 (lupus)** could not be used: no CD3 antibody, and T and NK cells had been removed.
* COVID-19 was among the training diseases, and sepsis and infections are related to it. An unseen disease of another kind (cancer, for example) was not tested.
* CellTypist was trained on many tissues and about 100 fine types; here it is judged on seven broad ones. Azimuth and scANVI were not run.
* "Infection" pools seven diseases with 3 to 5 patients each: no statement about any single one.
* **A seed was missing** in the protein rules during the original run, so names could differ in up to 1.6% of cells from run to run. It is now set, and names,
  training and test were repeated in full ([final_test_repeat.json](../results/robust/final_test_repeat.json)). The figures above are from the original run. In the repeat every verdict against the
  existing classifiers holds (+4.1 over CellTypist, 3.5 to 4.7; +8.0 over v0.5.2, 7.2 to 8.8), and the small edge of stable genes disappears (+0.1, -0.2 to +0.3).

## 6. What is already published

Searched on 2026-12-29 (web and PubMed Central; several papers read only in part). This is a targeted search, not a systematic review.

* **Naming cells from protein-based examples** is established: [MMoCHi](https://pmc.ncbi.nlm.nih.gov/articles/PMC11840950/) (CITE-seq thresholds plus random forests),
  [ImmClassifier](https://pmc.ncbi.nlm.nih.gov/articles/PMC8536868/) (checked against CITE-seq).
* **Leaving out whole data sets** and refusing uncertain cells: [Compocyte](https://pmc.ncbi.nlm.nih.gov/articles/PMC13252358/) (12 data sets, reported better than CellTypist and Azimuth).
* **Choosing genes that stay stable** across conditions: [CausalCellInfer](https://pmc.ncbi.nlm.nih.gov/articles/PMC13669230/) (disease status as the "environment"),
  [scSCOPE](https://pmc.ncbi.nlm.nih.gov/articles/PMC12533881/), [scCTS](https://doi.org/10.1186/s13059-024-03410-8) (differences between donors).
* **Disease moves cells while confidence stays high**: [scDiagnostics](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548329/).
* **Blood across many diseases**: [PBMCpedia](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807695/), without accuracy for patients and healthy people apart.

**Not found**: accuracy of blood cell classifiers in patients and healthy people of the same study, judged by proteins, on diseases left out of training, with a protocol fixed in advance.
That describes the *test*, not the method. **The method itself is not new, and no originality is claimed for it.**

## 7. Reasonable next steps

1. Test the "same rules" doubt: judge by something neither rules nor models use, such as T- and B-cell receptor sequences. *(Done: [results](receptor_validation_results.md).)*
2. Look at why accuracy drops in patients: activated cells, sample quality or protein signal.
3. Add platelets, red cells, progenitors and dividing cells before offering the model as a tool.
4. Any further model needs a **new** final test: sepsis and infections are now used.
