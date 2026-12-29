# CD14+ monocyte signature in autoimmune disease: results (2026-12-29)

Rules: [monocyte_signature_autoimmune.md](monocyte_signature_autoimmune.md), committed before any expression value was
computed. The test script was committed before its first run. All numbers: `results/monocyte_signature.json`.
The classifier (v0.5.2) was not changed.

## Verdict: refuted as a shared response in autoimmune disease

**Status: closed (2026-12-29).** The signature is not changed afterwards to obtain a positive result.

277 patients and 164 controls, 16 studies, 16 disease labels, **one sample per patient**. Effect = patients minus controls,
log2 units. The first run also contained 10 repeated samples; it gave the same verdict (see "Donor overlap").

| Rule fixed in advance | Result | Met? |
|---|---|---|
| 1. Combined 95% interval above 0 | +0.12 (-0.03 to +0.27), p = 0.10 | **no** |
| 2. Above 0 in at least 70% of diseases | 14 of 16 (88%), but many are close to 0 | yes |
| 3. Rule 1 without RNASE2 | +0.10 (-0.03 to +0.23), p = 0.11 | **no** |
| 4. Beats 95% of 1,000 matched random gene sets | beats all of them | yes |

Studies differ strongly (tau 0.26), so the average describes no disease well.

**The same score in COVID-19.** The first stage used the authors' cell labels and slightly different averaging (+0.63 to +0.92).
Recomputed with exactly the definition used here (same cells called by the classifier, same reference genes):

| Infection | Study | Patients / healthy | 12 genes | Without RNASE2 |
|---|---|---|---|---|
| COVID-19 | COMBAT | 28 / 10 | +0.82 (+0.65 to +0.99) | +0.72 (+0.57 to +0.87) |
| COVID-19 | Stephenson | 25 / 22 | +0.75 (+0.57 to +0.92) | +0.58 (+0.43 to +0.73) |
| COVID-19 | Arunachalam | 7 / 5 | +0.74 (+0.35 to +1.12) | +0.59 (+0.27 to +0.92) |
| COVID-19 | IFN autoantibody | 30 / 11 | +0.57 (+0.43 to +0.70) | +0.47 (+0.34 to +0.59) |
| COVID-19 | Schulte-Schrepping (chemistry differs) | 17 / 21 | +0.53 (+0.34 to +0.73) | +0.39 (+0.21 to +0.56) |
| **COVID-19, combined** | 5 studies | | **+0.67 (+0.51 to +0.83)** | **+0.55 (+0.38 to +0.71)** |
| Influenza | COMBAT | 10 / 10 | +1.10 (+0.78 to +1.41) | +0.95 (+0.68 to +1.21) |
| Other respiratory disease | IFN autoantibody | 15 / 11 | +0.51 (+0.34 to +0.67) | +0.43 (+0.27 to +0.60) |
| **Autoimmune disease, combined** | 16 studies | | **+0.12 (-0.03 to +0.27)** | **+0.10 (-0.03 to +0.23)** |

With the authors' labels the COVID-19 result is +0.66 (+0.51 to +0.82). The signature marks these acute infections and does not
generalise to autoimmune disease.

## Every disease and study

| Disease | Study | Patients / controls | Effect (95% interval) | Hedges' g |
|---|---|---|---|---|
| Kawasaki disease, before treatment | GSE168732 | 6 / 3 | +0.95 (+0.64 to +1.26) | 3.4 |
| Systemic juvenile arthritis, active | GSE207633 | 7 / 5 | +0.65 (+0.37 to +0.94) | 2.5 |
| Systemic juvenile arthritis, lung disease | GSE207633 | 5 / 5 | +0.54 (+0.39 to +0.68) | 5.2 |
| Systemic juvenile arthritis, inactive | GSE207633 | 5 / 5 | +0.08 (-0.14 to +0.30) | 0.5 |
| Lupus, children | GSE135779 | 33 / 11 | +0.40 (+0.30 to +0.49) | 1.7 |
| Lupus, adults | GSE135779 | 7 / 5 | +0.17 (-0.09 to +0.44) | 0.7 |
| Behcet's, blood cells | GSE198616 | 4 / 4 | +0.28 (-0.02 to +0.58) | 1.4 |
| Behcet's, sorted monocytes | GSE198616 | 4 / 4 | +0.24 (-0.01 to +0.49) | 1.6 |
| Sjogren's | GSE253568 | 9 / 8 | +0.26 (+0.10 to +0.41) | 1.6 |
| Sjogren's | GSE157278 | 5 / 5 | **-0.25** (-0.47 to -0.03) | -1.5 |
| Type 1 diabetes, children | GSE316337 | 27 / 27 | **-0.13** (-0.19 to -0.06) | -1.1 |
| Type 1 diabetes, adults, new | GSE221297 | 5 / 3 | -0.05 (-0.20 to +0.09) | -0.6 |
| Type 1 diabetes, adults, remission | GSE221297 | 3 / 3 | +0.22 (+0.02 to +0.42) | 2.1 |
| Multiple sclerosis (controls not healthy) | GSE138266 | 5 / 5 | **-0.20** (-0.38 to -0.01) | -1.5 |
| Multiple sclerosis, relapsing, before natalizumab | GSE144744 | 9 / 10 | +0.04 (-0.10 to +0.18) | 0.3 |
| Multiple sclerosis, same patients on natalizumab (not in the combined result) | GSE144744 | 10 / 10 | +0.03 (-0.09 to +0.16) | 0.2 |
| Multiple sclerosis, relapsing, second cohort | GSE144744 | 11 / 11 | 0.00 (-0.13 to +0.13) | 0.0 |
| Multiple sclerosis, primary progressive | GSE144744 | 10 / 10 | +0.05 (-0.09 to +0.18) | 0.3 |
| Myasthenia gravis, seronegative, before treatment | GSE227835 | 10 / 10 | +0.13 (+0.02 to +0.24) | 1.1 |
| Myasthenia gravis, AChR-positive | GSE227835 | 10 / 10 | -0.07 (-0.18 to +0.03) | -0.7 |
| Systemic sclerosis | GSE299141 | 7 / 4 | +0.11 (-0.12 to +0.34) | 0.6 |
| IgA vasculitis | GSE243002 | 4 / 3 | +0.12 (-0.51 to +0.75) | 0.3 |
| Psoriasis | GSE194315 | 24 / 29 | +0.08 (-0.01 to +0.16) | 0.5 |
| Psoriasis or arthritis, unclear | GSE194315 | 14 / 29 | +0.01 (-0.08 to +0.11) | 0.1 |
| Psoriatic arthritis | GSE194315 | 28 / 29 | -0.03 (-0.11 to +0.05) | -0.2 |
| Axial spondyloarthritis | GSE194315 | 10 / 29 | 0.00 (-0.07 to +0.07) | 0.0 |
| Vitiligo | GSE231794 | 5 / 3 | +0.06 (-0.24 to +0.35) | 0.4 |
| Palmoplantar pustulosis | GSE185857 | 7 / 4 | 0.00 (-0.19 to +0.19) | 0.0 |

These intervals are not corrected for the number of comparisons.

**Hypothesis, not a finding:** the signature may mark strong, body-wide, active inflammation (COVID-19, Kawasaki disease,
active systemic juvenile arthritis, childhood lupus) rather than autoimmunity. We saw this pattern after the test, and the first two of
these autoimmune cohorts are small. Without Kawasaki disease and systemic juvenile arthritis the combined effect is +0.04 (-0.05 to +0.13).

## Single genes

Combined effect above 0 (12 genes tested, not corrected): FPR1 +0.23 (+0.06 to +0.39), MTARC1 +0.20 (+0.05 to +0.35), TCN2 +0.15
(+0.02 to +0.27). RNASE2 has the largest average, +0.32, but it is very uneven (-0.07 to +0.70). The other eight are not
distinguishable from 0: LILRA5, CEACAM4, LILRB4, STAC3, FFAR2, STAB1, MXD1 and ADM.

## Treatment, age, sex, technology

| Checked | Donors | Patient effect after adjusting | Reading |
|---|---|---|---|
| Age | 196 | +0.08 (+0.03 to +0.13), unchanged | not explained by age |
| Sex | 150 | -0.02 (-0.07 to +0.03), unchanged | no effect to explain in these studies |
| 10x chemistry (one study) | 62 | +0.03 (-0.04 to +0.10), unchanged | too little data |
| Genes, cells per donor | 441 | +0.09, +0.08, unchanged | not explained |
| Mitochondrial share | 441 | +0.09 (+0.05 to +0.12), unchanged | affects the score itself (p < 0.001), not the difference |

These models pool donors and assume one common effect, so their intervals are narrower than in the main test. They
do not replace it: they show that a small average difference exists, but not that it is shared by the studies.

**Treatment** is known for few cohorts:
* **Steroids** are unlikely to be the main explanation where we could look. In active systemic juvenile arthritis the score was
  *higher* off steroids (-0.34, 3 patients) than on them (-0.70, 4 patients); healthy donors: -1.20. The steroid signature as a whole
  is unchanged (0.00, -0.06 to +0.07), and adjusting for it changes nothing. Still, three of the 12 genes are induced by
  methylprednisolone in monocytes (CEACAM4, FPR1, TCN2). Two of the three genes that rise on average are among them.
* **Kawasaki disease, same 6 patients after immunoglobulin:** the score falls by 0.56 (0.16 to 0.96). Recovery and
  treatment cannot be separated.
* **Seronegative myasthenia, same 10 patients after treatment:** no change (+0.03, -0.08 to +0.15).
* **Natalizumab** in multiple sclerosis: no difference (+0.04 before, +0.03 during).

## Compared with published signatures

Same scoring, same donors, the 12 genes removed from every set.

| Signature | Its own combined effect | Our signature after adjusting for it | Correlation with ours |
|---|---|---|---|
| Interferon (Hallmark alpha) | +0.09 (-0.05 to +0.23) | +0.10 (-0.05 to +0.25) | 0.31 |
| Inflammation (Hallmark) | -0.05 (-0.12 to +0.02) | +0.14 (0.00 to +0.28) | 0.29 |
| TNF via NF-kB (Hallmark) | -0.14 (-0.29 to +0.01) | +0.14 (0.00 to +0.28) | 0.26 |
| Sepsis state MS1 | +0.19 (-0.01 to +0.39) | **+0.05 (-0.03 to +0.14)** | **0.54** |
| Wang 2025, module 1 (named genes) | **+0.23 (+0.05 to +0.40)** | +0.08 (-0.05 to +0.21) | 0.27 |
| S100A8/A9/A12 minus HLA class II | **+0.53 (+0.02 to +1.04)** | +0.08 (-0.04 to +0.20) | 0.35 |
| Steroid response | 0.00 (-0.06 to +0.07) | +0.12 (-0.02 to +0.26) | 0.16 |

* The nearest known state is **MS1**, described in sepsis. After adjusting for it, less than half of our effect remains. Our set
  may be largely the same biology.
* Published sets do **better** than ours as shared signals: Wang module 1 and the S100/HLA shift are above 0. Half of the studies
  were also used by Wang; in the other eight alone module 1 is +0.30 (-0.09 to +0.69), so it is not independently confirmed here.
* Five of the 12 genes are already in the Hallmark inflammation set (ADM, FFAR2, FPR1, MXD1, STAB1).

## Identity, shared changes, disease-specific changes

* **Identity is stable here too.** In the median contrast only 0.3% of identity genes lost half of their contrast; the most
  affected were IgA vasculitis (8.7%, 4 patients), sorted Behcet's monocytes (5.6%, few genes measurable) and Kawasaki disease (4.6%). No
  gene lost contrast consistently.
* **Shared changes: none proven.** Of 658 CD14+ monocyte genes measurable in at least 12 studies, 0 pass a 5% false discovery rate.
  20 have p < 0.01 where about 7 are expected by chance, so there is some weak shared signal (for example FPR2, NAIP up; TPPP3 down).
* **Disease-specific changes: candidates only.** Genes changed at 5% FDR by more than 0.5 log2: Sjogren's 63, type 1 diabetes 39, Kawasaki 38, lupus 26,
  myasthenia 25, systemic juvenile arthritis 14. Clearest: RNASE2, S100A12 and MCEMP1 up in Kawasaki disease; RETN up and LGALS2 down in systemic
  juvenile arthritis; PLSCR1, LAP3 and TYMP (interferon genes) up in lupus.
* **Many "specific" genes are not trustworthy:** IL1B, G0S2, EREG, ATF3, PPIF and IER3 in Sjogren's and type 1 diabetes are switched on within an hour or so by
  sample handling. With one or two studies per disease, disease and laboratory cannot be separated. The two Sjogren's
  studies give opposite signs for our signature.

**So the overall goal is only half reached:** identity separates well from disease. Shared and disease-specific changes cannot
yet be separated reproducibly with these data.

## Donor overlap with data used earlier

* No accession is shared with the earlier cohorts. Lupus GSE135779 comes from another institution than the lupus cohorts used before.
* **Not excluded:** GSE194315 (psoriasis, arthritis) comes from the same university as three earlier data sets. The check based on
  inherited gene presence/absence had only five usable genes; each donor matched about 23 of 105 others, so it cannot
  decide. This study's effect is about 0, and leaving it out changes nothing (+0.13, -0.03 to +0.29).
* Within the new data, nine multiple sclerosis patients appeared both before and during natalizumab, and the GEO table gives two lung disease samples the
  same patient number. We noticed this after the first run of the test. All results here now use one sample per patient. The first run (287 samples)
  gave +0.12 (-0.03 to +0.27), without RNASE2 +0.10 (-0.03 to +0.23): the same.

## Natural killer cells in COMBAT (exploratory)

* NK cells were named correctly in 73% (COVID-19) and 76% (influenza) of cases against 85% in healthy donors. Nearly
  all errors are "Cytotoxic T cell" (25% and 24% against 14%). The size of the error is similar in both infections.
* **Why:** activation and interferon genes rise (MT2A, ISG15, STMN1, GZMH) and mature NK genes fall (CLIC3, CX3CR1, IL2RB, PTGDR, GNLY). The model
  reads this as a T cell. Dividing cells are more common (14.5% and 20.4% against 9.8%) and named worse (58%), but
  the drop remains without them (77% and 79% against 88%).
* Part of it may be wrong author labels: misnamed cells express CD3E more often (60% against 36%).
* **Not a general effect of COVID-19:** patients against healthy were 86/87% (Stephenson), 69/68% (IFN autoantibody) and 96/97% (Arunachalam). Schulte
  (88/73%) is confounded by chemistry. HIV shows a drop (65/89%) with only two healthy donors.
* Severity could not be tested: the public file has no severity column.

## What others have already published

This was a targeted search (Europe PMC, web), not a systematic review. The long papers below were read only in part, without
their supplementary tables.

* [Wang 2025, iScience](https://pmc.ncbi.nlm.nih.gov/articles/PMC12283746/): 375 people, 14 autoimmune diseases, a shared myeloid module. It
  states that treatment information was missing.
* [iScience, December 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12814431/): six autoimmune diseases; **already splits gene groups into identity-driven and
  disease-driven**, and finds a CD14+ monocyte group raised in multiple sclerosis, lupus and Sjogren's.
* [Nature Medicine 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12920142/): 1,047 patients, 19 diseases, shared and specific inflammation programs.
* [Perez 2022, Science](https://pmc.ncbi.nlm.nih.gov/articles/PMC9297655/): RNASE2 is in the myeloid module raised in lupus.
* [scDiagnostics](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548329/): annotation confidence can stay high while disease changes the cells.

**We therefore claim no new signature, and separating identity from disease is not a new idea.** We found no paper that
reports these 12 genes as a set, but that has little value for a set that failed its own test. What we did not find published is
a pre-registered, per-donor test of whether disease lowers annotation accuracy against healthy donors of the same study. "Not found" is not
"new"; a systematic review would be needed.

## What was not analysed, and changes to the plan

* GSE266852 (rheumatoid arthritis, lupus): one pooled matrix per disease, no donors. **Rheumatoid arthritis was therefore not tested.**
* GSE125527 (ulcerative colitis): only 801 of the model's 1,636 genes, below the classifier's limit. Tested separately: +0.07
  (-0.14 to +0.28); including it gives +0.12 (-0.02 to +0.25).
* Macrophage activation syndrome: two patients, below the minimum of three.
* Author labels exist for GSE194315 and GSE207633; with them the effects differ by at most 0.03.
* Leaving out any one study keeps the combined interval across 0.

## Limits

* Most cohorts are small, and 16 studies with this much disagreement can miss a modest shared effect. Refuted means "not shown under the rules fixed in
  advance", not "proven absent".
* Treatment is unknown for most patients.
* Genes were chosen partly in lupus, so lupus is new patients but not a new disease.
