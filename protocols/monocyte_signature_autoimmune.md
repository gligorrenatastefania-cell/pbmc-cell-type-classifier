# Does the CD14+ monocyte signature hold in autoimmune disease? Rules fixed before analysis (2026-12-29)

Written after downloading sample lists and clinical tables, before computing any expression value in
the cohorts below. The classifier (v0.5.2, model `part2`) is not changed.

## The signature, frozen

Twelve genes, **equal weights**: LILRA5, CEACAM4, LILRB4, MTARC1 (older name MARC1), STAC3, FFAR2, FPR1,
STAB1, TCN2, MXD1, ADM, RNASE2. FCGR1BP, the thirteenth gene of the first protocol, was never measurable
and is dropped. The genes were chosen in lupus, juvenile dermatomyositis, rheumatoid arthritis, COVID-19 and influenza
data, then held in five COVID-19 cohorts. Lupus is therefore not a new disease here, only new patients.

**Score of one donor:** all CD14+ monocytes of the donor are summed (pseudobulk); log2(counts per million + 10);
mean of the 12 genes minus the mean of the other CD14+ monocyte genes in `identity_genes.csv`. Genes missing
from a data set are left out of both means. The donor is the statistical unit.

**Which cells:** cells the frozen classifier calls CD14+ monocyte above its "Unknown" cut-off, with at least
200 genes. A donor needs at least 20. One sample per donor: the earliest or untreated one. Where authors
published cell labels, the analysis is repeated with their labels.

## Cohorts

| Source | Disease | Donors listed (patients / controls) |
|---|---|---|
| GSE135779 * | lupus, children and adults (two contrasts) | 56 in total |
| GSE157278 * | primary Sjogren's | 5 / 5 |
| GSE138266 * | multiple sclerosis; controls have intracranial hypertension, not healthy | 5 / 5 |
| GSE198616 * | Behcet's: PBMC (main); sorted monocytes, other donors (second contrast) | 4 / 4 and 4 / 4 |
| GSE231794 * | vitiligo | 5 / 3 |
| GSE194315 * | psoriasis, psoriatic arthritis, unclear psoriasis/arthritis (PSX), axial spondyloarthritis | 76 / 30 |
| GSE185857 * | palmoplantar pustulosis | 7 / 4 |
| GSE207633 * | systemic juvenile arthritis: active, inactive, with lung disease or macrophage activation | 21 / 5 |
| GSE253568 | Sjogren's | 9 / 8 |
| GSE227835 | myasthenia gravis, AChR-positive and seronegative before treatment | 20 / 10 |
| GSE144744 | multiple sclerosis (relapsing untreated, relapsing on natalizumab, primary progressive) | about half / half |
| GSE125527 | ulcerative colitis | from metadata |
| GSE299141 | systemic sclerosis | 6 / 4 |
| GSE316337, GSE221297 | type 1 diabetes (children; adults new-onset and remission) | 27 / 27; 9 / 3 |
| GSE168732 | Kawasaki disease, before treatment | 6 / 3 |
| GSE243002 | IgA vasculitis | 4 / 3 |
| GSE266852 | rheumatoid arthritis; lupus | 3 / 4; 3 / 4 |

\* used in Wang 2025 ([PMC12283746](https://pmc.ncbi.nlm.nih.gov/articles/PMC12283746/)). That study generated no new data.
Its other sources are not usable here: Crohn's (blood without healthy donors), multiple sclerosis GSE133028 (two healthy donors),
type 1 diabetes (Synapse login), rheumatoid arthritis (controlled access), vasculitis (host not reachable).
A cohort that cannot be read or has fewer than three donors on one side is listed as not analysed, with the reason.

## Main test

Effect per disease and study: patients minus controls, in log2 units, with a 95% t-interval (Welch), and
Hedges' g. Contrasts that share controls are averaged within a study first. Studies are then combined with a
random-effects model (Paule-Mandel, Hartung-Knapp interval).

The signature is called a **shared response in autoimmune disease** only if all four hold:

1. the combined 95% interval is above 0;
2. the effect is above 0 in at least 70% of the diseases (several studies of one disease averaged);
3. point 1 still holds **without RNASE2** (11 genes);
4. the combined effect beats at least 95% of 1,000 random sets of 12 other CD14+ monocyte identity genes with
   similar expression.

If 1 fails, the claim is **refuted for autoimmune disease in general**, and single diseases are described as
hypotheses only. If 1 holds and any other fails, the result is **partial**.
For scale: the effect was 0.63 to 0.92 in the COVID-19 cohorts.

## Secondary questions (all reported, none can rescue the main test)

* **Each gene** separately, combined over studies.
* **Treatment, age, sex, technology:** within studies that give them. Linear model over donors with a study term. In
  systemic juvenile arthritis, patients on and off steroids are compared.
* **Known signatures**, scored the same way after removing any of the 12 genes: interferon (Hallmark interferon alpha),
  inflammation (Hallmark inflammatory response; TNF via NF-kB), the sepsis monocyte state MS1 (RETN, ALOX5AP, IL1R2, CLU,
  PLAC8, CD63, SEC61G, TXN, MT1X), S100A8/S100A9/S100A12 minus HLA-DRA/HLA-DRB1/CD74, the shared module 1 of Wang 2025
  (only the genes named in its text: NCF1, CD36, SELL, CCR1, CCR2, ITGAM, CLU), and the **steroid response**: the 100 genes most induced in monocytes by
  methylprednisolone in GSE112101 (adjusted p < 0.01, latest time point).
  Question: does the disease effect remain after adjusting for each one? FPR1 is a known steroid-induced gene, so steroids are the main rival explanation.
* **Shared vs. disease-specific:** the same combined analysis for all CD14+ monocyte identity genes; genes with a clear combined effect
  against genes that differ in one disease only.
* **Donor overlap** with earlier data: same accession, same laboratory, and presence/absence of genes that are switched on or
  off by common inherited variants (for example GSTM1) for cohorts from the same city. This can exclude a match, not prove one.

## Separate question: natural killer cells in COMBAT

NK cells were recognised 12 points less often in patients. Checked: which wrong names they get, which genes of the model push them there, whether it
follows severity or disease, and whether it repeats in the other cohorts. This is exploratory.
