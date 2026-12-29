# Cell identity vs. disease: results (2026-12-29)

Rules: [identity_vs_disease.md](identity_vs_disease.md), committed before the new cohorts were analysed.
All numbers: `results/identity_vs_disease.json`.

| Study | Patients / healthy | Accuracy healthy | Patients minus healthy (95% interval) | Identity genes that lost half their contrast | Monocyte score (95% interval) |
|---|---|---|---|---|---|
| combat | 40 / 10 | 87.9% | -3.3 (-5.5 to -0.9) | 1.8% | 0.85 (0.67 to 1.04) |
| stephenson | 35 / 29 | 88.3% | +1.0 (-1.3 to +3.3) | 0.8% | 0.64 (0.49 to 0.79) |
| ifnab | 45 / 11 | 87.2% | -1.9 (-4.5 to +0.6) | 0.4% | 0.63 (0.49 to 0.76) |
| schulte | 18 / 21 | 84.1% | +7.0 (+3.9 to +10.2) | 1.0% | 0.92 (0.72 to 1.11) |
| arun | 7 / 5 | 92.0% | 0.0 (-3.4 to +3.6) | 2.6% | 0.75 (0.39 to 1.13) |
| **average** | 145 / 76 | | **+0.6 (-0.7 to +1.9)** | | |
| hiv (described only) | 8 / 2 | 89.7% | -3.1 (-9.8 to +3.6) | 3.9% | 0.53 (0.15 to 0.98) |

* **H1 confirmed.** On average, being ill changed accuracy by less than 2 points.
* **H2 confirmed.** 97-99% of the identity genes kept at least half of their contrast.
* **H3 confirmed** in five of five studies. RNASE2 rose most, about 3 to 6.5 times.

## What weakens these results

* **schulte is not a fair comparison.** All its patients were measured with 10x 3' v3 chemistry and nearly
  all its healthy donors with v2, which we noticed only afterwards. Without it: H1 -1.0 points (-2.4 to +0.4),
  H3 four of four. The verdicts do not change.
* An average hides exceptions: in COMBAT, natural killer cells were recognised 12 points less often in patients.
* "The study matters more than the disease" is weaker here than in the exploration: healthy donors ranged
  from 84% to 92% between the new studies (60% to 87% before).
* The labels come largely from the same RNA, so errors shared by the authors and the model are invisible.
* These are infections, mostly COVID-19. Autoimmune disease was seen only in the exploration.
* Higher RNASE2 in severe COVID-19 was already published
  ([s41421-020-00225-2](https://www.nature.com/articles/s41421-020-00225-2)). We have not shown that this gene set is new.
* FCGR1BP could not be scored: its name carries a suffix in the gene table, so the set has 12 genes at most.
