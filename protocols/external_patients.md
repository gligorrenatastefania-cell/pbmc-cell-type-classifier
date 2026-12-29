# External check on new patients: rules fixed before seeing any result (2026-12-29)

* Model: saved `part4` (per-sample correction) and `part2` (no correction), v0.4.1, unchanged.
* Data: five blood datasets from CELLxGENE Census 2025-01-30, never used in the project, raw counts,
  labels made by the original authors:
  lupus (Perez 2022; 20 random patients + 10 random healthy donors, seed 0), juvenile dermatomyositis
  (CITE-seq), rheumatoid arthritis, COVID-19 (Wilk 2020, Seq-Well), COVID-19 + influenza (Lee 2020).
* Up to 2,000 random cells per donor (seed 0); donors with fewer than 200 scorable cells are not scored.
* Correction unit: one donor (all sampled cells of the donor, including cells of types that are not scored).
* Main result: accuracy per patient with minus without the correction, averaged over patients, for each
  dataset, with a 95% bootstrap interval over patients. The claim "helps on patients" is confirmed for a
  dataset only if the whole interval is above 0.
* Also reported: healthy donors, balanced accuracy, "Unknown" share, accuracy on kept cells, CellTypist.
* Cell types with no clear match among the 8 types are not scored (mapping in `src/pbmc_celltype/external.py`).
* All five datasets are reported whatever the outcome.
