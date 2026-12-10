# Applications

[← README](../README.md)

Deconvolution used the way a study would use it, on the local benchmark data (`ngx bench applications`, results in [runs/applications/](../runs/applications/)).

- **Deconfounded DE** (Segerstolpe pseudo-bulk, 40 vs 40 samples that differ only in composition):
  a naive per-gene test calls 3489 of 5000 genes at FDR 0.05, all false. Adding NNLS-estimated
  proportions as covariates calls 0. With 100 planted 2-fold genes, the adjusted test recovers all
  100 but its false discovery proportion is 0.19 (0.09 with the true proportions), above the
  nominal 0.05. A likely cause is that planting changes library size and so every gene's CPM.
- **Fine-then-aggregate:** NuSVR on all 22 LM22 subsets, summed to the 5 flow-measured lineages,
  gives PCC 0.851. Deconvolving 5 averaged lineage profiles directly gives 0.527. LM22's neutrophil
  estimate tracks measured neutrophils across donors (r = 0.88) at about half the level
  (0.35 vs 0.64), as expected for mRNA fractions of a low-mRNA cell type.
- **Reference size:** on Segerstolpe, a reference built from 30 cells per type reaches RMSE 0.031,
  against 0.027 for the full training half. With 3 cells per type the RMSE is 0.118.
- **Missing neutrophils:** with a PBMC reference, the open (EPIC-like) model sets aside 47% as
  "other" on average (measured neutrophils: 64%), but this does not track neutrophil fraction
  across donors (r = −0.26).
