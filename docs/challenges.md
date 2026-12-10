# Challenges × mitigations

[← README](../README.md)

`ngx bench challenges` builds six experiments. Each one deliberately induces a known failure mode
(the *stressor*) and compares a baseline against the mitigations usually proposed for it.

- **How Δ is scored.** Δ is paired per unit (dataset × stressor level × seed), with a 95% bootstrap
  CI over bulk samples.
- **How a verdict is reached.** An arm is called *helps* or *hurts* only when its CI excludes zero
  in at least a third of units, those units outnumber the opposite direction, and the mean Δ
  agrees.
- **Caveat.** Paired CIs are tight, so a few verdicts rest on a mean Δ of about 0.001. Those
  effects are detectable but too small to matter, and are marked "(negligible)" below.

The full run took about 2.4 h. Results are in
[runs/challenges/full/report.md](../runs/challenges/full/report.md) and on the web app's **Challenges** page.

| # | Stressor | What helped | What did not |
|---|---|---|---|
| C1 | Reference choice: 3 pancreas references; LM22 vs 3′/5′ PBMC for blood | **Ensembles across references**: RMSE-weighted mean +0.172 PCC over a single reference (helps in 10/12 units); plain mean +0.141 | DSSC with CV-tuned λc is mixed: CV picks λc = 0 on pancreas and collapses to PCC 0.08 on WholeBlood with the 5′ reference. Fixed high λc ≈ NNLS |
| C2 | Batch: per-gene multipliers on a fraction f of genes; mismatched scales | **Trimmed NNLS** +0.104 PCC (32/36 units); at f = 0.4, 0.86 vs 0.59. On natural cross-study batch: 0.81 vs 0.59 (Baron), 0.88 vs 0.81 (Muraro). **Common scaling** fixes a log-scale reference (0.62 → 0.96) | Common scaling cannot undo double normalisation (0.61); trimmed NNLS handles it (0.87). NuSVR helps modestly (+0.016); weighted NNLS +0.001 (negligible). Ss/Sg anchoring stops DSSC collapsing (0.36 vs 0.04 at f = 0.4) but stays at or below NNLS |
| C3 | Leave one type out of the reference | **Open (EPIC-like) model**: missing-type error 0.14 vs 0.30, known-type error lower in 23/25 units. DSSC + unknown column: missing error 0.20 | DSSC's unknown column lowers renormalised known-type PCC in 14/25 units; adaptive C hurts. On WholeBlood (neutrophils missing from PBMC refs) neither open model tracks donors' neutrophil fraction |
| C4 | Close subtypes: LM22 CD4/CD8 etc.; a synthetic blend sweep that raises collinearity | **Fine-then-aggregate** on LM22 (NuSVR 0.851 vs coarse 0.527); NuSVR vs OLS on LM22 (0.851 vs 0.467). Strict markers cut the anti-correlated CD4↔CD8 error in 13/16 units | Strict markers *raise* pair RMSE and lower PCC on the blend sweep: they drop the few genes that separate the pair (condition number 1.7 vs 25 for all genes, but less information). Ridge and elastic net do not help |
| C5 | One rare type at 0.25–5% under a 95% dominant type | Nothing beat the baseline in a way that matters. NNLS on DE markers already estimates 0.25% as 0.21–0.29% (12–18% relative error) | Weighted NNLS, MuSiC-lite and cohort Ss move estimates by < 0.01 points (negligible). **Zero-background "digital" markers hurt** (17/18 units): Baron has almost no genes with zero background for α/β/δ cells. Caveat: same-study pseudo-bulk is the best case |
| C6 | Reference-free NMF: n = 10…1000 samples, k mis-set by ±1, 3 seeds | **Best-of-5 seeds by fit** raises seed agreement (+0.061) at equal accuracy. The **SVD elbow** recovers k in 9/10 settings (misses only Camp at n = 10) | 5-seed consensus averaging raises agreement (+0.077) but costs accuracy (−0.025 PCC). A DE-marker prefilter hurts NMF (−0.067; the top-2000 variable genes do better). Ss/Sg-regularised DSSC2 is no better (−0.040). Gavish–Donoho and cumulative-variance estimates of k grow with n (up to 479 for k = 7) |

What the suite says overall:

- **Errors from the reference** (choice of reference, batch, missing types) respond to cheap,
  robust fixes: ensembling, trimming outlier genes and an open compartment.
- **Changing the objective** with similarity regularisation or reference anchoring did not beat
  plain NNLS on any stressor here.
- **Two of the sanity checks did not behave as planned**, and the report says so:
  - The C2 baseline is not monotone in f.
  - NMF seed agreement at small n (0.72–0.79) is barely below its value at n = 1000 (0.84–0.89),
    so "instability" at small n is mostly lost accuracy, not disagreement.
- **Giving NMF one extra component (k + 1) raised PCC** (0.92 vs 0.82 on Camp): the spare
  component absorbs residual structure and is dropped when components are matched to types.
