# Deconvolution challenge × mitigation report

Generated 2026-12-05 04:07. Each challenge induces a known failure mode (the *stressor*) and compares a baseline arm against mitigation arms. Δ is paired per unit (dataset × stressor level × seed); a unit counts as *helped* / *hurt* when the 95% paired-bootstrap CI over bulk samples excludes zero. **overall** = helps/hurts when that holds in ≥ 1/3 of units, outnumbers the opposite, and the mean Δ points the same way; otherwise mixed. Read verdicts per stressor level in the detail tables: a mitigation aimed at one level (e.g. un-logging a log reference) is neutral elsewhere.

## Reference sensitivity (`c1_reference_sensitivity`)

**Question.** Do ensembles over references and CV-tuned reference trust (λc) reduce the dependence of estimates on the chosen reference?

Baseline: `nnls`. Runtime 809s.

**Sanity check (does the stressor hurt the baseline?)**

```json
{
 "pancreas|reference_noise": {
  "baseline_by_level": {
   "0.0": 0.957,
   "0.5": 0.877,
   "1.0": 0.678,
   "1.5": 0.5916
  },
  "range": 0.36540416971061185,
  "degrades": true
 },
 "pancreas|which_reference": {
  "baseline_by_level": {
   "baron": 0.5944,
   "muraro": 0.8057,
   "segerstolpe": 0.957
  },
  "range": 0.3626102988961796
 },
 "wholeblood|which_reference": {
  "baseline_by_level": {
   "3pbmcs": 0.6737,
   "5pbmcs": 0.68,
   "lm22": 0.4493
  },
  "range": 0.230656745990863
 }
}
```

**Verdicts (primary metrics)**

| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |
|---|---|---|---|---|
| dssc3_cv | P_pcc (↑ better) | -0.013 | 14 / 7 / 24 | **mixed / no clear effect** |
| dssc3_trust | P_pcc (↑ better) | -0.002 | 3 / 15 / 24 | **hurts** |
| ensemble_mean | P_pcc (↑ better) | +0.141 | 9 / 3 / 12 | **helps** |
| ensemble_weighted | P_pcc (↑ better) | +0.172 | 10 / 2 / 12 | **helps** |
| dssc3_cv | P_rmse (↓ better) | +0.010 | 17 / 6 / 24 | **mixed / no clear effect** |
| dssc3_trust | P_rmse (↓ better) | +0.001 | 10 / 12 / 24 | **hurts** |
| ensemble_mean | P_rmse (↓ better) | -0.047 | 9 / 3 / 12 | **helps** |
| ensemble_weighted | P_rmse (↓ better) | -0.061 | 10 / 2 / 12 | **helps** |

<details><summary>Mean metric per stressor level and arm</summary>

| stressor | level | arm | P_pcc | P_rmse |
|---|---|---|---|---|
| reference_noise | 0.0 | dssc3_cv | 0.957 | 0.042 |
| reference_noise | 0.0 | dssc3_trust | 0.957 | 0.042 |
| reference_noise | 0.0 | nnls | 0.957 | 0.042 |
| reference_noise | 0.5 | dssc3_cv | 0.872 | 0.076 |
| reference_noise | 0.5 | dssc3_trust | 0.877 | 0.075 |
| reference_noise | 0.5 | nnls | 0.877 | 0.075 |
| reference_noise | 1.0 | dssc3_cv | 0.738 | 0.119 |
| reference_noise | 1.0 | dssc3_trust | 0.677 | 0.136 |
| reference_noise | 1.0 | nnls | 0.678 | 0.136 |
| reference_noise | 1.5 | dssc3_cv | 0.692 | 0.135 |
| reference_noise | 1.5 | dssc3_trust | 0.584 | 0.154 |
| reference_noise | 1.5 | nnls | 0.592 | 0.153 |
| which_reference | 3pbmcs | dssc3_cv | 0.454 | 0.352 |
| which_reference | 3pbmcs | dssc3_trust | 0.674 | 0.140 |
| which_reference | 3pbmcs | ensemble_mean | 0.786 | 0.089 |
| which_reference | 3pbmcs | ensemble_weighted | 0.785 | 0.087 |
| which_reference | 3pbmcs | nnls | 0.674 | 0.139 |
| which_reference | 5pbmcs | dssc3_cv | 0.079 | 0.306 |
| which_reference | 5pbmcs | dssc3_trust | 0.683 | 0.141 |
| which_reference | 5pbmcs | ensemble_mean | 0.786 | 0.089 |
| which_reference | 5pbmcs | ensemble_weighted | 0.785 | 0.087 |
| which_reference | 5pbmcs | nnls | 0.680 | 0.141 |
| which_reference | baron | dssc3_cv | 0.760 | 0.106 |
| which_reference | baron | dssc3_trust | 0.583 | 0.146 |
| which_reference | baron | ensemble_mean | 0.912 | 0.061 |
| which_reference | baron | ensemble_weighted | 0.954 | 0.042 |
| which_reference | baron | nnls | 0.594 | 0.144 |
| which_reference | lm22 | dssc3_cv | 0.071 | 0.303 |
| which_reference | lm22 | dssc3_trust | 0.451 | 0.168 |
| which_reference | lm22 | ensemble_mean | 0.786 | 0.089 |
| which_reference | lm22 | ensemble_weighted | 0.785 | 0.087 |
| which_reference | lm22 | nnls | 0.449 | 0.169 |
| which_reference | muraro | dssc3_cv | 0.781 | 0.108 |
| which_reference | muraro | dssc3_trust | 0.805 | 0.123 |
| which_reference | muraro | ensemble_mean | 0.912 | 0.061 |
| which_reference | muraro | ensemble_weighted | 0.954 | 0.042 |
| which_reference | muraro | nnls | 0.806 | 0.123 |
| which_reference | segerstolpe | dssc3_cv | 0.957 | 0.042 |
| which_reference | segerstolpe | dssc3_trust | 0.957 | 0.042 |
| which_reference | segerstolpe | ensemble_mean | 0.912 | 0.061 |
| which_reference | segerstolpe | ensemble_weighted | 0.954 | 0.042 |
| which_reference | segerstolpe | nnls | 0.957 | 0.042 |

</details>

Notes: - all arm runs succeeded - WholeBlood truth is renormalised over the 5 flow-measured PBMC types.

## Batch effects & normalisation mismatch (`c2_batch_mismatch`)

**Question.** Do consistent scaling, similarity anchoring (Ss/Sg) and robust/weighted regression protect estimates from scale mismatches and batch-distorted genes?

Baseline: `nnls_raw | nnls`. Runtime 3261s.

**Sanity check (does the stressor hurt the baseline?)**

```json
{
 "ref_representation": {
  "baseline_by_level": {
   "column_cpm": 0.9573,
   "double_norm": 0.6077,
   "log": 0.6152,
   "none": 0.957
  }
 },
 "gene_batch_fraction": {
  "baseline_by_level": {
   "0.0": 0.957,
   "0.05": 0.8571,
   "0.1": 0.9546,
   "0.2": 0.9454,
   "0.4": 0.5868
  },
  "degrades": true
 },
 "natural_batch": {
  "baseline_by_level": {
   "inter:baron": 0.5944,
   "inter:muraro": 0.8057,
   "intra:segerstolpe": 0.957
  },
  "intra_minus_inter": 0.2569
 }
}
```

**Verdicts (primary metrics)**

| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |
|---|---|---|---|---|
| dssc3_anchor | P_pcc (↑ better) | +0.000 | 13 / 18 / 36 | **mixed / no clear effect** |
| dssc3_noanchor | P_pcc (↑ better) | -0.198 | 8 / 27 / 36 | **hurts** |
| nnls_common | P_pcc (↑ better) | +0.085 | 5 / 1 / 12 | **helps** |
| nusvr | P_pcc (↑ better) | +0.016 | 21 / 8 / 36 | **helps** |
| ols_raw | P_pcc (↑ better) | -0.006 | 3 / 3 / 12 | **mixed / no clear effect** |
| trimmed_nnls | P_pcc (↑ better) | +0.104 | 32 / 1 / 36 | **helps** |
| wnnls | P_pcc (↑ better) | +0.001 | 23 / 7 / 36 | **helps** |
| dssc3_anchor | P_rmse (↓ better) | +0.005 | 11 / 24 / 36 | **hurts** |
| dssc3_noanchor | P_rmse (↓ better) | +0.055 | 11 / 25 / 36 | **hurts** |
| nnls_common | P_rmse (↓ better) | -0.045 | 5 / 1 / 12 | **helps** |
| nusvr | P_rmse (↓ better) | -0.021 | 23 / 9 / 36 | **helps** |
| ols_raw | P_rmse (↓ better) | -0.013 | 9 / 0 / 12 | **helps** |
| trimmed_nnls | P_rmse (↓ better) | -0.043 | 33 / 1 / 36 | **helps** |
| wnnls | P_rmse (↓ better) | -0.008 | 24 / 6 / 36 | **helps** |

<details><summary>Mean metric per stressor level and arm</summary>

| stressor | level | arm | P_pcc | P_rmse |
|---|---|---|---|---|
| gene_batch_fraction | 0.0 | dssc3_anchor | 0.946 | 0.061 |
| gene_batch_fraction | 0.0 | dssc3_noanchor | 0.954 | 0.043 |
| gene_batch_fraction | 0.0 | nnls | 0.957 | 0.042 |
| gene_batch_fraction | 0.0 | nusvr | 0.959 | 0.041 |
| gene_batch_fraction | 0.0 | trimmed_nnls | 0.966 | 0.037 |
| gene_batch_fraction | 0.0 | wnnls | 0.962 | 0.039 |
| gene_batch_fraction | 0.05 | dssc3_anchor | 0.855 | 0.099 |
| gene_batch_fraction | 0.05 | dssc3_noanchor | 0.697 | 0.126 |
| gene_batch_fraction | 0.05 | nnls | 0.857 | 0.081 |
| gene_batch_fraction | 0.05 | nusvr | 0.865 | 0.077 |
| gene_batch_fraction | 0.05 | trimmed_nnls | 0.955 | 0.043 |
| gene_batch_fraction | 0.05 | wnnls | 0.875 | 0.076 |
| gene_batch_fraction | 0.1 | dssc3_anchor | 0.857 | 0.086 |
| gene_batch_fraction | 0.1 | dssc3_noanchor | 0.474 | 0.195 |
| gene_batch_fraction | 0.1 | nnls | 0.955 | 0.043 |
| gene_batch_fraction | 0.1 | nusvr | 0.957 | 0.041 |
| gene_batch_fraction | 0.1 | trimmed_nnls | 0.964 | 0.038 |
| gene_batch_fraction | 0.1 | wnnls | 0.954 | 0.044 |
| gene_batch_fraction | 0.2 | dssc3_anchor | 0.778 | 0.113 |
| gene_batch_fraction | 0.2 | dssc3_noanchor | 0.253 | 0.264 |
| gene_batch_fraction | 0.2 | nnls | 0.945 | 0.046 |
| gene_batch_fraction | 0.2 | nusvr | 0.959 | 0.041 |
| gene_batch_fraction | 0.2 | trimmed_nnls | 0.958 | 0.041 |
| gene_batch_fraction | 0.2 | wnnls | 0.938 | 0.052 |
| gene_batch_fraction | 0.4 | dssc3_anchor | 0.360 | 0.228 |
| gene_batch_fraction | 0.4 | dssc3_noanchor | 0.037 | 0.372 |
| gene_batch_fraction | 0.4 | nnls | 0.587 | 0.158 |
| gene_batch_fraction | 0.4 | nusvr | 0.711 | 0.128 |
| gene_batch_fraction | 0.4 | trimmed_nnls | 0.860 | 0.082 |
| gene_batch_fraction | 0.4 | wnnls | 0.581 | 0.166 |
| natural_batch | inter:baron | dssc3_anchor | 0.789 | 0.107 |
| natural_batch | inter:baron | dssc3_noanchor | 0.199 | 0.264 |
| natural_batch | inter:baron | nnls | 0.594 | 0.144 |
| natural_batch | inter:baron | nusvr | 0.741 | 0.112 |
| natural_batch | inter:baron | trimmed_nnls | 0.811 | 0.103 |
| natural_batch | inter:baron | wnnls | 0.637 | 0.134 |
| natural_batch | inter:muraro | dssc3_anchor | 0.810 | 0.119 |
| natural_batch | inter:muraro | dssc3_noanchor | 0.654 | 0.160 |
| natural_batch | inter:muraro | nnls | 0.806 | 0.123 |
| natural_batch | inter:muraro | nusvr | 0.627 | 0.161 |
| natural_batch | inter:muraro | trimmed_nnls | 0.880 | 0.094 |
| natural_batch | inter:muraro | wnnls | 0.720 | 0.132 |
| natural_batch | intra:segerstolpe | dssc3_anchor | 0.946 | 0.061 |
| natural_batch | intra:segerstolpe | dssc3_noanchor | 0.954 | 0.043 |
| natural_batch | intra:segerstolpe | nnls | 0.957 | 0.042 |
| natural_batch | intra:segerstolpe | nusvr | 0.959 | 0.041 |
| natural_batch | intra:segerstolpe | trimmed_nnls | 0.966 | 0.037 |
| natural_batch | intra:segerstolpe | wnnls | 0.962 | 0.039 |
| ref_representation | column_cpm | dssc3_anchor | 0.947 | 0.059 |
| ref_representation | column_cpm | dssc3_noanchor | 0.956 | 0.041 |
| ref_representation | column_cpm | nnls_common | 0.957 | 0.040 |
| ref_representation | column_cpm | nnls_raw | 0.957 | 0.040 |
| ref_representation | column_cpm | nusvr | 0.957 | 0.040 |
| ref_representation | column_cpm | ols_raw | 0.957 | 0.040 |
| ref_representation | column_cpm | trimmed_nnls | 0.958 | 0.040 |
| ref_representation | column_cpm | wnnls | 0.959 | 0.040 |
| ref_representation | double_norm | dssc3_anchor | 0.784 | 0.136 |
| ref_representation | double_norm | dssc3_noanchor | 0.656 | 0.152 |
| ref_representation | double_norm | nnls_common | 0.608 | 0.223 |
| ref_representation | double_norm | nnls_raw | 0.608 | 0.223 |
| ref_representation | double_norm | nusvr | 0.627 | 0.120 |
| ref_representation | double_norm | ols_raw | 0.598 | 0.194 |
| ref_representation | double_norm | trimmed_nnls | 0.868 | 0.070 |
| ref_representation | double_norm | wnnls | 0.616 | 0.179 |
| ref_representation | log | dssc3_anchor | 0.777 | 0.137 |
| ref_representation | log | dssc3_noanchor | 0.631 | 0.161 |
| ref_representation | log | nnls_common | 0.957 | 0.042 |
| ref_representation | log | nnls_raw | 0.615 | 0.222 |
| ref_representation | log | nusvr | 0.669 | 0.114 |
| ref_representation | log | ols_raw | 0.601 | 0.198 |
| ref_representation | log | trimmed_nnls | 0.895 | 0.064 |
| ref_representation | log | wnnls | 0.648 | 0.163 |
| ref_representation | none | dssc3_anchor | 0.946 | 0.061 |
| ref_representation | none | dssc3_noanchor | 0.954 | 0.043 |
| ref_representation | none | nnls_common | 0.957 | 0.042 |
| ref_representation | none | nnls_raw | 0.957 | 0.042 |
| ref_representation | none | nusvr | 0.959 | 0.041 |
| ref_representation | none | ols_raw | 0.957 | 0.042 |
| ref_representation | none | trimmed_nnls | 0.966 | 0.037 |
| ref_representation | none | wnnls | 0.962 | 0.039 |

</details>

Notes: - all arm runs succeeded - ref_representation Δs are vs nnls_raw (inputs as given); other stressors vs nnls on a common scale.

## Missing or unmatched cell types (`c3_missing_types`)

**Question.** When a cell type in the bulk is absent from the reference, do an unknown column, an open compartment or an adaptive C limit the damage to the other estimates?

Baseline: `nnls`. Runtime 121s.

**Sanity check (does the stressor hurt the baseline?)**

```json
{
 "known_rmse_abs_nnls_vs_oracle": {
  "mixture:CellLines": {
   "nnls": 0.1274,
   "nnls_oracle": 0.068
  },
  "mixture:LiverBrainLung": {
   "nnls": 0.2085,
   "nnls_oracle": 0.0522
  },
  "mixture:RatBrain": {
   "nnls": 0.1488,
   "nnls_oracle": 0.041
  },
  "pancreas": {
   "nnls": 0.0758,
   "nnls_oracle": 0.046
  },
  "wholeblood:3pbmcs": {
   "nnls": 0.1539,
   "nnls_oracle": NaN
  },
  "wholeblood:5pbmcs": {
   "nnls": 0.1492,
   "nnls_oracle": NaN
  }
 },
 "degrades": true
}
```

**Verdicts (primary metrics)**

| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |
|---|---|---|---|---|
| dssc3_adaptive | known_pcc_renorm (↑ better) | -0.027 | 8 / 11 / 25 | **hurts** |
| dssc_unknown | known_pcc_renorm (↑ better) | -0.036 | 8 / 14 / 25 | **hurts** |
| epic_open | known_pcc_renorm (↑ better) | -0.000 | 0 / 0 / 25 | **mixed / no clear effect** |
| nnls_oracle | known_pcc_renorm (↑ better) | -0.000 | 11 / 6 / 23 | **mixed / no clear effect** |
| dssc3_adaptive | known_rmse_abs (↓ better) | +0.016 | 6 / 13 / 25 | **hurts** |
| dssc_unknown | known_rmse_abs (↓ better) | -0.006 | 13 / 8 / 25 | **helps** |
| epic_open | known_rmse_abs (↓ better) | -0.044 | 23 / 1 / 25 | **helps** |
| nnls_oracle | known_rmse_abs (↓ better) | -0.065 | 23 / 0 / 23 | **helps** |
| dssc3_adaptive | missing_abs_err (↓ better) | +0.008 | 0 / 1 / 25 | **mixed / no clear effect** |
| dssc_unknown | missing_abs_err (↓ better) | -0.069 | 21 / 1 / 25 | **helps** |
| epic_open | missing_abs_err (↓ better) | -0.122 | 22 / 0 / 25 | **helps** |
| nnls_oracle | missing_abs_err (↓ better) | -0.180 | 22 / 0 / 23 | **helps** |

<details><summary>Mean metric per stressor level and arm</summary>

| stressor | level | arm | known_rmse_abs | known_pcc_renorm | missing_abs_err |
|---|---|---|---|---|---|
| leave_one_out | Astrocytic | dssc3_adaptive | 0.222 | 0.986 | 0.390 |
| leave_one_out | Astrocytic | dssc_unknown | 0.164 | 0.950 | 0.197 |
| leave_one_out | Astrocytic | epic_open | 0.095 | 0.984 | 0.198 |
| leave_one_out | Astrocytic | nnls | 0.219 | 0.984 | 0.390 |
| leave_one_out | Astrocytic | nnls_oracle | 0.044 | 0.990 | 0.023 |
| leave_one_out | Brain | dssc3_adaptive | 0.202 | 0.995 | 0.326 |
| leave_one_out | Brain | dssc_unknown | 0.152 | 0.980 | 0.219 |
| leave_one_out | Brain | epic_open | 0.159 | 0.996 | 0.279 |
| leave_one_out | Brain | nnls | 0.200 | 0.996 | 0.326 |
| leave_one_out | Brain | nnls_oracle | 0.054 | 0.995 | 0.035 |
| leave_one_out | IM.9 | dssc3_adaptive | 0.140 | 0.977 | 0.317 |
| leave_one_out | IM.9 | dssc_unknown | 0.165 | 0.912 | 0.285 |
| leave_one_out | IM.9 | epic_open | 0.128 | 0.977 | 0.296 |
| leave_one_out | IM.9 | nnls | 0.140 | 0.977 | 0.317 |
| leave_one_out | IM.9 | nnls_oracle | 0.058 | 0.963 | 0.093 |
| leave_one_out | Jurkat | dssc3_adaptive | 0.104 | 0.798 | 0.078 |
| leave_one_out | Jurkat | dssc_unknown | 0.121 | 0.862 | 0.071 |
| leave_one_out | Jurkat | epic_open | 0.094 | 0.798 | 0.056 |
| leave_one_out | Jurkat | nnls | 0.104 | 0.798 | 0.078 |
| leave_one_out | Jurkat | nnls_oracle | 0.079 | 0.804 | 0.016 |
| leave_one_out | Liver | dssc3_adaptive | 0.294 | 0.993 | 0.500 |
| leave_one_out | Liver | dssc_unknown | 0.180 | 0.995 | 0.233 |
| leave_one_out | Liver | epic_open | 0.142 | 0.991 | 0.263 |
| leave_one_out | Liver | nnls | 0.289 | 0.991 | 0.500 |
| leave_one_out | Liver | nnls_oracle | 0.049 | 0.993 | 0.049 |
| leave_one_out | Lung | dssc3_adaptive | 0.136 | 0.987 | 0.174 |
| leave_one_out | Lung | dssc_unknown | 0.180 | 0.901 | 0.144 |
| leave_one_out | Lung | epic_open | 0.095 | 0.983 | 0.140 |
| leave_one_out | Lung | nnls | 0.136 | 0.983 | 0.174 |
| leave_one_out | Lung | nnls_oracle | 0.053 | 0.980 | 0.041 |
| leave_one_out | Microglial | dssc3_adaptive | 0.059 | 0.971 | 0.020 |
| leave_one_out | Microglial | dssc_unknown | 0.128 | 0.868 | 0.110 |
| leave_one_out | Microglial | epic_open | 0.059 | 0.971 | 0.020 |
| leave_one_out | Microglial | nnls | 0.059 | 0.971 | 0.020 |
| leave_one_out | Microglial | nnls_oracle | 0.047 | 0.982 | 0.004 |
| leave_one_out | Neuronal | dssc3_adaptive | 0.255 | 0.990 | 0.500 |
| leave_one_out | Neuronal | dssc_unknown | 0.209 | 0.929 | 0.321 |
| leave_one_out | Neuronal | epic_open | 0.129 | 0.994 | 0.270 |
| leave_one_out | Neuronal | nnls | 0.262 | 0.994 | 0.500 |
| leave_one_out | Neuronal | nnls_oracle | 0.037 | 0.993 | 0.045 |
| leave_one_out | Oligodendrocytic | dssc3_adaptive | 0.056 | 0.995 | 0.090 |
| leave_one_out | Oligodendrocytic | dssc_unknown | 0.114 | 0.924 | 0.145 |
| leave_one_out | Oligodendrocytic | epic_open | 0.055 | 0.995 | 0.090 |
| leave_one_out | Oligodendrocytic | nnls | 0.055 | 0.995 | 0.090 |
| leave_one_out | Oligodendrocytic | nnls_oracle | 0.036 | 0.995 | 0.038 |
| leave_one_out | Raji | dssc3_adaptive | 0.135 | 0.945 | 0.306 |
| leave_one_out | Raji | dssc_unknown | 0.113 | 0.877 | 0.181 |
| leave_one_out | Raji | epic_open | 0.100 | 0.938 | 0.208 |
| leave_one_out | Raji | nnls | 0.138 | 0.938 | 0.306 |
| leave_one_out | Raji | nnls_oracle | 0.079 | 0.852 | 0.016 |
| leave_one_out | THP.1 | dssc3_adaptive | 0.127 | 0.910 | 0.299 |
| leave_one_out | THP.1 | dssc_unknown | 0.161 | 0.897 | 0.213 |
| leave_one_out | THP.1 | epic_open | 0.086 | 0.918 | 0.148 |
| leave_one_out | THP.1 | nnls | 0.128 | 0.918 | 0.299 |
| leave_one_out | THP.1 | nnls_oracle | 0.057 | 0.959 | 0.094 |
| leave_one_out | acinar | dssc3_adaptive | 0.071 | 0.945 | 0.161 |
| leave_one_out | acinar | dssc_unknown | 0.061 | 0.959 | 0.126 |
| leave_one_out | acinar | epic_open | 0.045 | 0.949 | 0.063 |
| leave_one_out | acinar | nnls | 0.069 | 0.949 | 0.161 |
| leave_one_out | acinar | nnls_oracle | 0.040 | 0.967 | 0.055 |
| leave_one_out | alpha | dssc3_adaptive | 0.090 | 0.896 | 0.180 |
| leave_one_out | alpha | dssc_unknown | 0.077 | 0.938 | 0.135 |
| leave_one_out | alpha | epic_open | 0.050 | 0.946 | 0.045 |
| leave_one_out | alpha | nnls | 0.081 | 0.946 | 0.180 |
| leave_one_out | alpha | nnls_oracle | 0.048 | 0.945 | 0.026 |
| leave_one_out | beta | dssc3_adaptive | 0.082 | 0.927 | 0.168 |
| leave_one_out | beta | dssc_unknown | 0.073 | 0.943 | 0.125 |
| leave_one_out | beta | epic_open | 0.053 | 0.942 | 0.046 |
| leave_one_out | beta | nnls | 0.080 | 0.942 | 0.168 |
| leave_one_out | beta | nnls_oracle | 0.049 | 0.942 | 0.020 |
| leave_one_out | delta | dssc3_adaptive | 0.083 | 0.915 | 0.162 |
| leave_one_out | delta | dssc_unknown | 0.070 | 0.942 | 0.119 |
| leave_one_out | delta | epic_open | 0.052 | 0.942 | 0.041 |
| leave_one_out | delta | nnls | 0.077 | 0.942 | 0.162 |
| leave_one_out | delta | nnls_oracle | 0.049 | 0.943 | 0.020 |
| leave_one_out | ductal | dssc3_adaptive | 0.075 | 0.954 | 0.170 |
| leave_one_out | ductal | dssc_unknown | 0.071 | 0.949 | 0.134 |
| leave_one_out | ductal | epic_open | 0.046 | 0.955 | 0.039 |
| leave_one_out | ductal | nnls | 0.075 | 0.955 | 0.170 |
| leave_one_out | ductal | nnls_oracle | 0.045 | 0.953 | 0.040 |
| leave_one_out | gamma | dssc3_adaptive | 0.077 | 0.930 | 0.159 |
| leave_one_out | gamma | dssc_unknown | 0.060 | 0.959 | 0.098 |
| leave_one_out | gamma | epic_open | 0.048 | 0.953 | 0.043 |
| leave_one_out | gamma | nnls | 0.074 | 0.953 | 0.159 |
| leave_one_out | gamma | nnls_oracle | 0.045 | 0.954 | 0.038 |
| natural_missing | neutrophils+other | dssc3_adaptive | 0.334 | 0.454 | 0.509 |
| natural_missing | neutrophils+other | dssc_unknown | 0.140 | 0.444 | 0.248 |
| natural_missing | neutrophils+other | epic_open | 0.061 | 0.677 | 0.128 |
| natural_missing | neutrophils+other | nnls | 0.152 | 0.677 | 0.410 |

</details>

Notes: - all arm runs succeeded - Fractions are absolute; closed methods necessarily report missing = 0. - WholeBlood: unmapped PBMC reference types (NK T, DC, megakaryocytes) count toward 'missing'.

## Closely related subtypes (`c4_subtypes`)

**Question.** Do stringent markers, fine-then-aggregate and penalised/robust regression reduce confusion between closely related cell types?

Baseline: `ols_all`. Runtime 988s.

**Sanity check (does the stressor hurt the baseline?)**

```json
{
 "pair_rmse_ols_by_beta": {
  "0.0": 0.0334,
  "0.5": 0.0462,
  "0.75": 0.0709,
  "0.9": 0.1323,
  "0.95": 0.1848
 },
 "degrades": true,
 "condition_numbers": {
  "wholeblood|lm22": {
   "fine": 10.914453626845768,
   "coarse": 3.714412326189791
  },
  "pancreas|seed0|beta~alpha": {
   "0.0": {
    "all_genes": 1.5020856784600474,
    "markers": 1.238831260315776
   },
   "0.5": {
    "all_genes": 2.0832427707529377,
    "markers": 1.609677601026973
   },
   "0.75": {
    "all_genes": 4.364128540122106,
    "markers": 2.010898080848566
   },
   "0.9": {
    "all_genes": 12.028868925112345,
    "markers": 1.6163776201323123
   },
   "0.95": {
    "all_genes": 25.051010579268553,
    "markers": 1.6848466988464992
   }
  },
  "pancreas|seed1|alpha~beta": {
   "0.0": {
    "all_genes": 1.6102452075063298,
    "markers": 1.53736156562228
   },
   "0.5": {
    "all_genes": 4.062194419353594,
    "markers": 1.713922884299165
   },
   "0.75": {
    "all_genes": 11.050131465225496,
    "markers": 1.7459475646753821
   },
   "0.9": {
    "all_genes": 32.550238263143434,
    "markers": 2.1398308396401204
   },
   "0.95": {
    "all_genes": 68.49246895778649,
    "markers": 2.175665823045975
   }
  },
  "pancreas|seed2|alpha~beta": {
   "0.0": {
    "all_genes": 1.4726280787387038,
    "markers": 1.2811499945290898
   },
   "0.5": {
    "all_genes": 3.2827721268156296,
    "markers": 1.2550621165793263
   },
   "0.75": {
    "all_genes": 8.620323753384922,
    "markers": 1.7635034877990874
   },
   "0.9": {
    "all_genes": 25.224966230942833,
    "markers": 1.732221331084127
   },
   "0.95": {
    "all_genes": 53.02547426819506,
    "markers": 1.775742574999415
   }
  }
 },
 "pairs": [
  "beta~alpha",
  "alpha~beta",
  "alpha~beta"
 ]
}
```

**Verdicts (primary metrics)**

| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |
|---|---|---|---|---|
| elasticnet_all | P_rmse (↓ better) | +0.017 | 0 / 0 / 1 | **mixed / no clear effect** |
| elasticnet_markers | P_rmse (↓ better) | +0.030 | 1 / 13 / 16 | **hurts** |
| nnls_all | P_rmse (↓ better) | -0.004 | 9 / 7 / 17 | **helps** |
| nnls_coarse | P_rmse (↓ better) | +0.040 | 0 / 0 / 1 | **mixed / no clear effect** |
| nnls_markers | P_rmse (↓ better) | -0.000 | 2 / 11 / 16 | **mixed / no clear effect** |
| nusvr_all | P_rmse (↓ better) | -0.070 | 1 / 0 / 1 | **helps** |
| nusvr_coarse | P_rmse (↓ better) | +0.049 | 0 / 1 / 1 | **hurts** |
| nusvr_markers | P_rmse (↓ better) | +0.002 | 4 / 9 / 16 | **hurts** |
| ridge_all | P_rmse (↓ better) | +0.016 | 0 / 0 / 1 | **mixed / no clear effect** |
| ridge_markers | P_rmse (↓ better) | +0.026 | 2 / 13 / 16 | **hurts** |
| elasticnet_all | pair_err_corr (↑ better) | -0.321 | 0 / 0 / 1 | **mixed / no clear effect** |
| elasticnet_markers | pair_err_corr (↑ better) | +0.362 | 13 / 0 / 16 | **helps** |
| nnls_all | pair_err_corr (↑ better) | -0.032 | 2 / 9 / 17 | **hurts** |
| nnls_coarse | pair_err_corr (↑ better) | -0.146 | 0 / 0 / 1 | **mixed / no clear effect** |
| nnls_markers | pair_err_corr (↑ better) | +0.190 | 11 / 0 / 16 | **helps** |
| nusvr_all | pair_err_corr (↑ better) | +0.073 | 0 / 0 / 1 | **mixed / no clear effect** |
| nusvr_coarse | pair_err_corr (↑ better) | +0.005 | 0 / 0 / 1 | **mixed / no clear effect** |
| nusvr_markers | pair_err_corr (↑ better) | +0.214 | 12 / 1 / 16 | **helps** |
| ridge_all | pair_err_corr (↑ better) | -0.306 | 0 / 0 / 1 | **mixed / no clear effect** |
| ridge_markers | pair_err_corr (↑ better) | +0.356 | 13 / 0 / 16 | **helps** |
| elasticnet_all | pair_pcc (↑ better) | -0.008 | 0 / 0 / 1 | **mixed / no clear effect** |
| elasticnet_markers | pair_pcc (↑ better) | +0.027 | 2 / 7 / 16 | **mixed / no clear effect** |
| nnls_all | pair_pcc (↑ better) | +0.010 | 8 / 1 / 17 | **helps** |
| nnls_coarse | pair_pcc (↑ better) | +0.048 | 0 / 0 / 1 | **mixed / no clear effect** |
| nnls_markers | pair_pcc (↑ better) | -0.027 | 1 / 12 / 16 | **hurts** |
| nusvr_all | pair_pcc (↑ better) | +0.184 | 1 / 0 / 1 | **helps** |
| nusvr_coarse | pair_pcc (↑ better) | +0.206 | 1 / 0 / 1 | **helps** |
| nusvr_markers | pair_pcc (↑ better) | -0.008 | 1 / 12 / 16 | **hurts** |
| ridge_all | pair_pcc (↑ better) | -0.020 | 0 / 0 / 1 | **mixed / no clear effect** |
| ridge_markers | pair_pcc (↑ better) | -0.131 | 1 / 14 / 16 | **hurts** |
| elasticnet_all | pair_rmse (↓ better) | -0.048 | 1 / 0 / 1 | **helps** |
| elasticnet_markers | pair_rmse (↓ better) | +0.040 | 3 / 12 / 16 | **hurts** |
| nnls_all | pair_rmse (↓ better) | -0.012 | 11 / 2 / 17 | **helps** |
| nnls_coarse | pair_rmse (↓ better) | +0.056 | 0 / 0 / 1 | **mixed / no clear effect** |
| nnls_markers | pair_rmse (↓ better) | +0.004 | 2 / 9 / 16 | **hurts** |
| nusvr_all | pair_rmse (↓ better) | -0.048 | 1 / 0 / 1 | **helps** |
| nusvr_coarse | pair_rmse (↓ better) | +0.022 | 0 / 0 / 1 | **mixed / no clear effect** |
| nusvr_markers | pair_rmse (↓ better) | +0.007 | 5 / 9 / 16 | **hurts** |
| ridge_all | pair_rmse (↓ better) | -0.049 | 1 / 0 / 1 | **helps** |
| ridge_markers | pair_rmse (↓ better) | +0.039 | 2 / 13 / 16 | **hurts** |

<details><summary>Mean metric per stressor level and arm</summary>

| stressor | level | arm | P_rmse | pair_rmse | pair_err_corr | pair_pcc |
|---|---|---|---|---|---|---|
| blend_beta | 0.0 | elasticnet_markers | 0.047 | 0.033 | 0.040 | 0.987 |
| blend_beta | 0.0 | nnls_all | 0.043 | 0.033 | -0.054 | 0.990 |
| blend_beta | 0.0 | nnls_markers | 0.043 | 0.034 | -0.021 | 0.987 |
| blend_beta | 0.0 | nusvr_markers | 0.041 | 0.032 | -0.046 | 0.988 |
| blend_beta | 0.0 | ols_all | 0.043 | 0.033 | -0.057 | 0.990 |
| blend_beta | 0.0 | ridge_markers | 0.043 | 0.034 | -0.007 | 0.987 |
| blend_beta | 0.5 | elasticnet_markers | 0.112 | 0.151 | -0.515 | 0.892 |
| blend_beta | 0.5 | nnls_all | 0.046 | 0.046 | -0.676 | 0.974 |
| blend_beta | 0.5 | nnls_markers | 0.063 | 0.076 | -0.583 | 0.871 |
| blend_beta | 0.5 | nusvr_markers | 0.072 | 0.094 | -0.563 | 0.889 |
| blend_beta | 0.5 | ols_all | 0.046 | 0.046 | -0.665 | 0.974 |
| blend_beta | 0.5 | ridge_markers | 0.106 | 0.146 | -0.542 | 0.745 |
| blend_beta | 0.75 | elasticnet_markers | 0.121 | 0.166 | -0.396 | 0.892 |
| blend_beta | 0.75 | nnls_all | 0.055 | 0.070 | -0.897 | 0.915 |
| blend_beta | 0.75 | nnls_markers | 0.076 | 0.102 | -0.550 | 0.786 |
| blend_beta | 0.75 | nusvr_markers | 0.089 | 0.122 | -0.488 | 0.840 |
| blend_beta | 0.75 | ols_all | 0.055 | 0.071 | -0.880 | 0.913 |
| blend_beta | 0.75 | ridge_markers | 0.118 | 0.165 | -0.405 | 0.670 |
| blend_beta | 0.9 | elasticnet_markers | 0.135 | 0.184 | -0.293 | 0.694 |
| blend_beta | 0.9 | nnls_all | 0.082 | 0.125 | -0.974 | 0.704 |
| blend_beta | 0.9 | nnls_markers | 0.100 | 0.145 | -0.587 | 0.598 |
| blend_beta | 0.9 | nusvr_markers | 0.104 | 0.149 | -0.535 | 0.611 |
| blend_beta | 0.9 | ols_all | 0.085 | 0.132 | -0.942 | 0.687 |
| blend_beta | 0.9 | ridge_markers | 0.129 | 0.182 | -0.288 | 0.481 |
| blend_beta | 0.95 | elasticnet_markers | 0.148 | 0.201 | -0.278 | 0.514 |
| blend_beta | 0.95 | nnls_all | 0.102 | 0.164 | -0.985 | 0.528 |
| blend_beta | 0.95 | nnls_markers | 0.120 | 0.181 | -0.619 | 0.449 |
| blend_beta | 0.95 | nusvr_markers | 0.114 | 0.167 | -0.577 | 0.445 |
| blend_beta | 0.95 | ols_all | 0.114 | 0.185 | -0.927 | 0.488 |
| blend_beta | 0.95 | ridge_markers | 0.143 | 0.203 | -0.231 | 0.356 |
| reference | 3pbmcs | elasticnet_markers | 0.138 | 0.164 | -0.548 | 0.664 |
| reference | 3pbmcs | nnls_all | 0.273 | 0.256 | -0.120 | – |
| reference | 3pbmcs | nnls_markers | 0.139 | 0.167 | -0.547 | 0.662 |
| reference | 3pbmcs | nusvr_markers | 0.123 | 0.144 | -0.612 | 0.719 |
| reference | 3pbmcs | ols_all | 0.315 | 0.320 | -0.249 | 0.006 |
| reference | 3pbmcs | ridge_markers | 0.139 | 0.164 | -0.542 | 0.355 |
| reference | lm22 | elasticnet_all | 0.169 | 0.111 | -0.727 | 0.636 |
| reference | lm22 | nnls_all | 0.169 | 0.111 | -0.724 | 0.635 |
| reference | lm22 | nnls_coarse | 0.193 | 0.215 | -0.552 | 0.693 |
| reference | lm22 | nusvr_all | 0.082 | 0.111 | -0.333 | 0.828 |
| reference | lm22 | nusvr_coarse | 0.202 | 0.181 | -0.401 | 0.850 |
| reference | lm22 | ols_all | 0.152 | 0.159 | -0.406 | 0.644 |
| reference | lm22 | ridge_all | 0.169 | 0.110 | -0.712 | 0.625 |

</details>

Notes: - all arm runs succeeded - WholeBlood has 12 donors: CIs are wide. - Synthetic pair (seed 0): beta ~ alpha (highest log-profile correlation).

## Rare cell populations (`c5_rare_types`)

**Question.** Do gene weighting, cohort-wide sample similarity and zero-background markers lower the detection limit for a rare type under a >= 95% dominant type?

Baseline: `nnls_de`. Runtime 352s.

**Sanity check (does the stressor hurt the baseline?)**

```json
{
 "segerstolpe:delta|n=2": {
  "baseline_rel_err_lowest": 0.11591053919339407,
  "baseline_rel_err_highest": 0.03913692024066301,
  "degrades": true
 },
 "segerstolpe:delta|n=10": {
  "baseline_rel_err_lowest": 0.11655518353641363,
  "baseline_rel_err_highest": 0.004237105113876066,
  "degrades": true
 },
 "segerstolpe:delta|n=40": {
  "baseline_rel_err_lowest": 0.1482343059771539,
  "baseline_rel_err_highest": 0.024312181870382726,
  "degrades": true
 },
 "baron:gamma|n=2": {
  "baseline_rel_err_lowest": 0.17746349819163265,
  "baseline_rel_err_highest": 0.016824979684391533,
  "degrades": true
 },
 "baron:gamma|n=10": {
  "baseline_rel_err_lowest": 0.05775575278160923,
  "baseline_rel_err_highest": 0.008578711028529723,
  "degrades": true
 },
 "baron:gamma|n=40": {
  "baseline_rel_err_lowest": 0.029722717395321355,
  "baseline_rel_err_highest": 0.018565271135639605,
  "degrades": true
 }
}
```

**Verdicts (primary metrics)**

| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |
|---|---|---|---|---|
| dssc3_cohort_ss | rare_abs_err (↓ better) | -0.000 | 7 / 1 / 18 | **helps** |
| dssc3_l1_0 | rare_abs_err (↓ better) | -0.000 | 7 / 1 / 18 | **helps** |
| music_lite_de | rare_abs_err (↓ better) | +0.000 | 5 / 4 / 18 | **mixed / no clear effect** |
| nnls_digital | rare_abs_err (↓ better) | +0.011 | 0 / 16 / 18 | **hurts** |
| wnnls_de | rare_abs_err (↓ better) | +0.000 | 4 / 6 / 18 | **hurts** |
| wnnls_digital | rare_abs_err (↓ better) | +0.008 | 0 / 17 / 18 | **hurts** |
| dssc3_cohort_ss | rare_false_zero (↓ better) | -0.001 | 0 / 0 / 18 | **mixed / no clear effect** |
| dssc3_l1_0 | rare_false_zero (↓ better) | -0.001 | 0 / 0 / 18 | **mixed / no clear effect** |
| music_lite_de | rare_false_zero (↓ better) | +0.000 | 0 / 0 / 18 | **mixed / no clear effect** |
| nnls_digital | rare_false_zero (↓ better) | +0.192 | 0 / 7 / 18 | **hurts** |
| wnnls_de | rare_false_zero (↓ better) | +0.000 | 0 / 0 / 18 | **mixed / no clear effect** |
| wnnls_digital | rare_false_zero (↓ better) | +0.203 | 0 / 9 / 18 | **hurts** |
| dssc3_cohort_ss | rare_pcc (↑ better) | -0.000 | 0 / 0 / 18 | **mixed / no clear effect** |
| dssc3_l1_0 | rare_pcc (↑ better) | -0.000 | 0 / 0 / 18 | **mixed / no clear effect** |
| music_lite_de | rare_pcc (↑ better) | +0.001 | 6 / 0 / 18 | **helps** |
| nnls_digital | rare_pcc (↑ better) | -0.320 | 0 / 16 / 18 | **hurts** |
| wnnls_de | rare_pcc (↑ better) | +0.000 | 1 / 0 / 18 | **mixed / no clear effect** |
| wnnls_digital | rare_pcc (↑ better) | -0.304 | 0 / 17 / 18 | **hurts** |
| dssc3_cohort_ss | rare_rel_err (↓ better) | -0.008 | 5 / 2 / 18 | **mixed / no clear effect** |
| dssc3_l1_0 | rare_rel_err (↓ better) | -0.008 | 5 / 2 / 18 | **mixed / no clear effect** |
| music_lite_de | rare_rel_err (↓ better) | +0.002 | 4 / 4 / 18 | **mixed / no clear effect** |
| nnls_digital | rare_rel_err (↓ better) | +1.279 | 0 / 17 / 18 | **hurts** |
| wnnls_de | rare_rel_err (↓ better) | +0.008 | 4 / 6 / 18 | **hurts** |
| wnnls_digital | rare_rel_err (↓ better) | +0.950 | 0 / 17 / 18 | **hurts** |

<details><summary>Mean metric per stressor level and arm</summary>

| stressor | level | arm | rare_abs_err | rare_rel_err | rare_false_zero | rare_pcc |
|---|---|---|---|---|---|---|
| cohort_size | 2 | dssc3_cohort_ss | 0.002 | 0.169 | 0.000 | 0.994 |
| cohort_size | 2 | dssc3_l1_0 | 0.002 | 0.169 | 0.000 | 0.994 |
| cohort_size | 2 | music_lite_de | 0.002 | 0.177 | 0.000 | 0.994 |
| cohort_size | 2 | nnls_de | 0.002 | 0.179 | 0.000 | 0.994 |
| cohort_size | 2 | nnls_digital | 0.012 | 1.717 | 0.200 | 0.708 |
| cohort_size | 2 | wnnls_de | 0.002 | 0.189 | 0.000 | 0.994 |
| cohort_size | 2 | wnnls_digital | 0.012 | 1.486 | 0.200 | 0.716 |
| cohort_size | 10 | dssc3_cohort_ss | 0.002 | 0.176 | 0.000 | 0.992 |
| cohort_size | 10 | dssc3_l1_0 | 0.002 | 0.176 | 0.000 | 0.992 |
| cohort_size | 10 | music_lite_de | 0.002 | 0.189 | 0.000 | 0.993 |
| cohort_size | 10 | nnls_de | 0.002 | 0.185 | 0.000 | 0.992 |
| cohort_size | 10 | nnls_digital | 0.012 | 1.147 | 0.183 | 0.673 |
| cohort_size | 10 | wnnls_de | 0.002 | 0.192 | 0.000 | 0.992 |
| cohort_size | 10 | wnnls_digital | 0.010 | 0.928 | 0.200 | 0.641 |
| cohort_size | 40 | dssc3_cohort_ss | 0.002 | 0.184 | 0.000 | 0.991 |
| cohort_size | 40 | dssc3_l1_0 | 0.002 | 0.184 | 0.000 | 0.991 |
| cohort_size | 40 | music_lite_de | 0.002 | 0.194 | 0.002 | 0.992 |
| cohort_size | 40 | nnls_de | 0.002 | 0.191 | 0.002 | 0.991 |
| cohort_size | 40 | nnls_digital | 0.014 | 1.527 | 0.194 | 0.635 |
| cohort_size | 40 | wnnls_de | 0.002 | 0.196 | 0.002 | 0.992 |
| cohort_size | 40 | wnnls_digital | 0.010 | 0.991 | 0.210 | 0.707 |

</details>

Notes: - all arm runs succeeded - Detection curves: mean estimated rare fraction per planted level (x) per arm.

## Reference-free instability (`c6_ref_free_stability`)

**Question.** Do an SVD estimate of k, similarity-regularised factorisation with marker prefiltering, and multi-seed consensus make reference-free deconvolution stable?

Baseline: `nmf_all`. Runtime 3133s.

**Sanity check (does the stressor hurt the baseline?)**

```json
{
 "camp|baseline_seed_agreement_by_n": {
  "10": 0.7721,
  "30": 0.7246,
  "100": 0.734,
  "300": 0.8007,
  "1000": 0.8441
 },
 "segerstolpe|baseline_seed_agreement_by_n": {
  "10": 0.7641,
  "30": 0.7912,
  "100": 0.7633,
  "300": 0.7435,
  "1000": 0.8901
 },
 "k_hat_hit_rate": {
  "elbow": 0.9,
  "gavish_donoho": 0.2,
  "cumvar": 0.2
 }
}
```

**Verdicts (primary metrics)**

| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |
|---|---|---|---|---|
| dssc2_markers | P_pcc (↑ better) | -0.040 | 11 / 18 / 36 | **hurts** |
| nmf_best | P_pcc (↑ better) | +0.001 | 17 / 15 / 48 | **helps** |
| nmf_consensus | P_pcc (↑ better) | -0.025 | 13 / 19 / 48 | **hurts** |
| nmf_khat | P_pcc (↑ better) | -0.084 | 5 / 17 / 30 | **hurts** |
| nmf_markers | P_pcc (↑ better) | -0.067 | 11 / 27 / 48 | **hurts** |
| dssc2_markers | P_rmse (↓ better) | +0.017 | 5 / 25 / 36 | **hurts** |
| nmf_best | P_rmse (↓ better) | +0.002 | 15 / 14 / 48 | **mixed / no clear effect** |
| nmf_consensus | P_rmse (↓ better) | +0.006 | 14 / 16 / 48 | **hurts** |
| nmf_khat | P_rmse (↓ better) | +0.025 | 5 / 18 / 30 | **hurts** |
| nmf_markers | P_rmse (↓ better) | +0.017 | 9 / 29 / 48 | **hurts** |
| dssc2_markers | seed_agreement (↑ better) | +0.003 | 0 / 0 / 12 | **mixed / no clear effect** |
| nmf_best | seed_agreement (↑ better) | +0.061 | 0 / 0 / 16 | **mixed / no clear effect** |
| nmf_consensus | seed_agreement (↑ better) | +0.077 | 0 / 0 / 16 | **mixed / no clear effect** |
| nmf_khat | seed_agreement (↑ better) | +0.008 | 0 / 0 / 10 | **mixed / no clear effect** |
| nmf_markers | seed_agreement (↑ better) | +0.014 | 0 / 0 / 16 | **mixed / no clear effect** |

<details><summary>Mean metric per stressor level and arm</summary>

| stressor | level | arm | P_pcc | P_rmse | seed_agreement |
|---|---|---|---|---|---|
| k_offset | -1 | nmf_all | 0.649 | 0.131 | 0.906 |
| k_offset | -1 | nmf_best | 0.698 | 0.127 | 0.943 |
| k_offset | -1 | nmf_consensus | 0.692 | 0.126 | 0.977 |
| k_offset | -1 | nmf_markers | 0.660 | 0.135 | 0.954 |
| k_offset | 0 | dssc2_markers | 0.763 | 0.107 | 0.730 |
| k_offset | 0 | nmf_all | 0.756 | 0.099 | 0.772 |
| k_offset | 0 | nmf_best | 0.779 | 0.094 | 0.829 |
| k_offset | 0 | nmf_consensus | 0.735 | 0.104 | 0.813 |
| k_offset | 0 | nmf_markers | 0.706 | 0.112 | 0.852 |
| k_offset | 1 | nmf_all | 0.876 | 0.072 | 0.798 |
| k_offset | 1 | nmf_best | 0.878 | 0.071 | 0.916 |
| k_offset | 1 | nmf_consensus | 0.818 | 0.086 | 0.883 |
| k_offset | 1 | nmf_markers | 0.727 | 0.108 | 0.749 |
| n_samples | 10 | dssc2_markers | 0.693 | 0.122 | 0.788 |
| n_samples | 10 | nmf_all | 0.745 | 0.112 | 0.768 |
| n_samples | 10 | nmf_best | 0.836 | 0.095 | 0.909 |
| n_samples | 10 | nmf_consensus | 0.758 | 0.107 | 0.823 |
| n_samples | 10 | nmf_khat | 0.580 | 0.173 | 0.767 |
| n_samples | 10 | nmf_markers | 0.656 | 0.129 | 0.759 |
| n_samples | 30 | dssc2_markers | 0.675 | 0.122 | 0.782 |
| n_samples | 30 | nmf_all | 0.772 | 0.096 | 0.758 |
| n_samples | 30 | nmf_best | 0.712 | 0.111 | 0.764 |
| n_samples | 30 | nmf_consensus | 0.740 | 0.099 | 0.919 |
| n_samples | 30 | nmf_khat | 0.709 | 0.110 | 0.825 |
| n_samples | 30 | nmf_markers | 0.709 | 0.110 | 0.825 |
| n_samples | 100 | dssc2_markers | 0.709 | 0.131 | 0.826 |
| n_samples | 100 | nmf_all | 0.790 | 0.088 | 0.749 |
| n_samples | 100 | nmf_best | 0.740 | 0.105 | 0.894 |
| n_samples | 100 | nmf_consensus | 0.761 | 0.098 | 0.971 |
| n_samples | 100 | nmf_khat | 0.751 | 0.102 | 0.788 |
| n_samples | 100 | nmf_markers | 0.751 | 0.102 | 0.788 |
| n_samples | 300 | dssc2_markers | 0.763 | 0.107 | 0.730 |
| n_samples | 300 | nmf_all | 0.756 | 0.099 | 0.772 |
| n_samples | 300 | nmf_best | 0.779 | 0.094 | 0.829 |
| n_samples | 300 | nmf_consensus | 0.735 | 0.104 | 0.813 |
| n_samples | 300 | nmf_khat | 0.706 | 0.112 | 0.852 |
| n_samples | 300 | nmf_markers | 0.706 | 0.112 | 0.852 |
| n_samples | 1000 | dssc2_markers | 0.788 | 0.096 | 0.850 |
| n_samples | 1000 | nmf_all | 0.808 | 0.087 | 0.867 |
| n_samples | 1000 | nmf_best | 0.741 | 0.105 | 0.791 |
| n_samples | 1000 | nmf_consensus | 0.711 | 0.109 | 0.810 |
| n_samples | 1000 | nmf_khat | 0.705 | 0.112 | 0.722 |
| n_samples | 1000 | nmf_markers | 0.705 | 0.112 | 0.722 |

</details>

Notes: - all arm runs succeeded - The reference is used only to label components after fitting. - Consensus arms use seed blocks {10s .. 10s+4} for repeat s. - seed_agreement is one number per condition (agreement across all seeds), so it has no per-unit interval and never earns a verdict; read its mean Δ. - dssc2_markers is not run at k_offset != 0: DSSC takes k from the reference.
