"""Evaluation metrics for deconvolution results."""
from __future__ import annotations

import numpy as np
import pandas as pd


def pcc(a, b) -> float:
    a = np.asarray(a, float).ravel()
    b = np.asarray(b, float).ravel()
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    if a.size < 2 or a.std() == 0 or b.std() == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def rmse(a, b) -> float:
    a = np.asarray(a, float).ravel()
    b = np.asarray(b, float).ravel()
    return float(np.sqrt(np.nanmean((a - b) ** 2)))


def ccc(a, b) -> float:
    """Lin's concordance correlation coefficient."""
    a = np.asarray(a, float).ravel()
    b = np.asarray(b, float).ravel()
    ma, mb = a.mean(), b.mean()
    va, vb = a.var(), b.var()
    cov = ((a - ma) * (b - mb)).mean()
    d = va + vb + (ma - mb) ** 2
    return float(2 * cov / d) if d > 0 else float("nan")


def align(true: pd.DataFrame, est: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Restrict two (types x samples) frames to shared rows/cols in the same order."""
    rows = [r for r in true.index if r in est.index]
    cols = [c for c in true.columns if c in est.columns]
    return true.loc[rows, cols], est.loc[rows, cols]


def evaluate_P(P_true: pd.DataFrame, P_est: pd.DataFrame, prefix: str = "P_") -> dict:
    """PCC/RMSE/CCC overall, mean per-sample PCC, per-type PCC/RMSE."""
    t, e = align(P_true, P_est)
    out = {
        f"{prefix}pcc": pcc(t.values, e.values),
        f"{prefix}rmse": rmse(t.values, e.values),
        f"{prefix}ccc": ccc(t.values, e.values),
        f"{prefix}pcc_sample_mean": float(np.nanmean([pcc(t[c], e[c]) for c in t.columns])),
        f"{prefix}n_types": int(t.shape[0]),
        f"{prefix}n_samples": int(t.shape[1]),
    }
    # Reference line: predict every sample's composition as the cohort-average truth.
    mean_pred = np.repeat(t.values.mean(axis=1, keepdims=True), t.shape[1], axis=1)
    out[f"{prefix}pcc_meanbaseline"] = pcc(t.values, mean_pred)
    out[f"{prefix}rmse_meanbaseline"] = rmse(t.values, mean_pred)
    for ct in t.index:
        out[f"{prefix}pcc[{ct}]"] = pcc(t.loc[ct], e.loc[ct])
        out[f"{prefix}rmse[{ct}]"] = rmse(t.loc[ct], e.loc[ct])
    return out


def evaluate_C(C_true: pd.DataFrame, C_est: pd.DataFrame, prefix: str = "C_") -> dict:
    """C is genes x types. PCC overall (log1p) and per type."""
    genes = C_true.index.intersection(C_est.index)
    types = [c for c in C_true.columns if c in C_est.columns]
    if len(genes) == 0 or not types:
        return {}
    t = np.log1p(C_true.loc[genes, types].clip(lower=0))
    e = np.log1p(C_est.loc[genes, types].clip(lower=0))
    out = {f"{prefix}pcc": pcc(t.values, e.values), f"{prefix}rmse": rmse(t.values, e.values)}
    for ct in types:
        out[f"{prefix}pcc[{ct}]"] = pcc(t[ct], e[ct])
    return out


def abundance_bins(P_true: pd.DataFrame, P_est: pd.DataFrame,
                   bins=(0, 0.005, 0.01, 0.02, 0.05, 0.1, 1.0001)) -> pd.DataFrame:
    """Bias, abs error and false-zero rate grouped by true abundance."""
    t, e = align(P_true, P_est)
    df = pd.DataFrame({"true": t.values.ravel(), "est": e.values.ravel()})
    df["bin"] = pd.cut(df.true, bins=list(bins), right=False)
    g = df.groupby("bin", observed=True)
    return pd.DataFrame({
        "n": g.size(),
        "bias": g.apply(lambda x: (x.est - x.true).mean(), include_groups=False),
        "abs_err": g.apply(lambda x: (x.est - x.true).abs().mean(), include_groups=False),
        "rel_err": g.apply(lambda x: ((x.est - x.true).abs() / x.true.clip(lower=1e-9)).mean(),
                           include_groups=False),
        "false_zero": g.apply(lambda x: ((x.est < 1e-4) & (x.true > 0)).mean(), include_groups=False),
    })
