"""Helpers shared by the challenge modules."""
from __future__ import annotations

import time
import warnings

import numpy as np
import pandas as pd

from ngx.challenges.base import Arm, Record, run_arm
from ngx.deconv import hierarchy


def evaluate_arm(arm: Arm, unit: dict, X, ref, markers, Pt: pd.DataFrame,
                 eval_map: dict | None = None, eval_types: list[str] | None = None,
                 extras_fn=None, **override) -> Record:
    """Run one arm and map its estimate into the evaluation space of Pt."""
    t0 = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = run_arm(arm, X, ref, markers, **override)
    except Exception as e:  # recorded, not fatal: one failing arm must not sink the suite
        rec = Record(unit=unit, arm=arm.name, role=arm.role, seconds=time.time() - t0)
        rec.error = repr(e)[:300]
        return rec
    P = res.P
    if eval_map:
        P = hierarchy.aggregate(P, eval_map, other="other", renormalise=False)
    types = eval_types or list(Pt.index)
    Pe = hierarchy.restrict(P, types)
    Pt_ = hierarchy.restrict(Pt, types)
    extras = extras_fn(res) if extras_fn else {}
    rec = Record(unit=unit, arm=arm.name, role=arm.role, Pt=Pt_, Pe=Pe[Pt_.columns], extras=extras,
                 seconds=time.time() - t0)
    rec.raw = res      # kept in memory for challenge-specific post-processing
    return rec


def take_samples(X: pd.DataFrame, P: pd.DataFrame, n: int | None, seed: int = 0):
    if n is None or X.shape[1] <= n:
        return X, P
    rng = np.random.default_rng(seed)
    cols = sorted(rng.choice(X.shape[1], n, replace=False))
    return X.iloc[:, cols], P.iloc[:, cols]


def lognormal_noise(C: pd.DataFrame, sigma: float, seed: int = 0) -> pd.DataFrame:
    """Multiplicative per-entry noise with unit mean."""
    if sigma <= 0:
        return C
    rng = np.random.default_rng(seed)
    f = np.exp(sigma * rng.standard_normal(C.shape) - sigma ** 2 / 2)
    return C * f


def top_expressed(C: pd.DataFrame, n: int = 2000) -> list[str]:
    return C.max(axis=1).sort_values(ascending=False).index[:n].tolist()


def sample_scatter(Pt: pd.DataFrame, Pe: pd.DataFrame, max_points: int = 600) -> dict:
    """Plot-ready true-vs-estimated scatter (subsampled)."""
    t = Pt.stack()
    e = Pe.reindex_like(Pt).stack()
    df = pd.DataFrame({"true": t, "est": e}).reset_index()
    df.columns = ["type", "sample", "true", "est"]
    if len(df) > max_points:
        df = df.sample(max_points, random_state=0)
    return {"type": df["type"].tolist(), "true": df["true"].round(5).tolist(),
            "est": df["est"].round(5).tolist()}
