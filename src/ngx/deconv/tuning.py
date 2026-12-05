"""DSSC regularisation tuning by 5-fold masked-entry cross-validation (paper, after Elyanow 2020).

20% of the entries of X are hidden per fold; DSSC is fit with an observation mask W and scored
on the hidden entries.

criterion
  masked_rmse (default) : RMSE between hidden X and (CP) on hidden entries, for DSSC2 and DSSC3.
  ref_pcc (paper DSSC3) : PCC between inferred C and the reference on genes with hidden
                          entries. Note: this criterion rewards large lc by construction, so it
                          cannot reveal when a reference should be trusted less; the
                          challenge suite therefore uses masked_rmse.
"""
from __future__ import annotations

import itertools

import numpy as np

from ngx.core.metrics import pcc
from ngx.deconv.dssc import dssc

DEFAULT_GRID = {"l1": [0, 0.001, 0.01, 0.1, 1, 10], "l2": [0, 0.001, 0.01, 0.1, 1, 10],
                "lc": [0, 1, 10, 100, 1000, 10000]}
SMALL_GRID = {"l1": [0, 0.01, 1], "l2": [0, 0.01, 1], "lc": [0, 1, 100, 10000]}


def masked_folds(shape, n_folds: int = 5, seed: int = 0):
    rng = np.random.default_rng(seed)
    fold = rng.integers(0, n_folds, size=shape)
    return [fold == f for f in range(n_folds)]


def tune_dssc(X: np.ndarray, rho: np.ndarray, grid: dict | None = None, n_folds: int = 5,
              criterion: str = "masked_rmse", max_samples: int | None = 150,
              max_iter: int = 500, tol: float = 1e-5, seed: int = 0, init: str = "reference",
              unknown: bool = False) -> dict:
    """Grid search. Returns {'best': {...}, 'table': [...]}"""
    grid = grid or SMALL_GRID
    rng = np.random.default_rng(seed)
    if max_samples and X.shape[1] > max_samples:
        X = X[:, np.sort(rng.choice(X.shape[1], max_samples, replace=False))]
    folds = masked_folds(X.shape, n_folds, seed)
    table = []
    for l1, l2, lc in itertools.product(grid["l1"], grid["l2"], grid["lc"]):
        scores = []
        for hide in folds:
            W = (~hide).astype(float)
            r = dssc(X, rho, l1=l1, l2=l2, lc=lc, W=W, init=init, unknown=unknown,
                     max_iter=max_iter, tol=tol, seed=seed)
            # reconstruct on the input scale using unnormalised P
            P_un = r.P * r.info["P_unnormalised_sum"][None, :]
            recon = (r.C / r.info["scale_c"]) @ P_un * r.info["scale_c"] * r.info["scale_s"]
            if criterion == "masked_rmse":
                d = (X - recon)[hide]
                scores.append(float(np.sqrt(np.mean(d ** 2)) / (np.std(X[hide]) + 1e-12)))
            else:
                genes = hide.any(axis=1)
                scores.append(-pcc(r.C[genes, : rho.shape[1]], rho[genes]))
        table.append({"l1": l1, "l2": l2, "lc": lc, "score": float(np.mean(scores)),
                      "score_sd": float(np.std(scores))})
    best = min(table, key=lambda t: t["score"])
    return {"best": {k: best[k] for k in ("l1", "l2", "lc")}, "best_score": best["score"],
            "criterion": criterion, "table": table}
