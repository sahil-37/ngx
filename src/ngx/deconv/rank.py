"""Estimate the number of cell types k from the bulk SVD spectrum (Challenge 6 mitigation).

Rows (genes) are scaled to unit RMS first; row scaling preserves the rank of X = C P while
evening out heteroscedastic noise across genes.

elbow         : largest gap in log singular values among the leading components (default)
gavish_donoho : optimal hard threshold tau = omega(beta) * median(s) (Gavish & Donoho 2014);
                assumes i.i.d. noise
cumvar        : smallest k whose cumulative energy >= `thresh`
"""
from __future__ import annotations

import numpy as np


def _spectrum(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, float)
    rms = np.sqrt(np.mean(X ** 2, axis=1, keepdims=True))
    rms[rms == 0] = 1
    return np.linalg.svd(X / rms, compute_uv=False)


def gavish_donoho(s: np.ndarray, shape: tuple[int, int]) -> int:
    m, n = sorted(shape)
    beta = m / n
    omega = 0.56 * beta ** 3 - 0.95 * beta ** 2 + 1.82 * beta + 1.43
    tau = omega * np.median(s)
    return int(max(1, (s > tau).sum()))


def elbow(s: np.ndarray, k_max: int = 30) -> int:
    ls = np.log(s[: k_max + 1] + 1e-12)
    gaps = ls[:-1] - ls[1:]
    return int(np.argmax(gaps[1:]) + 2) if len(gaps) > 1 else 1   # skip the mean component gap


def cumvar(s: np.ndarray, thresh: float = 0.99) -> int:
    e = np.cumsum(s ** 2) / np.sum(s ** 2)
    return int(np.searchsorted(e, thresh) + 1)


def estimate_k(X: np.ndarray, method: str = "elbow", **kw) -> dict:
    """Default 'elbow'. Gavish-Donoho assumes i.i.d. noise; pseudo-bulk noise comes from cell
    sampling (heteroscedastic, structured) and GD returned k=93 for a true k=7 at n=300 on
    Segerstolpe, while the elbow returned 7. (This default was chosen after that observation;
    the C6 report lists the hit rate of all three estimators.)"""
    s = _spectrum(X)
    est = {
        "gavish_donoho": gavish_donoho(s, X.shape),
        "elbow": elbow(s, kw.get("k_max", 30)),
        "cumvar": cumvar(s, kw.get("thresh", 0.99)),
    }
    return {"k": est[method], "method": method, "all": est,
            "singular_values": s[:50].tolist()}
