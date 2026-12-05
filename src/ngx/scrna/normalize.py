"""Scale detection and normalisation (shared by scRNA references and bulk matrices)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _values(M) -> np.ndarray:
    if sp.issparse(M):
        return M.data
    return np.asarray(M, float).ravel()


def detect_scale(M, axis_sum: int = 0) -> str:
    """Classify a non-negative matrix as 'log', 'counts', 'cpm' or 'normalized'.

    axis_sum: axis along which library sizes are summed (0 -> columns are samples).
    """
    v = _values(M)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return "normalized"
    sample = v[: min(v.size, 200_000)]
    vmax = float(sample.max())
    integer = bool(np.allclose(sample % 1, 0))
    if integer:
        return "counts"
    if vmax <= 30:
        return "log"
    sums = np.asarray(M.sum(axis=axis_sum)).ravel()
    sums = sums[sums > 0]
    if sums.size and np.median(np.abs(sums / 1e6 - 1)) < 0.05:
        return "cpm"
    return "normalized"


def unlog(M, base: float = 2.0):
    """Invert log(x + 1)."""
    if sp.issparse(M):
        M = M.copy()
        M.data = np.power(base, M.data) - 1
        return M
    return np.power(base, M) - 1


def cpm(M, axis_sum: int = 0):
    """Counts per million along axis_sum (0 -> columns are samples)."""
    if isinstance(M, pd.DataFrame):
        s = M.sum(axis=axis_sum).replace(0, 1)
        return M.div(s, axis=1 - axis_sum) * 1e6
    if sp.issparse(M):
        s = np.asarray(M.sum(axis=axis_sum)).ravel()
        s[s == 0] = 1
        d = sp.diags(1e6 / s)
        return (M @ d) if axis_sum == 0 else (d @ M)
    M = np.asarray(M, float)
    s = M.sum(axis=axis_sum, keepdims=True)
    s[s == 0] = 1
    return M / s * 1e6


def to_linear(M, scale: str | None = None, log_base: float = 2.0):
    """Bring a matrix to linear (non-log) scale without re-normalising normalised data."""
    scale = scale or detect_scale(M)
    if scale == "log":
        if isinstance(M, pd.DataFrame):
            return pd.DataFrame(unlog(M.values, log_base), index=M.index, columns=M.columns)
        return unlog(M, log_base)
    return M
