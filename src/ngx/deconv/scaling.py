"""Put bulk X and reference C on a consistent scale (Challenge 2 mitigation).

common: un-log anything that is log-scaled; bulk -> per-sample CPM over the shared genes;
        reference -> ONE global factor (mean column sum 1e6). A single factor keeps the
        relative mRNA content of cell types, so renormalised P estimates cell fractions,
        not mRNA fractions. Already-normalised data is never re-normalised per column.
none:   use both matrices exactly as given (the baseline for scale-mismatch experiments).
"""
from __future__ import annotations

import pandas as pd

from ngx.scrna.normalize import detect_scale, to_linear


def harmonise(X: pd.DataFrame, C: pd.DataFrame, mode: str = "common",
              x_scale: str | None = None, c_scale: str | None = None):
    """Return (X', C', factor applied to C, info)."""
    info = {"mode": mode}
    if mode == "none":
        return X, C, 1.0, info
    if mode != "common":
        raise ValueError(f"unknown scaling mode {mode!r}")
    xs = x_scale or detect_scale(X.values)
    cs = c_scale or detect_scale(C.values)
    info.update({"x_scale": xs, "c_scale": cs})
    X = to_linear(X, xs)
    C = to_linear(C, cs)
    lib = X.sum(axis=0).replace(0, 1)
    X = X / lib * 1e6
    f = 1e6 / max(float(C.sum(axis=0).mean()), 1e-12)
    return X, C * f, f, info


# ---- stressors used by the batch-mismatch challenge ------------------------------------
def distort_reference(C: pd.DataFrame, how: str) -> pd.DataFrame:
    """Return C in a deliberately mismatched representation."""
    if how == "none":
        return C
    if how == "log":
        import numpy as np
        return np.log2(C.clip(lower=0) + 1)
    if how == "column_cpm":          # per-type CPM: destroys relative mRNA content
        return C / C.sum(axis=0) * 1e6
    if how == "double_norm":         # CPM, log, then CPM again of the log values
        import numpy as np
        L = np.log2(C / C.sum(axis=0) * 1e6 + 1)
        return L / L.sum(axis=0) * 1e6
    raise ValueError(how)
