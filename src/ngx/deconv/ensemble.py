"""Multi-reference ensembles (Challenge 1 mitigation).

Run the same method against several references and combine the proportion matrices:
  mean      : plain average over references
  weighted  : per-sample weights proportional to 1 / relative reconstruction residual, so a
              reference that explains a given bulk sample poorly gets less say for that sample
Only cell types present in every reference are combined (after optional aggregation).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from ngx.deconv.registry import DeconvResult


def combine(results: list[DeconvResult], how: str = "mean",
            types: list[str] | None = None) -> pd.DataFrame:
    if not results:
        raise ValueError("no results to combine")
    if types is None:
        types = [t for t in results[0].P.index if all(t in r.P.index for r in results[1:])]
    samples = list(results[0].P.columns)
    Ps = []
    for r in results:
        sub = r.P.reindex(types).fillna(0)[samples]
        Ps.append((sub / sub.sum(axis=0).replace(0, 1)).to_numpy())
    Ps = np.stack(Ps)                                   # R x k x n
    if how == "mean":
        out = Ps.mean(axis=0)
    elif how == "weighted":
        res = np.stack([np.asarray(r.info.get("rel_resid"), float) for r in results])  # R x n
        w = 1.0 / np.maximum(res, 1e-6)
        w = w / w.sum(axis=0, keepdims=True)
        out = np.einsum("rn,rkn->kn", w, Ps)
    else:
        raise ValueError(how)
    out = out / out.sum(axis=0, keepdims=True)
    return pd.DataFrame(out, index=types, columns=samples)
