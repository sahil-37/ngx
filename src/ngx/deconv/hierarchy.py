"""Fine -> parent lineage maps, for 'deconvolve fine, then aggregate' (Challenge 4)."""
from __future__ import annotations

import pandas as pd

# LM22 (CIBERSORT) subsets -> the 5 flow-cytometry PBMC types of the WholeBlood benchmark.
LM22_TO_PBMC5 = {
    "B.cells.naive": "B.cells", "B.cells.memory": "B.cells",
    "T.cells.CD8": "T.cells.CD8",
    "T.cells.CD4.naive": "T.cells.CD4", "T.cells.CD4.memory.resting": "T.cells.CD4",
    "T.cells.CD4.memory.activated": "T.cells.CD4", "T.cells.follicular.helper": "T.cells.CD4",
    "T.cells.regulatory.Tregs": "T.cells.CD4",
    "NK.cells.resting": "NK.cells", "NK.cells.activated": "NK.cells",
    "Monocytes": "Monocytes",
}

# PBMC scRNA reference types -> the 5 flow types (others become 'other')
PBMC_TO_PBMC5 = {"B.cells": "B.cells", "Monocytes": "Monocytes", "T.cells.CD4": "T.cells.CD4",
                 "T.cells.CD8": "T.cells.CD8", "NK.cells": "NK.cells"}

MAPS = {"lm22_to_pbmc5": LM22_TO_PBMC5, "pbmc_to_pbmc5": PBMC_TO_PBMC5}


def aggregate(P: pd.DataFrame, mapping: dict[str, str], other: str | None = "other",
              renormalise: bool = True) -> pd.DataFrame:
    """Sum fine-type rows of P (types x samples) into parents. Unmapped rows -> `other`
    (dropped if other is None)."""
    parent = [mapping.get(t, other) for t in P.index]
    df = P.copy()
    df["_parent"] = parent
    df = df[df._parent.notna()]
    out = df.groupby("_parent").sum()
    out.index.name = None
    if renormalise:
        out = out / out.sum(axis=0)
    return out


def restrict(P: pd.DataFrame, types: list[str]) -> pd.DataFrame:
    """Keep `types` and renormalise them to sum 1 (evaluation on a shared subset)."""
    sub = P.reindex(types).fillna(0)
    s = sub.sum(axis=0).replace(0, 1)
    return sub / s


def lm22_coarse_reference(C_lm22: pd.DataFrame) -> pd.DataFrame:
    """Coarse-direct alternative: average LM22 subset profiles within each parent."""
    m = {k: v for k, v in LM22_TO_PBMC5.items() if k in C_lm22.columns}
    df = C_lm22[list(m)].T
    df["_p"] = [m[c] for c in df.index]
    return df.groupby("_p").mean().T
