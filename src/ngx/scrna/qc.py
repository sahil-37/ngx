"""Light QC. The benchmark datasets are already filtered by their authors, so defaults are permissive."""
from __future__ import annotations

import numpy as np


def basic_qc(adata, min_genes: int = 0, min_cells: int = 3, min_cells_per_type: int = 4):
    """Drop rarely expressed genes, empty cells and cell types too small to split 1:1."""
    X = adata.X
    n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
    keep_cells = n_genes >= max(min_genes, 1)
    a = adata[keep_cells]
    n_cells = np.asarray((a.X > 0).sum(axis=0)).ravel()
    a = a[:, n_cells >= min_cells]
    vc = a.obs.cellType.value_counts()
    ok = vc[vc >= min_cells_per_type].index
    a = a[a.obs.cellType.isin(ok)].copy()
    a.uns["qc"] = {"cells": int(a.n_obs), "genes": int(a.n_vars),
                   "dropped_types": sorted(set(vc.index) - set(ok))}
    return a
