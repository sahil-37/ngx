"""Reference profiles for deconvolution."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ngx.scrna.normalize import detect_scale
from ngx.scrna.pseudobulk import type_means


@dataclass
class Reference:
    C: pd.DataFrame                       # genes x types, mean expression
    name: str = "ref"
    cells: object | None = None           # AnnData of reference cells (for DE markers)
    var: pd.DataFrame | None = None       # genes x types, cross-subject variance of type means
    frac_expr: pd.DataFrame | None = None # genes x types, fraction of cells expressing
    scale: str = "normalized"

    @property
    def types(self) -> list[str]:
        return list(self.C.columns)

    def subset_types(self, types: list[str]) -> "Reference":
        keep = [t for t in self.C.columns if t in types]
        cells = None
        if self.cells is not None:
            cells = self.cells[self.cells.obs.cellType.isin(keep)].copy()
        return Reference(
            C=self.C[keep], name=self.name, cells=cells,
            var=None if self.var is None else self.var[keep],
            frac_expr=None if self.frac_expr is None else self.frac_expr[keep],
            scale=self.scale,
        )


def _frac_expr(adata) -> pd.DataFrame:
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    out = {}
    for ct in sorted(adata.obs.cellType.unique()):
        m = adata.obs.cellType.values == ct
        out[ct] = np.asarray((X[m] > 0).mean(axis=0)).ravel()
    return pd.DataFrame(out, index=adata.var_names)


def _subject_var(adata, min_subjects: int = 2) -> pd.DataFrame | None:
    """Cross-subject variance of each type's mean (MuSiC). None if < 2 subjects."""
    obs = adata.obs
    if obs.sampleID.nunique() < min_subjects:
        return None
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    out = {}
    for ct in sorted(obs.cellType.unique()):
        means = []
        for sid in obs.sampleID.unique():
            m = (obs.cellType.values == ct) & (obs.sampleID.values == sid)
            if m.sum() >= 3:
                means.append(np.asarray(X[m].mean(axis=0)).ravel())
        out[ct] = np.var(np.vstack(means), axis=0, ddof=1) if len(means) >= min_subjects else np.nan
    df = pd.DataFrame(out, index=adata.var_names)
    if df.isna().all().all():
        return None
    return df.apply(lambda c: c.fillna(c.median()) if c.notna().any() else c.fillna(0))


def from_cells(adata, name: str = "sc", keep_cells: bool = True) -> Reference:
    return Reference(
        C=type_means(adata), name=name, cells=adata if keep_cells else None,
        var=_subject_var(adata), frac_expr=_frac_expr(adata),
        scale=detect_scale(adata.X, axis_sum=1),
    )


def from_profiles(C: pd.DataFrame, name: str = "profiles") -> Reference:
    return Reference(C=C.astype(float), name=name, scale=detect_scale(C.values))


def from_pure(pure: pd.DataFrame, labels: pd.Series, name: str = "pure") -> Reference:
    """Treat purified bulk samples as 'cells' (paper: 100% purified samples = training set)."""
    import anndata as ad

    obs = pd.DataFrame({"cellType": labels.values, "sampleID": labels.index.astype(str)},
                       index=pure.columns.astype(str))
    a = ad.AnnData(X=sp.csr_matrix(pure.T.values.astype(np.float32)), obs=obs,
                   var=pd.DataFrame(index=pure.index.astype(str)))
    r = from_cells(a, name=name)
    r.var = None  # one replicate per sample; subject variance is not meaningful here
    return r
