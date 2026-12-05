"""Marker-gene selection modes.

  all      : every gene expressed in the reference
  de       : Wilcoxon DE on log1p-CPM cells, log2FC >= 1 and BH-adjusted p < 0.1 (paper)
  topn     : top-N genes per type by log2 fold change vs the mean of other types
  digital  : zero-background markers, ~0 in every other type, ranked by specificity
  profile  : fold-change markers from mean profiles only (no cells, e.g. LM22, pure arrays)
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def union(markers: dict[str, list[str]]) -> list[str]:
    seen, out = set(), []
    for genes in markers.values():
        for g in genes:
            if g not in seen:
                seen.add(g)
                out.append(g)
    return out


def _subsample(adata, max_cells_per_type: int, seed: int):
    if max_cells_per_type is None:
        return adata
    rng = np.random.default_rng(seed)
    idx = []
    for _, rows in adata.obs.groupby("cellType", observed=True).indices.items():
        idx.extend(rng.choice(rows, size=min(len(rows), max_cells_per_type), replace=False))
    return adata[np.sort(np.array(idx))]


def de_markers(adata, lfc: float = 1.0, padj: float = 0.1, max_per_type: int | None = 200,
               max_cells_per_type: int | None = 500, seed: int = 0) -> dict[str, list[str]]:
    """Paper markers: Wilcoxon on log1p-CPM, log2FC >= lfc and BH p < padj."""
    import scanpy as sc

    from ngx.scrna.normalize import cpm, detect_scale, to_linear

    a = _subsample(adata, max_cells_per_type, seed).copy()
    scale = detect_scale(a.X, axis_sum=1)
    a.X = to_linear(a.X, scale)
    if scale == "counts":
        a.X = cpm(a.X, axis_sum=1)
    sc.pp.log1p(a)
    sc.tl.rank_genes_groups(a, "cellType", method="wilcoxon", corr_method="benjamini-hochberg",
                            pts=False, tie_correct=False)
    out = {}
    for ct in a.obs.cellType.cat.categories if hasattr(a.obs.cellType, "cat") else sorted(a.obs.cellType.unique()):
        df = sc.get.rank_genes_groups_df(a, group=ct)
        df = df[(df.logfoldchanges >= lfc) & (df.pvals_adj < padj)]
        df = df.sort_values("logfoldchanges", ascending=False)
        genes = df.names.astype(str).tolist()
        out[ct] = genes[:max_per_type] if max_per_type else genes
    return out


def profile_markers(C: pd.DataFrame, lfc: float = 1.0, top_n: int | None = 100,
                    min_expr: float = 1.0) -> dict[str, list[str]]:
    """Fold-change markers from mean profiles: log2((c_t+1)/(mean others+1)) >= lfc."""
    L = np.log2(C.clip(lower=0) + 1)
    out = {}
    for ct in C.columns:
        others = L.drop(columns=ct)
        fc = L[ct] - others.max(axis=1)   # vs the closest other type: stringent
        ok = (fc >= lfc) & (C[ct] >= min_expr)
        genes = fc[ok].sort_values(ascending=False).index.tolist()
        out[ct] = genes[:top_n] if top_n else genes
    return out


def topn_markers(C: pd.DataFrame, n: int = 50) -> dict[str, list[str]]:
    """Top-n genes per type by log2FC vs the mean of other types (no significance filter)."""
    L = np.log2(C.clip(lower=0) + 1)
    out = {}
    for ct in C.columns:
        fc = L[ct] - L.drop(columns=ct).mean(axis=1)
        out[ct] = fc.sort_values(ascending=False).index[:n].tolist()
    return out


def digital_markers(C: pd.DataFrame, frac_expr: pd.DataFrame | None = None,
                    bg_rel: float = 0.02, bg_frac: float = 0.05, min_expr: float = 1.0,
                    top_n: int | None = 50) -> dict[str, list[str]]:
    """Zero-background markers.

    A gene is a digital marker of type t if, in every other type, its mean expression is
    below bg_rel * expression in t and (when frac_expr is given) fewer than bg_frac of the
    cells express it. Ranked by specificity c_t / sum(c).
    """
    out = {}
    tot = C.sum(axis=1).replace(0, np.nan)
    for ct in C.columns:
        others = C.drop(columns=ct)
        ok = (C[ct] >= min_expr) & (others.max(axis=1) <= bg_rel * C[ct])
        if frac_expr is not None:
            ok &= frac_expr.drop(columns=ct).max(axis=1).reindex(C.index).fillna(1) <= bg_frac
        spec = (C[ct] / tot)[ok].sort_values(ascending=False)
        genes = spec.index.tolist()
        out[ct] = genes[:top_n] if top_n else genes
    return out


def expressed_genes(C: pd.DataFrame, min_expr: float = 1.0) -> list[str]:
    return C.index[(C.max(axis=1) >= min_expr)].tolist()


def select(mode: str, ref, **kw) -> dict[str, list[str]]:
    """Dispatch on mode. `ref` is a deconv.reference.Reference."""
    mode = mode.lower()
    if mode == "all":
        return {"all": expressed_genes(ref.C, kw.get("min_expr", 1.0))}
    if mode == "de":
        if ref.cells is not None:
            return de_markers(ref.cells, lfc=kw.get("lfc", 1.0), padj=kw.get("padj", 0.1),
                              max_per_type=kw.get("max_per_type", 200),
                              max_cells_per_type=kw.get("max_cells_per_type", 500),
                              seed=kw.get("seed", 0))
        return profile_markers(ref.C, lfc=kw.get("lfc", 1.0), top_n=kw.get("max_per_type", 200))
    if mode == "topn":
        return topn_markers(ref.C, n=kw.get("n", 50))
    if mode == "digital":
        return digital_markers(ref.C, ref.frac_expr, bg_rel=kw.get("bg_rel", 0.02),
                               bg_frac=kw.get("bg_frac", 0.05), top_n=kw.get("max_per_type", 50))
    if mode == "profile":
        return profile_markers(ref.C, lfc=kw.get("lfc", 1.0), top_n=kw.get("max_per_type", 100))
    if mode == "given":
        return kw["markers"]
    raise ValueError(f"unknown marker mode {mode!r}")
