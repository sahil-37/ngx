"""One interface for every deconvolution method.

    res = deconvolve("dssc3", X_df, ref, markers=markers, scaling="common", l1=0.01, ...)
    res.P  -> DataFrame types x samples (columns sum to 1)
    res.C  -> DataFrame genes x types (methods that estimate C), else None
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ngx.core.factorize import normalize_cols
from ngx.deconv import baselines, refree, robust
from ngx.deconv.dssc import dssc
from ngx.deconv.reference import Reference
from ngx.deconv.scaling import harmonise
from ngx.scrna.markers import union


@dataclass
class DeconvResult:
    method: str
    P: pd.DataFrame
    C: pd.DataFrame | None = None
    info: dict = field(default_factory=dict)


@dataclass
class Prepared:
    X: np.ndarray
    C: np.ndarray
    genes: list[str]
    types: list[str]
    samples: list[str]
    X_total: np.ndarray
    C_total: np.ndarray
    var: np.ndarray | None
    info: dict


def prepare(X: pd.DataFrame, ref: Reference, genes=None, scaling: str = "common") -> Prepared:
    shared = ref.C.index.intersection(X.index)
    shared = shared[~shared.duplicated()]
    if len(shared) == 0:
        raise ValueError("no genes shared between bulk and reference")
    Xs = X.loc[shared]
    Xs = Xs.loc[:, ~Xs.columns.duplicated()]
    Cs = ref.C.loc[shared]
    Xh, Ch, f, info = harmonise(Xs, Cs, scaling)
    X_total = Xh.sum(axis=0).to_numpy(float)
    C_total = Ch.sum(axis=0).to_numpy(float)
    if genes is not None:
        if isinstance(genes, dict):
            genes = union(genes)
        g = [x for x in genes if x in Xh.index]
        seen = set()
        g = [x for x in g if not (x in seen or seen.add(x))]
        if len(g) < len(ref.types):
            raise ValueError(f"only {len(g)} marker genes shared with bulk")
        Xh, Ch = Xh.loc[g], Ch.loc[g]
    # drop genes that are zero everywhere in the reference (no information, break weights)
    nz = (Ch.to_numpy() > 0).any(axis=1)
    Xh, Ch = Xh[nz], Ch[nz]
    var = None
    if ref.var is not None:
        var = (ref.var.reindex(Ch.index).fillna(0) * f ** 2)[Ch.columns].to_numpy(float)
    info.update({"n_genes": int(Ch.shape[0]), "n_shared": int(len(shared))})
    return Prepared(X=Xh.to_numpy(float), C=Ch.to_numpy(float), genes=list(Ch.index),
                    types=list(Ch.columns), samples=list(Xh.columns), X_total=X_total,
                    C_total=C_total, var=var, info=info)


FIXED = {
    "ols": baselines.ols, "nnls": baselines.nnls, "ridge": baselines.ridge,
    "lasso": baselines.lasso, "elasticnet": baselines.elasticnet, "nusvr": baselines.nusvr,
    "trimmed_nnls": robust.trimmed_nnls, "wnnls": robust.wnnls,
    "music_lite": robust.music_lite, "epic_open": robust.epic_open,
}
DSSC_VARIANTS = {
    # Defaults chosen from a small grid on intra:segerstolpe (tune per task with tuning.py).
    "dssc3": dict(init="reference", unknown=False, lc=100.0, l1=0.01, l2=0.0, tol=1e-8),
    "dssc2": dict(init="random", unknown=False, lc=0.0, l1=0.01, l2=0.0, tol=1e-8),
    "dssc_unknown": dict(init="reference", unknown=True, lc=100.0, l1=0.01, l2=0.0, tol=1e-8),
}
REFFREE = {"nmf": refree.nmf, "deconf": refree.deconf}

METHOD_DOCS = {
    "ols": "Least squares; negatives clipped, then renormalised to sum 1.",
    "nnls": "Non-negative least squares (exact p>=0); renormalised to sum 1.",
    "ridge": "Non-negative ridge (L2) – stabilises collinear reference columns.",
    "lasso": "Non-negative lasso (L1) – sparse proportions.",
    "elasticnet": "Non-negative elastic net (L1+L2).",
    "nusvr": "CIBERSORT-style linear nu-SVR on z-scored data; robust epsilon-insensitive loss.",
    "trimmed_nnls": "FARDEEP-like NNLS that iteratively drops outlier genes.",
    "wnnls": "DWLS-like weighted NNLS (relative-error weights, dampened).",
    "music_lite": "MuSiC-like weighted NNLS using cross-subject gene variance.",
    "epic_open": "EPIC-like: no sum-to-one; deficit reported as an 'other' compartment.",
    "dssc3": "DSSC with reference penalty (lc>0), reference init; C and P jointly updated.",
    "dssc2": "DSSC without reference penalty, random init; reference only for labels.",
    "dssc_unknown": "DSSC3 plus a free 'unknown' column absorbing missing cell types.",
    "nmf": "Reference-free multiplicative NMF; components labelled by Hungarian matching.",
    "deconf": "Reference-free alternating NNLS (deconf).",
}


def list_methods() -> dict[str, str]:
    return dict(METHOD_DOCS)


def deconvolve(method: str, X: pd.DataFrame, ref: Reference, markers=None,
               scaling: str = "common", consensus_seeds: int | None = None,
               k: int | None = None, **params) -> DeconvResult:
    method = method.lower()
    prep = prepare(X, ref, markers, scaling)
    info = {"prep": prep.info}
    C_est = None
    types = list(prep.types)

    if method in FIXED:
        extra = {}
        if method == "epic_open":
            extra = {"X_total": prep.X_total, "C_total": prep.C_total}
        if method == "music_lite":
            extra = {"var": prep.var}
        P_raw, minfo = FIXED[method](prep.X, prep.C, **extra, **params)
        info.update(minfo)
        types = types + minfo.get("extra_types", [])
        P = P_raw if minfo.get("open") else normalize_cols(P_raw)
        resid = prep.X - prep.C @ P_raw[: len(prep.types)]
        info["rel_resid"] = (np.linalg.norm(resid, axis=0) /
                             (np.linalg.norm(prep.X, axis=0) + 1e-12)).tolist()

    elif method in DSSC_VARIANTS:
        kw = {**DSSC_VARIANTS[method], **params}
        r = dssc(prep.X, prep.C, ref_labels=types, **kw)
        P, C_est, types = r.P, r.C, r.labels
        info.update({"n_iter": r.n_iter, "rel_resid": r.info["rel_resid"].tolist(),
                     "params": {k_: kw[k_] for k_ in ("l1", "l2", "lc", "init", "unknown")},
                     "match_corr": r.info["match_corr"]})
        if r.objective:
            info["objective"] = r.objective

    elif method in REFFREE:
        # Fully reference-free fit; the reference is used only afterwards to name components.
        k_ = k or len(prep.types)
        solver = REFFREE[method]
        combine = params.pop("combine", "mean")
        if consensus_seeds:
            C_est, P, cinfo = refree.consensus(solver, prep.X, k_, seeds=range(consensus_seeds),
                                               combine=combine, C_anchor=None, **params)
            info.update(cinfo)
        else:
            C_est, P, minfo = solver(prep.X, k_, **params)
            info.update(minfo)
            P = normalize_cols(P)
        labels = _label_components(C_est, prep.C, types)
        C_est, P, types = _reorder(C_est, P, labels)
        info["k_used"] = k_
    else:
        raise ValueError(f"unknown method {method!r}; available: {sorted(METHOD_DOCS)}")

    P_df = pd.DataFrame(np.asarray(P), index=types, columns=prep.samples)
    C_df = None if C_est is None else pd.DataFrame(C_est, index=prep.genes, columns=types)
    return DeconvResult(method=method, P=P_df, C=C_df, info=info)


def _label_components(C_est: np.ndarray, C_ref: np.ndarray, ref_types: list[str]) -> list[str]:
    """Label k_est components by the reference: Hungarian when k_est >= k_ref (extras become
    unmatchedN); when k_est < k_ref each component takes its best-correlated distinct type."""
    k_est = C_est.shape[1]
    from scipy.optimize import linear_sum_assignment

    A = (C_est - C_est.mean(0)) / (C_est.std(0) + 1e-12)
    B = (C_ref - C_ref.mean(0)) / (C_ref.std(0) + 1e-12)
    corr = A.T @ B / A.shape[0]
    rows, cols = linear_sum_assignment(-corr)
    labels = [None] * k_est
    for r, c in zip(rows, cols):
        labels[r] = ref_types[c]
    n = 0
    for i in range(k_est):
        if labels[i] is None:
            labels[i] = f"unmatched{n}"
            n += 1
    return labels


def _reorder(C, P, labels):
    order = sorted(range(len(labels)), key=lambda i: (labels[i].startswith("unmatched"), labels[i]))
    return C[:, order], P[order], [labels[i] for i in order]
