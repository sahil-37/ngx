"""Robust / weighted / open-compartment solvers.

trimmed_nnls  FARDEEP-like: iteratively refit NNLS after removing outlier genes whose
              robust residual |r - med(r)| / MAD exceeds `k`. Protects against a minority
              of batch-distorted genes.
wnnls         DWLS-like: weights w_g = 1 / (C p)_g^2 (relative error), dampened so that
              max(w)/min(w) <= damp, iterated to convergence. Gives rare-type markers,
              which have low absolute expression, comparable influence.
music_lite    MuSiC-like: w_g = 1 / (s2_res + sum_k p_k^2 var_gk) with var_gk the
              cross-subject variance of type-k means; down-weights genes that are
              unstable across individuals.
epic_open     EPIC-like: NNLS on a shared absolute scale WITHOUT sum-to-one; the deficit
              1 - sum(p) is reported as an 'other' (uncharacterised) compartment.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import nnls as _nnls

from ngx.core.factorize import EPS, nnls_matrix


def trimmed_nnls(X, C, k: float = 3.0, max_iter: int = 20, min_keep: float = 0.5, **_):
    g, n = X.shape
    P = np.zeros((C.shape[1], n))
    kept_frac = np.zeros(n)
    for j in range(n):
        x = X[:, j]
        keep = np.ones(g, dtype=bool)
        p = _nnls(C, x, maxiter=50 * C.shape[1])[0]
        for _ in range(max_iter):
            r = x - C @ p
            med = np.median(r[keep])
            mad = 1.4826 * np.median(np.abs(r[keep] - med)) + EPS
            new_keep = np.abs(r - med) / mad <= k
            if new_keep.sum() < min_keep * g:
                break
            if np.array_equal(new_keep, keep):
                break
            keep = new_keep
            p = _nnls(C[keep], x[keep], maxiter=50 * C.shape[1])[0]
        P[:, j] = p
        kept_frac[j] = keep.mean()
    return P, {"kept_gene_frac_mean": float(kept_frac.mean())}


def _dampen(w, damp):
    w = w / (np.min(w[w > 0]) if np.any(w > 0) else 1.0)
    return np.clip(w, 1.0, damp)


def wnnls(X, C, damp: float = 64.0, max_iter: int = 50, tol: float = 1e-4, **_):
    P = nnls_matrix(C, X)
    n_it = np.zeros(X.shape[1], dtype=int)
    for j in range(X.shape[1]):
        p = P[:, j]
        for it in range(1, max_iter + 1):
            fit = C @ p
            w = 1.0 / np.maximum(fit, np.percentile(fit[fit > 0], 1) if np.any(fit > 0) else 1.0) ** 2
            w = _dampen(w, damp)
            sw = np.sqrt(w)
            p_new = _nnls(C * sw[:, None], X[:, j] * sw, maxiter=50 * C.shape[1])[0]
            denom = np.abs(p).sum() + EPS
            done = np.abs(p_new - p).sum() / denom < tol
            p = p_new
            if done:
                break
        P[:, j] = p
        n_it[j] = it
    return P, {"damp": damp, "iters_mean": float(n_it.mean())}


def music_lite(X, C, var=None, max_iter: int = 50, tol: float = 1e-4, **kw):
    if var is None:
        P, info = wnnls(X, C, **kw)
        info["fallback"] = "wnnls (no multi-subject variance in reference)"
        return P, info
    var = np.asarray(var, float)
    P = nnls_matrix(C, X)
    for j in range(X.shape[1]):
        p = P[:, j]
        for _ in range(max_iter):
            s = p.sum() + EPS
            pn = p / s
            r = X[:, j] - C @ p
            s2 = np.var(r)
            w = 1.0 / (s2 + (var * (pn ** 2)[None, :]).sum(axis=1) * s ** 2 + EPS)
            w = w / np.median(w)
            sw = np.sqrt(w)
            p_new = _nnls(C * sw[:, None], X[:, j] * sw, maxiter=50 * C.shape[1])[0]
            done = np.abs(p_new - p).sum() / (np.abs(p).sum() + EPS) < tol
            p = p_new
            if done:
                break
        P[:, j] = p
    return P, {}


def epic_open(X, C, X_total=None, C_total=None, **_):
    """Fractions on an absolute scale. X_total (n,) and C_total (k,) are library totals over
    ALL genes (before marker restriction) so that sum(p) < 1 when unknown cells are present."""
    if X_total is None or C_total is None:
        raise ValueError("epic_open needs X_total and C_total (set by the registry)")
    Xa = X / np.asarray(X_total)[None, :]
    Ca = C / np.asarray(C_total)[None, :]
    M = nnls_matrix(Ca, Xa)                       # mRNA fractions of known types
    tot = M.sum(axis=0)
    over = tot > 1
    M[:, over] = M[:, over] / tot[over]
    m_other = np.clip(1 - M.sum(axis=0), 0, 1)
    # mRNA fractions -> cell fractions: divide by per-cell mRNA content (C_total); the
    # unknown compartment is assumed to have the average content of the known types.
    T = np.asarray(C_total, float)
    F = np.vstack([M / T[:, None], m_other[None, :] / T.mean()])
    F = F / np.maximum(F.sum(axis=0, keepdims=True), EPS)
    return F, {"extra_types": ["other"], "open": True,
               "other_mean": float(F[-1].mean()), "mrna_other_mean": float(m_other.mean())}
