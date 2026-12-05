"""Shared constrained-factorisation primitives.

Used by bulk RNA deconvolution (X = C P) and, in phase 2, pooled-DNA decoding (VAF = A G).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import linear_sum_assignment, nnls

EPS = 1e-12


def normalize_cols(P: np.ndarray) -> np.ndarray:
    """Clip to >= 0 and scale every column to sum 1 (uniform if a column is all zero)."""
    P = np.clip(np.asarray(P, float), 0, None)
    s = P.sum(axis=0, keepdims=True)
    k = P.shape[0]
    out = np.where(s > 0, P / np.where(s > 0, s, 1), 1.0 / k)
    return out


def nnls_matrix(C: np.ndarray, X: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """Solve min ||sqrt(w) * (x_j - C p_j)||, p_j >= 0 for every column of X.

    weights: None, (g,) shared gene weights, or (g, n) per-sample gene weights.
    """
    C = np.asarray(C, float)
    X = np.asarray(X, float)
    g, n = X.shape
    k = C.shape[1]
    P = np.zeros((k, n))
    if weights is None or np.ndim(weights) == 1:
        sw = None if weights is None else np.sqrt(np.asarray(weights, float))[:, None]
        A = C if sw is None else C * sw
        for j in range(n):
            b = X[:, j] if sw is None else X[:, j] * sw[:, 0]
            P[:, j] = nnls(A, b, maxiter=50 * k)[0]
    else:
        sw = np.sqrt(np.asarray(weights, float))
        for j in range(n):
            P[:, j] = nnls(C * sw[:, [j]], X[:, j] * sw[:, j], maxiter=50 * k)[0]
    return P


def hungarian_match(C_est: np.ndarray, C_ref: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Columns of C_est assigned to columns of C_ref by maximising Pearson correlation.

    Returns (perm, corr) where C_est[:, perm[j]] is matched to C_ref[:, j] and corr is the
    k_est x k_ref correlation matrix. Requires k_est >= k_ref.
    """
    A = np.asarray(C_est, float)
    B = np.asarray(C_ref, float)
    Az = (A - A.mean(0)) / (A.std(0) + EPS)
    Bz = (B - B.mean(0)) / (B.std(0) + EPS)
    corr = Az.T @ Bz / A.shape[0]
    rows, cols = linear_sum_assignment(-corr)
    perm = np.empty(B.shape[1], dtype=int)
    perm[cols] = rows
    return perm, corr


def nmf_mu(X: np.ndarray, k: int, W: np.ndarray | None = None, max_iter: int = 2000,
           tol: float = 1e-6, seed: int = 0, C0=None, P0=None) -> tuple[np.ndarray, np.ndarray, int]:
    """Lee-Seung multiplicative-update NMF, X ~ C P, with optional observation mask W."""
    rng = np.random.default_rng(seed)
    X = np.asarray(X, float)
    g, n = X.shape
    scale = np.sqrt(max(X.mean(), EPS) / k)
    C = rng.uniform(0.5, 1.5, (g, k)) * scale if C0 is None else np.array(C0, float) + EPS
    P = rng.uniform(0.5, 1.5, (k, n)) * scale if P0 is None else np.array(P0, float) + EPS
    WX = X if W is None else W * X
    it = 0
    for it in range(1, max_iter + 1):
        CP = C @ P
        WCP = CP if W is None else W * CP
        C_new = C * (WX @ P.T) / (WCP @ P.T + EPS)
        CP = C_new @ P
        WCP = CP if W is None else W * CP
        P_new = P * (C_new.T @ WX) / (C_new.T @ WCP + EPS)
        dc = np.linalg.norm(C_new - C) ** 2 / (np.linalg.norm(C) ** 2 + EPS)
        dp = np.linalg.norm(P_new - P) ** 2 / (np.linalg.norm(P) ** 2 + EPS)
        C, P = C_new, P_new
        if dc < tol and dp < tol:
            break
    return C, P, it
