"""DSSC: deconvolution with sample-wise and gene-wise similarities (Wang et al., BMC Genomics 2024).

    min_{C,P>=0} ||W*(X - CP)||^2 + l1 ||Ss - P'P||^2 + l2 ||Sg - CC'||^2 + lc ||C - rho(Y)||^2

Multiplicative updates (paper Eq. 4-5, with an observation mask W for cross-validation):

    C <- C * (W*X P' + lc rho + 2 l2 Sg C) / (W*(CP) P' + lc C + 2 l2 C C' C)
    P <- P * (C' W*X + 2 l1 P Ss)          / (C' W*(CP) + 2 l1 P P' P)

Variants
  DSSC3          : reference-initialised, lc > 0
  DSSC2          : random init, lc = 0; reference used only to label components
  unknown=True   : one extra free column in C (lc = 0 on it) to absorb cell types that are
                   missing from the reference (extension used for Challenge 3)

Implementation notes beyond the paper
  * Scale harmonisation: X and rho are divided by a common factor so that rows of rho have
    unit median squared norm, and X is further rescaled so that NNLS proportions sum to ~1.
    This makes P'P and CC' commensurate with Ss, Sg (both in [0.5, 1]); the returned C is
    mapped back to the input scale.
  * C C' C is evaluated as C (C' C) and never forms a g x g product.
  * min_iter (default 0 = paper): with reference initialisation the relative-change stopping
    rule can fire after a few iterations, before C has adapted; min_iter forces adaptation.

"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ngx.core.factorize import EPS, hungarian_match, nnls_matrix, normalize_cols
from ngx.core.similarity import pearson_similarity


@dataclass
class DSSCResult:
    C: np.ndarray                 # g x k_out (input scale), columns matched to reference order
    P: np.ndarray                 # k_out x n, columns sum to 1
    labels: list[str]
    n_iter: int
    objective: list[float] = field(default_factory=list)
    info: dict = field(default_factory=dict)


def _objective(X, C, P, W, Ss, Sg, rho, l1, l2, lcv):
    R = X - C @ P
    if W is not None:
        R = W * R
    f = np.sum(R ** 2)
    if l1:
        f += l1 * np.sum((Ss - P.T @ P) ** 2)
    if l2:
        f += l2 * np.sum((Sg - C @ C.T) ** 2)
    if rho is not None and np.any(lcv):
        f += np.sum(lcv[None, :] * (C - rho) ** 2)
    return float(f)


def dssc(X: np.ndarray, rho: np.ndarray | None, k: int | None = None, *, l1: float = 0.0,
         l2: float = 0.0, lc: float = 0.0, init: str = "reference", unknown: bool = False,
         W: np.ndarray | None = None, Ss: np.ndarray | None = None, Sg: np.ndarray | None = None,
         max_iter: int = 3000, tol: float = 1e-5, seed: int = 0, track_objective: bool = False,
         ref_labels: list[str] | None = None, annotate: str = "auto",
         min_iter: int = 0) -> DSSCResult:
    """Run DSSC on X (g x n) with reference profile rho (g x k), both on the same gene set."""
    rng = np.random.default_rng(seed)
    X = np.asarray(X, float)
    g, n = X.shape
    if rho is not None:
        rho = np.asarray(rho, float)
        k_ref = rho.shape[1]
    else:
        if k is None:
            raise ValueError("k is required without a reference")
        k_ref = k
    k_tot = k_ref + (1 if unknown else 0)

    # ---- scale harmonisation -------------------------------------------------------
    base = rho if rho is not None else X
    c = np.sqrt(np.median(np.sum(base ** 2, axis=1)) + EPS)
    Xs = X / c
    rho_s = None if rho is None else rho / c
    if rho_s is not None:
        p0 = nnls_matrix(rho_s, Xs)
        s = float(np.median(p0.sum(axis=0)))
        s = s if s > 0 else 1.0
    else:
        s = 1.0
    Xs = Xs / s

    if Ss is None and l1 > 0:
        Ss = pearson_similarity(X, axis=1)
    if Sg is None and l2 > 0:
        Sg = pearson_similarity(X, axis=0)

    # ---- initialisation ---------------------------------------------------------------
    rho_full = None
    if rho_s is not None:
        rho_full = np.hstack([rho_s, np.zeros((g, k_tot - k_ref))])
    lcv = np.array([lc] * k_ref + [0.0] * (k_tot - k_ref))
    if init == "reference" and rho_s is not None:
        C = rho_full.copy()
        if unknown:
            # mean reference profile with jitter. (A residual-based start was tried and was
            # slightly worse on the C3 leave-one-out cases, so it is not used.)
            C[:, -1] = rho_s.mean(axis=1) * rng.uniform(0.5, 1.5, g)
        C += EPS
        P = nnls_matrix(C, Xs) + 1e-3
    else:
        scale = np.sqrt(max(Xs.mean(), EPS) / k_tot)
        C = rng.uniform(0.5, 1.5, (g, k_tot)) * scale
        P = rng.uniform(0.5, 1.5, (k_tot, n)) / k_tot
    WX = Xs if W is None else W * Xs
    lc_rho = None if rho_full is None else lcv[None, :] * rho_full

    obj = []
    it = 0
    for it in range(1, max_iter + 1):
        CP = C @ P
        WCP = CP if W is None else W * CP
        num = WX @ P.T
        den = WCP @ P.T
        if lc_rho is not None:
            num = num + lc_rho
            den = den + lcv[None, :] * C
        if l2:
            num = num + 2 * l2 * (Sg @ C)
            den = den + 2 * l2 * (C @ (C.T @ C))
        C_new = C * num / (den + EPS)

        CP = C_new @ P
        WCP = CP if W is None else W * CP
        num = C_new.T @ WX
        den = C_new.T @ WCP
        if l1:
            num = num + 2 * l1 * (P @ Ss)
            den = den + 2 * l1 * (P @ (P.T @ P))
        P_new = P * num / (den + EPS)

        dc = np.sum((C_new - C) ** 2) / (np.sum(C ** 2) + EPS)
        dp = np.sum((P_new - P) ** 2) / (np.sum(P ** 2) + EPS)
        C, P = C_new, P_new
        if track_objective:
            obj.append(_objective(Xs, C, P, W, Ss, Sg, rho_full, l1, l2, lcv))
        if dc < tol and dp < tol and it >= min_iter:
            break

    resid = Xs - C @ P
    if W is not None:
        resid = W * resid
    rel_resid = np.linalg.norm(resid, axis=0) / (np.linalg.norm(Xs, axis=0) + EPS)

    # ---- annotation: match components to reference columns ---------------------------
    # 'auto': reference-initialised components keep their identity (the paper re-matches by
    # correlation, which can swap columns once C adapts to a new batch); random-init runs
    # are matched by Hungarian assignment on PCC with the reference.
    if annotate == "auto":
        annotate = "identity" if (init == "reference" and rho is not None) else "hungarian"
    if rho is not None and annotate == "identity":
        order = list(range(k_tot))
        corr = None
        labels = list(ref_labels or [f"type{j}" for j in range(k_ref)]) + \
            (["unknown"] if unknown else [])
    elif rho is not None:
        perm, corr = hungarian_match(C, rho)
        rest = [j for j in range(k_tot) if j not in set(perm)]
        order = list(perm) + rest
        labels = list(ref_labels or [f"type{j}" for j in range(k_ref)]) + \
            [f"unknown{i}" if len(rest) > 1 else "unknown" for i in range(len(rest))]
    else:
        order = list(range(k_tot))
        corr = None
        labels = [f"comp{j}" for j in range(k_tot)]
    C = C[:, order] * c
    P = P[order]
    P_norm = normalize_cols(P)
    return DSSCResult(
        C=C, P=P_norm, labels=labels, n_iter=it, objective=obj,
        info={"scale_c": c, "scale_s": s, "rel_resid": rel_resid,
              "P_unnormalised_sum": P.sum(axis=0),
              "match_corr": None if corr is None else corr[order][:, :k_ref].diagonal().tolist()},
    )
