"""Reference-free factorisation: NMF (multiplicative), deconf-style ALS-NNLS, consensus."""
from __future__ import annotations

import numpy as np

from ngx.core.factorize import EPS, hungarian_match, nmf_mu, nnls_matrix, normalize_cols


def nmf(X, k, seed=0, max_iter=2000, tol=1e-6, **_):
    C, P, it = nmf_mu(X, k, max_iter=max_iter, tol=tol, seed=seed)
    return C, P, {"n_iter": it}


def deconf(X, k, seed=0, max_iter=200, tol=1e-6, **_):
    """Alternating NNLS (deconf, Repsilber et al. 2010)."""
    rng = np.random.default_rng(seed)
    g, n = X.shape
    P = rng.dirichlet(np.ones(k), size=n).T
    C = np.zeros((g, k))
    prev = np.inf
    it = 0
    for it in range(1, max_iter + 1):
        C = nnls_matrix(P.T, X.T).T            # min ||X' - P' C'||
        P = nnls_matrix(C, X)
        err = np.linalg.norm(X - C @ P) / (np.linalg.norm(X) + EPS)
        if abs(prev - err) < tol:
            break
        prev = err
    return C, P, {"n_iter": it, "rel_err": float(err)}


def align_runs(runs, C_anchor):
    """Hungarian-align (C, P) runs to an anchor profile matrix. Returns aligned lists."""
    Cs, Ps = [], []
    for C, P in runs:
        perm, _ = hungarian_match(C, C_anchor)
        Cs.append(C[:, perm])
        Ps.append(normalize_cols(P[perm]))
    return Cs, Ps


def seed_agreement(Ps) -> float:
    """Mean pairwise PCC between aligned P matrices of different seeds."""
    if len(Ps) < 2:
        return float("nan")
    vals = []
    for i in range(len(Ps)):
        for j in range(i + 1, len(Ps)):
            a, b = Ps[i].ravel(), Ps[j].ravel()
            if a.std() > 0 and b.std() > 0:
                vals.append(np.corrcoef(a, b)[0, 1])
    return float(np.mean(vals)) if vals else float("nan")


def consensus(solver, X, k, seeds=range(10), combine="mean", C_anchor=None, **kw):
    """Run `solver` over seeds, align components, combine.

    combine='mean'     : average aligned P (and C)
    combine='best'     : keep the run with the lowest reconstruction error
    Alignment anchor: C_anchor if given (reference, used only for labels), else the best run.
    """
    runs, errs = [], []
    for s in seeds:
        C, P, _ = solver(X, k, seed=s, **kw)
        runs.append((C, P))
        errs.append(np.linalg.norm(X - C @ P) / (np.linalg.norm(X) + EPS))
    best = int(np.argmin(errs))
    anchor = C_anchor if C_anchor is not None else runs[best][0]
    Cs, Ps = align_runs(runs, anchor)
    agree = seed_agreement(Ps)
    if combine == "best":
        C, P = Cs[best], Ps[best]
    else:
        C, P = np.mean(Cs, axis=0), normalize_cols(np.mean(Ps, axis=0))
    return C, P, {"seed_agreement": agree, "recon_err": [float(e) for e in errs], "best_seed": best}
