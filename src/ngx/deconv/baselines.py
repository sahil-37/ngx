"""Regression-style deconvolution with a fixed reference C (genes x k).

Every function takes X (g x n) and C (g x k) as numpy arrays and returns (P_raw k x n, info).
How each one handles the constraints:
  ols          unconstrained least squares; negatives clipped to 0, then sum-to-one
  nnls         p >= 0 exactly (active set); sum-to-one by renormalisation
  ridge/lasso/ positive=True coordinate/L-BFGS solvers on RMS-scaled data; L2 / L1 / mixed
  elasticnet   penalties stabilise collinear columns; renormalised
  nusvr        CIBERSORT: z-scored C and x, linear nu-SVR for nu in {.25,.5,.75}, keep the
               lowest-RMSE fit; negative weights zeroed, renormalised
"""
from __future__ import annotations

import numpy as np
from joblib import Parallel, delayed

from ngx.core.factorize import EPS, nnls_matrix


def _rms(a):
    return float(np.sqrt(np.mean(np.square(a)))) + EPS


def ols(X, C, **_):
    P, *_ = np.linalg.lstsq(C, X, rcond=None)
    return np.clip(P, 0, None), {"n_negative": int((P < 0).sum())}


def nnls(X, C, **_):
    return nnls_matrix(C, X), {}


def _sk_linear(model_factory, X, C):
    Cs = C / _rms(C)
    P = np.zeros((C.shape[1], X.shape[1]))
    for j in range(X.shape[1]):
        x = X[:, j] / _rms(X[:, j])
        m = model_factory().fit(Cs, x)
        P[:, j] = np.clip(m.coef_, 0, None)
    return P


def ridge(X, C, alpha: float = 1.0, **_):
    from sklearn.linear_model import Ridge
    return _sk_linear(lambda: Ridge(alpha=alpha, positive=True, fit_intercept=False), X, C), {"alpha": alpha}


def lasso(X, C, alpha: float = 1e-3, **_):
    from sklearn.linear_model import Lasso
    return _sk_linear(lambda: Lasso(alpha=alpha, positive=True, fit_intercept=False, max_iter=20000), X, C), {"alpha": alpha}


def elasticnet(X, C, alpha: float = 1e-3, l1_ratio: float = 0.5, **_):
    from sklearn.linear_model import ElasticNet
    return _sk_linear(lambda: ElasticNet(alpha=alpha, l1_ratio=l1_ratio, positive=True,
                                         fit_intercept=False, max_iter=20000), X, C), \
        {"alpha": alpha, "l1_ratio": l1_ratio}


def _nusvr_one(Cz, x, nus, max_iter):
    import warnings

    from sklearn.exceptions import ConvergenceWarning
    from sklearn.svm import NuSVR
    warnings.simplefilter("ignore", ConvergenceWarning)   # runs inside joblib workers
    xz = (x - x.mean()) / (x.std() + EPS)
    best, best_err, best_nu = None, np.inf, None
    for nu in nus:
        m = NuSVR(kernel="linear", nu=nu, C=1.0, max_iter=max_iter).fit(Cz, xz)
        w = np.clip(m.coef_.ravel(), 0, None)
        if w.sum() <= 0:
            continue
        wn = w / w.sum()
        recon = Cz @ wn
        err = np.sqrt(np.mean((xz - (recon - recon.mean()) / (recon.std() + EPS)) ** 2))
        if err < best_err:
            best, best_err, best_nu = w, err, nu
    if best is None:
        best = np.zeros(Cz.shape[1])
    return best, best_nu


def nusvr(X, C, nus=(0.25, 0.5, 0.75), n_jobs: int = -1, max_iter: int = 20000, **_):
    """max_iter caps libsvm (-1 = uncapped). Uncapped, the 49-type Manno reference (3,103
    genes) takes ~8 s per sample per nu. Measured effect of the 20000 cap on 6 bulks: Segerstolpe
    PCC 0.9554 -> 0.9559 (no change); Manno PCC 0.684 -> 0.667 (slightly worse)."""
    Cz = (C - C.mean()) / (C.std() + EPS)
    out = Parallel(n_jobs=n_jobs, prefer="processes")(
        delayed(_nusvr_one)(Cz, X[:, j], nus, max_iter) for j in range(X.shape[1]))
    P = np.column_stack([o[0] for o in out])
    return P, {"nu": [o[1] for o in out]}
