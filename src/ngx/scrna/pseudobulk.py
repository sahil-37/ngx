"""Pseudo-bulk generation from labelled single cells.

paper-style (Wang et al. 2024 / Avila Cobos 2020): each bulk = sum of `n_cells` cells drawn at
random from the test set, so P_true follows the test-set composition with sampling noise.

controlled: each bulk has prescribed proportions; cells are drawn with replacement within
each type. Needed for rare-type (0.25%) and dominant-type (>= 95%) experiments.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp


def split_train_test(adata, frac_train: float = 0.5, seed: int = 0):
    """Stratified split by cellType (the paper uses 1:1)."""
    rng = np.random.default_rng(seed)
    train = np.zeros(adata.n_obs, dtype=bool)
    for _, rows in adata.obs.groupby("cellType", observed=True).indices.items():
        rows = rng.permutation(rows)
        n_tr = int(round(len(rows) * frac_train))
        n_tr = min(max(n_tr, 1), len(rows) - 1) if len(rows) > 1 else len(rows)
        train[rows[:n_tr]] = True
    return adata[train].copy(), adata[~train].copy()


def type_means(adata) -> pd.DataFrame:
    """Mean expression per type, genes x types."""
    types = sorted(adata.obs.cellType.unique())
    X = adata.X.tocsr() if sp.issparse(adata.X) else np.asarray(adata.X)
    cols = {}
    for ct in types:
        m = (adata.obs.cellType.values == ct)
        cols[ct] = np.asarray(X[m].mean(axis=0)).ravel()
    return pd.DataFrame(cols, index=adata.var_names)


def _bulk_from_indicator(adata, S: sp.csr_matrix, names) -> pd.DataFrame:
    X = adata.X.tocsc() if sp.issparse(adata.X) else sp.csc_matrix(adata.X)
    B = (X.T @ S).toarray() if sp.issparse(X.T @ S) else np.asarray(X.T @ S)
    return pd.DataFrame(B, index=adata.var_names, columns=names)


def simulate_random(test, n_samples: int = 1000, n_cells: int = 100, seed: int = 0):
    """Paper-style random pseudo-bulk. Returns X (genes x n), P_true (types x n), C_true."""
    rng = np.random.default_rng(seed)
    N = test.n_obs
    rows, cols = [], []
    for j in range(n_samples):
        idx = rng.choice(N, size=min(n_cells, N), replace=False)
        rows.append(idx)
        cols.append(np.full(len(idx), j))
    rows = np.concatenate(rows)
    cols = np.concatenate(cols)
    S = sp.csr_matrix((np.ones_like(rows, dtype=float), (rows, cols)), shape=(N, n_samples))
    names = [f"bulk{j}" for j in range(n_samples)]
    X = _bulk_from_indicator(test, S, names)
    types = sorted(test.obs.cellType.unique())
    lab = test.obs.cellType.values
    P = np.zeros((len(types), n_samples))
    for t_i, ct in enumerate(types):
        P[t_i] = np.asarray(S[lab == ct].sum(axis=0)).ravel()
    P = P / P.sum(axis=0, keepdims=True)
    return X, pd.DataFrame(P, index=types, columns=names), type_means(test)


def simulate_controlled(test, proportions: pd.DataFrame, n_cells: int = 1000, seed: int = 0):
    """Pseudo-bulk with prescribed proportions (types x n). Cells sampled with replacement
    within type; realised proportions are returned as P_true (integer cell counts / n_cells)."""
    rng = np.random.default_rng(seed)
    lab = test.obs.cellType.values
    by_type = {ct: np.where(lab == ct)[0] for ct in proportions.index}
    missing = [ct for ct, r in by_type.items() if len(r) == 0]
    if missing:
        raise ValueError(f"types not in test set: {missing}")
    n = proportions.shape[1]
    rows, cols, vals = [], [], []
    P = np.zeros(proportions.shape)
    for j in range(n):
        p = proportions.iloc[:, j].to_numpy(float)
        p = p / p.sum()
        cnt = np.floor(p * n_cells).astype(int)
        rem = n_cells - cnt.sum()
        if rem > 0:   # largest remainders
            order = np.argsort(-(p * n_cells - cnt))
            cnt[order[:rem]] += 1
        P[:, j] = cnt / n_cells
        for t_i, ct in enumerate(proportions.index):
            if cnt[t_i] == 0:
                continue
            idx = rng.choice(by_type[ct], size=cnt[t_i], replace=True)
            u, c = np.unique(idx, return_counts=True)
            rows.append(u)
            cols.append(np.full(len(u), j))
            vals.append(c.astype(float))
    S = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(test.n_obs, n))
    names = list(proportions.columns)
    X = _bulk_from_indicator(test, S, names)
    return X, pd.DataFrame(P, index=proportions.index, columns=names)


def dirichlet_proportions(types: list[str], n: int, alpha: float = 1.0, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    P = rng.dirichlet(np.full(len(types), alpha), size=n).T
    return pd.DataFrame(P, index=types, columns=[f"bulk{j}" for j in range(n)])


def rare_proportions(types: list[str], dominant: str, rare: str, rare_levels: list[float],
                     n_per_level: int, dominant_min: float = 0.95, seed: int = 0) -> pd.DataFrame:
    """Dominant type >= dominant_min, `rare` at each level, rest split randomly among others."""
    rng = np.random.default_rng(seed)
    others = [t for t in types if t not in (dominant, rare)]
    cols, names = [], []
    for lv in rare_levels:
        for r in range(n_per_level):
            p = dict.fromkeys(types, 0.0)
            p[rare] = lv
            rest = 1.0 - lv
            dom = rng.uniform(dominant_min, 1.0) * rest if others else rest
            p[dominant] = dom
            if others:
                w = rng.dirichlet(np.ones(len(others))) * (rest - dom)
                for t, x in zip(others, w):
                    p[t] = x
            cols.append([p[t] for t in types])
            names.append(f"rare{lv:g}_{r}")
    return pd.DataFrame(np.array(cols).T, index=types, columns=names)
