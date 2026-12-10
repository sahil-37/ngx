"""Pooled sequencing for rare variants: find the carriers among n people from m < n pools.

Each person's DNA goes into w pools (an overlapping design A, m x n, 0/1). For one variant
with genotypes g (alt-allele counts 0/1/2), pool j's alt-allele fraction is

    f_j = (A g)_j / (2 s_j),      s_j = people in pool j,

and sequencing pool j at depth d gives alt reads ~ Binomial(d, f_j (1 - e) + (1 - f_j) e) with
error rate e. Decoding recovers g from the m observed pool VAFs: the same "mixture = design x
composition" problem as expression deconvolution, but with a known 0/1 design, integer
unknowns and binomial noise.

Decoders
  nnls      non-negative least squares on y = 2 s ⊙ VAF, rounded to {0,1,2}
  lasso     non-negative L1 (sparsity: carriers are rare), rounded
  comp      group testing: anyone in a pool with no evidence of the allele is cleared;
            everyone left is called a carrier (high recall)
  dd        definite defectives: among COMP's possibles, call only those who are the sole
            possible member of some positive pool (high precision)
  mle       exact search: among COMP's possibles, the genotype vector (up to `max_carriers`
            carriers, het or hom) with the highest binomial likelihood of all pool reads
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np
from scipy import optimize, stats

DECODERS = ["nnls", "lasso", "comp", "dd", "mle"]


# --------------------------------------------------------------------------- designs
def random_design(n: int, m: int, w: int = 3, seed: int = 0, distinct: bool = True,
                  n_candidates: int = 300) -> np.ndarray:
    """Each person in exactly w distinct pools, pool loads balanced.

    distinct=True picks each person's pool set to (1) differ from every earlier person's set,
    (2) share as few pools as possible with any earlier person, (3) use lightly loaded pools.
    Two people with the same pool set are indistinguishable whatever the depth; a naive random
    assignment of 100 people to w=3 of 10 pools leaves ~30 such pairs.
    """
    if w > m:
        raise ValueError("w must be <= m")
    rng = np.random.default_rng(seed)
    A = np.zeros((m, n), dtype=np.int8)
    load = np.zeros(m)
    for k, i in enumerate(rng.permutation(n)):
        if not distinct:
            pools = np.lexsort((rng.random(m), load))[:w]
        else:
            placed = A[:, A.sum(axis=0) > 0].T.astype(int)          # earlier people x m
            best, best_key = None, None
            for _ in range(n_candidates):
                cand = rng.choice(m, w, replace=False)
                v = np.zeros(m, dtype=int)
                v[cand] = 1
                overlap = int((placed @ v).max()) if len(placed) else 0
                key = (overlap, float(load[cand].sum()))
                if best_key is None or key < best_key:
                    best, best_key = cand, key
            pools = best
        A[pools, i] = 1
        load[pools] += 1
    return A


def design_stats(A: np.ndarray) -> dict:
    """Pairwise overlap: two people sharing all w pools cannot be told apart."""
    cols = A.T.astype(int)
    G = cols @ cols.T
    np.fill_diagonal(G, 0)
    w = A.sum(axis=0)
    return {"m": int(A.shape[0]), "n": int(A.shape[1]), "w": int(w.max()),
            "pool_size_mean": float(A.sum(axis=1).mean()),
            "max_pair_overlap": int(G.max()),
            "indistinguishable_pairs": int(((G == w[:, None]) & (G == w[None, :])).sum() // 2)}


# --------------------------------------------------------------------------- simulation
@dataclass
class PoolObs:
    A: np.ndarray        # m x n design
    depth: np.ndarray    # m reads per pool
    alt: np.ndarray      # m alt reads
    g: np.ndarray        # n true genotypes (0/1/2)

    @property
    def vaf(self) -> np.ndarray:
        return self.alt / np.maximum(self.depth, 1)


def simulate_variant(A: np.ndarray, n_carriers: int, depth: float, err: float = 1e-3,
                     hom_frac: float = 0.0, depth_cv: float = 0.2, rng=None) -> PoolObs:
    rng = rng or np.random.default_rng()
    m, n = A.shape
    g = np.zeros(n, dtype=int)
    carriers = rng.choice(n, n_carriers, replace=False)
    g[carriers] = np.where(rng.random(n_carriers) < hom_frac, 2, 1)
    f = expected_fraction(A, g)
    p = f * (1 - err) + (1 - f) * err
    d = np.maximum(1, rng.gamma(1 / depth_cv ** 2, depth * depth_cv ** 2, m)).round().astype(int)
    return PoolObs(A=A, depth=d, alt=rng.binomial(d, p), g=g)


def expected_fraction(A: np.ndarray, g: np.ndarray) -> np.ndarray:
    s = A.sum(axis=1)
    return (A @ g) / (2 * np.maximum(s, 1))


# --------------------------------------------------------------------------- decoders
def _round(x: np.ndarray) -> np.ndarray:
    return np.clip(np.round(x), 0, 2).astype(int)


def decode_nnls(o: PoolObs) -> np.ndarray:
    y = 2 * o.A.sum(axis=1) * o.vaf
    x, _ = optimize.nnls(o.A.astype(float), y)
    return _round(x)


def decode_lasso(o: PoolObs, alpha: float | None = None) -> np.ndarray:
    from sklearn.linear_model import Lasso
    y = 2 * o.A.sum(axis=1) * o.vaf
    alpha = alpha if alpha is not None else 0.5 / len(y)
    mdl = Lasso(alpha=alpha, positive=True, fit_intercept=False, max_iter=20000)
    mdl.fit(o.A.astype(float), y)
    return _round(mdl.coef_)


def positive_pools(o: PoolObs, err: float = 1e-3, alpha: float = 1e-3) -> np.ndarray:
    """A pool is positive if its alt count is too high to be sequencing error alone."""
    p = stats.binom.sf(o.alt - 1, o.depth, err)      # P(X >= alt | error only)
    return p < alpha


def decode_comp(o: PoolObs, **kw) -> np.ndarray:
    pos = positive_pools(o, **kw)
    cleared = (o.A[~pos].sum(axis=0) > 0)
    return (~cleared).astype(int)


def decode_dd(o: PoolObs, **kw) -> np.ndarray:
    pos = positive_pools(o, **kw)
    possible = decode_comp(o, **kw).astype(bool)
    call = np.zeros(o.A.shape[1], dtype=int)
    for j in np.where(pos)[0]:
        members = np.where(o.A[j].astype(bool) & possible)[0]
        if len(members) == 1:
            call[members[0]] = 1
    return call


def _loglik(o: PoolObs, g: np.ndarray, err: float) -> float:
    f = expected_fraction(o.A, g)
    p = np.clip(f * (1 - err) + (1 - f) * err, 1e-12, 1 - 1e-12)
    return float(stats.binom.logpmf(o.alt, o.depth, p).sum())


def decode_mle(o: PoolObs, err: float = 1e-3, max_carriers: int = 3, max_possible: int = 12,
               allow_hom: bool = True) -> np.ndarray:
    """Exact likelihood search over carrier sets drawn from the `max_possible` most likely people.

    Candidates are ranked by the single-carrier likelihood ratio (each person alone as a het),
    not by COMP's hard clearing: at low depth a carrier's pool can show no alt read at all and
    COMP would clear the true carrier before the search starts.
    """
    n = o.A.shape[1]
    zero = np.zeros(n, dtype=int)
    ll0 = _loglik(o, zero, err)
    single = np.array([_loglik(o, np.eye(1, n, i, dtype=int)[0], err) - ll0 for i in range(n)])
    possible = np.argsort(-single)[:max_possible]
    best, best_ll = zero, ll0
    levels = (1, 2) if allow_hom else (1,)
    for k in range(1, min(max_carriers, len(possible)) + 1):
        for who in itertools.combinations(possible, k):
            for gts in itertools.product(levels, repeat=k):
                g = zero.copy()
                g[list(who)] = gts
                ll = _loglik(o, g, err)
                if ll > best_ll + 1e-9:
                    best, best_ll = g, ll
    # Ranking people one at a time can leave a true carrier out of the candidates (a hom carrier,
    # or overlapping pools); greedy forward selection + swap search over everyone covers that.
    g2, ll2 = _greedy_swap(o, err, max_carriers, levels)
    if ll2 > best_ll + 1e-9:
        best, best_ll = g2, ll2
    # a carrier set must beat "no carrier" by a margin (BIC-like: log(m) per carrier) to be called
    k = int((best > 0).sum())
    if k and best_ll - ll0 < 0.5 * k * np.log(len(o.alt)) + 2:
        return zero
    return best


def _greedy_swap(o: PoolObs, err: float, max_carriers: int, levels) -> tuple[np.ndarray, float]:
    n = o.A.shape[1]
    g = np.zeros(n, dtype=int)
    ll = _loglik(o, g, err)
    for _ in range(max_carriers):                       # forward: add the best (person, genotype)
        best = None
        for i in np.where(g == 0)[0]:
            for lv in levels:
                g[i] = lv
                v = _loglik(o, g, err)
                if best is None or v > best[0]:
                    best = (v, i, lv)
                g[i] = 0
        if best is None or best[0] <= ll + 1e-9:
            break
        ll, g[best[1]] = best[0], best[2]
    improved = True
    while improved:                                    # swap: move one carrier anywhere else
        improved = False
        for i in np.where(g > 0)[0]:
            old = g[i]
            g[i] = 0
            for j in range(n):
                if g[j] > 0 and j != i:
                    continue
                for lv in levels:
                    g[j] = lv
                    v = _loglik(o, g, err)
                    if v > ll + 1e-9:
                        ll, old, i, improved = v, lv, j, True
                    g[j] = 0
            g[i] = old
    return g, ll


def decode(name: str, o: PoolObs, **kw) -> np.ndarray:
    return {"nnls": decode_nnls, "lasso": decode_lasso, "comp": decode_comp,
            "dd": decode_dd, "mle": decode_mle}[name](o, **kw)


# --------------------------------------------------------------------------- evaluation
def score(g_true: np.ndarray, g_call: np.ndarray) -> dict:
    t, c = g_true > 0, g_call > 0
    tp = int((t & c).sum())
    return {"tp": tp, "fp": int((~t & c).sum()), "fn": int((t & ~c).sum()),
            "exact": bool((t == c).all()), "genotype_exact": bool((g_true == g_call).all())}


def benchmark(n: int = 100, pools=(10, 15, 20, 30, 40), depths=(100, 300, 1000),
              carriers=(1, 2, 3), w: int = 3, reps: int = 40, hom_frac: float = 0.1,
              decoders=DECODERS, seed: int = 0) -> list[dict]:
    """Sweep pools x depth x carriers; one row per (setting, decoder) with summed counts."""
    rows = []
    for m in pools:
        A = random_design(n, m, w, seed)
        ds = design_stats(A)
        for depth in depths:
            for k in carriers:
                rng = np.random.default_rng(hash((m, depth, k, seed)) % 2 ** 32)
                tot = {d: {"tp": 0, "fp": 0, "fn": 0, "exact": 0, "genotype_exact": 0} for d in decoders}
                for _ in range(reps):
                    o = simulate_variant(A, k, depth, hom_frac=hom_frac, rng=rng)
                    for dname in decoders:
                        s = score(o.g, decode(dname, o))
                        for key in tot[dname]:
                            tot[dname][key] += int(s[key])
                for dname, t in tot.items():
                    prec = t["tp"] / (t["tp"] + t["fp"]) if t["tp"] + t["fp"] else 1.0
                    rec = t["tp"] / (t["tp"] + t["fn"]) if t["tp"] + t["fn"] else 1.0
                    rows.append({"pools": m, "people": n, "pools_per_person": w,
                                 "pool_size": round(ds["pool_size_mean"], 1), "depth": depth,
                                 "carriers": k, "decoder": dname, "reps": reps,
                                 "precision": prec, "recall": rec,
                                 "exact_rate": t["exact"] / reps,
                                 "genotype_exact_rate": t["genotype_exact"] / reps,
                                 "indistinguishable_pairs": ds["indistinguishable_pairs"]})
    return rows
