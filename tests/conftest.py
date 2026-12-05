import numpy as np
import pandas as pd
import pytest


def make_mix(g=300, k=4, n=60, noise=0.02, seed=0, marker_strength=8.0):
    """Synthetic X = C P + noise with cell-type-specific marker blocks."""
    rng = np.random.default_rng(seed)
    C = rng.gamma(2.0, 20.0, size=(g, k))
    block = g // k
    for j in range(k):
        C[j * block:(j + 1) * block, j] *= marker_strength
    P = rng.dirichlet(np.ones(k), size=n).T
    X = C @ P
    X = X * (1 + noise * rng.standard_normal(X.shape))
    X = np.clip(X, 0, None)
    types = [f"T{j}" for j in range(k)]
    genes = [f"g{i}" for i in range(g)]
    samples = [f"s{i}" for i in range(n)]
    return (pd.DataFrame(X, index=genes, columns=samples),
            pd.DataFrame(C, index=genes, columns=types),
            pd.DataFrame(P, index=types, columns=samples))


@pytest.fixture
def mix():
    return make_mix()
