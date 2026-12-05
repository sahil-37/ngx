import numpy as np

from ngx.core.factorize import hungarian_match, nmf_mu, nnls_matrix, normalize_cols
from ngx.core.metrics import ccc, evaluate_P, pcc, rmse
from ngx.core.similarity import pearson_similarity


def test_metrics_basic():
    a = np.array([0.1, 0.2, 0.7])
    assert abs(pcc(a, a) - 1.0) < 1e-12
    assert rmse(a, a) == 0.0
    assert abs(ccc(a, a) - 1.0) < 1e-12
    assert ccc(a, a + 0.1) < 1.0


def test_normalize_cols():
    P = np.array([[1.0, 0.0], [3.0, 0.0]])
    out = normalize_cols(P)
    assert np.allclose(out.sum(0), 1)
    assert np.allclose(out[:, 1], 0.5)


def test_nnls_recovers_exact(mix):
    X, C, P = mix
    est = normalize_cols(nnls_matrix(C.values, X.values))
    assert pcc(est, P.values) > 0.99


def test_weighted_nnls_uniform_equals_nnls(mix):
    X, C, _ = mix
    a = nnls_matrix(C.values, X.values)
    b = nnls_matrix(C.values, X.values, weights=np.ones(X.shape[0]) * 3.0)
    assert np.allclose(a, b, atol=1e-6)


def test_hungarian_permutation():
    rng = np.random.default_rng(1)
    C = rng.gamma(2, 1, (100, 5))
    perm_true = np.array([3, 0, 4, 1, 2])
    Cp = C[:, perm_true]
    perm, _ = hungarian_match(Cp, C)
    assert np.allclose(Cp[:, perm], C)


def test_similarity_range():
    rng = np.random.default_rng(0)
    X = rng.random((50, 8))
    S = pearson_similarity(X, axis=1)
    assert S.shape == (8, 8)
    assert np.allclose(np.diag(S), 1.0)
    assert (S >= 1 / 3 - 1e-9).all() and (S <= 1 + 1e-9).all()


def test_masked_nmf_ignores_hidden_entries(mix):
    X, _, _ = mix
    Xv = X.values.copy()
    W = np.ones_like(Xv)
    W[:10, :10] = 0
    Xc = Xv.copy()
    Xc[:10, :10] = 1e9      # garbage in hidden entries must not matter
    C1, P1, _ = nmf_mu(Xv, 4, W=W, seed=3, max_iter=300)
    C2, P2, _ = nmf_mu(Xc, 4, W=W, seed=3, max_iter=300)
    assert np.allclose(C1 @ P1, C2 @ P2)


def test_evaluate_P_keys(mix):
    _, _, P = mix
    m = evaluate_P(P, P)
    assert abs(m["P_pcc"] - 1.0) < 1e-12 and m["P_rmse"] == 0.0
    assert "P_pcc[T0]" in m
