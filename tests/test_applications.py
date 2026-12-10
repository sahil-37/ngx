"""Statistics behind the deconfounded-DE application."""
import numpy as np

from ngx.applications import _bh, _group_test


def test_bh_matches_reference_values():
    p = np.array([0.01, 0.04, 0.03, 0.2])
    np.testing.assert_allclose(_bh(p), [0.04, 0.0533333, 0.0533333, 0.2], rtol=1e-5)


def test_adjusting_for_the_confounder_removes_false_positives():
    rng = np.random.default_rng(0)
    n, g = 80, 400
    group = np.repeat([0, 1], n // 2)
    prop = 0.3 + 0.3 * group + rng.normal(0, 0.05, n)          # composition differs by group
    load = rng.normal(0, 1, g)                                  # each gene depends on composition only
    Y = np.outer(prop, load) * 5 + rng.normal(0, 0.3, (n, g))
    naive = (_bh(_group_test(Y, group, None)) < 0.05).sum()
    adjusted = (_bh(_group_test(Y, group, prop[:, None])) < 0.05).sum()
    assert naive > 100 and adjusted <= 0.1 * g * 0.05 + 2
