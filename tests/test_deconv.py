import numpy as np
import pandas as pd
import pytest

from ngx.core.metrics import pcc
from ngx.deconv import ensemble, hierarchy, rank, refree
from ngx.deconv.dssc import dssc
from ngx.deconv.reference import from_profiles
from ngx.deconv.registry import deconvolve, list_methods
from ngx.deconv.robust import trimmed_nnls
from ngx.deconv.scaling import distort_reference
from ngx.scrna.normalize import detect_scale
from tests.conftest import make_mix


def test_dssc_recovers_P_and_objective_decreases(mix):
    X, C, P = mix
    r = dssc(X.values, C.values, l1=0.01, l2=0.001, lc=1.0, track_objective=True,
             ref_labels=list(C.columns), max_iter=800)
    assert np.allclose(r.P.sum(0), 1)
    assert pcc(r.P, P.values) > 0.95
    obj = np.array(r.objective)
    # multiplicative updates are monotone up to float noise
    assert (np.diff(obj) <= 1e-6 * obj[:-1]).mean() > 0.99


def test_dssc2_random_init_labels_correctly(mix):
    X, C, P = mix
    r = dssc(X.values, C.values, lc=0.0, l1=0.01, init="random", ref_labels=list(C.columns),
             max_iter=3000, seed=1)
    assert r.labels == list(C.columns)
    assert pcc(r.P, P.values) > 0.9


@pytest.mark.parametrize("method", [m for m in list_methods() if m not in ("nusvr",)])
def test_every_method_runs(mix, method):
    X, C, P = mix
    ref = from_profiles(C)
    res = deconvolve(method, X, ref, max_iter=300) if method.startswith(("dssc", "nmf")) \
        else deconvolve(method, X, ref)
    assert np.allclose(res.P.sum(0), 1, atol=1e-6)
    assert (res.P.values >= -1e-12).all()


def test_nusvr_small(mix):
    X, C, P = mix
    res = deconvolve("nusvr", X.iloc[:, :8], from_profiles(C), n_jobs=1)
    assert pcc(res.P.loc[P.index].values, P.iloc[:, :8].values) > 0.9


def test_trimmed_nnls_ignores_outlier_genes(mix):
    X, C, P = mix
    Xb = X.values.copy()
    Xb[:15] *= 50                 # 5% batch-distorted genes
    from ngx.core.factorize import nnls_matrix, normalize_cols
    plain = normalize_cols(nnls_matrix(C.values, Xb))
    trim, _ = trimmed_nnls(Xb, C.values)
    assert pcc(normalize_cols(trim), P.values) > pcc(plain, P.values)
    assert pcc(normalize_cols(trim), P.values) > 0.97


def test_unknown_column_absorbs_missing_type():
    X, C, P = make_mix(k=4, n=80, seed=2)
    ref = from_profiles(C.drop(columns="T3"))
    res = deconvolve("dssc_unknown", X, ref, max_iter=2000)
    assert "unknown" in res.P.index
    assert pcc(res.P.loc["unknown"], P.loc["T3"]) > 0.8


def test_epic_open_reports_other():
    X, C, P = make_mix(k=4, n=40, seed=4)
    ref = from_profiles(C.drop(columns="T3"))
    res = deconvolve("epic_open", X, ref)
    assert "other" in res.P.index
    assert pcc(res.P.loc["other"], P.loc["T3"]) > 0.8


def test_rank_estimate_recovers_k():
    X, _, _ = make_mix(g=400, k=5, n=120, noise=0.01, seed=5)
    assert rank.estimate_k(X.values)["k"] == 5


def test_consensus_invariant_to_permutation(mix):
    X, C, _ = mix
    runs = [(C.values, np.eye(4)), (C.values[:, [2, 0, 3, 1]], np.eye(4)[[2, 0, 3, 1]])]
    Cs, Ps = refree.align_runs(runs, C.values)
    assert np.allclose(Cs[0], Cs[1]) and np.allclose(Ps[0], Ps[1])


def test_ensemble_identical_refs_equals_single(mix):
    X, C, _ = mix
    ref = from_profiles(C)
    r = deconvolve("nnls", X, ref)
    for how in ("mean", "weighted"):
        out = ensemble.combine([r, r, r], how=how)
        assert np.allclose(out.values, r.P.loc[out.index].values)


def test_scale_detection():
    rng = np.random.default_rng(0)
    counts = rng.poisson(5, (200, 10)).astype(float)
    assert detect_scale(counts) == "counts"
    cpm = counts / counts.sum(0) * 1e6
    assert detect_scale(cpm) == "cpm"
    assert detect_scale(np.log2(cpm + 1)) == "log"


def test_common_scaling_undoes_log_reference(mix):
    X, C, P = mix
    Clog = distort_reference(C, "log")
    bad = deconvolve("nnls", X, from_profiles(Clog), scaling="none")
    good = deconvolve("nnls", X, from_profiles(Clog), scaling="common")
    assert pcc(good.P.values, P.values) > pcc(bad.P.values, P.values)
    assert pcc(good.P.values, P.values) > 0.98


def test_hierarchy_aggregate():
    P = pd.DataFrame({"s": [0.2, 0.3, 0.1, 0.4]},
                     index=["B.cells.naive", "B.cells.memory", "Monocytes", "Eosinophils"])
    out = hierarchy.aggregate(P, hierarchy.LM22_TO_PBMC5, other="other", renormalise=False)
    assert abs(out.loc["B.cells", "s"] - 0.5) < 1e-12
    assert abs(out.loc["other", "s"] - 0.4) < 1e-12
