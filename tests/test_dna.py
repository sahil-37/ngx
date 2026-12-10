"""Phase 2 DNA modules: designs, decoders, CNV segmentation, mosaic features."""
import numpy as np
import pandas as pd
import pytest

from ngx.dna import cnv, mosaic, pooled


# --------------------------------------------------------------------------- pooled
def test_design_is_balanced_and_distinguishable():
    A = pooled.random_design(100, 10, 3, seed=0)
    assert (A.sum(axis=0) == 3).all()
    assert A.sum(axis=1).max() - A.sum(axis=1).min() <= 1
    assert pooled.design_stats(A)["indistinguishable_pairs"] == 0
    assert pooled.design_stats(pooled.random_design(100, 10, 3, 0, distinct=False))["indistinguishable_pairs"] > 0


def test_expected_fraction():
    A = np.array([[1, 1, 0], [0, 1, 1]])
    np.testing.assert_allclose(pooled.expected_fraction(A, np.array([1, 0, 2])), [0.25, 0.5])


@pytest.mark.parametrize("dec", pooled.DECODERS)
def test_decoders_recover_a_single_carrier_at_high_depth(dec):
    A = pooled.random_design(60, 20, 3, seed=1)
    rng = np.random.default_rng(0)
    for _ in range(5):
        o = pooled.simulate_variant(A, 1, 5000, rng=rng)
        assert (pooled.decode(dec, o) > 0).tolist() == (o.g > 0).tolist()


def test_mle_finds_homozygous_and_multiple_carriers():
    A = pooled.random_design(100, 30, 3, seed=0)
    rng = np.random.default_rng(3)
    hits = 0
    for _ in range(10):
        o = pooled.simulate_variant(A, 3, 3000, hom_frac=0.5, rng=rng)
        hits += (pooled.decode_mle(o) == o.g).all()
    assert hits >= 9


def test_comp_never_clears_a_carrier_without_noise():
    A = pooled.random_design(50, 15, 3, seed=2)
    o = pooled.simulate_variant(A, 2, 100000, err=1e-4, rng=np.random.default_rng(1))
    assert (pooled.decode_comp(o, err=1e-4)[o.g > 0] == 1).all()


# --------------------------------------------------------------------------- CNV
def _step(n=300, a=120, b=150, shift=-1.0, sd=0.1, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.normal(0, sd, n)
    x[a:b] += shift
    return x


@pytest.mark.parametrize("seg", [cnv.cbs, cnv.pelt])
def test_segmenters_find_an_internal_event(seg):
    segs = seg(_step())
    assert (120, 150) in segs or any(abs(a - 120) <= 1 and abs(b - 150) <= 1 for a, b in segs)


def test_cbs_finds_a_short_event_binary_split_would_miss():
    x = _step(n=500, a=250, b=253, shift=-1.0, sd=0.08)
    assert any(a <= 251 and b >= 252 and b - a <= 5 for a, b in cnv.cbs(x))


def test_hmm_states():
    x = _step(shift=-1.0)
    _, states = cnv.hmm(x)
    assert (states[125:145] == 1).all() and (states[:100] == 2).all()


def test_merge_and_evaluate():
    calls = [cnv.Call(0, 10, 15, -1, "loss"), cnv.Call(0, 15, 20, -0.9, "loss"), cnv.Call(1, 0, 5, 0.6, "gain")]
    merged = cnv.merge_calls(calls)
    assert [(c.chrom, c.start_bin, c.end_bin) for c in merged] == [(0, 10, 20), (1, 0, 5)]
    ev = [cnv.Event(0, 10, 20, 1)]
    res = cnv.evaluate(ev, merged)
    assert res["found"] == [True] and res["n_false"] == 1


def test_pipeline_end_to_end_small_genome():
    g = cnv.make_genome(bin_kb=2000, seed=0)
    c3 = np.where(g.chrom == 3)[0]                      # Event bins are genome-wide indices
    ev = [cnv.Event(0, 20, 30, 1), cnv.Event(3, int(c3[10]), int(c3[25]), 3)]
    s = cnv.simulate_sample(g, 1.0, ev, rng=np.random.default_rng(0))
    x, keep = cnv.log2_ratio(s, g)
    calls = cnv.call_segments(x, np.where(keep)[0], g.chrom, "cbs")
    assert cnv.evaluate(ev, calls)["found"] == [True, True]


# --------------------------------------------------------------------------- mosaic
def test_genotype_likelihoods_rank_the_right_genotype():
    q = np.full(100, 35.0)
    het = mosaic.genotype_loglik(q, np.arange(100) < 50)
    mos = mosaic.genotype_loglik(q, np.arange(100) < 8)
    ref = mosaic.genotype_loglik(q, np.zeros(100, bool))
    assert max(het, key=het.get) == "ll_het"
    assert max(mos, key=mos.get) == "ll_mosaic"
    assert max(ref, key=ref.get) == "ll_refhom"


def test_haplotype_classes():
    def reads(haps):
        return pd.DataFrame({"hap": haps})
    assert mosaic.haplotype_class(reads(["ref-A"] * 5 + ["alt-B"] * 5)) == "hap=2"
    assert mosaic.haplotype_class(reads(["ref-A"] * 5 + ["ref-B"] * 5 + ["alt-B"] * 3)) == "hap=3"
    assert mosaic.haplotype_class(reads(["ref-A", "ref-A", "ref-B", "ref-B", "alt-A", "alt-A", "alt-B", "alt-B"])) == "hap>3"


def test_features_detect_artifact_signatures():
    rng = np.random.default_rng(0)
    art = [mosaic.features(mosaic.simulate_site("refhom", 200, rng).reads) for _ in range(30)]
    mos = [mosaic.features(mosaic.simulate_site("mosaic", 200, rng).reads) for _ in range(30)]
    assert np.median([f["baseq_ref"] - f["baseq_alt"] for f in art]) > np.median([f["baseq_ref"] - f["baseq_alt"] for f in mos])
    assert set(mosaic.FEATURES) <= set(art[0])


def test_workflow_beats_unfiltered_candidates():
    cand, _ = mosaic.simulate_candidates(1500, 150, seed=0)
    res = mosaic.run_workflow(cand, n_validated=80)
    base = mosaic.score_calls(res["test"], res["calls"]["all_candidates"])["precision"]
    refined = mosaic.score_calls(res["test"], res["calls"]["refined_rf"])["precision"]
    assert refined > base + 0.2
