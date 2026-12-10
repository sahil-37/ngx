"""Offline checks of the real-data validation code (no network)."""
import gzip

import numpy as np
import pandas as pd

from ngx.dna import mosaic, real_cnv, real_mosaic, real_pooled


def _layout(n_chr1=4, n_chr2=2):
    rows = [{"chrom": "chr1", "bin": i, "gc": 0.4, "n_frac": 0.0, "chrom_idx": 0, "start": i * real_cnv.BIN}
            for i in range(n_chr1)]
    rows += [{"chrom": "chr2", "bin": i, "gc": 0.4, "n_frac": 0.0, "chrom_idx": 1, "start": i * real_cnv.BIN}
             for i in range(n_chr2)]
    return pd.DataFrame(rows)


def test_crai_counts_spreads_slices_over_bins(tmp_path):
    B = real_cnv.BIN
    # (ref, start (1-based), span, container offset, slice offset, slice size)
    lines = [
        (0, 1, 100_000, 0, 0, 0),              # inside bin 0
        (0, B - 50_000 + 1, 100_000, 0, 0, 0),  # half in bin 0, half in bin 1
        (1, B + 1, 50_000, 0, 0, 0),            # chr2 bin 1
        (-1, 0, 0, 0, 0, 0),                    # unmapped: ignored
    ]
    p = tmp_path / "x.crai"
    with gzip.open(p, "wt") as f:
        for ln in lines:
            f.write("\t".join(map(str, ln)) + "\n")
    c = real_cnv.crai_counts(p, _layout())
    r = real_cnv.READS_PER_SLICE
    assert np.allclose(c, [1.5 * r, 0.5 * r, 0, 0, 0, r])
    assert np.isclose(c.sum(), 3 * r)


def test_sequence_index_reader_handles_shifted_rows(tmp_path):
    hdr = ["ENA_FILE_PATH", "MD5SUM", "RUN_ID", "STUDY_ID", "STUDY_NAME", "CENTER_NAME", "SUBMISSION_ID",
           "SUBMISSION_DATE", "SAMPLE_ID", "SAMPLE_NAME", "POPULATION", "EXPERIMENT_ID", "X", "Y"]
    good = ["f1", "m", "r", "s", "n", "c", "sub", "d", "sid", "S1", "CEU", "E1", "x", "y"]
    shifted = good[:11] + [""] + ["E2", "x", "y"]
    p = tmp_path / "seq.index"
    p.write_text("##comment\n#" + "\t".join(hdr) + "\n" + "\t".join(good) + "\n" + "\t".join(shifted) + "\n")
    t = real_cnv.read_sequence_index(p)
    assert list(t.SAMPLE_NAME) == ["S1", "S1"]
    assert list(t.EXPERIMENT_ID) == ["E1", "E2"]


def test_thinning_scales_counts():
    rng = np.random.default_rng(0)
    c = np.full(1000, 100_000.0)
    t = real_cnv.thin(c, full_cov=30, cov=0.3, rng=rng)
    assert abs(t.mean() - 1000) < 10


def test_weighted_precision_counts_negatives_by_weight():
    test = pd.DataFrame({"label": ["mosaic", "mosaic", "refhom", "het"], "weight": [1, 1, 3.0, 100.0]})
    s = real_mosaic.weighted_score(test, np.array([True, False, True, False]), n_pos=2)
    assert s["tp"] == 1 and s["fp_weighted"] == 3.0
    assert np.isclose(s["precision"], 1 / 4) and np.isclose(s["recall"], 0.5)


def test_validation_set_by_hap_reaches_rare_mosaics():
    rng = np.random.default_rng(0)
    hap = np.array(["hap=3"] * 20 + ["hap=2"] * 500 + ["hap>3"] * 480)
    train = pd.DataFrame({"hap": hap})
    idx = mosaic._validation_set(train, 100, "by_hap", rng)
    assert len(idx) == 100 and len(set(idx)) == 100
    assert (train.hap.values[idx] == "hap=3").sum() == 20      # all of them (quota 50 > 20)


def test_pool_obs_matches_genotype_fraction():
    rng = np.random.default_rng(1)
    A = np.zeros((2, 4), int)
    A[0, :2] = 1
    A[1, 2:] = 1
    frac = np.array([0.5, 0.0, 0.0, 0.0])                     # one het carrier in pool 0
    d, alt = real_pooled._pool_obs(A, frac, 100_000, rng, depth_cv=0.01)
    assert abs(alt[0] / d[0] - 0.25) < 0.01 and alt[1] == 0
