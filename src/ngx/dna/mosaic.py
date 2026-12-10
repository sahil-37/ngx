"""Mosaic SNVs without a matched control, after MosaicForecast (Dou et al., Nat Biotechnol 2020).

A candidate site (alt reads present, 0.02 <= VAF < 0.4) can be:
  mosaic    a post-zygotic mutation in a fraction of cells (clean reads, low VAF)
  het       a germline heterozygote with low observed VAF (allelic imbalance, low depth)
  refhom    a sequencing / alignment artifact (alt reads: low base quality, one strand,
            near read ends, extra mismatches, clipped)
  repeat    mis-mapped reads from a paralog or a CNV (excess depth, low mapping quality)

MosaicForecast's idea: ~10-30% of candidates sit near a germline SNP that a read also covers,
so their haplotypes can be counted. A mosaic adds exactly one haplotype (hap=3); a het gives
hap=2; artifacts and repeats spread alt reads over both homologs (hap>3). These noisy labels
train a random forest on read-level features, which then classifies the non-phasable sites.
A refinement step uses a small validated set and multinomial logistic regression to turn the
hap labels into the 4 genotypes before training the final forest.

The simulator generates reads per site; `features` computes paper-style read-level features
(Methods, Supplementary Table 1 subset) and the four genotype likelihoods (Methods, p. 11).
`features_from_bam` is the same feature set from a real BAM via pysam (optional dependency).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import betaln, gammaln

CLASSES = ["mosaic", "het", "refhom", "repeat"]
READ_LEN = 150


@dataclass
class Site:
    label: str
    true_vaf: float
    reads: pd.DataFrame        # one row per read
    phasable: bool


# --------------------------------------------------------------------------- read simulator
def _clean_reads(rng, n, is_alt):
    return pd.DataFrame({
        "alt": is_alt,
        "strand": rng.integers(0, 2, n),
        "baseq": np.clip(rng.normal(35, 3, n), 2, 41).round(),
        "mapq": np.where(rng.random(n) < 0.95, 60, rng.integers(20, 60, n)),
        "qpos": rng.integers(0, READ_LEN, n),
        "mismatches": rng.poisson(0.6, n),
        "clipped": rng.random(n) < 0.02,
    })


def simulate_site(label: str, depth: float, rng, phasable_rate: float = 0.3,
                  snp_cover: float = 0.45) -> Site:
    """Artifacts are heterogeneous: each carries a random subset of error signatures at a random
    strength, and some carry none (they look clean and differ only in their VAF)."""
    dmult = float(rng.uniform(1.2, 2.0)) if label == "repeat" else 1.0
    d = max(5, int(rng.negative_binomial(20, 20 / (20 + depth * dmult))))
    if label == "het":
        vaf = 0.5
    elif label == "mosaic":
        vaf = float(np.exp(rng.uniform(np.log(0.01), np.log(0.35))))
    elif label == "refhom":
        vaf = float(rng.uniform(0.02, 0.15))
    else:
        vaf = float(rng.uniform(0.08, 0.35))
    is_alt = rng.random(d) < vaf
    r = _clean_reads(rng, d, is_alt)
    a = is_alt
    k = int(a.sum())
    if label == "refhom":
        clean_artifact = rng.random() < 0.15          # e.g. early PCR error: no read-level trace
        active = (rng.random(5) < 0.45) & (not clean_artifact)
        st = rng.uniform(0.3, 1.0, 5)
        if active[0]:
            r.loc[a, "baseq"] = np.clip(rng.normal(35 - 13 * st[0], 4 + 2 * st[0], k), 2, 41).round()
        if active[1]:
            main = rng.integers(0, 2)
            r.loc[a, "strand"] = np.where(rng.random(k) < 0.5 + 0.45 * st[1], main, 1 - main)
        if active[2]:
            near_end = rng.random(k) < 0.7 * st[2]
            r.loc[a, "qpos"] = np.where(near_end, np.where(rng.random(k) < 0.5, rng.integers(0, 12, k),
                                                           READ_LEN - 1 - rng.integers(0, 12, k)), r.loc[a, "qpos"])
        if active[3]:
            r.loc[a, "mismatches"] = rng.poisson(0.6 + 1.9 * st[3], k)
        if active[4]:
            r.loc[a, "clipped"] = rng.random(k) < 0.02 + 0.25 * st[4]
    elif label == "repeat":                           # paralogous reads: low MAPQ, extra mismatches
        s_all, s_alt, s_mm = rng.uniform(0.05, 0.5), rng.uniform(0.2, 0.8), rng.uniform(0.0, 1.0)
        r["mapq"] = np.where(rng.random(d) < s_all, rng.integers(0, 40, d), 60)
        r.loc[a, "mapq"] = np.where(rng.random(k) < s_alt, rng.integers(0, 30, k), 60)
        r.loc[a, "mismatches"] = rng.poisson(0.6 + 1.2 * s_mm, k)
    elif label == "mosaic" and rng.random() < 0.15:   # true mosaic in a lower-quality region:
        r["mapq"] = np.where(rng.random(d) < 0.25, rng.integers(10, 50, d), 60)   # affects ref and alt alike
        r["mismatches"] = rng.poisson(1.2, d)

    phasable = rng.random() < phasable_rate
    hap = np.full(d, "", dtype=object)
    if phasable:
        covers = rng.random(d) < snp_cover
        homolog = rng.integers(0, 2, d)          # 0 = A, 1 = B
        if label in ("het", "mosaic"):           # alt on homolog B only
            homolog[a] = 1
            if label == "het":
                homolog[~a] = 0
        # refhom / repeat: alt reads land on both homologs (no linkage)
        snp = np.where(homolog == 0, "A", "B")
        hap[covers] = [("alt" if x else "ref") + "-" + s for x, s in zip(a[covers], snp[covers])]
    r["hap"] = hap
    return Site(label, vaf, r, phasable)


def simulate_candidates(n_sites: int = 6000, depth: float = 100, mix=(0.3, 0.2, 0.3, 0.2),
                        phasable_rate: float = 0.3, seed: int = 0) -> tuple[pd.DataFrame, list[Site]]:
    """Simulate sites, compute features, keep candidates (alt >= 3, 0.02 <= VAF < 0.4)."""
    rng = np.random.default_rng(seed)
    labels = rng.choice(CLASSES, n_sites, p=np.array(mix) / sum(mix))
    sites, rows = [], []
    for lab in labels:
        s = simulate_site(lab, depth, rng, phasable_rate)
        f = features(s.reads)
        if f["alt_count"] >= 3 and 0.02 <= f["vaf"] < 0.4:
            f.update({"label": s.label, "true_vaf": s.true_vaf, "phasable": s.phasable,
                      "hap": haplotype_class(s.reads) if s.phasable else "unphased"})
            rows.append(f)
            sites.append(s)
    return pd.DataFrame(rows), sites


# --------------------------------------------------------------------------- features
def _mwu_p(a, b) -> float:
    if len(a) < 2 or len(b) < 2 or (np.ptp(np.r_[a, b]) == 0):
        return 1.0
    return float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue)


def _t_stat(a, b) -> float:
    if len(a) < 2 or len(b) < 2:
        return 0.0
    t = stats.ttest_ind(a, b, equal_var=False).statistic
    return float(0.0 if not np.isfinite(t) else t)


def genotype_loglik(baseq: np.ndarray, is_alt: np.ndarray) -> dict:
    """The paper's four likelihoods (Methods): refhom, het, althom, mosaic (theta ~ U(0,1))."""
    e = 10 ** (-baseq / 10)
    p_alt = np.where(is_alt, 1 - e, e / 3)
    depth = len(baseq)
    r = float(p_alt.sum())
    logc = gammaln(depth + 1) - gammaln(r + 1) - gammaln(depth - r + 1)
    return {"ll_refhom": float(logc + np.log(np.clip(1 - p_alt, 1e-300, 1)).sum()),
            "ll_het": float(logc + depth * np.log(0.5)),
            "ll_althom": float(logc + np.log(np.clip(p_alt, 1e-300, 1)).sum()),
            "ll_mosaic": float(logc + betaln(r + 1, depth - r + 1))}


FEATURES = ["depth", "alt_count", "vaf", "mapq_ref", "mapq_alt", "mapq_difference", "mapq_p",
            "baseq_ref", "baseq_alt", "baseq_p", "baseq_t", "mismatches_ref", "mismatches_alt",
            "mismatches_p", "alt_strand_frac", "strand_p", "querypos_p", "alt_end_frac",
            "clipped_ref", "clipped_alt", "ll_refhom", "ll_het", "ll_althom", "ll_mosaic",
            "llr_mosaic_het", "llr_mosaic_refhom"]


def features(r: pd.DataFrame) -> dict:
    a = r.alt.values.astype(bool)
    ref, alt = r[~a], r[a]
    end_dist = np.minimum(r.qpos.values, READ_LEN - 1 - r.qpos.values)
    n_alt, n_ref = int(a.sum()), int((~a).sum())
    tab = [[int((ref.strand == 0).sum()), int((ref.strand == 1).sum())],
           [int((alt.strand == 0).sum()), int((alt.strand == 1).sum())]]
    f = {
        "depth": len(r), "alt_count": n_alt, "vaf": n_alt / max(len(r), 1),
        "mapq_ref": float(ref.mapq.mean()) if n_ref else 60.0,
        "mapq_alt": float(alt.mapq.mean()) if n_alt else 60.0,
        "mapq_p": _mwu_p(ref.mapq.values, alt.mapq.values),
        "baseq_ref": float(ref.baseq.mean()) if n_ref else 35.0,
        "baseq_alt": float(alt.baseq.mean()) if n_alt else 35.0,
        "baseq_p": _mwu_p(ref.baseq.values, alt.baseq.values),
        "baseq_t": _t_stat(alt.baseq.values, ref.baseq.values),
        "mismatches_ref": float(ref.mismatches.mean()) if n_ref else 0.0,
        "mismatches_alt": float(alt.mismatches.mean()) if n_alt else 0.0,
        "mismatches_p": _mwu_p(ref.mismatches.values, alt.mismatches.values),
        "alt_strand_frac": float(alt.strand.mean()) if n_alt else 0.5,
        "strand_p": float(stats.fisher_exact(tab).pvalue) if n_alt and n_ref else 1.0,
        "querypos_p": _mwu_p(end_dist[~a], end_dist[a]),
        "alt_end_frac": float((end_dist[a] < 15).mean()) if n_alt else 0.0,
        "clipped_ref": float(ref.clipped.mean()) if n_ref else 0.0,
        "clipped_alt": float(alt.clipped.mean()) if n_alt else 0.0,
    }
    f["mapq_difference"] = f["mapq_ref"] - f["mapq_alt"]
    f.update(genotype_loglik(r.baseq.values.astype(float), a))
    f["llr_mosaic_het"] = f["ll_mosaic"] - f["ll_het"]
    f["llr_mosaic_refhom"] = f["ll_mosaic"] - f["ll_refhom"]
    return f


def haplotype_class(r: pd.DataFrame, min_reads: int = 2) -> str:
    """Count (candidate allele, SNP allele) combinations supported by >= min_reads reads."""
    h = r.hap[r.hap != ""].value_counts()
    n = int((h >= min_reads).sum())
    return "hap=2" if n <= 2 else ("hap=3" if n == 3 else "hap>3")


# --------------------------------------------------------------------------- the workflow
def _rf(seed=0):
    from sklearn.ensemble import RandomForestClassifier
    return RandomForestClassifier(n_estimators=300, min_samples_leaf=2, class_weight="balanced",
                                  n_jobs=2, random_state=seed)


def _transform(df: pd.DataFrame) -> np.ndarray:
    X = df[FEATURES].astype(float).copy()
    for c in ("mapq_p", "baseq_p", "mismatches_p", "strand_p", "querypos_p"):
        X[c] = -np.log10(X[c].clip(1e-300, 1))
    return X.values


def _validation_set(train: pd.DataFrame, n: int, how: str, rng) -> np.ndarray:
    """Indices of the phasable sites whose true genotype is 'validated'.

    random  a uniform sample (fine when mosaics are common, as in the simulator)
    by_hap  half from hap=3 sites, a quarter each from hap=2 and hap>3: validation effort goes
            where mosaics are, as in MosaicForecast. With real data, where 0.3% of candidates
            are mosaic, a uniform 100 would hold almost none.
    """
    n = min(n, len(train))
    if how == "random":
        return rng.choice(len(train), n, replace=False)
    quota = {"hap=3": n // 2, "hap=2": n // 4, "hap>3": n - n // 2 - n // 4}
    idx = []
    for h, q in quota.items():
        pool = np.where(train.hap.values == h)[0]
        idx += rng.choice(pool, min(q, len(pool)), replace=False).tolist()
    rest = np.setdiff1d(np.arange(len(train)), idx)
    if len(idx) < n and len(rest):
        idx += rng.choice(rest, min(n - len(idx), len(rest)), replace=False).tolist()
    return np.array(idx, dtype=int)


def run_workflow(cand: pd.DataFrame, n_validated: int = 100, seed: int = 0,
                 validate: str = "random") -> dict:
    """Train on phasable candidates, evaluate mosaic calls on non-phasable ones.
    -> {arm: boolean mosaic calls on the test set}, plus the test frame."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    rng = np.random.default_rng(seed)
    train = cand[cand.phasable].reset_index(drop=True)
    test = cand[~cand.phasable].reset_index(drop=True)
    Xtr, Xte = _transform(train), _transform(test)
    calls = {"all_candidates": np.ones(len(test), bool)}

    # hard filters, the pre-ML approach
    calls["hard_filters"] = ((test.strand_p > 1e-3) & (test.baseq_alt > test.baseq_ref - 6)
                             & (test.mapq_difference < 10) & (test.alt_end_frac < 0.5)
                             & (test.mismatches_alt < test.mismatches_ref + 1.0)).values

    # Phasing model: RF on hap labels (hap=3 ~ mosaic)
    rf = _rf(seed).fit(Xtr, train.hap.values)
    calls["phasing_rf"] = rf.predict(Xte) == "hap=3"

    # Refined model: multinomial LR on a small validated subset relabels the phasable sites
    val = _validation_set(train, n_validated, validate, rng)
    hap_onehot = pd.get_dummies(train.hap).reindex(columns=["hap=2", "hap=3", "hap>3"], fill_value=0).values
    Z = np.hstack([Xtr, hap_onehot])
    lr = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, C=1.0))
    lr.fit(Z[val], train.label.values[val])
    refined = lr.predict(Z)
    refined[val] = train.label.values[val]          # validated sites keep their true label
    rf2 = _rf(seed).fit(Xtr, refined)
    calls["refined_rf"] = rf2.predict(Xte) == "mosaic"

    # Upper bound: every phasable site's true genotype known
    rf3 = _rf(seed).fit(Xtr, train.label.values)
    calls["oracle_rf"] = rf3.predict(Xte) == "mosaic"
    importances = dict(sorted(zip(FEATURES, rf2.feature_importances_), key=lambda kv: -kv[1])[:10])
    return {"calls": calls, "test": test, "train": train, "importances": importances,
            "refined_label_accuracy": float((refined == train.label.values).mean())}


def score_calls(test: pd.DataFrame, call: np.ndarray) -> dict:
    truth = (test.label == "mosaic").values
    tp = int((truth & call).sum())
    fp = int((~truth & call).sum())
    fn = int((truth & ~call).sum())
    prec = tp / (tp + fp) if tp + fp else float("nan")
    rec = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * prec * rec / (prec + rec) if tp else 0.0
    return {"tp": tp, "fp": fp, "fn": fn, "precision": prec, "recall": rec, "f1": f1}


VAF_BINS = [0.02, 0.05, 0.1, 0.2, 0.4]


def benchmark(depths=(50, 100, 250), n_sites: int = 6000, seeds=(0, 1, 2), n_validated: int = 100) -> dict:
    rows, by_vaf, hap_table, imps = [], [], [], {}
    for depth in depths:
        for seed in seeds:
            cand, _ = simulate_candidates(n_sites, depth, seed=seed)
            res = run_workflow(cand, n_validated, seed)
            test = res["test"]
            for arm, call in res["calls"].items():
                rows.append({"depth": depth, "seed": seed, "arm": arm, "n_test": len(test),
                             "mosaic_share": float((test.label == "mosaic").mean()),
                             **score_calls(test, call)})
                vb = pd.cut(test.vaf, VAF_BINS, right=False)
                for b, idx in test.groupby(vb, observed=True).groups.items():
                    sub = test.loc[idx]
                    by_vaf.append({"depth": depth, "seed": seed, "arm": arm, "vaf_bin": str(b),
                                   **score_calls(sub, call[idx])})
            if seed == seeds[0]:
                ph = res["train"]
                t = pd.crosstab(ph.hap, ph.label)
                for h in t.index:
                    hap_table.append({"depth": depth, "hap": h, **{c: int(t.loc[h].get(c, 0)) for c in CLASSES}})
                imps[str(depth)] = res["importances"]
                rows[-1]["refined_label_accuracy"] = res["refined_label_accuracy"]
    return {"rows": rows, "by_vaf": by_vaf, "hap_table": hap_table, "importances": imps}


def features_from_bam(bam_path: str, chrom: str, pos: int, ref_base: str, alt_base: str,
                      min_mapq: int = 0) -> dict:
    """The same feature set for one site of a real BAM (1-based pos). Requires pysam."""
    import pysam   # optional: not installed in the default environment
    rows = []
    with pysam.AlignmentFile(bam_path) as bam:
        for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_mapping_quality=min_mapq,
                              stepper="nofilter", ignore_orphans=False):
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.query_position is None:
                    continue
                aln = pr.alignment
                base = aln.query_sequence[pr.query_position]
                if base not in (ref_base, alt_base):
                    continue
                cig = aln.cigartuples or []
                rows.append({"alt": base == alt_base, "strand": int(aln.is_reverse),
                             "baseq": aln.query_qualities[pr.query_position], "mapq": aln.mapping_quality,
                             "qpos": pr.query_position, "mismatches": max(0, aln.get_tag("NM") - 1) if aln.has_tag("NM") else 0,
                             "clipped": any(op in (4, 5) for op, _ in cig), "hap": ""})
    return features(pd.DataFrame(rows))
