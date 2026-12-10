"""Copy-number calling from low-pass whole-genome sequencing (0.05-1x).

Reads are counted in fixed bins. Raw counts depend on copy number but also on GC content
(PCR / library bias, sample-specific), mappability and bin-specific effects shared across
samples. The pipeline:

  1. bin counts  -> drop low-mappability bins, divide by mappability
  2. GC LOWESS   -> remove the sample's count-vs-GC curve
  3. normalise   -> log2 ratio vs the sample median, or vs a panel of normals (PoN), which
                    also removes the bin effects shared by every sample
  4. segment     -> circular binary segmentation (CBS), PELT (L2 cost), or a 5-state HMM
  5. call        -> segments whose mean log2 ratio passes a gain / loss threshold

The simulator plants deletions (CN 1), duplications (CN 3) and homozygous deletions (CN 0),
optionally mosaic (only a fraction of cells), on a genome of 22 autosomes.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

GENOME_MB = [249, 243, 198, 191, 182, 171, 159, 146, 141, 136, 135, 134,
             115, 107, 102, 90, 83, 80, 59, 64, 47, 51]            # GRCh38 autosomes, rounded
READ_LEN = 150
SEGMENTERS = ["cbs", "pelt", "hmm"]


@dataclass
class Genome:
    bin_kb: int
    chrom: np.ndarray        # chromosome index per bin
    start: np.ndarray        # bin start (kb)
    gc: np.ndarray
    mappability: np.ndarray
    bin_effect: np.ndarray   # multiplicative, shared by all samples (what a PoN learns)


def make_genome(bin_kb: int = 500, seed: int = 0) -> Genome:
    rng = np.random.default_rng(seed)
    chrom, start = [], []
    for c, mb in enumerate(GENOME_MB):
        nb = mb * 1000 // bin_kb
        chrom.append(np.full(nb, c))
        start.append(np.arange(nb) * bin_kb)
    chrom, start = np.concatenate(chrom), np.concatenate(start)
    n = len(chrom)
    # GC: a smooth AR(1) process around 41%
    gc = np.empty(n)
    gc[0] = 0.41
    for i in range(1, n):
        gc[i] = 0.41 + 0.93 * (gc[i - 1] - 0.41) + rng.normal(0, 0.018)
    gc = np.clip(gc, 0.3, 0.62)
    mapp = np.where(rng.random(n) < 0.04, rng.uniform(0.1, 0.8, n), rng.uniform(0.95, 1.0, n))
    bin_effect = np.exp(rng.normal(0, 0.06, n))
    return Genome(bin_kb, chrom, start, gc, mapp, bin_effect)


@dataclass
class Event:
    chrom: int
    start_bin: int
    end_bin: int           # exclusive
    cn: int
    cell_fraction: float = 1.0

    @property
    def direction(self) -> str:
        return "gain" if self.cn > 2 else "loss"


@dataclass
class Sample:
    counts: np.ndarray
    events: list[Event] = field(default_factory=list)
    coverage: float = 0.1


def plant_events(g: Genome, sizes_mb=(1, 2, 5, 10, 20), per_size: int = 2, mosaic: float = 1.0,
                 hom_del_frac: float = 0.1, rng=None) -> list[Event]:
    rng = rng or np.random.default_rng()
    events, used = [], np.zeros(len(g.chrom), bool)
    for size in sizes_mb:
        nb = max(1, int(round(size * 1000 / g.bin_kb)))
        for _ in range(per_size):
            for _try in range(200):
                c = rng.integers(len(GENOME_MB))
                idx = np.where(g.chrom == c)[0]
                if len(idx) <= nb + 4:
                    continue
                s = idx[0] + 2 + rng.integers(len(idx) - nb - 4)
                if used[s - 2:s + nb + 2].any():
                    continue
                used[s:s + nb] = True
                r = rng.random()
                cn = 0 if r < hom_del_frac else (1 if r < 0.55 else 3)
                events.append(Event(int(c), int(s), int(s + nb), cn, mosaic))
                break
    return events


def simulate_sample(g: Genome, coverage: float, events: list[Event] | None = None,
                    overdispersion: float = 0.001, rng=None) -> Sample:
    """Counts ~ NegBin with mean = reads/bin x GC bias x mappability x bin effect x CN/2."""
    rng = rng or np.random.default_rng()
    events = events or []
    lam = coverage * g.bin_kb * 1000 / READ_LEN
    # sample-specific GC curve: a gentle hump, different for each library
    peak, width, tilt = rng.normal(0.45, 0.02), rng.uniform(0.12, 0.2), rng.normal(0, 0.8)
    gc_bias = np.exp(-((g.gc - peak) / width) ** 2) * np.exp(tilt * (g.gc - 0.41))
    gc_bias /= gc_bias.mean()
    cn = np.full(len(g.chrom), 2.0)
    for e in events:
        cn[e.start_bin:e.end_bin] = 2 + e.cell_fraction * (e.cn - 2)
    mu = lam * gc_bias * g.mappability * g.bin_effect * np.maximum(cn, 0.02) / 2
    r = 1 / overdispersion
    counts = rng.poisson(rng.gamma(r, mu / r))
    return Sample(counts=counts, events=events, coverage=coverage)


# --------------------------------------------------------------------------- correction
def lowess_gc(log_counts: np.ndarray, gc: np.ndarray, frac: float = 0.3) -> np.ndarray:
    from statsmodels.nonparametric.smoothers_lowess import lowess
    fit = lowess(log_counts, gc, frac=frac, return_sorted=False)
    return log_counts - fit


def log2_ratio(sample: Sample, g: Genome, pon: np.ndarray | None = None,
               min_mappability: float = 0.9) -> tuple[np.ndarray, np.ndarray]:
    """-> (log2 ratio per kept bin, kept-bin mask). `pon`: median corrected profile of normals."""
    keep = g.mappability >= min_mappability
    x = np.log2((sample.counts[keep] + 0.5) / g.mappability[keep])
    x = lowess_gc(x, g.gc[keep])
    if pon is not None:
        x = x - pon[keep]
    return x - np.median(x), keep


def panel_of_normals(g: Genome, coverage: float, n: int = 10, seed: int = 100) -> np.ndarray:
    """Median GC-corrected profile of n event-free samples, over all bins (NaN where dropped)."""
    rng = np.random.default_rng(seed)
    prof = []
    for _ in range(n):
        s = simulate_sample(g, coverage, rng=rng)
        x, keep = log2_ratio(s, g)
        full = np.full(len(g.chrom), np.nan)
        full[keep] = x
        prof.append(full)
    return np.nanmedian(np.array(prof), axis=0)


# --------------------------------------------------------------------------- segmentation
def _noise_sd(x: np.ndarray) -> float:
    d = np.diff(x)
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)) or 1e-6


def cbs(x: np.ndarray, sd: float | None = None, z: float = 5.5, min_size: int = 2,
        max_len: int | None = None) -> list[tuple[int, int]]:
    """Circular binary segmentation: in each segment, find the sub-segment [i, j) whose mean
    differs most from the rest (a t statistic over all i < j, vectorised with cumulative sums),
    split there if it exceeds z, and recurse. Unlike a single-split search, this finds short
    events in the middle of a long chromosome. No permutation p-values: z is fixed (~1 false
    split per genome at this bin count)."""
    sd = sd or _noise_sd(x)
    out = []

    def best_pair(seg):
        n = len(seg)
        cs = np.concatenate([[0.0], np.cumsum(seg)])
        tot = cs[-1]
        best = (0.0, 0, n)
        L = max_len or n
        for i in range(0, n - min_size + 1):
            j = np.arange(i + min_size, min(n, i + L) + 1)
            k = j - i
            rest = n - k
            valid = rest >= min_size          # the complement may be the left part, the right, or both
            k, j, rest = k[valid], j[valid], rest[valid]
            if len(k) == 0:
                continue
            inner = (cs[j] - cs[i]) / k
            outer = (tot - (cs[j] - cs[i])) / rest
            t = np.abs(inner - outer) / (sd * np.sqrt(1 / k + 1 / rest))
            m = int(np.argmax(t))
            if t[m] > best[0]:
                best = (float(t[m]), i, int(j[m]))
        return best

    def rec(a, b):
        if b - a < 2 * min_size:
            out.append((a, b))
            return
        t, i, j = best_pair(x[a:b])
        if t < z:
            out.append((a, b))
            return
        cuts = sorted({a, a + i, a + j, b})
        for u, v in zip(cuts[:-1], cuts[1:]):
            if v > u:
                rec(u, v) if (u, v) != (a, b) else out.append((u, v))
    rec(0, len(x))
    return sorted(out)


def pelt(x: np.ndarray, sd: float | None = None, penalty: float | None = None,
         min_size: int = 2) -> list[tuple[int, int]]:
    """PELT with an L2 (Gaussian mean-change) cost and penalty ~ 3 log n (in sd^2 units)."""
    sd = sd or _noise_sd(x)
    n = len(x)
    beta = penalty if penalty is not None else 3 * np.log(n)
    y = x / sd
    cs = np.concatenate([[0], np.cumsum(y)])
    cs2 = np.concatenate([[0], np.cumsum(y ** 2)])

    def cost(a, b):     # vectorised over a (array of starts), fixed end b
        m = b - a
        return cs2[b] - cs2[a] - (cs[b] - cs[a]) ** 2 / m

    F = np.full(n + 1, np.inf)
    F[0] = -beta
    last = np.zeros(n + 1, dtype=int)
    cand = np.array([0])
    for t in range(min_size, n + 1):
        ok = cand[t - cand >= min_size]
        if len(ok) == 0:
            continue
        vals = F[ok] + cost(ok, t) + beta
        j = int(np.argmin(vals))
        F[t], last[t] = vals[j], ok[j]
        keep = F[cand] + cost(cand, t) <= F[t] if len(cand) else np.array([], bool)
        cand = np.append(cand[keep | (t - cand < min_size)], t)
    bps, t = [], n
    while t > 0:
        bps.append((last[t], t))
        t = last[t]
    return sorted(bps)


HMM_CN = np.array([0, 1, 2, 3, 4])


def hmm(x: np.ndarray, sd: float | None = None, p_stay: float = 1 - 1e-4,
        purity: float = 1.0) -> tuple[list[tuple[int, int]], np.ndarray]:
    """5-state Gaussian HMM (CN 0..4) decoded with Viterbi; -> (segments, state per bin)."""
    sd = sd or _noise_sd(x)
    cn_eff = 2 + purity * (HMM_CN - 2)
    means = np.log2(np.maximum(cn_eff, 0.15) / 2)
    K, n = len(means), len(x)
    logp_trans = np.full((K, K), np.log((1 - p_stay) / (K - 1)))
    np.fill_diagonal(logp_trans, np.log(p_stay))
    prior = np.log(np.where(HMM_CN == 2, 0.96, 0.01))
    em = -0.5 * ((x[:, None] - means[None, :]) / sd) ** 2
    V = np.empty((n, K))
    ptr = np.empty((n, K), dtype=np.int8)
    V[0] = prior + em[0]
    for i in range(1, n):
        s = V[i - 1][:, None] + logp_trans
        ptr[i] = np.argmax(s, axis=0)
        V[i] = s[ptr[i], np.arange(K)] + em[i]
    path = np.empty(n, dtype=int)
    path[-1] = int(np.argmax(V[-1]))
    for i in range(n - 1, 0, -1):
        path[i - 1] = ptr[i, path[i]]
    segs, a = [], 0
    for i in range(1, n + 1):
        if i == n or path[i] != path[a]:
            segs.append((a, i))
            a = i
    return segs, HMM_CN[path]


# --------------------------------------------------------------------------- calling + evaluation
@dataclass
class Call:
    chrom: int
    start_bin: int
    end_bin: int
    log2: float
    direction: str


def call_segments(x: np.ndarray, kept_idx: np.ndarray, chrom: np.ndarray, method: str = "binseg",
                  gain: float = 0.2, loss: float = -0.25, min_bins: int = 2, **kw) -> list[Call]:
    """Segment each chromosome separately; call segments past the gain / loss thresholds.
    `kept_idx` maps positions in x back to genome bins."""
    calls = []
    sd = _noise_sd(x)
    for c in np.unique(chrom[kept_idx]):
        pos = np.where(chrom[kept_idx] == c)[0]
        xc = x[pos]
        if method == "cbs":
            segs = cbs(xc, sd, **kw)
        elif method == "pelt":
            segs = pelt(xc, sd, **kw)
        elif method == "hmm":
            segs = hmm(xc, sd, **kw)[0]
        else:
            raise ValueError(method)
        for a, b in segs:
            if b - a < min_bins:
                continue
            m = float(np.mean(xc[a:b]))
            if m >= gain or m <= loss:
                calls.append(Call(int(c), int(kept_idx[pos[a]]), int(kept_idx[pos[b - 1]] + 1), m,
                                  "gain" if m > 0 else "loss"))
    return merge_calls(calls)


def merge_calls(calls: list[Call], max_gap: int = 1) -> list[Call]:
    """Join adjacent same-direction calls (a noisy bin can split one event into pieces)."""
    out: list[Call] = []
    for c in sorted(calls, key=lambda c: (c.chrom, c.start_bin)):
        p = out[-1] if out else None
        if p and p.chrom == c.chrom and p.direction == c.direction and c.start_bin - p.end_bin <= max_gap:
            w1, w2 = p.end_bin - p.start_bin, c.end_bin - c.start_bin
            out[-1] = Call(p.chrom, p.start_bin, c.end_bin, (p.log2 * w1 + c.log2 * w2) / (w1 + w2), p.direction)
        else:
            out.append(c)
    return out


def _overlap(a0, a1, b0, b1) -> int:
    return max(0, min(a1, b1) - max(a0, b0))


def evaluate(events: list[Event], calls: list[Call], reciprocal: float = 0.5) -> dict:
    """An event is found if a same-direction call on its chromosome overlaps it reciprocally."""
    found = []
    matched_calls = set()
    for e in events:
        hit = False
        for j, c in enumerate(calls):
            if c.chrom != e.chrom or c.direction != e.direction:
                continue
            ov = _overlap(e.start_bin, e.end_bin, c.start_bin, c.end_bin)
            if ov >= reciprocal * (e.end_bin - e.start_bin) and ov >= reciprocal * (c.end_bin - c.start_bin):
                hit = True
                matched_calls.add(j)
        found.append(hit)
    false_calls = [c for j, c in enumerate(calls) if j not in matched_calls
                   and not any(c.chrom == e.chrom and _overlap(e.start_bin, e.end_bin, c.start_bin, c.end_bin) > 0
                               for e in events)]
    return {"found": found, "n_false": len(false_calls), "n_calls": len(calls)}


def benchmark(coverages=(0.05, 0.1, 0.25, 0.5, 1.0), sizes_mb=(1, 2, 5, 10, 20), reps: int = 6,
              methods=SEGMENTERS, use_pon=(False, True), mosaic: float = 1.0, bin_kb: int = 500,
              seed: int = 0) -> pd.DataFrame:
    """Sensitivity per (coverage, size, method, PoN) and false calls per genome."""
    g = make_genome(bin_kb, seed)
    rows = []
    for cov in coverages:
        pon = panel_of_normals(g, cov, seed=seed + 1000) if any(use_pon) else None
        rng = np.random.default_rng(seed + int(cov * 1000))
        for r in range(reps):
            ev = plant_events(g, sizes_mb, per_size=2, mosaic=mosaic, rng=rng)
            s = simulate_sample(g, cov, ev, rng=rng)
            for up in use_pon:
                x, keep = log2_ratio(s, g, pon if up else None)
                kept_idx = np.where(keep)[0]
                for m in methods:
                    kw = {"purity": mosaic} if m == "hmm" else {}
                    calls = call_segments(x, kept_idx, g.chrom, m, **kw)
                    res = evaluate(ev, calls)
                    for e, hit in zip(ev, res["found"]):
                        rows.append({"coverage": cov, "size_mb": round((e.end_bin - e.start_bin) * bin_kb / 1000, 2),
                                     "cn": e.cn, "method": m, "pon": up, "rep": r, "found": hit,
                                     "false_calls": res["n_false"], "noise_sd": _noise_sd(x)})
    return pd.DataFrame(rows)
