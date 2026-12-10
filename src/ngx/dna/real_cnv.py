"""Low-pass CNV calling on real genomes: 1000 Genomes 30x CRAMs, read depth from the CRAM index.

Read depth without downloading reads. A CRAM index (.crai, ~1.4 MB) lists every slice of the
file: reference, first aligned position, span. The NYGC 1000 Genomes CRAMs hold 10,000 reads per
slice (checked: a 3-slice region held 30,646 reads, the excess being reads that overlap from the
neighbouring slice), so reads per bin = sum over slices of 10,000 x (overlap / span). This is the
`goleft indexcov` idea (Pedersen et al., GigaScience 2017). The bins carry the library's real GC
bias, mappability, duplicates and MAPQ-0 reads, because nothing was filtered.

Low-pass sequencing is a random subset of a library's reads, so a 0.1x genome is made by keeping
each read with probability 0.1 / full coverage (binomial thinning of the real bin counts).

Truth
  sex     chrX copy number from the 1000 Genomes pedigree: males carry one X, so against a
          female panel of normals their chrX sits at log2 ratio -1.
  events  rare (AF < 5%) PASS deletions and duplications of 500 kb or more from the 1000 Genomes
          high-coverage SV callset (Byrska-Bishop et al., Cell 2022: GATK-SV + svtools + Absinthe
          on the same 30x data). These are the events scored for sensitivity: a low-pass call is
          checked against calls made from 30x data.
  false   a call that overlaps no DEL/DUP/multi-allelic CNV of 100 kb or more that the callset
          gives this genome (any filter, any frequency). Calls on smaller or common CNVs are
          counted separately: they are real copy-number changes, just not scored events.

Mappability has no track here: a bin is kept when its depth across the normal panel is within
0.6-1.4x of the median and stable across normals (a data-driven blacklist, as QDNAseq builds
from 1000 Genomes residuals), and when the reference has under 10% N.
"""
from __future__ import annotations

import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from ngx import paths
from ngx.dna import cnv as C

DIR = paths.ROOT / "data" / "real" / "1kg"
GC_TSV = paths.ROOT / "data" / "real" / "grch38" / "gc_100kb.tsv"
KG = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage"
SOURCES = {
    "cram_index": KG + "/1000G_2504_high_coverage.sequence.index",
    "related_index": KG + "/1000G_698_related_high_coverage.sequence.index",
    "pedigree": KG + "/20130606_g1k_3202_samples_ped_population.txt",
    "sv_truth": KG + "/working/20210124.SV_Illumina_Integration/1KGP_3202.gatksv_svtools_novelins.freeze_V3.wAF.vcf.gz",
    "reference_gc": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz",
}
CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X"]]       # crai reference ids 0..22
READS_PER_SLICE = 10_000
BIN = 500_000
X = 22


# --------------------------------------------------------------------------- inputs
def read_sequence_index(p: Path) -> pd.DataFrame:
    """ENA sequence.index: '##' comment lines, then a '#'-prefixed header."""
    with open(p) as f:
        lines = [ln for ln in f if not ln.startswith("##")]
    header = lines[0].lstrip("#").rstrip("\n").split("\t")
    rows = [ln.rstrip("\n").split("\t") for ln in lines[1:] if ln.strip()]
    n = len(header)
    # the 698-related index has an extra empty field after POPULATION, shifting later columns
    rows = [r[:11] + r[12:] if len(r) == n + 1 and r[11] == "" else r for r in rows]
    return pd.DataFrame([(r + [""] * n)[:n] for r in rows], columns=header)


def sample_table() -> pd.DataFrame:
    """One row per sample: CRAM URL, read count, sex, population."""
    rows = []
    for name in ("1000G_2504_high_coverage.sequence.index", "1000G_698_related_high_coverage.sequence.index"):
        p = DIR / name
        if not p.exists():
            urllib.request.urlretrieve(f"{KG}/{name}", p)
        t = read_sequence_index(p)
        rows.append(t[["ENA_FILE_PATH", "SAMPLE_NAME", "READ_COUNT", "BASE_COUNT"]])
    s = pd.concat(rows).drop_duplicates("SAMPLE_NAME")
    s["url"] = s.ENA_FILE_PATH.str.replace("ftp://", "https://", regex=False)
    ped = pd.read_csv(DIR / "20130606_g1k_3202_samples_ped_population.txt", sep=r"\s+")
    s = s.merge(ped[["SampleID", "Sex", "Population", "Superpopulation"]], left_on="SAMPLE_NAME",
                right_on="SampleID")
    s["sex"] = s.Sex.map({1: "male", 2: "female"})
    s["coverage"] = pd.to_numeric(s.BASE_COUNT, errors="coerce") / 3.1e9   # 4 related samples lack counts
    return s[["SAMPLE_NAME", "url", "READ_COUNT", "coverage", "sex", "Population", "Superpopulation"]] \
        .rename(columns={"SAMPLE_NAME": "sample"}).reset_index(drop=True)


def all_svs(path: Path | None = None, min_size: int = 100_000) -> pd.DataFrame:
    """Deletions, duplications and multi-allelic CNVs >= min_size, one row per (event, carrier).
    Biallelic DEL/DUP carriers come from GT; multi-allelic CNV carriers from FORMAT/CN != 2."""
    import pysam
    vf = pysam.VariantFile(str(path or DIR / "sv_100kb.vcf.gz"))
    rows = []
    for r in vf:
        t = r.info.get("SVTYPE")
        if r.chrom not in CHROMS or t not in ("DEL", "DUP", "CNV") or r.stop - r.pos < min_size:
            continue
        af = r.info.get("AF")
        af = float(af[0]) if isinstance(af, tuple) and af and af[0] is not None else np.nan
        common = {"chrom": r.chrom, "start": r.pos, "end": r.stop, "size": r.stop - r.pos,
                  "is_pass": "PASS" in r.filter.keys(), "af": af, "id": r.id}
        if t == "CNV":
            # copy number per sample (a string field); in multi-copy regions the usual copy
            # number is not 2, so a carrier differs from the record's median
            cns = {}
            for smp, call in r.samples.items():
                v = call.get("CN") if "CN" in call else None
                v = v[0] if isinstance(v, tuple) else v
                if v not in (None, "."):
                    cns[smp] = int(v)
            if not cns:
                continue
            base = int(np.median(list(cns.values())))
            for smp, cn in cns.items():
                if cn != base:
                    rows.append({"sample": smp, "svtype": "DEL" if cn < base else "DUP",
                                 "n_alt": min(2, abs(cn - base)), "multiallelic": True, **common})
            continue
        for smp, call in r.samples.items():
            gt = call.get("GT")
            n_alt = sum(1 for a in (gt or ()) if a not in (None, 0))
            if n_alt:
                rows.append({"sample": smp, "svtype": t, "n_alt": n_alt, "multiallelic": False, **common})
    return pd.DataFrame(rows)


def truth_events(sv: pd.DataFrame, min_size: int = 500_000, max_af: float = 0.05) -> pd.DataFrame:
    """The events scored for sensitivity: rare PASS biallelic DEL/DUP of at least min_size."""
    return sv[sv.is_pass & ~sv.multiallelic & (sv["size"] >= min_size) & (sv.af < max_af)]


def fetch_crai(samples: pd.DataFrame, workers: int = 6) -> None:
    d = DIR / "crai"
    d.mkdir(exist_ok=True)

    def get(row):
        out = d / f"{row['sample']}.crai"
        if out.exists() and out.stat().st_size > 100_000:
            return
        for attempt in range(5):
            try:
                urllib.request.urlretrieve(row["url"] + ".crai", out)
                if out.read_bytes()[:2] == b"\x1f\x8b":      # gzip; some ENA .crai are empty folders
                    return
                out.unlink()
                return
            except OSError:
                time.sleep(5 * (attempt + 1))
    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(get, samples.to_dict("records")))


# --------------------------------------------------------------------------- depth from the index
def bin_layout() -> pd.DataFrame:
    """500 kb bins for chr1-22, X with GC (ACGT fraction) and N fraction from 100 kb GC bins."""
    g = pd.read_csv(GC_TSV, sep="\t")
    g = g[g.chrom.isin(CHROMS)].copy()
    g["bin"] = g.start // BIN
    g["acgt"] = (1 - g.n_frac) * (g.end - g.start)
    agg = g.groupby(["chrom", "bin"], sort=False).apply(
        lambda t: pd.Series({"gc": np.average(t.gc, weights=t.acgt + 1e-9), "n_frac": 1 - t.acgt.sum() / (t.end - t.start).sum()}),
        include_groups=False).reset_index()
    agg["chrom_idx"] = agg.chrom.map({c: i for i, c in enumerate(CHROMS)})
    agg = agg.sort_values(["chrom_idx", "bin"]).reset_index(drop=True)
    agg["start"] = agg.bin * BIN
    return agg


def crai_counts(path: Path, layout: pd.DataFrame) -> np.ndarray:
    """Reads per bin from a .crai: each slice's 10,000 reads spread evenly over its span."""
    t = pd.read_csv(path, sep="\t", header=None, compression="gzip", usecols=[0, 1, 2],
                    names=["ref", "start", "span"])
    t = t[(t.ref >= 0) & (t.ref < len(CHROMS)) & (t.span > 0)]
    offset = np.zeros(len(CHROMS) + 1, dtype=int)
    per = layout.groupby("chrom_idx").size().reindex(range(len(CHROMS)), fill_value=0).values
    offset[1:] = np.cumsum(per)
    counts = np.zeros(len(layout))
    s, e, r = t.start.values - 1, t.start.values - 1 + t.span.values, t.ref.values
    b0, b1 = s // BIN, (e - 1) // BIN
    same = b0 == b1
    idx = offset[r[same]] + np.minimum(b0[same], per[r[same]] - 1)
    np.add.at(counts, idx, READS_PER_SLICE)
    for si, ei, ri, a, b in zip(s[~same], e[~same], r[~same], b0[~same], b1[~same]):
        span = ei - si
        for k in range(a, min(b, per[ri] - 1) + 1):
            ov = min(ei, (k + 1) * BIN) - max(si, k * BIN)
            counts[offset[ri] + k] += READS_PER_SLICE * ov / span
    return counts


def load_counts(samples: list[str], layout: pd.DataFrame) -> dict[str, np.ndarray]:
    cache = DIR / "counts_500kb.npz"
    have = dict(np.load(cache)) if cache.exists() else {}
    for s in samples:
        p = DIR / "crai" / f"{s}.crai"
        if s not in have and p.exists():
            have[s] = crai_counts(p, layout)
    np.savez_compressed(cache, **have)
    return {s: have[s] for s in samples if s in have}


# --------------------------------------------------------------------------- pipeline on real bins
def thin(counts: np.ndarray, full_cov: float, cov: float, rng) -> np.ndarray:
    return rng.binomial(np.round(counts).astype(np.int64), min(1.0, cov / full_cov))


def build_genome(layout: pd.DataFrame, normals: dict[str, np.ndarray], male: dict[str, bool]) -> C.Genome:
    """Genome for the cnv module; 'mappability' = 1 for bins kept by the data-driven blacklist.
    Male chrX depth is doubled first, so X bins are judged at a diploid baseline."""
    on_x = layout.chrom_idx.values == X
    M = np.array([v * np.where(on_x & male[s], 2.0, 1.0) / np.median(v[~on_x]) for s, v in normals.items()])
    med = np.median(M, axis=0)
    L = np.log2(np.clip(M, 1e-3, None))
    spread = np.median(np.abs(L - np.log2(np.clip(med, 1e-3, None))), axis=0)
    base = (layout.n_frac.values < 0.1) & (med > 0.6) & (med < 1.4) & (spread < 0.15)
    # Copy-number polymorphic bins: after each normal's GC correction, >= 2 normals deviate from
    # the panel median by > 0.25 log2. Judged on the normals only (never on test genomes).
    dev = np.full(L.shape, 0.0)
    for i in range(len(L)):
        y = L[i].copy()
        y[base] = C.lowess_gc(L[i][base], layout.gc.values[base])
        dev[i] = y
    dev = dev - np.median(dev, axis=0)
    polymorphic = (np.abs(dev) > 0.25).sum(axis=0) >= 2
    ok = base & ~polymorphic
    return C.Genome(bin_kb=BIN // 1000, chrom=layout.chrom_idx.values, start=(layout.start.values // 1000),
                    gc=layout.gc.values, mappability=ok.astype(float), bin_effect=np.ones(len(layout)))


def pon_profile(g: C.Genome, counts: list[np.ndarray], full_cov: list[float], cov: float, rng) -> np.ndarray:
    prof = []
    for c, fc in zip(counts, full_cov):
        x, keep = C.log2_ratio(C.Sample(thin(c, fc, cov, rng)), g)
        full = np.full(len(g.chrom), np.nan)
        full[keep] = x
        prof.append(full)
    return np.nanmedian(np.array(prof), axis=0)


def to_events(sv: pd.DataFrame, layout: pd.DataFrame) -> list[C.Event]:
    first = layout.reset_index().groupby("chrom_idx")["index"].min().to_dict()
    ev = []
    for r in sv.itertuples():
        ci = CHROMS.index(r.chrom)
        a, b = first[ci] + (r.start - 1) // BIN, first[ci] + -(-r.end // BIN)
        cn = (2 - r.n_alt) if r.svtype == "DEL" else 2 + r.n_alt
        ev.append(C.Event(ci, int(a), int(b), int(cn)))
    return ev


def run(coverages=(0.05, 0.1, 0.25, 1.0), methods=C.SEGMENTERS, n_pon: int = 20, seed: int = 0,
        log=print) -> dict:
    t0 = time.time()
    samples = pd.read_csv(DIR / "selected_samples.tsv", sep="\t")
    sv = pd.read_csv(DIR / "sv_truth.tsv", sep="\t")
    layout = bin_layout()
    counts = load_counts(samples["sample"].tolist(), layout)
    samples = samples[samples["sample"].isin(counts)].reset_index(drop=True)
    # full coverage as the index sees it (reads x 150 bp over the binned genome), so that
    # thinning to 'cov' means the same thing for every sample
    gsize = len(layout) * BIN
    samples["coverage"] = [counts[s].sum() * 150 / gsize for s in samples["sample"]]
    pon_s = samples[samples.role == "pon"]
    g = build_genome(layout, {s: counts[s] for s in pon_s["sample"]},
                     dict(zip(pon_s["sample"], pon_s.sex == "male")))
    auto_keep = (g.mappability > 0) & (g.chrom < X)
    log(f"{len(samples)} genomes; {int(auto_keep.sum())} of {int((g.chrom < X).sum())} autosomal bins kept")
    rng = np.random.default_rng(seed)
    rows, sex_rows, examples = [], [], {}
    fem_pon = pon_s[pon_s.sex == "female"]
    test = samples[samples.role != "pon"]
    for cov in coverages:
        pon = pon_profile(g, [counts[s] for s in fem_pon["sample"]], fem_pon.coverage.tolist(), cov, rng)
        for s in test.itertuples():
            c = thin(counts[s.sample], s.coverage, cov, rng)
            x, keep = C.log2_ratio(C.Sample(c), g, pon)
            kept = np.where(keep)[0]
            on_x = g.chrom[kept] == X
            # chrX copy-number changes the 30x callset itself sees (cell lines can lose or gain an X)
            xsv = sv[(sv["sample"] == s.sample) & (sv.chrom == "chrX")]
            sex_rows.append({"coverage": cov, "sample": s.sample, "sex": s.sex,
                             "chrX_log2": float(np.median(x[on_x])), "noise_sd": C._noise_sd(x[~on_x]),
                             "x_del_mb": float(xsv[xsv.svtype == "DEL"]["size"].sum() / 1e6),
                             "x_dup_mb": float(xsv[xsv.svtype == "DUP"]["size"].sum() / 1e6)})
            # autosomes only for event calling; chrX is the sex check above
            xa, ka = x[~on_x], kept[~on_x]
            mine = sv[sv["sample"] == s.sample]
            te = truth_events(mine)
            pairs = [(e, sz) for e, sz in zip(to_events(te, layout), te["size"]) if e.chrom < X]
            ev, true_mb = [p[0] for p in pairs], [p[1] / 1e6 for p in pairs]
            known = [e for e in to_events(mine, layout) if e.chrom < X]     # any DEL/DUP/CNV >= 100 kb
            for m in methods:
                calls = C.call_segments(xa, ka, g.chrom, m)
                r = C.evaluate(ev, calls)
                unexplained = [c for c in calls if not any(
                    c.chrom == e.chrom and C._overlap(e.start_bin, e.end_bin, c.start_bin, c.end_bin) > 0 for e in known)]
                # Found (default): same-direction calls cover >= 50% of the event's usable bins.
                # The 30x callset splits whole-chromosome and arm-level gains (cell-line aneuploidy)
                # into pieces; a correct whole-chromosome call then fails reciprocal overlap with
                # every piece, so reciprocal overlap is kept as a second, stricter column.
                cov_by = {d: np.zeros(len(g.chrom), bool) for d in ("gain", "loss")}
                for cl in calls:
                    cov_by[cl.direction][cl.start_bin:cl.end_bin] = True
                for e, f, tmb in zip(ev, r["found"], true_mb):
                    usable = int(g.mappability[e.start_bin:e.end_bin].sum())
                    ub = g.mappability[e.start_bin:e.end_bin] > 0
                    hit = cov_by[e.direction][e.start_bin:e.end_bin][ub]
                    frac_cov = float(hit.mean()) if ub.any() else 0.0
                    rows.append({"coverage": cov, "sample": s.sample, "role": s.role, "method": m,
                                 "kind": "event", "chrom": CHROMS[e.chrom], "size_mb": round(tmb, 3),
                                 "span_mb": (e.end_bin - e.start_bin) * BIN / 1e6,
                                 "svtype": "DEL" if e.cn < 2 else "DUP", "cn": e.cn, "usable_bins": usable,
                                 "found": frac_cov >= 0.5, "found_reciprocal": bool(f), "covered_frac": frac_cov})
                rows.append({"coverage": cov, "sample": s.sample, "role": s.role, "method": m, "kind": "genome",
                             "n_calls": r["n_calls"], "false_calls": len(unexplained),
                             "calls_on_smaller_or_common_cnv": r["n_false"] - len(unexplained),
                             "noise_sd": C._noise_sd(xa)})
                if cov == 0.1 and m == "cbs" and s.role == "carrier" and len(examples) < 6:
                    examples[s.sample] = {"bin": ka.tolist(), "chrom": g.chrom[ka].tolist(), "log2": np.round(xa, 3).tolist(),
                                          "events": [{"chrom": e.chrom, "start": e.start_bin, "end": e.end_bin, "cn": e.cn} for e in ev],
                                          "calls": [{"chrom": cl.chrom, "start": cl.start_bin, "end": cl.end_bin,
                                                     "log2": cl.log2, "direction": cl.direction} for cl in calls]}
        log(f"  coverage {cov}: done ({time.time() - t0:.0f}s)")
    return {"rows": rows, "sex": sex_rows, "examples": examples,
            "n_samples": {k: int(v) for k, v in samples.role.value_counts().items()},
            "bins_kept": int(auto_keep.sum()), "bins_total": int((g.chrom < X).sum()), "sources": SOURCES}


def select_samples(n_pon_each: int = 10, n_normal: int = 20, max_carriers: int = 100, seed: int = 0) -> pd.DataFrame:
    """Carriers of rare large PASS DEL/DUP, a sex-balanced panel of normals, and extra normals that
    carry no CNV of 500 kb or more at any frequency.

    Carriers are taken largest event first (every carrier of an event >= 2 Mb, then >= 1 Mb, then
    the rest at random): 78% of the rare events are 0.5-1 Mb, which 500 kb bins barely resolve,
    so a random draw would hold almost no large events."""
    st = sample_table()
    sv = all_svs()
    sv = sv[sv["sample"].isin(st["sample"])]
    ev = truth_events(sv)
    biggest = ev.groupby("sample")["size"].max().sample(frac=1, random_state=seed)
    order = pd.cut(biggest, [0, 1e6, 2e6, np.inf], labels=[2, 1, 0]).astype(int).sort_values(kind="stable")
    carriers = pd.Series(order.index[:max_carriers])
    any_large = set(sv[sv["size"] >= 500_000]["sample"])
    pool = st[~st["sample"].isin(any_large)]
    pon = pd.concat([pool[pool.sex == s].sample(n_pon_each, random_state=seed) for s in ("female", "male")])
    rest = pool[~pool["sample"].isin(pon["sample"])].sample(n_normal, random_state=seed + 1)
    sel = pd.concat([pon.assign(role="pon"), rest.assign(role="normal"),
                     st[st["sample"].isin(carriers)].assign(role="carrier")], ignore_index=True)
    sel.to_csv(DIR / "selected_samples.tsv", sep="\t", index=False)
    sv[sv["sample"].isin(sel["sample"])].to_csv(DIR / "sv_truth.tsv", sep="\t", index=False)
    return sel
