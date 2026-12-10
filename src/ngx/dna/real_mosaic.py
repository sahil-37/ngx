"""Mosaic SNV calling on real reads: GIAB HG002 300x Illumina vs the GIAB HG002 mosaic benchmark.

Truth: GIAB HG002 GRCh38 Mosaic SNV benchmark v1.1 (NIST). 85 mosaic SNVs, all confidently
above 5% VAF, in benchmark regions covering 2.46 Gb. Inside those regions, any other candidate is
confidently not a mosaic variant at VAF above 5% (sites that were uncertain were cut out of the
regions).

Candidates, as in MosaicForecast's single-sample setting (alt >= 3, 0.02 <= VAF < 0.4):
  mosaic   the 85 benchmark variants
  refhom   every other Strelka2 SNV candidate inside the benchmark regions (Strelka2 was run on
           the same 300x data with HG002 as tumour and HG003 + HG004 as normal, so this list
           holds the low-VAF noise a single-sample caller sees: errors, paralogs, low-level
           systematic artifacts). There are about 29k of them, so a random subset is fetched and
           each fetched site carries a weight of (population / sampled).
  het      germline heterozygous SNVs (GIAB v4.2.1) inside the regions. They become
           candidates when sampling pushes their VAF below 0.4, which is common at 50x and rare at
           300x. A random subset is fetched and weighted to the 1.79M in the regions.

Reads come from the GIAB 300x BAM (remote, indexed; ~0.4 s per site). A window of +-700 bp
holds both mates, so a candidate can be phased with a nearby GIAB germline het. Lower depths
are made by keeping each fragment with probability depth / full depth (hashing the read name with
a seed, so mates stay together).

Precision is weighted: TP / (TP + sum of weights of false positives). Recall counts the 85
benchmark variants directly.
"""
from __future__ import annotations

import json
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

from ngx import paths
from ngx.dna import mosaic as M

GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab"
BAM_URL = (GIAB + "/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/"
           "NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam")
SOURCES = {
    "reads": BAM_URL,
    "mosaic_truth": GIAB + "/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV/",
    "germline_truth": GIAB + "/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/",
}
WINDOW = 700
DIR = paths.ROOT / "data" / "real" / "giab_mosaic"


# --------------------------------------------------------------------------- site selection
def _pysam():
    import pysam
    return pysam


def load_strata(n_neg: int = 8000, n_het: int = 2000, seed: int = 0) -> pd.DataFrame:
    """The sites to fetch: every mosaic, a random subset of other candidates and of germline hets."""
    pysam = _pysam()
    c = pd.read_csv(DIR / "candidates_300x.tsv", sep="\t")
    rng = np.random.default_rng(seed)
    het_vcf = pysam.VariantFile(str(DIR / "germline_het_snv_in_bed.vcf.gz"))
    n_het_pop = sum(1 for _ in het_vcf.fetch())
    het_keys = set()
    # drop germline sites from the candidate pool: they belong to the het stratum
    hv = pysam.VariantFile(str(DIR / "germline_het_snv.vcf.gz"))
    is_germ = np.array([any(True for _ in hv.fetch(ch, p - 1, p)) for ch, p in zip(c.chrom, c.pos)])
    pos = c[c.mosaic].assign(stratum="mosaic", label="mosaic", weight=1.0)
    negpool = c[~c.mosaic & ~is_germ]
    neg = negpool.sample(min(n_neg, len(negpool)), random_state=seed)
    neg = neg.assign(stratum="candidate", label="refhom", weight=len(negpool) / len(neg))
    # germline hets: reservoir-free sampling by index
    pick = set(rng.choice(n_het_pop, n_het, replace=False).tolist())
    rows = []
    for i, rec in enumerate(het_vcf.fetch()):
        if i in pick:
            rows.append({"chrom": rec.chrom, "pos": rec.pos, "ref": rec.ref, "alt": rec.alts[0]})
            het_keys.add((rec.chrom, rec.pos))
    het = pd.DataFrame(rows).assign(stratum="het", label="het", weight=n_het_pop / n_het)
    cols = ["chrom", "pos", "ref", "alt", "stratum", "label", "weight"]
    sites = pd.concat([pos[cols], neg[cols], het[cols]], ignore_index=True)
    sites["site"] = np.arange(len(sites))
    meta = {"n_candidates_300x": int(len(c)), "n_mosaic": int(c.mosaic.sum()),
            "n_candidate_pool": int(len(negpool)), "n_germline_in_candidates": int(is_germ.sum()),
            "n_het_population": int(n_het_pop), "n_neg_sampled": int(len(neg)), "n_het_sampled": n_het}
    (DIR / "strata.json").write_text(json.dumps(meta, indent=2))
    sites.to_csv(DIR / "sites.tsv", sep="\t", index=False)
    return sites


# --------------------------------------------------------------------------- read fetching
_BAM = None
_HETS = None


def _init_worker():
    """Open the remote BAM (index cached in the working directory) and the local germline VCF."""
    global _BAM, _HETS
    pysam = _pysam()
    old, _BAM = _BAM, None
    if old is not None:
        try:
            old.close()
        except OSError:      # a handle broken by a failed range request cannot close cleanly
            pass
    _BAM = pysam.AlignmentFile(BAM_URL)
    _HETS = _HETS or pysam.VariantFile(str(DIR / "germline_het_snv.vcf.gz"))


def _site_reads(chrom: str, pos: int, ref: str, alt: str) -> tuple[pd.DataFrame, dict]:
    """One row per fragment covering the site; hap alleles at the best nearby germline het."""
    p0 = pos - 1
    snps = {r.pos - 1: (r.ref, r.alts[0]) for r in _HETS.fetch(chrom, max(0, p0 - WINDOW), p0 + WINDOW + 1)
            if r.pos != pos and len(r.ref) == 1 and len(r.alts[0]) == 1}
    frag: dict[str, dict] = {}
    for a in _BAM.fetch(chrom, max(0, p0 - WINDOW), p0 + WINDOW + 1):
        if a.is_secondary or a.is_supplementary or a.is_qcfail or a.is_duplicate or a.is_unmapped:
            continue
        pairs = dict((rp, qp) for qp, rp in a.get_aligned_pairs(matches_only=True))
        seq, qual = a.query_sequence, a.query_qualities
        f = frag.setdefault(a.query_name, {"snp": {}})
        for sp, (sr, sa) in snps.items():
            qp = pairs.get(sp)
            if qp is not None and qual[qp] >= 13:
                b = seq[qp]
                f["snp"].setdefault(sp, "R" if b == sr else "A" if b == sa else "")
        qp = pairs.get(p0)
        if qp is None or "base" in f:
            continue
        b = seq[qp]
        nm = a.get_tag("NM") if a.has_tag("NM") else 0
        cig = a.cigartuples or []
        f.update({"base": b, "strand": int(a.is_reverse), "baseq": qual[qp], "mapq": a.mapping_quality,
                  "qpos": qp, "mismatches": max(0, nm - (b != ref)),
                  "clipped": any(op in (4, 5) for op, _ in cig)})
    # best SNP: most fragments that cover both the site and the SNP
    cover = {sp: sum(1 for f in frag.values() if "base" in f and f["snp"].get(sp)) for sp in snps}
    best = max(cover, key=cover.get) if cover and max(cover.values()) > 0 else None
    rows = []
    for name, f in frag.items():
        if "base" not in f or f["base"] not in (ref, alt):
            continue
        h = f["snp"].get(best, "") if best is not None else ""
        rows.append({"qname": name, "alt": f["base"] == alt, "strand": f["strand"], "baseq": f["baseq"],
                     "mapq": f["mapq"], "qpos": f["qpos"], "mismatches": f["mismatches"],
                     "clipped": f["clipped"], "snp": h})
    return pd.DataFrame(rows), {"snp_pos": None if best is None else best + 1, "n_snps": len(snps)}


def _fetch_chunk(chunk: list[dict], out: str) -> str:
    frames, meta = [], []
    for s in chunk:
        # The server answers bursts of range requests with 503s, which htslib reports as a
        # truncated file: back off, reopen, retry.
        for attempt in range(6):
            try:
                r, m = _site_reads(s["chrom"], int(s["pos"]), s["ref"], s["alt"])
                break
            except (OSError, ValueError):
                time.sleep(min(60, 5 * 2 ** attempt))
                try:
                    _init_worker()
                except OSError:
                    pass
        else:
            meta.append({"site": s["site"], "error": True})
            continue
        frames.append(r.assign(site=s["site"]))
        meta.append({"site": s["site"], **m})
    reads = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    pd.to_pickle({"reads": reads, "meta": meta}, out)
    return out


def fetch(sites: pd.DataFrame, workers: int = 3, chunk: int = 50, log=print) -> None:
    """Fetch reads for every site in chunks (resumable: finished chunks are skipped)."""
    d = DIR / "reads"
    d.mkdir(parents=True, exist_ok=True)
    recs = sites.to_dict("records")
    jobs = [(recs[i:i + chunk], str(d / f"chunk_{i // chunk:05d}.pkl.gz")) for i in range(0, len(recs), chunk)]
    todo = [j for j in jobs if not Path(j[1]).exists()]
    log(f"{len(jobs) - len(todo)} of {len(jobs)} chunks already fetched")
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=_init_worker) as ex:
        futs = [ex.submit(_fetch_chunk, c, o) for c, o in todo]
        for i, f in enumerate(as_completed(futs), 1):
            f.result()
            if i % 10 == 0 or i == len(futs):
                log(f"  {i}/{len(futs)} chunks, {time.time() - t0:.0f}s")


def load_reads() -> tuple[pd.DataFrame, pd.DataFrame]:
    reads, meta = [], []
    for p in sorted((DIR / "reads").glob("chunk_*.pkl.gz")):
        o = pd.read_pickle(p)
        reads.append(o["reads"])
        meta += o["meta"]
    return pd.concat(reads, ignore_index=True), pd.DataFrame(meta)


# --------------------------------------------------------------------------- features at a depth
def _keep(qnames: pd.Series, frac: float, seed: int) -> np.ndarray:
    u = np.fromiter((zlib.crc32(f"{seed}:{q}".encode()) for q in qnames), dtype=np.uint64, count=len(qnames))
    return (u / 2 ** 32) < frac


def site_table(reads: pd.DataFrame, sites: pd.DataFrame, depth: float | None, full_depth: float,
               seed: int = 0, min_alt: int = 3, vaf_range=(0.02, 0.4)) -> pd.DataFrame:
    """Candidates at one depth: features, hap class, phasable flag, label and weight."""
    r = reads if depth is None else reads[_keep(reads.qname, min(1.0, depth / full_depth), seed)]
    rows = []
    for site, g in r.groupby("site", sort=False):
        n_alt = int(g.alt.sum())
        vaf = n_alt / len(g)
        if n_alt < min_alt or not (vaf_range[0] <= vaf < vaf_range[1]):
            continue
        g = g.assign(hap=np.where(g.snp != "", np.where(g.alt, "A", "R") + "-" + g.snp, ""))
        alt_phased = int(((g.hap != "") & g.alt).sum())
        rows.append({"site": site, **M.features(g), "hap": M.haplotype_class(g), "phasable": alt_phased >= 2})
    t = pd.DataFrame(rows)
    return t.merge(sites[["site", "chrom", "pos", "stratum", "label", "weight"]], on="site")


def weighted_score(test: pd.DataFrame, call: np.ndarray, n_pos: int) -> dict:
    """Precision with negatives weighted back to their population; recall over all positives."""
    truth = (test.label == "mosaic").values
    tp = int((truth & call).sum())
    fp_w = float(test.weight.values[~truth & call].sum())
    prec = tp / (tp + fp_w) if tp + fp_w else float("nan")
    rec = tp / n_pos if n_pos else float("nan")
    f1 = 2 * prec * rec / (prec + rec) if tp else 0.0
    return {"tp": tp, "fp_weighted": fp_w, "fp_sites": int((~truth & call).sum()), "n_pos": n_pos,
            "precision": prec, "recall": rec, "f1": f1}


def evaluate(depths=(50, 100, 200, None), seeds=(0, 1, 2), log=print) -> dict:
    sites = pd.read_csv(DIR / "sites.tsv", sep="\t")
    reads, meta = load_reads()
    het_sites = sites.site[sites.stratum == "het"]
    het_reads = reads[reads.site.isin(het_sites)]
    # germline hets sit in ordinary sequence; fall back to all sites before any are fetched
    full = float((het_reads if len(het_reads) else reads).groupby("site").size().median())
    log(f"{reads.site.nunique()} sites with reads; full depth (median at germline hets) {full:.0f}")
    out_rows, hap_rows, imps, comp = [], [], {}, []
    for depth in depths:
        for seed in (seeds if depth is not None else seeds[:1]):
            t = site_table(reads, sites, depth, full, seed)
            dlab = "full" if depth is None else str(depth)
            n_pos = int((t.label == "mosaic").sum())
            comp.append({"depth": dlab, "seed": seed, **{f"n_{k}": int(v) for k, v in t.label.value_counts().items()},
                         **{f"w_{k}": float(v) for k, v in t.groupby("label").weight.sum().items()},
                         "phasable_rate": float(t.phasable.mean()),
                         "mosaic_phasable": int(t[t.label == "mosaic"].phasable.sum())})
            res = M.run_workflow(t, n_validated=100, seed=seed, validate="by_hap")
            test = res["test"]
            n_pos_test = int((test.label == "mosaic").sum())
            for arm, call in res["calls"].items():
                out_rows.append({"depth": dlab, "seed": seed, "arm": arm, "n_test": len(test),
                                 "candidates_mosaic": n_pos, **weighted_score(test, call, n_pos_test)})
            if seed == seeds[0]:
                ph = res["train"]
                ct = pd.crosstab(ph.hap, ph.label)
                for h in ct.index:
                    hap_rows.append({"depth": dlab, "hap": h, **{c: int(ct.loc[h].get(c, 0)) for c in ("mosaic", "het", "refhom")},
                                     **{f"w_{c}": float(ph[(ph.hap == h) & (ph.label == c)].weight.sum())
                                        for c in ("mosaic", "het", "refhom")}})
                imps[dlab] = res["importances"]
            log(f"  depth {dlab} seed {seed}: {len(t)} candidates ({n_pos} mosaic), test {len(test)} "
                f"({n_pos_test} mosaic)")
    return {"rows": out_rows, "hap_table": hap_rows, "importances": imps, "composition": comp,
            "full_depth": full, "strata": json.loads((DIR / "strata.json").read_text()),
            "sources": SOURCES, "fetch_errors": int(meta.get("error", pd.Series(dtype=bool)).fillna(False).sum())}


def main(n_neg: int = 8000, n_het: int = 2000, workers: int = 3, log=print) -> dict:
    sites = pd.read_csv(DIR / "sites.tsv", sep="\t") if (DIR / "sites.tsv").exists() else load_strata(n_neg, n_het)
    fetch(sites, workers=workers, log=log)
    return evaluate(log=log)

