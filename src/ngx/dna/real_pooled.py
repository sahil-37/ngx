"""Pooled carrier detection with real reads: in-silico pools of 100 people from 1000 Genomes 30x.

People: 100 unrelated EUR samples from the 1000 Genomes 30x (NYGC) set. Region: chr22:40.00-40.15
Mb. Truth: the 1000 Genomes high-coverage phased genotypes (SNV/indel/SV panel, 2022).

For every biallelic SNV in the region, each person's real reads are counted (MAPQ >= 20, base
quality >= 20, no duplicates / secondary / QC-fail). A pool of DNA from its members, sequenced
at depth D, gives alt reads ~ Binomial(D, sum_i w_i a_i / n_i), where a_i / n_i is member i's
observed alt fraction and w_i the member's share of the DNA (equal, or with pipetting noise).
This is the same as drawing D reads at random, with replacement, from the members' real reads.
It carries real allelic imbalance, mapping bias and sequencing errors (a non-carrier's alt reads
are real errors), plus each person's 30x sampling noise, which a physical pool would not have
(so the real-read arm is, if anything, pessimistic).

Trials
  carrier sites  SNVs with 1-3 carriers among the 100 (real carrier sets, real hom carriers)
  null sites     SNVs carried by other 1000 Genomes samples but by none of the 100: any call
                 is a false positive
The 'ideal' arm decodes the same sites and designs with the pool fractions the genotypes imply
(binomial reads, error 0.1%), isolating what real reads change.
"""
from __future__ import annotations

import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

from ngx import paths
from ngx.dna import pooled as P
from ngx.dna import real_cnv

DIR = paths.ROOT / "data" / "real" / "pooled"
REGION = ("chr22", 40_000_000, 40_150_000)
PHASED = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
          "20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
REF_FASTA = DIR / "chr22_analysis_set.fa"     # fetched by MD5 from https://www.ebi.ac.uk/ena/cram/md5/
SOURCES = {"genotypes": PHASED, "reads": real_cnv.SOURCES["cram_index"],
           "reference": "https://www.ebi.ac.uk/ena/cram/md5/ac37ec46683600f808cdd41eac1d55cd"}


# CRAMs whose .crai on ENA is an empty directory (no index, so no region queries)
NO_INDEX = {"NA12813", "NA12748", "NA07056"}


def select_people(n: int = 100, superpop: str = "EUR", seed: int = 0) -> pd.DataFrame:
    st = real_cnv.sample_table()
    st = st[~st["sample"].isin(NO_INDEX)]
    # the 2504 set is unrelated; the 698 related samples are left out
    unrel = real_cnv.read_sequence_index(real_cnv.DIR / "1000G_2504_high_coverage.sequence.index")
    st = st[st["sample"].isin(unrel.SAMPLE_NAME) & (st.Superpopulation == superpop)]
    people = st.sample(n, random_state=seed).reset_index(drop=True)
    people.to_csv(DIR / "people.tsv", sep="\t", index=False)
    return people


def genotypes(people: pd.DataFrame) -> pd.DataFrame:
    """Biallelic SNVs in the region: dosage per person (sites x people), plus AC in all 3202."""
    import pysam
    out = DIR / "region.vcf.gz"
    if not out.exists():
        import subprocess
        import sys
        bcftools = str(Path(sys.executable).parent / "bcftools")
        subprocess.run([bcftools, "view", "-r", f"{REGION[0]}:{REGION[1]}-{REGION[2]}", "-v", "snps",
                        "-m2", "-M2", "-Oz", "-o", str(out), PHASED], check=True)
    vf = pysam.VariantFile(str(out))
    names = people["sample"].tolist()
    rows, dos = [], []
    for r in vf:
        d = []
        for s in names:
            gt = r.samples[s]["GT"]
            d.append(np.nan if gt is None or None in gt else sum(a > 0 for a in gt))
        rows.append({"pos": r.pos, "ref": r.ref, "alt": r.alts[0], "ac_all": int(r.info["AC"][0])
                     if isinstance(r.info.get("AC"), tuple) else int(r.info.get("AC", 0))})
        dos.append(d)
    sites = pd.DataFrame(rows)
    G = pd.DataFrame(dos, columns=names)
    return sites, G


def _counts_one(url: str, sites: pd.DataFrame) -> np.ndarray:
    """(ref, alt) read counts at each site for one person."""
    import pysam
    for attempt in range(5):
        try:
            f = pysam.AlignmentFile(url, "rc", reference_filename=str(REF_FASTA))

            def ok(r):
                return not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail
                            or r.is_unmapped) and r.mapping_quality >= 20
            acgt = np.array(f.count_coverage(REGION[0], REGION[1] - 1, REGION[2], quality_threshold=20,
                                             read_callback=ok))
            f.close()
            idx = sites.pos.values - REGION[1]
            base = {"A": 0, "C": 1, "G": 2, "T": 3}
            ref = acgt[[base[b] for b in sites.ref], idx]
            alt = acgt[[base[b] for b in sites.alt], idx]
            return np.stack([ref, alt], axis=1)
        except (OSError, ValueError):
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"failed to read {url}")


def _counts_cached(row: dict, sites: pd.DataFrame) -> str | None:
    out = DIR / "counts" / f"{row['sample']}.npy"
    if out.exists():
        return row["sample"]
    try:
        np.save(out, _counts_one(row["url"], sites))
        return row["sample"]
    except RuntimeError:
        return None


def fetch_counts(people: pd.DataFrame, sites: pd.DataFrame, workers: int = 4, log=print) -> np.ndarray:
    """people x sites x (ref, alt); one cached file per person, failed people retried once."""
    (DIR / "counts").mkdir(exist_ok=True)
    t0 = time.time()
    rows = people.to_dict("records")
    for attempt in range(2):
        todo = [r for r in rows if not (DIR / "counts" / f"{r['sample']}.npy").exists()]
        if not todo:
            break
        with ProcessPoolExecutor(workers) as ex:      # htslib holds the GIL while decoding
            done = list(ex.map(partial(_counts_cached, sites=sites), todo))
        missing = [r for r, d in zip(todo, done) if d is None]
        log(f"read counts: {len(rows) - len(missing)} of {len(rows)} people ({time.time() - t0:.0f}s)")
        if not missing:
            break
    missing = [r["sample"] for r in people.to_dict("records") if not (DIR / "counts" / f"{r['sample']}.npy").exists()]
    if missing:
        raise RuntimeError(f"no reads for {missing}")
    return np.stack([np.load(DIR / "counts" / f"{s}.npy") for s in people["sample"]])


def _pool_obs(A, frac_alt, depth, rng, share_cv: float = 0.0, depth_cv: float = 0.2) -> tuple:
    m, n = A.shape
    w = A * (np.exp(rng.normal(0, share_cv, (m, n))) if share_cv else 1.0)
    w = w / w.sum(axis=1, keepdims=True)
    p = np.clip(w @ frac_alt, 0, 1)
    d = np.maximum(1, rng.gamma(1 / depth_cv ** 2, depth * depth_cv ** 2, m)).round().astype(int)
    return d, rng.binomial(d, p)


def run(pools=(10, 20, 30, 40), depths=(100, 300, 1000), share_cvs=(0.0, 0.2), n_null: int = 200,
        seed: int = 0, log=print) -> dict:
    people = pd.read_csv(DIR / "people.tsv", sep="\t")
    sites, G = genotypes(people)
    cnt = fetch_counts(people, sites, log=log)            # n x sites x 2
    tot = cnt.sum(axis=2)
    ok = (~G.isna().any(axis=1)).values & (tot.min(axis=0) >= 5)
    k = G.fillna(0).astype(int).gt(0).sum(axis=1).values
    carrier = np.where(ok & (k >= 1) & (k <= 3))[0]
    rng = np.random.default_rng(seed)
    null_all = np.where(ok & (k == 0) & (sites.ac_all.values > 0))[0]
    null = rng.choice(null_all, min(n_null, len(null_all)), replace=False)
    frac = cnt[:, :, 1] / np.maximum(tot, 1)              # n x sites
    # what the reads look like: alt fraction in carriers (het) and non-carriers
    g_np = G.fillna(0).astype(int).values                # sites x n
    het_fr = frac.T[g_np == 1]
    err = frac.T[(g_np == 0)][:, None].ravel()
    read_stats = {"mean_depth": float(tot.mean()), "het_alt_frac_mean": float(het_fr.mean()),
                  "het_alt_frac_sd": float(het_fr.std()), "noncarrier_alt_rate": float(err.mean()),
                  "noncarrier_any_alt": float((cnt[:, :, 1].T[g_np == 0] > 0).mean())}
    log(f"{len(sites)} SNVs, {len(carrier)} with 1-3 carriers among 100, {len(null)} null; {read_stats}")
    rows = []
    for m in pools:
        A = P.random_design(len(people), m, 3, seed)
        for depth in depths:
            for cv in share_cvs:
                for arm in ("real", "ideal"):
                    if arm == "ideal" and cv:
                        continue
                    r2 = np.random.default_rng(hash((m, depth, cv, arm, seed)) % 2 ** 32)
                    tot_k = {}
                    for kind, idx in (("carrier", carrier), ("null", null)):
                        for s in idx:
                            g = g_np[s]
                            fa = frac[:, s] if arm == "real" else g / 2 * (1 - 2e-3) + 1e-3
                            d, alt = _pool_obs(A, fa, depth, r2, share_cv=cv)
                            o = P.PoolObs(A=A, depth=d, alt=alt, g=g)
                            kk = int((g > 0).sum())
                            for dec in P.DECODERS:
                                sc = P.score(g, P.decode(dec, o))
                                key = (kind, kk, dec)
                                t = tot_k.setdefault(key, {"tp": 0, "fp": 0, "fn": 0, "exact": 0, "n": 0})
                                for f in ("tp", "fp", "fn", "exact"):
                                    t[f] += int(sc[f])
                                t["n"] += 1
                    for (kind, kk, dec), t in tot_k.items():
                        rows.append({"pools": m, "depth": depth, "share_cv": cv, "arm": arm, "kind": kind,
                                     "carriers": kk, "decoder": dec, "n_sites": t["n"],
                                     "precision": t["tp"] / (t["tp"] + t["fp"]) if t["tp"] + t["fp"] else None,
                                     "recall": t["tp"] / (t["tp"] + t["fn"]) if t["tp"] + t["fn"] else None,
                                     "exact_rate": t["exact"] / t["n"],
                                     "false_per_site": t["fp"] / t["n"]})
            log(f"  pools {m} depth {depth} done")
    kc = pd.Series(k[carrier]).value_counts().sort_index()
    return {"rows": rows, "read_stats": read_stats, "n_people": len(people), "region": list(REGION),
            "n_snvs": int(len(sites)), "n_carrier_sites": {str(a): int(b) for a, b in kc.items()},
            "n_null_sites": int(len(null)), "hom_carriers": int((g_np[carrier] == 2).sum()),
            "sources": SOURCES}
