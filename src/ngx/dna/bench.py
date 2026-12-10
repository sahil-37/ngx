"""Run the three DNA benchmarks and write runs/dna/<name>.json for the API and UI."""
from __future__ import annotations

import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ngx import paths

DNA = ["pooled", "cnv", "mosaic"]


def out_dir() -> Path:
    d = paths.RUNS / "dna"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (bool, np.bool_)):
        return bool(o)
    if isinstance(o, (float, np.floating)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def run_pooled(quick: bool = False) -> dict:
    from ngx.dna import pooled
    kw = dict(pools=(10, 20, 40), depths=(100, 1000), carriers=(1, 3), reps=10) if quick else {}
    rows = pooled.benchmark(**kw)
    designs = [pooled.design_stats(pooled.random_design(100, m, 3, 0, distinct=d)) | {"distinct": d}
               for m in (10, 15, 20, 30, 40) for d in (False, True)]
    return {"rows": rows, "designs": designs, "people": 100,
            "note": ("100 people, each in 3 of m pools. One rare variant per trial with 1-3 carriers "
                     "(10% of carriers homozygous); pool depths vary with CV 0.2; error rate 0.1%. "
                     "'exact' = the carrier set is recovered exactly.")}


def run_cnv(quick: bool = False) -> dict:
    from ngx.dna import cnv
    kw = dict(coverages=(0.05, 0.25, 1.0), reps=2) if quick else dict(reps=6)
    full = cnv.benchmark(**kw)
    mos = cnv.benchmark(coverages=(0.1, 0.5, 1.0) if not quick else (0.5,), reps=3 if not quick else 1,
                        methods=("cbs", "hmm"), use_pon=(True,), mosaic=0.5)
    sens = (full.groupby(["coverage", "size_mb", "method", "pon"]).found.mean().reset_index())
    fc = (full.drop_duplicates(["coverage", "method", "pon", "rep"])
          .groupby(["coverage", "method", "pon"])[["false_calls", "noise_sd"]].mean().reset_index())
    msens = mos.groupby(["coverage", "size_mb", "method"]).found.mean().reset_index()
    # one example genome for the profile plot
    g = cnv.make_genome()
    rng = np.random.default_rng(7)
    ev = cnv.plant_events(g, rng=rng)
    s = cnv.simulate_sample(g, 0.1, ev, rng=rng)
    pon = cnv.panel_of_normals(g, 0.1)
    x, keep = cnv.log2_ratio(s, g, pon)
    kept = np.where(keep)[0]
    calls = cnv.call_segments(x, kept, g.chrom, "hmm")
    example = {"coverage": 0.1, "bin": kept.tolist(), "chrom": g.chrom[kept].tolist(),
               "log2": np.round(x, 3).tolist(),
               "events": [{"chrom": e.chrom, "start": e.start_bin, "end": e.end_bin, "cn": e.cn} for e in ev],
               "calls": [{"chrom": c.chrom, "start": c.start_bin, "end": c.end_bin, "log2": c.log2,
                          "direction": c.direction} for c in calls]}
    return {"sensitivity": sens.to_dict(orient="records"), "false_calls": fc.to_dict(orient="records"),
            "mosaic_sensitivity": msens.to_dict(orient="records"), "example": example,
            "bin_kb": g.bin_kb, "n_bins": len(g.chrom),
            "note": ("22 autosomes in 500 kb bins. Each genome carries 10 events (2 each of 1, 2, 5, 10, "
                     "20 Mb): deletions, duplications and some homozygous deletions. Found = a "
                     "same-direction call with 50% reciprocal overlap. Counts carry a sample-specific "
                     "GC bias and bin effects shared by all samples (what a panel of 10 normals "
                     "removes).")}


def run_mosaic(quick: bool = False) -> dict:
    from ngx.dna import mosaic
    kw = dict(depths=(100,), n_sites=2500, seeds=(0,)) if quick else {}
    res = mosaic.benchmark(**kw)
    res["note"] = ("Candidates (alt >= 3, 0.02 <= VAF < 0.4) from a read-level simulator: mosaics, "
                   "germline hets, heterogeneous sequencing artifacts and paralog/CNV repeats. ~30% "
                   "are phasable with a nearby germline SNP. Models train on phasable sites only and "
                   "are scored on the non-phasable ones, as in MosaicForecast. 'refined_rf' uses 100 "
                   "validated sites; 'oracle_rf' knows every phasable site's true genotype.")
    return res


def run_real_mosaic(quick: bool = False) -> dict:
    from ngx.dna import real_mosaic
    return real_mosaic.main() if not quick else real_mosaic.evaluate(depths=(100,), seeds=(0,))


def run_real_cnv(quick: bool = False) -> dict:
    from ngx.dna import real_cnv
    if not (real_cnv.DIR / "selected_samples.tsv").exists():
        sel = real_cnv.select_samples()
        real_cnv.fetch_crai(sel)
    return real_cnv.run(coverages=(0.1,) if quick else (0.05, 0.1, 0.25, 1.0))


def run_real_pooled(quick: bool = False) -> dict:
    from ngx.dna import real_pooled
    if not (real_pooled.DIR / "people.tsv").exists():
        real_pooled.select_people()
    return real_pooled.run(pools=(20,) if quick else (10, 20, 30, 40), depths=(300,) if quick else (100, 300, 1000))


FUNCS = {"pooled": run_pooled, "cnv": run_cnv, "mosaic": run_mosaic,
         "real_pooled": run_real_pooled, "real_cnv": run_real_cnv, "real_mosaic": run_real_mosaic}
REAL = ["real_pooled", "real_cnv", "real_mosaic"]


def run_all(only: list[str] | None = None, quick: bool = False, log=print) -> Path:
    d = out_dir()
    for name in only or DNA:
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = FUNCS[name](quick)
        res["seconds"] = round(time.time() - t0, 1)
        res["quick"] = quick
        (d / f"{name}.json").write_text(json.dumps(_clean(res)))
        log(f"[{name}] {res['seconds']}s -> {d / (name + '.json')}")
    return d


def summary_tables(d: Path | None = None) -> dict[str, pd.DataFrame]:
    """Headline tables for the README / CLI."""
    d = d or out_dir()
    out = {}
    if (d / "pooled.json").exists():
        p = pd.DataFrame(json.loads((d / "pooled.json").read_text())["rows"])
        out["pooled_exact"] = p.pivot_table(index=["pools", "depth"], columns="decoder", values="exact_rate").round(2)
    if (d / "mosaic.json").exists():
        m = pd.DataFrame(json.loads((d / "mosaic.json").read_text())["rows"])
        out["mosaic"] = m.groupby(["depth", "arm"])[["precision", "recall", "f1"]].mean().round(3)
    if (d / "cnv.json").exists():
        c = pd.DataFrame(json.loads((d / "cnv.json").read_text())["sensitivity"])
        out["cnv"] = c.pivot_table(index=["coverage", "size_mb"], columns=["method", "pon"], values="found").round(2)
    return out
