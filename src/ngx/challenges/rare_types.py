"""C5 Rare cell populations under a dominant type.

Design: a dominant type makes up >= 95% of every bulk; one rare type is planted at
0.25 / 0.5 / 1 / 2 / 5% (2000 cells per bulk, so 0.25% = 5 cells). Stressor 'cohort_size' varies
how many bulks share each abundance level (2 / 10 / 40), which is what sample-sample similarity
(Ss) can pool over.

Arms (baseline: NNLS on DE markers)
  wnnls_de / music_lite_de        relative-error or cross-subject variance gene weighting   (a)
  dssc3_l1_0 / dssc3_cohort_ss    DSSC3 without vs with the sample-similarity penalty         (b)
  nnls_digital / wnnls_digital    zero-background 'digital' markers                           (c)

Metrics on the rare type: abs error, relative error, false-zero rate (estimate < 1e-4 while
present), PCC across bulks; plus overall P_rmse. Detection-limit curves (mean estimate per true
level) are exported for plotting.
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd

from ngx import tasks as T
from ngx.challenges._common import evaluate_arm
from ngx.challenges.base import STANDARD, Arm, ChallengeOutput, as_dicts, curve, deltas, score_records
from ngx.core.metrics import pcc

ID = "c5_rare_types"
TITLE = "Rare cell populations"
QUESTION = ("Do gene weighting, cohort-wide sample similarity and zero-background markers lower "
            "the detection limit for a rare type under a >= 95% dominant type?")

ARMS = [
    Arm("nnls_de", "nnls", role="baseline", markers="de"),
    Arm("wnnls_de", "wnnls", markers="de"),
    Arm("music_lite_de", "music_lite", markers="de"),
    Arm("dssc3_l1_0", "dssc3", markers="de", params={"l1": 0.0}),
    Arm("dssc3_cohort_ss", "dssc3", markers="de", params={"l1": 1.0}),
    Arm("nnls_digital", "nnls", markers="digital"),
    Arm("wnnls_digital", "wnnls", markers="digital"),
]

DEFAULT = {"seeds": [0, 1, 2], "cohort_sizes": [2, 10, 40],
           "designs": [("segerstolpe", "alpha", "delta"), ("baron", "beta", "gamma")],
           "levels": [0.0025, 0.005, 0.01, 0.02, 0.05], "n_cells": 2000}
QUICK = {"seeds": [0], "cohort_sizes": [10], "designs": [("segerstolpe", "alpha", "delta")]}


def rare_metrics(rare: str):
    def rows(t, e):
        return t.loc[rare].to_numpy(float), e.loc[rare].to_numpy(float)

    def abs_err(t, e):
        a, b = rows(t, e)
        return float(np.mean(np.abs(b - a)))

    def rel_err(t, e):
        a, b = rows(t, e)
        return float(np.mean(np.abs(b - a) / np.maximum(a, 1e-9)))

    def false_zero(t, e):
        a, b = rows(t, e)
        m = a > 0
        return float(np.mean(b[m] < 1e-4)) if m.any() else np.nan

    return {"rare_abs_err": (abs_err, False), "rare_rel_err": (rel_err, False),
            "rare_false_zero": (false_zero, False),
            "rare_pcc": (lambda t, e: pcc(*rows(t, e)), True)}


def _digital(task):
    m = task.markers.get("digital")
    if not m:
        from ngx.scrna import markers as mk
        m = mk.digital_markers(task.ref.C, task.ref.frac_expr, top_n=50)
        if sum(len(v) for v in m.values()) < 2 * len(task.ref.types):
            m = mk.digital_markers(task.ref.C, task.ref.frac_expr, bg_rel=0.1, bg_frac=0.2, top_n=50)
        task.markers["digital"] = m
    return m


def run(cfg: dict | None = None, quick: bool = False, log=print) -> ChallengeOutput:
    cfg = {**DEFAULT, **(QUICK if quick else {}), **(cfg or {})}
    t_start = time.time()
    results, dls, records, detection, marker_counts = [], [], [], {}, {}
    for ds, dom, rare in cfg["designs"]:
        recs = []
        for n_per in cfg["cohort_sizes"]:
            for seed in cfg["seeds"]:
                task = T.rare_task(ds, dom, rare, levels=tuple(cfg["levels"]), n_per_level=n_per,
                                   n_cells=cfg["n_cells"], seed=seed)
                mks = {"de": task.marker_genes("de"), "digital": _digital(task)}
                marker_counts[ds] = {k: {t: len(g) for t, g in v.items()} for k, v in mks.items()}
                unit = {"dataset": f"{ds}:{rare}", "stressor": "cohort_size", "level": n_per, "seed": seed}
                for arm in ARMS:
                    rec = evaluate_arm(arm, unit, task.X, task.ref, mks[arm.markers], task.P_true)
                    recs.append(rec)
                    if rec.Pe is not None:
                        lv = pd.Series(task.P_true.loc[rare].values).round(4)
                        est = pd.Series(rec.Pe.loc[rare].values)
                        d = detection.setdefault(f"{ds}:{rare}|n={n_per}", {}).setdefault(arm.name, {})
                        for level, val in est.groupby(lv.values).mean().items():
                            d.setdefault(str(level), []).append(float(val))
                log(f"  [C5] {ds} rare={rare} cohort={n_per} seed={seed}")
        m = {**STANDARD, **rare_metrics(rare)}
        results.append(score_records(recs, ID, m))
        dls.append(deltas(recs, "nnls_de", m))
        records += recs
    results = pd.concat(results, ignore_index=True)
    dl = pd.concat(dls, ignore_index=True)
    det = {k: {arm: {lv: float(np.mean(v)) for lv, v in lvls.items()} for arm, lvls in arms.items()}
           for k, arms in detection.items()}
    # sanity: relative error of the baseline at the lowest vs highest abundance
    sanity = {}
    for k, arms in det.items():
        base = arms.get("nnls_de", {})
        if base:
            lv = sorted(base, key=float)
            lo, hi = float(lv[0]), float(lv[-1])
            sanity[k] = {"baseline_rel_err_lowest": abs(base[lv[0]] - lo) / lo,
                         "baseline_rel_err_highest": abs(base[lv[-1]] - hi) / hi}
            sanity[k]["degrades"] = sanity[k]["baseline_rel_err_lowest"] > sanity[k]["baseline_rel_err_highest"]
    errors = [r.error for r in records if hasattr(r, "error")]
    return ChallengeOutput(
        id=ID, title=TITLE, question=QUESTION, baseline="nnls_de",
        primary=["rare_abs_err", "rare_rel_err", "rare_false_zero", "rare_pcc"],
        results=results, deltas=dl, sanity=sanity,
        plots={"detection_curves": det, "marker_counts": marker_counts,
               "curves": {mm: curve(results, mm) for mm in ("rare_abs_err", "rare_rel_err", "rare_false_zero")}},
        arms=as_dicts(ARMS),
        notes=[f"{len(errors)} arm runs failed: {errors[:3]}" if errors else "all arm runs succeeded",
               "Detection curves: mean estimated rare fraction per planted level (x) per arm."],
        seconds=time.time() - t_start)
