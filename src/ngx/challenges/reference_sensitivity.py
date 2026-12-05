"""C1 Reference sensitivity: estimates depend on which reference is used.

Stressors
  A. which reference (real): WholeBlood bulk vs LM22 (purified arrays) / 3' PBMC / 5' PBMC (scRNA)
  B. which reference (pseudo-bulk): Segerstolpe bulk vs Segerstolpe-train / Baron / Muraro
  C. reference noise: multiplicative log-normal noise of increasing sigma on the reference

Arms
  nnls                single reference                                  (baseline)
  ensemble_mean       mean of NNLS P across all references              (mitigation b)
  ensemble_weighted   per-sample 1/residual-weighted mean               (mitigation b)
  dssc3_trust         DSSC3 with a fixed large lc (always trusts the reference)
  dssc3_cv            DSSC3 with (l1, lc) chosen by masked-entry CV     (mitigation c)
Mitigation (a), scRNA-derived vs purified references, is read off stressor A by comparing
the baseline across reference levels.
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd

from ngx import tasks as T
from ngx.challenges._common import evaluate_arm, lognormal_noise, sample_scatter, take_samples
from ngx.challenges.base import (STANDARD, Arm, ChallengeOutput, Record, as_dicts, curve, deltas,
                                 score_records)
from ngx.deconv import ensemble, hierarchy
from ngx.deconv.registry import DeconvResult, prepare
from ngx.deconv.tuning import tune_dssc

ID = "c1_reference_sensitivity"
TITLE = "Reference sensitivity"
QUESTION = ("Do ensembles over references and CV-tuned reference trust (λc) reduce the "
            "dependence of estimates on the chosen reference?")

ARMS = [
    Arm("nnls", "nnls", role="baseline"),
    Arm("dssc3_trust", "dssc3", params={"lc": 1e4, "l1": 0.0}),
    Arm("dssc3_cv", "dssc3", note="l1, lc from 3-fold masked-entry CV per unit"),
]
ENSEMBLE_ARMS = ["ensemble_mean", "ensemble_weighted"]

DEFAULT = {"seeds": [0, 1, 2], "n_samples": 300, "noise_sigmas": [0.0, 0.5, 1.0, 1.5],
           "cv_grid": {"l1": [0, 0.01, 1], "l2": [0], "lc": [0, 1, 10, 100, 1000, 10000]},
           "cv_folds": 3, "cv_samples": 100, "wholeblood": True}
QUICK = {"seeds": [0], "n_samples": 150, "noise_sigmas": [0.0, 1.0], "cv_folds": 3,
         "cv_samples": 60, "cv_grid": {"l1": [0, 1], "l2": [0], "lc": [0, 10, 1000]}}


def _cv_arm(X, ref, markers, cfg, seed):
    prep = prepare(X, ref, markers, "common")
    tuned = tune_dssc(prep.X, prep.C, grid=cfg["cv_grid"], n_folds=cfg["cv_folds"],
                      max_samples=cfg["cv_samples"], max_iter=400, seed=seed)
    return tuned["best"]


def _ens_records(unit_base, levels, results_by_level, Pt, eval_types, seconds):
    """One ensemble estimate, attached to every reference level so Δ is paired per level."""
    recs = []
    for how in ("mean", "weighted"):
        Pe = ensemble.combine(list(results_by_level.values()), how=how, types=eval_types)
        Pe = hierarchy.restrict(Pe, eval_types)
        for lv in levels:
            recs.append(Record(unit={**unit_base, "level": lv}, arm=f"ensemble_{how}",
                               role="mitigation", Pt=hierarchy.restrict(Pt, eval_types),
                               Pe=Pe[Pt.columns], seconds=seconds))
    return recs


def _aggregated(res: DeconvResult, emap):
    P = hierarchy.aggregate(res.P, emap, other="other", renormalise=False) if emap else res.P
    return DeconvResult(method=res.method, P=P, info=res.info)


def run(cfg: dict | None = None, quick: bool = False, log=print) -> ChallengeOutput:
    cfg = {**DEFAULT, **(QUICK if quick else {}), **(cfg or {})}
    t_start = time.time()
    records: list[Record] = []
    spread_rows = []
    nnls, trust, cv = ARMS

    # ---- A. WholeBlood, real bulk, three references -----------------------------------
    if cfg["wholeblood"]:
        refs = {r: T.wholeblood_task(r) for r in ("lm22", "3pbmcs", "5pbmcs")}
        any_t = next(iter(refs.values()))
        unit0 = {"dataset": "wholeblood", "stressor": "which_reference", "seed": 0}
        by_level = {}
        t0 = time.time()
        for r, task in refs.items():
            unit = {**unit0, "level": r}
            mk = task.marker_genes("de")
            rec = evaluate_arm(nnls, unit, task.X, task.ref, mk, task.P_true,
                               eval_map=task.eval_map, eval_types=task.eval_types)
            records.append(rec)
            if hasattr(rec, "raw"):
                by_level[r] = _aggregated(rec.raw, task.eval_map)
            records.append(evaluate_arm(trust, unit, task.X, task.ref, mk, task.P_true,
                                        eval_map=task.eval_map, eval_types=task.eval_types))
            best = _cv_arm(task.X, task.ref, mk, cfg, 0)
            records.append(evaluate_arm(cv, unit, task.X, task.ref, mk, task.P_true,
                                        eval_map=task.eval_map, eval_types=task.eval_types,
                                        extras_fn=lambda _r, b=best: {"chosen_lc": b["lc"], "chosen_l1": b["l1"]},
                                        **best))
            log(f"  [C1] wholeblood ref={r} done")
        records += _ens_records(unit0, list(refs), by_level, any_t.P_true, any_t.eval_types,
                                time.time() - t0)
        spread_rows.append(_spread("wholeblood", by_level, any_t.eval_types))

    # ---- B + C. pancreas pseudo-bulk ----------------------------------------------------
    for seed in cfg["seeds"]:
        task = T.controlled_task("segerstolpe", ("segerstolpe", "baron", "muraro"),
                                 n_samples=300, seed=seed)   # shared cache with C2-C4
        refs = task.meta["refs"]
        X, Pt = take_samples(task.X, task.P_true, cfg["n_samples"], seed)
        unit0 = {"dataset": "pancreas", "stressor": "which_reference", "seed": seed}
        by_level = {}
        t0 = time.time()
        for name, (ref, mk) in refs.items():
            unit = {**unit0, "level": name}
            rec = evaluate_arm(nnls, unit, X, ref, mk, Pt)
            records.append(rec)
            if hasattr(rec, "raw"):
                by_level[name] = rec.raw
            records.append(evaluate_arm(trust, unit, X, ref, mk, Pt))
            best = _cv_arm(X, ref, mk, cfg, seed)
            records.append(evaluate_arm(cv, unit, X, ref, mk, Pt,
                                        extras_fn=lambda _r, b=best: {"chosen_lc": b["lc"], "chosen_l1": b["l1"]},
                                        **best))
        records += _ens_records(unit0, list(refs), by_level, Pt, list(Pt.index), time.time() - t0)
        spread_rows.append(_spread(f"pancreas_seed{seed}", by_level, list(Pt.index)))
        log(f"  [C1] pancreas which_reference seed={seed} done")

        # C. noise on the matched (intra) reference
        ref, mk = refs["segerstolpe"]
        for sigma in cfg["noise_sigmas"]:
            unit = {"dataset": "pancreas", "stressor": "reference_noise", "level": sigma, "seed": seed}
            noisy = type(ref)(C=lognormal_noise(ref.C, sigma, seed), name=f"noisy{sigma}")
            records.append(evaluate_arm(nnls, unit, X, noisy, mk, Pt))
            records.append(evaluate_arm(trust, unit, X, noisy, mk, Pt))
            best = _cv_arm(X, noisy, mk, cfg, seed)
            records.append(evaluate_arm(cv, unit, X, noisy, mk, Pt,
                                        extras_fn=lambda _r, b=best: {"chosen_lc": b["lc"], "chosen_l1": b["l1"]},
                                        **best))
            log(f"  [C1] reference_noise sigma={sigma} seed={seed} -> cv picked {best}")

    metrics = dict(STANDARD)
    results = score_records(records, ID, metrics)
    dl = deltas(records, "nnls", metrics)
    errors = [getattr(r, "error") for r in records if hasattr(r, "error")]
    sanity = _sanity(results)
    plots = {
        "curves": {m: curve(results, m) for m in ("P_pcc", "P_rmse", "chosen_lc")},
        "spread": spread_rows,
        "scatter": {f"{r.unit['dataset']}|{r.unit['level']}|{r.arm}": sample_scatter(r.Pt, r.Pe)
                    for r in records if r.Pt is not None and r.unit.get("seed", 0) == 0
                    and r.unit["stressor"] == "which_reference"},
    }
    return ChallengeOutput(
        id=ID, title=TITLE, question=QUESTION, baseline="nnls", primary=["P_pcc", "P_rmse"],
        results=results, deltas=dl, sanity=sanity, plots=plots,
        arms=as_dicts(ARMS) + [{"name": a, "method": "nnls x refs", "role": "mitigation"} for a in ENSEMBLE_ARMS],
        notes=[f"{len(errors)} arm runs failed: {errors[:3]}" if errors else "all arm runs succeeded",
               "WholeBlood truth is renormalised over the 5 flow-measured PBMC types."],
        seconds=time.time() - t_start)


def _spread(name, by_level, types):
    """Mean over samples/types of the SD of single-reference estimates across references."""
    if len(by_level) < 2:
        return {"dataset": name, "spread": float("nan")}
    Ps = [hierarchy.restrict(r.P, types).to_numpy() for r in by_level.values()]
    return {"dataset": name, "spread": float(np.mean(np.std(np.stack(Ps), axis=0))),
            "references": list(by_level)}


def _sanity(results: pd.DataFrame) -> dict:
    """Does the stressor degrade the baseline? (checked before reading mitigation Δs)"""
    out = {}
    b = results[(results.arm == "nnls") & (results.metric == "P_pcc")]
    for (ds, st), g in b.groupby(["dataset", "stressor"]):
        s = g.groupby("level")["value"].mean()
        out[f"{ds}|{st}"] = {"baseline_by_level": s.round(4).to_dict(),
                             "range": float(s.max() - s.min())}
        if st == "reference_noise":
            lv = sorted(s.index, key=float)
            out[f"{ds}|{st}"]["degrades"] = bool(s[lv[-1]] < s[lv[0]])
    return out
