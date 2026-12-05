"""C3 Missing / unmatched cell types.

Stressor: leave-one-type-out. Type t is removed from the reference (and its markers) but stays
in the bulk. Repeated for every t. Plus a natural case: WholeBlood bulk vs PBMC references,
which lack neutrophils (~50-80% of blood cells).

Evaluation keeps ABSOLUTE fractions and adds a 'missing' row:
  truth    : known types at their true fractions, missing = true fraction of t (or non-PBMC cells)
  estimate : known types as estimated, missing = the method's unknown/other compartment (0 for
             closed sum-to-one methods)

Arms
  nnls           closed, frozen reference C                          (baseline)
  dssc3_adaptive closed, C adapted to the bulk (lc=10, >=1000 iters)  (mitigation: adaptive C)
  dssc_unknown   DSSC3 + free 'unknown' column (lc = 0 on it)         (mitigation: unknown column)
  epic_open      no sum-to-one, deficit reported as 'other'          (mitigation: open compartment)
  nnls_oracle    NNLS with the full reference (upper bound; not a mitigation)
"""
from __future__ import annotations

import time
import warnings

import numpy as np
import pandas as pd

from ngx import tasks as T
from ngx.challenges._common import take_samples
from ngx.challenges.base import Arm, ChallengeOutput, Record, as_dicts, curve, deltas, run_arm, score_records
from ngx.core.metrics import pcc, rmse
from ngx.deconv import hierarchy
from ngx.io.rds_export import WB_TYPES

ID = "c3_missing_types"
TITLE = "Missing or unmatched cell types"
QUESTION = ("When a cell type in the bulk is absent from the reference, do an unknown column, "
            "an open compartment or an adaptive C limit the damage to the other estimates?")

ARMS = [
    Arm("nnls", "nnls", role="baseline"),
    Arm("dssc3_adaptive", "dssc3", params={"lc": 10.0, "min_iter": 1000},
        note="moderate lc and >= 1000 iterations so C actually adapts to the bulk"),
    Arm("dssc_unknown", "dssc_unknown"),
    Arm("epic_open", "epic_open"),
]
ORACLE = Arm("nnls_oracle", "nnls", role="reference")
OPEN_ROWS = ("unknown", "other")


def _known(t, e):
    k = [r for r in t.index if r != "missing"]
    return t.loc[k], e.loc[k]


def _renorm(df):
    return df / df.sum(axis=0).replace(0, 1)


METRICS = {
    "known_rmse_abs": (lambda t, e: rmse(*[x.values for x in _known(t, e)]), False),
    "known_pcc_renorm": (lambda t, e: pcc(*[_renorm(x).values for x in _known(t, e)]), True),
    "missing_abs_err": (lambda t, e: float(np.mean(np.abs(e.loc["missing"] - t.loc["missing"]))), False),
    "missing_pcc": (lambda t, e: pcc(t.loc["missing"], e.loc["missing"]), True),
    "P_rmse": (lambda t, e: rmse(t.values, e.values), False),
}

DEFAULT = {"seeds": [0, 1], "n_samples": 300,
           "datasets": ["pancreas", "mixture:RatBrain", "mixture:CellLines", "mixture:LiverBrainLung"],
           "wholeblood_refs": ["3pbmcs", "5pbmcs"]}
QUICK = {"seeds": [0], "n_samples": 100, "datasets": ["pancreas", "mixture:RatBrain"],
         "wholeblood_refs": ["3pbmcs"]}


def _estimate_frame(P: pd.DataFrame, known: list[str], emap=None) -> pd.DataFrame:
    if emap:
        P = hierarchy.aggregate(P, emap, other="other", renormalise=False)
    out = P.reindex(known).fillna(0.0)
    extra = [r for r in P.index if r not in known]
    out.loc["missing"] = P.loc[extra].sum(axis=0) if extra else 0.0
    return out


def _run(arm, unit, X, ref, mk, Pt, known, emap=None):
    t0 = time.time()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = run_arm(arm, X, ref, mk)
    except Exception as e:
        rec = Record(unit=unit, arm=arm.name, role=arm.role, seconds=time.time() - t0)
        rec.error = repr(e)[:300]
        return rec
    Pe = _estimate_frame(res.P, known, emap)[Pt.columns]
    return Record(unit=unit, arm=arm.name, role=arm.role, Pt=Pt, Pe=Pe, seconds=time.time() - t0)


def _loo(dataset, X, P, ref, mk, seed, records, log):
    for t in P.index:
        keep = [x for x in P.index if x != t]
        ref_t = ref.subset_types(keep)
        mk_t = {k: v for k, v in mk.items() if k != t}
        Pt = P.loc[keep].copy()
        Pt.loc["missing"] = P.loc[t]
        unit = {"dataset": dataset, "stressor": "leave_one_out", "level": t, "seed": seed}
        for arm in ARMS:
            records.append(_run(arm, unit, X, ref_t, mk_t, Pt, keep))
        # oracle: full reference; its estimate of t plays the 'missing' row
        rec = _run(ORACLE, unit, X, ref, mk, Pt, keep)
        records.append(rec)
        log(f"  [C3] {dataset} drop={t} seed={seed}")


def run(cfg: dict | None = None, quick: bool = False, log=print) -> ChallengeOutput:
    cfg = {**DEFAULT, **(QUICK if quick else {}), **(cfg or {})}
    t_start = time.time()
    records: list[Record] = []
    for ds in cfg["datasets"]:
        if ds == "pancreas":
            for seed in cfg["seeds"]:
                task = T.controlled_task("segerstolpe", ("segerstolpe", "baron", "muraro"),
                                         n_samples=300, seed=seed)
                X, P = take_samples(task.X, task.P_true, cfg["n_samples"], seed)
                ref, mk = task.meta["refs"]["segerstolpe"]
                _loo("pancreas", X, P, ref, mk, seed, records, log)
        else:
            task = T.mixture_task(ds.split(":", 1)[1])
            _loo(ds, task.X, task.P_true, task.ref, task.marker_genes("de"), 0, records, log)

    for r in cfg["wholeblood_refs"]:
        task = T.wholeblood_task(r)
        from ngx.io.rds_export import load_wholeblood
        wb = load_wholeblood()
        Pk = wb.meta["P_all"].loc[WB_TYPES, task.X.columns]
        Pt = Pk.copy()
        Pt.loc["missing"] = 1 - Pk.sum(axis=0)
        unit = {"dataset": f"wholeblood:{r}", "stressor": "natural_missing", "level": "neutrophils+other",
                "seed": 0}
        for arm in ARMS:
            records.append(_run(arm, unit, task.X, task.ref, task.marker_genes("de"), Pt, WB_TYPES,
                                emap=hierarchy.PBMC_TO_PBMC5))
        log(f"  [C3] wholeblood natural ref={r}")

    results = score_records(records, ID, METRICS)
    dl = deltas(records, "nnls", METRICS)
    errors = [r.error for r in records if hasattr(r, "error")]
    b = results[results.arm.isin(["nnls", "nnls_oracle"]) & (results.metric == "known_rmse_abs")]
    s = b.groupby(["dataset", "arm"])["value"].mean().unstack()
    sanity = {"known_rmse_abs_nnls_vs_oracle": s.round(4).to_dict(orient="index"),
              "degrades": bool((s["nnls"] > s.get("nnls_oracle", s["nnls"])).mean() > 0.5) if "nnls_oracle" in s else None}
    capture = (results[results.metric.isin(["missing_abs_err", "missing_pcc"])]
               .groupby(["dataset", "arm", "metric"])["value"].mean().unstack().round(4))
    return ChallengeOutput(
        id=ID, title=TITLE, question=QUESTION, baseline="nnls",
        primary=["known_rmse_abs", "known_pcc_renorm", "missing_abs_err"],
        results=results, deltas=dl, sanity=sanity,
        plots={"capture": capture.reset_index().to_dict(orient="records"),
               "by_type": {m: curve(results, m) for m in ("known_rmse_abs", "missing_abs_err")}},
        arms=as_dicts(ARMS) + as_dicts([ORACLE]),
        notes=[f"{len(errors)} arm runs failed: {errors[:3]}" if errors else "all arm runs succeeded",
               "Fractions are absolute; closed methods necessarily report missing = 0.",
               "WholeBlood: unmapped PBMC reference types (NK T, DC, megakaryocytes) count toward 'missing'."],
        seconds=time.time() - t_start)
