"""Challenge x mitigation framework.

A challenge sweeps a *stressor* (how badly the problem is induced) against *arms* (one
baseline + mitigations). Each (unit, arm) evaluation yields a Record holding the evaluated
true/estimated proportion frames (types x samples) plus optional scalar extras.

Scoring
  * every Record is scored with the standard metrics plus challenge-specific metric functions
  * Δ vs baseline is computed per unit (dataset, stressor, level, seed) and paired over bulk
    samples; 95% CIs come from a paired bootstrap over samples (so even 1 seed has a CI)
  * verdict: 'helps' / 'hurts' if the CI excludes 0 in the good / bad direction, else 'no clear effect'
"""
from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

from ngx.core.metrics import pcc, rmse
from ngx.deconv.registry import DeconvResult, deconvolve

# --------------------------------------------------------------------------- arms


@dataclass
class Arm:
    name: str
    method: str
    role: str = "mitigation"             # 'baseline' | 'mitigation' | 'reference'
    markers: str = "de"                  # marker mode resolved through the task
    scaling: str = "common"
    params: dict = field(default_factory=dict)
    consensus_seeds: int | None = None
    note: str = ""


def arm_from_dict(d: dict) -> Arm:
    return Arm(**d)


def run_arm(arm: Arm, X: pd.DataFrame, ref, markers, **override) -> DeconvResult:
    params = {**arm.params, **override}
    return deconvolve(arm.method, X, ref, markers=markers, scaling=arm.scaling,
                      consensus_seeds=arm.consensus_seeds, **params)


# --------------------------------------------------------------------------- records


@dataclass
class Record:
    unit: dict                          # dataset, stressor, level, seed
    arm: str
    role: str
    Pt: pd.DataFrame | None = None      # evaluated truth, types x samples
    Pe: pd.DataFrame | None = None      # evaluated estimate (same shape)
    extras: dict = field(default_factory=dict)
    seconds: float = 0.0


MetricFn = Callable[[pd.DataFrame, pd.DataFrame], float]

STANDARD: dict[str, tuple[MetricFn, bool]] = {
    "P_pcc": (lambda t, e: pcc(t.values, e.values), True),
    "P_rmse": (lambda t, e: rmse(t.values, e.values), False),
    "P_pcc_sample": (lambda t, e: float(np.nanmean([pcc(t[c], e[c]) for c in t.columns])), True),
}


def _align(t: pd.DataFrame, e: pd.DataFrame):
    rows = [r for r in t.index if r in e.index]
    cols = [c for c in t.columns if c in e.columns]
    return t.loc[rows, cols], e.loc[rows, cols]


def score_records(records: list[Record], challenge: str,
                  metrics: dict[str, tuple[MetricFn, bool]]) -> pd.DataFrame:
    rows = []
    for r in records:
        base = {"challenge": challenge, **r.unit, "arm": r.arm, "role": r.role, "seconds": r.seconds}
        if r.Pt is not None and r.Pe is not None:
            t, e = _align(r.Pt, r.Pe)
            for m, (fn, hib) in metrics.items():
                try:
                    v = fn(t, e)
                except Exception:      # metric not defined for this unit (e.g. missing type)
                    v = np.nan
                rows.append({**base, "metric": m, "value": v, "higher_is_better": hib})
        for m, v in r.extras.items():
            hib = not any(s in m for s in ("rmse", "err", "bias_abs", "false_zero", "cond", "spread"))
            rows.append({**base, "metric": m, "value": v, "higher_is_better": hib})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- deltas

UNIT_KEYS = ["dataset", "stressor", "level", "seed"]


def _unit_key(u: dict) -> tuple:
    return tuple(str(u.get(k)) for k in UNIT_KEYS)


def paired_bootstrap(t, e_base, e_arm, fn: MetricFn, B: int = 300, seed: int = 0):
    """Δ = fn(arm) - fn(base), with a bootstrap over samples (columns)."""
    t, e_base = _align(t, e_base)
    _, e_arm = _align(t, e_arm)
    n = t.shape[1]
    d0 = fn(t, e_arm) - fn(t, e_base)
    if n < 3:
        return d0, np.nan, np.nan
    rng = np.random.default_rng(seed)
    ds = []
    for _ in range(B):
        idx = rng.integers(0, n, n)
        tt, ea, eb = t.iloc[:, idx], e_arm.iloc[:, idx], e_base.iloc[:, idx]
        tt.columns = ea.columns = eb.columns = range(n)
        try:
            ds.append(fn(tt, ea) - fn(tt, eb))
        except Exception:
            continue
    ds = np.array([d for d in ds if np.isfinite(d)])
    if ds.size < 10:
        return d0, np.nan, np.nan
    return d0, float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))


def deltas(records: list[Record], baseline: str, metrics: dict[str, tuple[MetricFn, bool]],
           B: int = 300) -> pd.DataFrame:
    by_unit: dict[tuple, dict[str, Record]] = {}
    for r in records:
        by_unit.setdefault(_unit_key(r.unit), {})[r.arm] = r
    rows = []
    for key, arms in by_unit.items():
        if baseline not in arms:
            continue
        b = arms[baseline]
        for name, r in arms.items():
            if name == baseline:
                continue
            unit = dict(zip(UNIT_KEYS, key))
            if b.Pt is not None and r.Pe is not None and b.Pe is not None:
                for m, (fn, hib) in metrics.items():
                    try:
                        d, lo, hi = paired_bootstrap(b.Pt, b.Pe, r.Pe, fn, B=B)
                    except Exception:
                        continue
                    rows.append({**unit, "arm": name, "metric": m, "delta": d, "lo": lo, "hi": hi,
                                 "higher_is_better": hib})
            for m, v in r.extras.items():
                if m in b.extras and np.isfinite(v) and np.isfinite(b.extras[m]):
                    hib = not any(s in m for s in ("rmse", "err", "bias_abs", "false_zero", "cond", "spread"))
                    rows.append({**unit, "arm": name, "metric": m, "delta": v - b.extras[m],
                                 "lo": np.nan, "hi": np.nan, "higher_is_better": hib})
    df = pd.DataFrame(rows)
    if not df.empty:
        df["verdict"] = df.apply(_verdict, axis=1)
    return df


def _verdict(row) -> str:
    lo, hi, hib = row["lo"], row["hi"], row["higher_is_better"]
    if not (np.isfinite(lo) and np.isfinite(hi)):
        good = row["delta"] > 0 if hib else row["delta"] < 0
        return "helps (no CI)" if good and row["delta"] != 0 else ("hurts (no CI)" if row["delta"] != 0 else "no change")
    if hib:
        return "helps" if lo > 0 else ("hurts" if hi < 0 else "no clear effect")
    return "helps" if hi < 0 else ("hurts" if lo > 0 else "no clear effect")


# --------------------------------------------------------------------------- challenge


@dataclass
class ChallengeOutput:
    id: str
    title: str
    question: str
    baseline: str
    primary: list[str]
    results: pd.DataFrame
    deltas: pd.DataFrame
    sanity: dict
    plots: dict
    arms: list[dict]
    notes: list[str] = field(default_factory=list)
    seconds: float = 0.0


def timed(fn, *a, **kw):
    t0 = time.time()
    out = fn(*a, **kw)
    return out, time.time() - t0


def write_output(out: ChallengeOutput, root: Path) -> Path:
    d = root / out.id
    d.mkdir(parents=True, exist_ok=True)
    out.results.to_csv(d / "results.tsv", sep="\t", index=False)
    out.deltas.to_csv(d / "deltas.tsv", sep="\t", index=False)
    summary = {
        "id": out.id, "title": out.title, "question": out.question, "baseline": out.baseline,
        "primary": out.primary, "sanity": out.sanity, "arms": out.arms, "notes": out.notes,
        "seconds": out.seconds, "verdicts": verdict_table(out).to_dict(orient="records"),
    }
    (d / "summary.json").write_text(json.dumps(summary, indent=2, default=_json_default))
    (d / "plots.json").write_text(json.dumps(out.plots, default=_json_default))
    return d


def _json_default(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (pd.DataFrame, pd.Series)):
        return json.loads(o.to_json())
    return str(o)


def verdict_table(out: ChallengeOutput) -> pd.DataFrame:
    """Aggregate Δ over units for primary metrics: mean Δ, share of units helped/hurt."""
    d = out.deltas
    if d.empty:
        return pd.DataFrame()
    d = d[d.metric.isin(out.primary)]
    g = d.groupby(["arm", "metric"])
    tab = g.agg(mean_delta=("delta", "mean"), n_units=("delta", "size"),
                helps=("verdict", lambda v: int((v == "helps").sum())),
                hurts=("verdict", lambda v: int((v == "hurts").sum()))).reset_index()

    hib = d.groupby("metric")["higher_is_better"].first()

    def overall(r):
        # A verdict needs (1) significant units in >= 1/3 of units, (2) more of them than the
        # opposite, and (3) a mean effect in the same direction. Counting units alone can call
        # an arm 'helps' while it loses on average (a few large losses vs many small wins).
        good_mean = r.mean_delta > 0 if hib[r.metric] else r.mean_delta < 0
        bad_mean = r.mean_delta < 0 if hib[r.metric] else r.mean_delta > 0
        if r.helps > r.hurts and r.helps >= max(1, r.n_units / 3) and good_mean:
            return "helps"
        if r.hurts > r.helps and r.hurts >= max(1, r.n_units / 3) and bad_mean:
            return "hurts"
        return "mixed / no clear effect"
    tab["overall"] = tab.apply(overall, axis=1)
    return tab


def curve(results: pd.DataFrame, metric: str, x: str = "level") -> dict:
    """Plot-ready stressor curve: per dataset/stressor, per arm, mean metric vs level."""
    d = results[results.metric == metric]
    out = {}
    for (ds, st), g in d.groupby(["dataset", "stressor"]):
        series = {}
        for arm, ga in g.groupby("arm"):
            s = ga.groupby(x)["value"].agg(["mean", "std", "count"]).reset_index()
            series[arm] = {"x": s[x].tolist(), "y": s["mean"].tolist(), "sd": s["std"].fillna(0).tolist()}
        out[f"{ds} | {st}"] = series
    return out


def as_dicts(arms: list[Arm]) -> list[dict]:
    return [asdict(a) for a in arms]
