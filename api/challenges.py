"""Challenge-suite results: definitions, runs, verdicts and plot data."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd
from fastapi import APIRouter, HTTPException

from ngx import paths

router = APIRouter(prefix="/challenges", tags=["challenges"])


def _clean(o):
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return None
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_clean(v) for v in o]
    return o


def _run_dirs() -> dict[str, Path]:
    """Challenge runs: runs/challenges/<id> and challenge jobs runs/jobs/<id>."""
    out = {}
    for base, prefix in ((paths.RUNS / "challenges", ""), (paths.RUNS / "jobs", "jobs/")):
        if base.exists():
            for d in base.iterdir():
                if (d / "manifest.json").exists() or any(d.glob("c*_*/summary.json")):
                    out[prefix + d.name] = d
    return out


def _resolve(run: str) -> Path:
    d = _run_dirs().get(run)
    if d is None:
        raise HTTPException(404, f"challenge run {run!r} not found")
    return d


@router.get("")
def definitions():
    from ngx.challenges.suite import describe
    return describe()


@router.get("/runs")
def runs():
    out = []
    for name, d in _run_dirs().items():
        m = json.loads((d / "manifest.json").read_text()) if (d / "manifest.json").exists() else {}
        done = sorted(p.parent.name for p in d.glob("c*_*/summary.json"))
        out.append({"run": name, "quick": m.get("quick", name.endswith("quick")),
                    "created": m.get("created"), "complete": (d / "report.md").exists(),
                    "challenges": done})
    return sorted(out, key=lambda r: r.get("created") or "", reverse=True)


@router.get("/runs/{run:path}/report")
def report(run: str):
    f = _resolve(run) / "report.md"
    if not f.exists():
        raise HTTPException(404, "report not written yet (run still in progress?)")
    return {"markdown": f.read_text()}


@router.get("/runs/{run:path}/{cid}")
def challenge(run: str, cid: str):
    d = _resolve(run) / cid
    if not (d / "summary.json").exists():
        raise HTTPException(404, f"{cid} not in run {run}")
    summary = json.loads((d / "summary.json").read_text())
    plots = json.loads((d / "plots.json").read_text()) if (d / "plots.json").exists() else {}
    res = pd.read_csv(d / "results.tsv", sep="\t")
    means = (res.groupby(["dataset", "stressor", "level", "arm", "metric"], dropna=False)["value"]
             .mean().reset_index())
    deltas = pd.read_csv(d / "deltas.tsv", sep="\t") if (d / "deltas.tsv").stat().st_size > 1 else pd.DataFrame()
    if not deltas.empty:
        # Recompute verdicts with the current rule, so runs written by older code read the same.
        from types import SimpleNamespace

        from ngx.challenges.base import verdict_table
        summary["verdicts"] = verdict_table(SimpleNamespace(deltas=deltas, primary=summary.get("primary", []))) \
            .to_dict(orient="records")
    return _clean({"summary": summary, "plots": plots,
                   "means": means.astype(object).where(means.notna(), None).to_dict(orient="records"),
                   "deltas": deltas.astype(object).where(deltas.notna(), None).to_dict(orient="records")})
