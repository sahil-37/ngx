"""Read-only HTTP API over a benchmark results database.

    NGX_RESULTS_DB=runs/core/results.sqlite uvicorn api.app:app --reload
    GET /health                       liveness + which database is served
    GET /methods                      deconvolution methods and their descriptions
    GET /runs                         benchmark runs in the database
    GET /results?task=&method=        headline metrics, one row per task x method
    GET /results/cell-types?metric=   per-cell-type metric values
    GET /leaderboard?metric=          methods ranked across tasks
    GET /baseline-gap                 best method vs. the oracle cohort-mean baseline
    GET /report                       the static HTML results page

Interactive app (routers in api/learn.py, api/jobs.py, api/challenges.py):
    GET  /datasets                    datasets and benchmark task slugs
    POST /deconvolve                  upload bulk + reference TSVs, get proportions (synchronous)
    POST /learn/mix                   the 'smoothie' explainer
    GET  /challenges[/runs[/{run}/{cid}]]   challenge definitions, runs, verdicts, plot data
    POST /jobs, GET /jobs[/{id}]      background deconvolution / challenge runs
    GET  /                            the React UI (web/dist), when built
"""
from __future__ import annotations

import math
import os
import tempfile
from pathlib import Path
from typing import Literal

from fastapi import FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.responses import HTMLResponse

from ngx import paths
from ngx import results as R

app = FastAPI(title="ngx deconvolution", version="0.2.0")
Headline = Literal[tuple(R.HEADLINE)]


def db_path() -> Path:
    p = Path(os.environ.get("NGX_RESULTS_DB", paths.RUNS / "core" / "results.sqlite"))
    if not p.exists():
        raise HTTPException(503, f"results database {p} not found; run the workflow first")
    return p


def _records(df) -> list[dict]:
    # JSON has no NaN: send null instead.
    return [{k: (None if isinstance(v, float) and math.isnan(v) else v) for k, v in r.items()}
            for r in df.to_dict(orient="records")]


def _run(run_id: str | None) -> str:
    rid = run_id or R.latest_run(db_path())
    if rid is None or rid not in set(R.runs(db_path()).run_id):
        raise HTTPException(404, f"run {run_id!r} not found")
    return rid


@app.get("/health")
def health():
    p = Path(os.environ.get("NGX_RESULTS_DB", paths.RUNS / "core" / "results.sqlite"))
    return {"status": "ok", "db": str(p), "db_exists": p.exists()}


@app.get("/methods")
def methods():
    from ngx.deconv.registry import list_methods
    return list_methods()


@app.get("/runs")
def runs():
    return _records(R.runs(db_path()))


@app.get("/results")
def results(run_id: str | None = None, task: str | None = None, method: str | None = None):
    return _records(R.overall(db_path(), _run(run_id), task, method))


@app.get("/results/cell-types")
def cell_types(metric: str = Query("P_pcc", pattern=r"^[A-Za-z_]+$"), run_id: str | None = None):
    return _records(R.per_cell_type(db_path(), metric, _run(run_id)))


@app.get("/leaderboard")
def leaderboard(metric: Headline = "P_pcc", run_id: str | None = None):
    return _records(R.leaderboard(db_path(), metric, _run(run_id)))


@app.get("/baseline-gap")
def baseline_gap(run_id: str | None = None):
    return _records(R.baseline_gap(db_path(), _run(run_id)))


@app.get("/report", response_class=HTMLResponse)
def report(run_id: str | None = None):
    from ngx.report import build
    with tempfile.TemporaryDirectory() as d:
        return build(db_path(), Path(d) / "report.html", _run(run_id)).read_text()


# --------------------------------------------------------------------------- interactive app
from api import applications as _applications  # noqa: E402
from api import challenges as _challenges  # noqa: E402
from api import dna as _dna  # noqa: E402
from api import jobs as _jobs  # noqa: E402
from api import learn as _learn  # noqa: E402

app.include_router(_learn.router)
app.include_router(_challenges.router)
app.include_router(_jobs.router)
app.include_router(_applications.router)
app.include_router(_dna.router)


@app.on_event("startup")
def _startup():
    _jobs.recover()


@app.get("/datasets")
def datasets():
    from ngx.io.rds_export import list_datasets
    from ngx.tasks import spec_id, specs_by_slug
    return {"datasets": list_datasets(),
            "tasks": [{"slug": k, "id": spec_id(v), "kind": v["kind"]}
                      for k, v in specs_by_slug(False).items()]}


MAX_UPLOAD = 50 * 1024 * 1024


async def _read_table(f: UploadFile):
    import io

    import pandas as pd
    raw = await f.read()
    if len(raw) > MAX_UPLOAD:
        raise HTTPException(413, f"{f.filename}: larger than {MAX_UPLOAD // 2**20} MB")
    sep = "," if (f.filename or "").lower().endswith(".csv") else "\t"
    try:
        df = pd.read_csv(io.BytesIO(raw), sep=sep, index_col=0)
    except Exception as e:
        raise HTTPException(422, f"{f.filename}: cannot parse table ({e})") from e
    df.index = df.index.astype(str)
    num = df.select_dtypes("number")
    if num.shape[1] == 0:
        raise HTTPException(422, f"{f.filename}: no numeric columns")
    return num


@app.post("/deconvolve")
async def deconvolve_upload(
    bulk: UploadFile = File(..., description="genes x samples (TSV/CSV, first column = gene)"),
    reference: UploadFile = File(..., description="genes x cell types mean profiles"),
    methods: str = Form("nnls,dssc3,epic_open"),
    scaling: str = Form("common"),
    marker_mode: str = Form("profile", description="all | profile | topn | digital"),
):
    """Deconvolve an uploaded bulk matrix against an uploaded reference (small inputs)."""
    from ngx.deconv.reference import from_profiles
    from ngx.deconv.registry import METHOD_DOCS, deconvolve
    from ngx.scrna import markers as mk
    X = await _read_table(bulk)
    C = await _read_table(reference)
    if X.shape[1] > 2000:
        raise HTTPException(413, "more than 2000 bulk samples: run it through the CLI")
    ref = from_profiles(C)
    try:
        markers = mk.select(marker_mode, ref)
    except ValueError as e:
        raise HTTPException(422, str(e)) from e
    out = {}
    for m in [x.strip() for x in methods.split(",") if x.strip()]:
        if m not in METHOD_DOCS:
            raise HTTPException(422, f"unknown method {m!r}")
        try:
            r = deconvolve(m, X, ref, markers=markers, scaling=scaling)
        except ValueError as e:
            raise HTTPException(422, f"{m}: {e}") from e
        out[m] = {"P": r.P.round(5).T.to_dict(), "n_genes": r.info["prep"]["n_genes"]}
    return {"samples": list(X.columns), "types": list(C.columns), "results": out}


_WEB = paths.ROOT / "web" / "dist"
if _WEB.exists():
    from fastapi.staticfiles import StaticFiles
    app.mount("/", StaticFiles(directory=_WEB, html=True), name="web")
