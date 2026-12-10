"""Background jobs: deconvolution runs and challenge-suite runs.

Jobs execute in a ProcessPoolExecutor (one worker by default: challenge runs use every core
through joblib) and their state lives in SQLite (NGX_RUNS/jobs.sqlite), so job history
survives API restarts. A job still marked 'running' at startup was interrupted and is
marked 'failed'.
"""
from __future__ import annotations

import json
import os
import sqlite3
import traceback
import uuid
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

from ngx import paths

router = APIRouter(prefix="/jobs", tags=["jobs"])
_pool: ProcessPoolExecutor | None = None


def db_file() -> Path:
    p = paths.RUNS / "jobs.sqlite"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def _con():
    con = sqlite3.connect(db_file())
    con.execute("""CREATE TABLE IF NOT EXISTS jobs (
        id TEXT PRIMARY KEY, kind TEXT, params TEXT, status TEXT, created TEXT,
        finished TEXT, out_dir TEXT, error TEXT)""")
    return con


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _set(job_id, **kw):
    with _con() as con:
        sets = ", ".join(f"{k} = ?" for k in kw)
        con.execute(f"UPDATE jobs SET {sets} WHERE id = ?", (*kw.values(), job_id))


def recover():
    with _con() as con:
        con.execute("UPDATE jobs SET status='failed', error='interrupted (API restarted)' "
                    "WHERE status IN ('queued', 'running')")


def pool() -> ProcessPoolExecutor:
    global _pool
    if _pool is None:
        _pool = ProcessPoolExecutor(max_workers=int(os.environ.get("NGX_JOB_WORKERS", "1")))
    return _pool


# --------------------------------------------------------------------------- job bodies
def _run_job(job_id: str, kind: str, params: dict) -> None:
    """Executed in a worker process."""
    import warnings
    warnings.filterwarnings("ignore")
    out = paths.RUNS / "jobs" / job_id
    out.mkdir(parents=True, exist_ok=True)
    _set(job_id, status="running", out_dir=str(out))
    try:
        if kind == "deconvolve":
            _deconvolve_job(params, out)
        elif kind == "challenges":
            from ngx.challenges.suite import run_suite
            run_suite(params.get("only"), quick=params.get("quick", True), out_root=out)
        elif kind == "dna":
            from ngx.dna.bench import run_all as run_dna
            run_dna(params.get("only"), quick=params.get("quick", False))
        elif kind == "applications":
            from ngx.applications import run_all
            run_all(params.get("only"))
        else:
            raise ValueError(kind)
        _set(job_id, status="done", finished=_now())
    except Exception as e:  # stored for the UI
        _set(job_id, status="failed", finished=_now(),
             error=f"{e!r}\n{traceback.format_exc()[-2000:]}")


def _deconvolve_job(params: dict, out: Path) -> None:
    from ngx import tasks
    from ngx.core.metrics import evaluate_P
    from ngx.deconv.registry import deconvolve
    t = tasks.build(tasks.specs_by_slug(False)[params["task"]])
    X = t.X.iloc[:, : params.get("max_samples", 300)]
    rows, est = [], {}
    for m in params.get("methods", ["nnls", "dssc3"]):
        r = deconvolve(m, X, t.ref, markers=t.marker_genes(params.get("markers", "de")))
        Pt, Pe = t.evaluate_frame(r.P)
        rows.append({"method": m, **{k: v for k, v in evaluate_P(Pt, Pe).items() if "[" not in k}})
        est[m] = Pe.round(5).T.to_dict()   # {type: {sample: value}}
        r.P.to_csv(out / f"P_{m}.tsv", sep="\t")
    truth = t.evaluate_frame(t.P_true)[0]
    (out / "result.json").write_text(json.dumps(
        {"task": t.name, "metrics": rows, "truth": truth.round(5).T.to_dict(), "estimates": est},
        default=float))


# --------------------------------------------------------------------------- endpoints
class JobRequest(BaseModel):
    kind: Literal["deconvolve", "challenges", "applications", "dna"]
    params: dict = Field(default_factory=dict,
                         examples=[{"task": "mixture_CellLines", "methods": ["nnls", "dssc3"]},
                                   {"only": ["c3"], "quick": True}])


@router.post("")
def submit(req: JobRequest):
    if req.kind == "deconvolve":
        from ngx.tasks import specs_by_slug
        if req.params.get("task") not in specs_by_slug(False):
            raise HTTPException(422, "params.task must be a task slug (GET /datasets)")
    job_id = uuid.uuid4().hex[:12]
    with _con() as con:
        con.execute("INSERT INTO jobs (id, kind, params, status, created) VALUES (?,?,?,?,?)",
                    (job_id, req.kind, json.dumps(req.params), "queued", _now()))
    pool().submit(_run_job, job_id, req.kind, req.params)
    return {"id": job_id, "status": "queued"}


@router.get("")
def list_jobs(limit: int = 50):
    with _con() as con:
        rows = con.execute("SELECT id, kind, params, status, created, finished FROM jobs "
                           "ORDER BY created DESC LIMIT ?", (limit,)).fetchall()
    return [{"id": r[0], "kind": r[1], "params": json.loads(r[2]), "status": r[3],
             "created": r[4], "finished": r[5]} for r in rows]


@router.get("/{job_id}")
def get_job(job_id: str):
    with _con() as con:
        r = con.execute("SELECT id, kind, params, status, created, finished, out_dir, error "
                        "FROM jobs WHERE id = ?", (job_id,)).fetchone()
    if r is None:
        raise HTTPException(404, "no such job")
    job = {"id": r[0], "kind": r[1], "params": json.loads(r[2]), "status": r[3],
           "created": r[4], "finished": r[5], "error": r[7]}
    if r[3] == "done" and r[6]:
        res = Path(r[6]) / "result.json"
        if res.exists():
            job["result"] = json.loads(res.read_text())
        manifest = Path(r[6]) / "manifest.json"
        if manifest.exists():
            job["challenge_run"] = f"jobs/{r[0]}"
    return job
