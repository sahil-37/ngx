"""Application views (immune profiling, high-resolution panel, deconfounded DE, cohort scaling).

Results are precomputed by `ngx bench applications` (or a POST /jobs kind 'applications') into
runs/applications/<name>.json; this router only serves them.
"""
from __future__ import annotations

import json

from fastapi import APIRouter, HTTPException

router = APIRouter(prefix="/applications", tags=["applications"])


@router.get("")
def list_applications():
    from ngx.applications import APPS, FUNCS, out_dir
    d = out_dir()
    return [{"name": n, "doc": (FUNCS[n].__doc__ or "").strip(), "available": (d / f"{n}.json").exists()}
            for n in APPS]


@router.get("/{name}")
def application(name: str):
    from ngx.applications import APPS, out_dir
    if name not in APPS:
        raise HTTPException(404, f"unknown application {name!r}")
    f = out_dir() / f"{name}.json"
    if not f.exists():
        raise HTTPException(404, f"{name} not computed yet: run `ngx bench applications` or POST /jobs")
    return json.loads(f.read_text())
