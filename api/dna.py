"""Phase 2 DNA benchmarks (pooled carriers, low-pass CNV, mosaic SNVs) and their real-data
validations (real_*), served from runs/dna/."""
from __future__ import annotations

import json

from fastapi import APIRouter, HTTPException

router = APIRouter(prefix="/dna", tags=["dna"])


@router.get("")
def list_dna():
    from ngx.dna.bench import DNA, REAL, out_dir
    d = out_dir()
    return [{"name": n, "available": (d / f"{n}.json").exists()} for n in DNA + REAL]


@router.get("/{name}")
def dna(name: str):
    from ngx.dna.bench import DNA, REAL, out_dir
    if name not in DNA + REAL:
        raise HTTPException(404, f"unknown DNA benchmark {name!r}")
    f = out_dir() / f"{name}.json"
    if not f.exists():
        cmd = "ngx bench dna-real" if name in REAL else "ngx bench dna"
        raise HTTPException(404, f"{name} not computed yet: run `{cmd}`")
    return json.loads(f.read_text())
