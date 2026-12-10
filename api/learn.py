"""The 'smoothie' explainer: a tiny synthetic mixture you can blend and un-blend live.

POST /learn/mix with the cell-type proportions you chose and which challenge to switch on;
the response holds the blended expression (what bulk RNA-seq measures), the hidden truth,
and what NNLS / DSSC3 / the EPIC-like open model recover from the blend.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from fastapi import APIRouter
from pydantic import BaseModel, Field

from ngx.deconv.reference import from_profiles
from ngx.deconv.registry import deconvolve

router = APIRouter(prefix="/learn", tags=["learn"])

TYPES = ["T cell", "B cell", "Monocyte", "Neutrophil"]
GENES = [f"G{i:02d}" for i in range(40)]


def _profiles(seed: int = 7) -> pd.DataFrame:
    """Each type has 8 marker genes (high) plus 8 shared housekeeping genes."""
    rng = np.random.default_rng(seed)
    C = rng.gamma(2.0, 5.0, size=(len(GENES), len(TYPES)))
    for j in range(len(TYPES)):
        C[j * 8:(j + 1) * 8, j] *= 12
    C[32:] = rng.gamma(20.0, 5.0, size=(8, 1))   # housekeeping: similar in every type
    return pd.DataFrame(C, index=GENES, columns=TYPES)


class MixRequest(BaseModel):
    proportions: dict[str, float] = Field(default_factory=lambda: dict(zip(TYPES, [0.4, 0.2, 0.3, 0.1])))
    noise: float = Field(0.05, ge=0, le=1, description="multiplicative measurement noise (CV)")
    missing_type: str | None = Field(None, description="drop this type from the reference")
    similarity: float = Field(0.0, ge=0, le=0.99, description="blend B cell profile toward T cell")
    n_samples: int = Field(1, ge=1, le=50)
    seed: int = 0


@router.get("/types")
def types():
    C = _profiles()
    return {"types": TYPES, "genes": GENES, "profiles": C.round(2).to_dict(orient="list")}


@router.post("/mix")
def mix(req: MixRequest):
    rng = np.random.default_rng(req.seed)
    C = _profiles()
    if req.similarity > 0:
        C["B cell"] = (1 - req.similarity) * C["B cell"] + req.similarity * C["T cell"]
    p = np.array([max(req.proportions.get(t, 0.0), 0.0) for t in TYPES])
    p = p / p.sum() if p.sum() > 0 else np.full(len(TYPES), 1 / len(TYPES))
    # several samples: jitter the chosen proportions so multi-sample methods have a cohort
    P = np.column_stack([p] + [rng.dirichlet(p * 50 + 0.5) for _ in range(req.n_samples - 1)])
    X = C.values @ P
    X = X * np.exp(req.noise * rng.standard_normal(X.shape) - req.noise ** 2 / 2)
    samples = [f"s{j}" for j in range(P.shape[1])]
    Xdf = pd.DataFrame(X, index=GENES, columns=samples)
    ref_types = [t for t in TYPES if t != req.missing_type]
    ref = from_profiles(_profiles()[ref_types])   # the reference never sees the similarity blend
    out = {}
    for m in ("nnls", "dssc3", "epic_open"):
        kw = {"max_iter": 500} if m == "dssc3" else {}
        r = deconvolve(m, Xdf, ref, scaling="none", **kw)
        est = r.P.iloc[:, 0]
        out[m] = {k: round(float(v), 4) for k, v in est.items()}
    return {
        "truth": {t: round(float(v), 4) for t, v in zip(TYPES, P[:, 0])},
        "bulk": {g: round(float(v), 2) for g, v in zip(GENES, X[:, 0])},
        "contributions": {t: [round(float(v), 2) for v in C[t].values * P[i, 0]]
                          for i, t in enumerate(TYPES)},
        "estimates": out,
        "reference_types": ref_types,
        "explain": _explain(req, out, P[:, 0]),
    }


def _explain(req: MixRequest, est: dict, truth) -> str:
    if req.missing_type:
        miss = float(truth[TYPES.index(req.missing_type)])
        other = est["epic_open"].get("other", 0.0)
        return (f"The reference lacks '{req.missing_type}' (truly {miss:.0%} of the mix). Closed methods "
                "(NNLS, DSSC3) must make proportions sum to 1 over the remaining types, so its share is "
                f"pushed onto them. The open model leaves {other:.0%} as 'other': usually only part of "
                "the missing share, because genes the missing type shares with the others are explained "
                "by those types instead.")
    if req.similarity > 0.5:
        return ("B cells now look almost like T cells. Their columns in the reference are "
                "nearly collinear, so small noise moves mass between them (watch the two bars swap).")
    if req.noise > 0.3:
        return "High noise: every estimate wobbles; rare types can drop to zero."
    return ("Bulk RNA-seq only sees the blended bars on the left. Deconvolution solves "
            "bulk ≈ profiles × proportions for the proportions, with proportions ≥ 0 that sum to 1.")
