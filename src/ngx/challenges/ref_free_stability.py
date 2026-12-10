"""C6 Instability of reference-free deconvolution.

Data: Dirichlet pseudo-bulk (Segerstolpe 7 types; Camp 5 types). The reference is used ONLY to
name components after fitting (Hungarian matching), never to fit.

Stressors
  n_samples : cohort size n in {10, 30, 100, 300, 1000}
  k_offset  : k given to the solver = true k + {-1, 0, +1}, at n = 300

Arms (baseline: plain NMF, one random seed, user-given k, top-2000 expressed genes)
  nmf_markers        same NMF on DE markers only (marker prefilter alone)
  dssc2_markers      DSSC2: Ss/Sg-regularised factorisation on markers              (b)
  nmf_consensus      5-seed consensus (Hungarian-aligned mean) on markers             (c)
  nmf_best           5-seed, keep the lowest-reconstruction-error run, on markers     (c)
  nmf_khat           NMF on markers with k estimated from the SVD spectrum            (a)
Each arm is repeated with several seeds; seed_agreement = mean pairwise PCC of the P matrices
from different seeds (1 = perfectly reproducible).
"""
from __future__ import annotations

import time
import warnings
from itertools import combinations

import numpy as np
import pandas as pd

from ngx import tasks as T
from ngx.challenges._common import evaluate_arm, take_samples, top_expressed
from ngx.challenges.base import STANDARD, Arm, ChallengeOutput, Record, as_dicts, curve, deltas, score_records
from ngx.core.metrics import pcc
from ngx.deconv import hierarchy, rank, refree
from ngx.deconv.registry import REFFREE, DeconvResult, _label_components, _reorder, prepare

ID = "c6_ref_free_stability"
TITLE = "Reference-free instability"
QUESTION = ("Do an SVD estimate of k, similarity-regularised factorisation with marker "
            "prefiltering, and multi-seed consensus make reference-free deconvolution stable?")

NMF_KW = {"max_iter": 1000, "tol": 1e-6}
ARMS = [
    Arm("nmf_all", "nmf", role="baseline", markers="top2000", params=NMF_KW),
    Arm("nmf_markers", "nmf", markers="de", params=NMF_KW),
    Arm("dssc2_markers", "dssc2", markers="de", params={"l1": 0.1, "l2": 0.001, "max_iter": 1500}),
    Arm("nmf_consensus", "nmf", markers="de", consensus_seeds=5, params={**NMF_KW, "combine": "mean"}),
    Arm("nmf_best", "nmf", markers="de", consensus_seeds=5, params={**NMF_KW, "combine": "best"}),
    Arm("nmf_khat", "nmf", markers="de", params=NMF_KW, note="k from the SVD-spectrum elbow"),
]

# DSSC variants size C from the reference, so the k_offset stressor does not apply to them.
DSSC_K_FIXED = {"dssc2", "dssc3", "dssc_unknown"}

DEFAULT = {"datasets": ["segerstolpe", "camp"], "ns": [10, 30, 100, 300, 1000], "k_offsets": [-1, 0, 1],
           "k_offset_n": 300, "seeds": [0, 1, 2], "data_seed": 0}
QUICK = {"datasets": ["segerstolpe"], "ns": [30, 300], "k_offsets": [-1, 1], "seeds": [0, 1]}


def _agreement(Ps: list[pd.DataFrame]) -> float:
    vals = []
    for a, b in combinations(Ps, 2):
        rows = [r for r in a.index if r in b.index]
        if rows:
            vals.append(pcc(a.loc[rows].values, b.loc[rows].values))
    return float(np.nanmean(vals)) if vals else float("nan")


def run(cfg: dict | None = None, quick: bool = False, log=print) -> ChallengeOutput:
    cfg = {**DEFAULT, **(QUICK if quick else {}), **(cfg or {})}
    t_start = time.time()
    records: list[Record] = []
    khat_rows = []
    for ds in cfg["datasets"]:
        n_max = max(max(cfg["ns"]), cfg["k_offset_n"])
        task = T.controlled_task(ds, (ds,), n_samples=n_max, seed=cfg["data_seed"])
        ref = task.ref
        mks = {"de": task.marker_genes("de"), "top2000": {"all": top_expressed(ref.C, 2000)}}
        k_true = len(ref.types)
        plan = [("n_samples", n, n, 0) for n in cfg["ns"]] + \
               [("k_offset", off, cfg["k_offset_n"], off) for off in cfg["k_offsets"]]
        for stressor, level, n, off in plan:
            X, P = take_samples(task.X, task.P_true, n, seed=n)
            prep = prepare(X, ref, mks["de"], "common")
            est = rank.estimate_k(prep.X)
            khat = est["k"]
            khat_rows.append({"dataset": ds, "n": n, "k_true": k_true, "k_hat": khat, **est["all"]})
            per_arm: dict[str, list[pd.DataFrame]] = {}
            for arm in ARMS:
                if stressor == "k_offset" and arm.name == "nmf_khat":
                    continue  # k_hat does not depend on the offset; reported under n_samples
                if stressor == "k_offset" and off != 0 and arm.method in DSSC_K_FIXED:
                    continue  # DSSC takes k from the reference; a wrong k cannot be imposed
                k = khat if arm.name == "nmf_khat" else k_true + off
                for seed in cfg["seeds"]:
                    unit = {"dataset": ds, "stressor": stressor, "level": level, "seed": seed}
                    seed_kw = {"seed": seed} if arm.consensus_seeds is None else {}
                    a = arm
                    if arm.consensus_seeds:   # different seed blocks per repeat
                        a = Arm(**{**arm.__dict__, "consensus_seeds": None})
                    rec = _run_refree(a, arm, unit, X, ref, mks, P, k, seed, seed_kw)
                    records.append(rec)
                    if rec.Pe is not None:
                        per_arm.setdefault(arm.name, []).append(rec.raw.P)
            for name, Ps in per_arm.items():
                role = next(a.role for a in ARMS if a.name == name)
                records.append(Record(unit={"dataset": ds, "stressor": stressor, "level": level, "seed": "all"},
                                      arm=name, role=role, extras={"seed_agreement": _agreement(Ps)}))
            log(f"  [C6] {ds} {stressor}={level} (n={n}, k_true={k_true}, k_hat={khat})")

    results = score_records(records, ID, STANDARD)
    dl = deltas(records, "nmf_all", STANDARD)
    kh = pd.DataFrame(khat_rows)
    sanity = {}
    ag = results[(results.metric == "seed_agreement") & (results.arm == "nmf_all") & (results.stressor == "n_samples")]
    for ds, g in ag.groupby("dataset"):
        s = g.set_index("level")["value"].sort_index()
        sanity[f"{ds}|baseline_seed_agreement_by_n"] = {str(k): round(v, 4) for k, v in s.items()}
    if len(kh):
        kh1 = kh.drop_duplicates(["dataset", "n"])
        sanity["k_hat_hit_rate"] = {m: float((kh1[m] == kh1.k_true).mean())
                                    for m in ("elbow", "gavish_donoho", "cumvar")}
    errors = [r.error for r in records if hasattr(r, "error")]
    return ChallengeOutput(
        id=ID, title=TITLE, question=QUESTION, baseline="nmf_all",
        primary=["P_pcc", "P_rmse", "seed_agreement"],
        results=results, deltas=dl, sanity=sanity,
        # curve() already splits by dataset | stressor, so one entry per metric keeps both sweeps
        plots={"curves": {m: curve(results, m) for m in ("P_pcc", "seed_agreement")},
               "k_hat": kh.to_dict(orient="records")},
        arms=as_dicts(ARMS),
        notes=[f"{len(errors)} arm runs failed: {errors[:3]}" if errors else "all arm runs succeeded",
               "The reference is used only to label components after fitting.",
               "Consensus arms use seed blocks {10s .. 10s+4} for repeat s.",
               "seed_agreement is one number per condition (agreement across all seeds), so it "
               "has no per-unit interval and never earns a verdict; read its mean Δ.",
               "dssc2_markers is not run at k_offset != 0: DSSC takes k from the reference."],
        seconds=time.time() - t_start)


def _run_refree(a, arm, unit, X, ref, mks, P, k, seed, seed_kw):
    if not arm.consensus_seeds:
        return evaluate_arm(a, unit, X, ref, mks[arm.markers], P, k=k, **seed_kw)
    # consensus over a distinct block of seeds per repeat: {10s, ..., 10s + m - 1}
    t0 = time.time()
    params = dict(arm.params)
    combine = params.pop("combine", "mean")
    prep = prepare(X, ref, mks[arm.markers], arm.scaling)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        C, Pm, info = refree.consensus(REFFREE[arm.method], prep.X, k,
                                       seeds=range(10 * seed, 10 * seed + arm.consensus_seeds),
                                       combine=combine, **params)
    labels = _label_components(C, prep.C, list(prep.types))
    C, Pm, labels = _reorder(C, Pm, labels)
    Pdf = pd.DataFrame(Pm, index=labels, columns=prep.samples)
    rec = Record(unit=unit, arm=arm.name, role=arm.role, Pt=hierarchy.restrict(P, list(P.index)),
                 Pe=hierarchy.restrict(Pdf, list(P.index))[P.columns], seconds=time.time() - t0)
    rec.raw = DeconvResult(method=arm.method, P=Pdf, info=info)
    return rec
