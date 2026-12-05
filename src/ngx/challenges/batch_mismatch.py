"""C2 Batch effects & normalisation mismatch.

Stressors (pancreas: Segerstolpe Dirichlet pseudo-bulk)
  ref_representation : reference supplied as linear (none) / log / per-type CPM / double-normalised;
                       all methods run on the inputs as given (scaling='none') unless noted
  gene_batch_fraction: a fraction f of marker genes gets a per-gene batch multiplier
                       exp(N(0, 1.5^2)) in the bulk only (scaling='common' throughout)
  natural_batch      : same bulk, reference from the same study (intra) vs other studies (inter)

Arms
  nnls_raw / nnls           NNLS on inputs as given / on common scale              (baselines)
  nnls_common               consistent scaling (scaling='common')                   (mitigation a)
  dssc3_anchor              DSSC3 with Ss/Sg similarity anchoring (l1=1, l2=0.01)   (mitigation b)
  dssc3_noanchor            same DSSC3 with l1 = l2 = 0 (isolates the anchoring effect)
  nusvr / trimmed_nnls / wnnls  robust or weighted regression                       (mitigation c)
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd

from ngx import tasks as T
from ngx.challenges._common import evaluate_arm, take_samples
from ngx.challenges.base import STANDARD, Arm, ChallengeOutput, as_dicts, curve, deltas, score_records
from ngx.deconv.reference import Reference
from ngx.deconv.scaling import distort_reference

ID = "c2_batch_mismatch"
TITLE = "Batch effects & normalisation mismatch"
QUESTION = ("Do consistent scaling, similarity anchoring (Ss/Sg) and robust/weighted regression "
            "protect estimates from scale mismatches and batch-distorted genes?")


def _arms(scaling: str, baseline: str):
    return [
        Arm(baseline, "nnls", role="baseline", scaling=scaling),
        Arm("dssc3_noanchor", "dssc3", scaling=scaling, params={"l1": 0.0, "l2": 0.0}),
        Arm("dssc3_anchor", "dssc3", scaling=scaling, params={"l1": 1.0, "l2": 0.01}),
        Arm("nusvr", "nusvr", scaling=scaling),
        Arm("trimmed_nnls", "trimmed_nnls", scaling=scaling),
        Arm("wnnls", "wnnls", scaling=scaling),
    ]


REPR_ARMS = _arms("none", "nnls_raw") + [Arm("nnls_common", "nnls", scaling="common"),
                                         Arm("ols_raw", "ols", role="reference", scaling="none")]
GENE_ARMS = _arms("common", "nnls")
NATURAL_ARMS = _arms("common", "nnls")

DEFAULT = {"seeds": [0, 1, 2], "n_samples": 300,
           "representations": ["none", "log", "column_cpm", "double_norm"],
           "fractions": [0.0, 0.05, 0.1, 0.2, 0.4], "batch_sigma": 1.5}
QUICK = {"seeds": [0], "n_samples": 120, "representations": ["none", "log", "column_cpm"],
         "fractions": [0.0, 0.1, 0.4]}


def _gene_batch(X: pd.DataFrame, genes: list[str], frac: float, sigma: float, seed: int):
    if frac <= 0:
        return X
    rng = np.random.default_rng(1000 + seed)
    g = [x for x in genes if x in X.index]
    hit = rng.choice(len(g), int(round(frac * len(g))), replace=False)
    f = pd.Series(1.0, index=X.index)
    f.loc[[g[i] for i in hit]] = np.exp(sigma * rng.standard_normal(len(hit)))
    return X.mul(f, axis=0)


def run(cfg: dict | None = None, quick: bool = False, log=print) -> ChallengeOutput:
    cfg = {**DEFAULT, **(QUICK if quick else {}), **(cfg or {})}
    t_start = time.time()
    records = []
    for seed in cfg["seeds"]:
        task = T.controlled_task("segerstolpe", ("segerstolpe", "baron", "muraro"),
                                 n_samples=300, seed=seed)
        X, Pt = take_samples(task.X, task.P_true, cfg["n_samples"], seed)
        ref, mk = task.meta["refs"]["segerstolpe"]

        for how in cfg["representations"]:
            r2 = Reference(C=distort_reference(ref.C, how), name=f"{ref.name}:{how}")
            unit = {"dataset": "pancreas", "stressor": "ref_representation", "level": how, "seed": seed}
            for arm in REPR_ARMS:
                records.append(evaluate_arm(arm, unit, X, r2, mk, Pt))
            log(f"  [C2] representation={how} seed={seed}")

        for frac in cfg["fractions"]:
            Xb = _gene_batch(X, [g for v in mk.values() for g in v], frac, cfg["batch_sigma"], seed)
            unit = {"dataset": "pancreas", "stressor": "gene_batch_fraction", "level": frac, "seed": seed}
            for arm in GENE_ARMS:
                records.append(evaluate_arm(arm, unit, Xb, ref, mk, Pt))
            log(f"  [C2] gene batch f={frac} seed={seed}")

        for name, (r, m) in task.meta["refs"].items():
            lv = "intra:segerstolpe" if name == "segerstolpe" else f"inter:{name}"
            unit = {"dataset": "pancreas", "stressor": "natural_batch", "level": lv, "seed": seed}
            for arm in NATURAL_ARMS:
                records.append(evaluate_arm(arm, unit, X, r, m, Pt))
            log(f"  [C2] natural batch ref={name} seed={seed}")

    metrics = dict(STANDARD)
    results = score_records(records, ID, metrics)
    # Δ is computed within stressor families that share a baseline name
    dl = pd.concat([deltas([r for r in records if r.unit["stressor"] == "ref_representation"], "nnls_raw", metrics),
                    deltas([r for r in records if r.unit["stressor"] != "ref_representation"], "nnls", metrics)],
                   ignore_index=True)
    errors = [r.error for r in records if hasattr(r, "error")]
    b = results[results.metric == "P_pcc"]
    sanity = {}
    for st, base in (("ref_representation", "nnls_raw"), ("gene_batch_fraction", "nnls"), ("natural_batch", "nnls")):
        s = b[(b.stressor == st) & (b.arm == base)].groupby("level")["value"].mean()
        sanity[st] = {"baseline_by_level": {str(k): round(v, 4) for k, v in s.items()}}
    gb = b[(b.stressor == "gene_batch_fraction") & (b.arm == "nnls")].groupby("level")["value"].mean()
    if len(gb) > 1:
        sanity["gene_batch_fraction"]["degrades"] = bool(gb.iloc[-1] < gb.iloc[0])
    nb = sanity["natural_batch"]["baseline_by_level"]
    inter = [v for k, v in nb.items() if k.startswith("inter")]
    if inter and "intra:segerstolpe" in nb:
        sanity["natural_batch"]["intra_minus_inter"] = round(nb["intra:segerstolpe"] - float(np.mean(inter)), 4)
    return ChallengeOutput(
        id=ID, title=TITLE, question=QUESTION, baseline="nnls_raw | nnls", primary=["P_pcc", "P_rmse"],
        results=results, deltas=dl, sanity=sanity,
        plots={"curves": {m: curve(results, m) for m in ("P_pcc", "P_rmse")}},
        arms=as_dicts(REPR_ARMS) + as_dicts(GENE_ARMS[:1]),
        notes=[f"{len(errors)} arm runs failed: {errors[:3]}" if errors else "all arm runs succeeded",
               "ref_representation Δs are vs nnls_raw (inputs as given); other stressors vs nnls on a common scale."],
        seconds=time.time() - t_start)
