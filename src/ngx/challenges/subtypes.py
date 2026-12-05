"""C4 Closely related subtypes (collinear reference columns).

Part A (real): WholeBlood CD4 vs CD8 T cells.
  level lm22  : 22 LM22 subsets (fine, then aggregated to 5) vs LM22 averaged into 5 parents
  level 3pbmcs: scRNA reference; all expressed genes vs stringent DE markers
Part B (synthetic sweep): pancreas Dirichlet pseudo-bulk. The two most similar types A, B are
  made progressively more alike in BOTH the bulk cells and the reference:
      c_B <- (1 - beta) c_B + beta c_A,   beta in {0, .5, .75, .9, .95}
  The bulk keeps its real sampling noise (residual of the original bulk is preserved).

Arms (baseline: OLS on all genes)
  nnls_all                        non-negativity only
  nnls_markers                    stringent markers (DE / fold-change vs closest type)   (mitigation a)
  *_coarse vs *_all on LM22       coarse-direct vs fine-then-aggregate                    (mitigation b)
  ridge / elasticnet / nusvr      penalised or robust regression                          (mitigation c)

Pair metrics: pair_err_corr = corr(err_A, err_B) over samples (strongly negative = the solver
swaps mass between A and B); pair_rmse; pair_pcc = mean per-type PCC of A and B.
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd

from ngx import tasks as T
from ngx.challenges._common import evaluate_arm, take_samples
from ngx.challenges.base import STANDARD, Arm, ChallengeOutput, curve, deltas, score_records
from ngx.core.metrics import pcc, rmse
from ngx.deconv import hierarchy
from ngx.deconv.reference import Reference
from ngx.scrna import markers as mkmod

ID = "c4_subtypes"
TITLE = "Closely related subtypes"
QUESTION = ("Do stringent markers, fine-then-aggregate and penalised/robust regression reduce "
            "confusion between closely related cell types?")

RIDGE = {"alpha": 0.1}
ENET = {"alpha": 1e-3, "l1_ratio": 0.5}

DEFAULT = {"seeds": [0, 1, 2], "n_samples": 300, "betas": [0.0, 0.5, 0.75, 0.9, 0.95]}
QUICK = {"seeds": [0], "n_samples": 120, "betas": [0.0, 0.75, 0.95]}


def pair_metrics(a: str, b: str):
    def err_corr(t, e):
        return pcc(e.loc[a] - t.loc[a], e.loc[b] - t.loc[b])
    return {
        "pair_err_corr": (err_corr, True),     # closer to 0 / positive = less swapping
        "pair_rmse": (lambda t, e: rmse(t.loc[[a, b]].values, e.loc[[a, b]].values), False),
        "pair_pcc": (lambda t, e: float(np.nanmean([pcc(t.loc[a], e.loc[a]), pcc(t.loc[b], e.loc[b])])), True),
    }


def _cond(C: pd.DataFrame) -> float:
    s = np.linalg.svd(C.to_numpy(float) / (np.linalg.norm(C.to_numpy(float), axis=0) + 1e-12),
                      compute_uv=False)
    return float(s[0] / max(s[-1], 1e-12))


def _wholeblood(records, conds, log):
    # --- LM22: fine vs coarse
    t = T.wholeblood_task("lm22")
    sig = t.marker_genes("de")
    coarse = Reference(C=hierarchy.lm22_coarse_reference(t.ref.C), name="lm22_coarse")
    unit = {"dataset": "wholeblood", "stressor": "reference", "level": "lm22", "seed": 0}
    fine_arms = [Arm("ols_all", "ols", role="baseline"), Arm("nnls_all", "nnls"),
                 Arm("ridge_all", "ridge", params=RIDGE), Arm("elasticnet_all", "elasticnet", params=ENET),
                 Arm("nusvr_all", "nusvr")]
    for arm in fine_arms:
        records.append(evaluate_arm(arm, unit, t.X, t.ref, sig, t.P_true, eval_map=t.eval_map,
                                    eval_types=t.eval_types))
    for arm in (Arm("nnls_coarse", "nnls", note="coarse-direct"), Arm("nusvr_coarse", "nusvr", note="coarse-direct")):
        records.append(evaluate_arm(arm, unit, t.X, coarse, sig, t.P_true, eval_types=t.eval_types))
    conds["wholeblood|lm22"] = {"fine": _cond(t.ref.C.loc[t.ref.C.index.intersection(sig["all"])]),
                                "coarse": _cond(coarse.C)}
    log("  [C4] wholeblood lm22")
    # --- 3' PBMC scRNA: all genes vs stringent markers
    t = T.wholeblood_task("3pbmcs")
    allg = {"all": mkmod.expressed_genes(t.ref.C, 1.0)}
    de = t.marker_genes("de")
    unit = {"dataset": "wholeblood", "stressor": "reference", "level": "3pbmcs", "seed": 0}
    arms = [(Arm("ols_all", "ols", role="baseline"), allg), (Arm("nnls_all", "nnls"), allg),
            (Arm("nnls_markers", "nnls"), de), (Arm("ridge_markers", "ridge", params=RIDGE), de),
            (Arm("elasticnet_markers", "elasticnet", params=ENET), de), (Arm("nusvr_markers", "nusvr"), de)]
    for arm, mk in arms:
        records.append(evaluate_arm(arm, unit, t.X, t.ref, mk, t.P_true, eval_map=t.eval_map,
                                    eval_types=t.eval_types))
    log("  [C4] wholeblood 3pbmcs")


def _most_similar_pair(C: pd.DataFrame) -> tuple[str, str]:
    L = np.log1p(C)
    r = np.corrcoef(L.T.values)
    np.fill_diagonal(r, -1)
    i, j = np.unravel_index(np.argmax(r), r.shape)
    return C.columns[i], C.columns[j]


def _blend(C: pd.DataFrame, a: str, b: str, beta: float) -> pd.DataFrame:
    C = C.copy()
    C[b] = (1 - beta) * C[b] + beta * C[a]
    return C


def _synthetic(records, conds, cfg, log):
    out_pairs = []
    for seed in cfg["seeds"]:
        task = T.controlled_task("segerstolpe", ("segerstolpe", "baron", "muraro"), n_samples=300, seed=seed)
        X, P = take_samples(task.X, task.P_true, cfg["n_samples"], seed)
        ref, _ = task.meta["refs"]["segerstolpe"]
        a, b = _most_similar_pair(ref.C)
        out_pairs.append((a, b))
        genes = ref.C.index.intersection(task.C_true.index)
        Ct = task.C_true.loc[genes, P.index]
        n_cells = task.meta["n_cells"]
        Xg = X.loc[genes]
        R = Xg - n_cells * Ct.values @ P.values
        for beta in cfg["betas"]:
            Xb = n_cells * _blend(Ct, a, b, beta).values @ P.values + R
            Xb = pd.DataFrame(np.clip(Xb, 0, None), index=genes, columns=X.columns)
            rb = Reference(C=_blend(ref.C.loc[genes], a, b, beta), name=f"blend{beta}")
            allg = {"all": mkmod.expressed_genes(rb.C, 1.0)}
            strict = mkmod.profile_markers(rb.C, lfc=1.0, top_n=200)
            if sum(len(v) for v in strict.values()) < 2 * len(rb.types):
                strict = mkmod.topn_markers(rb.C, 50)
            unit = {"dataset": "pancreas", "stressor": "blend_beta", "level": beta, "seed": seed}
            arms = [(Arm("ols_all", "ols", role="baseline"), allg), (Arm("nnls_all", "nnls"), allg),
                    (Arm("nnls_markers", "nnls"), strict), (Arm("ridge_markers", "ridge", params=RIDGE), strict),
                    (Arm("elasticnet_markers", "elasticnet", params=ENET), strict),
                    (Arm("nusvr_markers", "nusvr"), strict)]
            for arm, mk in arms:
                rec = evaluate_arm(arm, unit, Xb, rb, mk, P)
                rec.unit["pair"] = f"{a}|{b}"
                records.append(rec)
            conds.setdefault(f"pancreas|seed{seed}|{a}~{b}", {})[str(beta)] = {
                "all_genes": _cond(rb.C.loc[allg["all"]]),
                "markers": _cond(rb.C.loc[[g for v in strict.values() for g in v]])}
            log(f"  [C4] blend beta={beta} pair={a}~{b} seed={seed}")
    return out_pairs


def run(cfg: dict | None = None, quick: bool = False, log=print) -> ChallengeOutput:
    cfg = {**DEFAULT, **(QUICK if quick else {}), **(cfg or {})}
    t_start = time.time()
    rec_wb, rec_syn, conds = [], [], {}
    _wholeblood(rec_wb, conds, log)
    pairs = _synthetic(rec_syn, conds, cfg, log)
    m_wb = {**STANDARD, **pair_metrics("T.cells.CD4", "T.cells.CD8")}
    a, b = pairs[0]
    if len(set(pairs)) > 1:
        log(f"  [C4] note: most-similar pair differs across seeds: {set(pairs)}; pair metrics use each unit's own pair")
    results, dls = [], []
    results.append(score_records(rec_wb, ID, m_wb))
    dls.append(deltas(rec_wb, "ols_all", m_wb))
    for pair in sorted(set(pairs)):
        rs = [r for r in rec_syn if r.unit.get("pair") == f"{pair[0]}|{pair[1]}"]
        m = {**STANDARD, **pair_metrics(*pair)}
        results.append(score_records(rs, ID, m))
        dls.append(deltas(rs, "ols_all", m))
    results = pd.concat(results, ignore_index=True)
    dl = pd.concat(dls, ignore_index=True)
    records = rec_wb + rec_syn
    errors = [r.error for r in records if hasattr(r, "error")]
    s = results[(results.arm == "ols_all") & (results.metric == "pair_rmse") & (results.stressor == "blend_beta")]
    by_beta = s.groupby("level")["value"].mean()
    sanity = {"pair_rmse_ols_by_beta": {str(k): round(v, 4) for k, v in by_beta.items()},
              "degrades": bool(by_beta.iloc[-1] > by_beta.iloc[0]) if len(by_beta) > 1 else None,
              "condition_numbers": conds, "pairs": [f"{x}~{y}" for x, y in pairs]}
    return ChallengeOutput(
        id=ID, title=TITLE, question=QUESTION, baseline="ols_all",
        primary=["P_rmse", "pair_rmse", "pair_err_corr", "pair_pcc"],
        results=results, deltas=dl, sanity=sanity,
        plots={"curves": {m: curve(results, m) for m in ("pair_rmse", "pair_err_corr", "P_pcc")},
               "condition_numbers": conds},
        arms=[{"name": n, "role": "see module doc"} for n in sorted(results.arm.unique())],
        notes=[f"{len(errors)} arm runs failed: {errors[:3]}" if errors else "all arm runs succeeded",
               "WholeBlood has 12 donors: CIs are wide.",
               f"Synthetic pair (seed 0): {a} ~ {b} (highest log-profile correlation)."],
        seconds=time.time() - t_start)
