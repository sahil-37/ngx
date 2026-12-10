"""Application views: deconvolution used the way a study would use it.

Each function returns a JSON-ready dict; `run_all` writes them to runs/applications/<name>.json
for the API and UI. All of them run on the local benchmark data.

  immune_profile   WholeBlood: per-donor immune composition vs flow cytometry, per reference
  high_res_panel   LM22: 22 immune subsets from one bulk profile, merged to 5 for validation
  deconfounded_de  Two groups that differ only in composition: naive DE vs DE adjusted for
                   estimated proportions (false positives; recovery of planted DE genes)
  cohort_scaling   How small can the scRNA reference be? Accuracy vs cells per type
"""
from __future__ import annotations

import json
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from ngx import paths

APPS = ["immune_profile", "high_res_panel", "deconfounded_de", "cohort_scaling"]


def _frame(P: pd.DataFrame, d: int = 4) -> dict:
    """types x samples -> {type: {sample: value}}"""
    return {t: {s: round(float(v), d) for s, v in row.items()} for t, row in P.iterrows()}


def _clean(o):
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


# --------------------------------------------------------------------------- immune profiling
WB_ARMS = [("lm22", "nusvr"), ("lm22", "nnls"), ("3pbmcs", "nnls"), ("3pbmcs", "wnnls"),
           ("5pbmcs", "nnls"), ("3pbmcs", "epic_open")]


def immune_profile(arms=WB_ARMS) -> dict:
    from ngx import tasks
    from ngx.core.metrics import evaluate_P
    from ngx.deconv.registry import deconvolve
    out, truth, nf = {}, None, None
    for ref, method in arms:
        t = tasks.wholeblood_task(ref)
        r = deconvolve(method, t.X, t.ref, markers=t.marker_genes("de"))
        Pt, Pe = t.evaluate_frame(r.P)
        truth = Pt
        nf = t.meta.get("neutrophil_fraction") if nf is None else nf
        m = evaluate_P(Pt, Pe)
        entry = {"reference": ref, "method": method, "P": _frame(Pe),
                 "pcc": m["P_pcc"], "rmse": m["P_rmse"],
                 "type_pcc": {ct: m.get(f"P_pcc[{ct}]") for ct in Pt.index}}
        if method == "epic_open" and "other" in r.P.index:
            entry["other"] = {s: float(v) for s, v in r.P.loc["other"].items()}
        out[f"{ref} · {method}"] = entry
    from ngx.io.rds_export import load_wholeblood
    ds = load_wholeblood()
    neut = ds.meta["neutrophil_fraction"]
    return {"types": list(truth.index), "samples": list(truth.columns), "truth": _frame(truth),
            "neutrophil_fraction": {s: float(neut[s]) for s in truth.columns}, "arms": out,
            "note": ("Flow truth is renormalised over the 5 PBMC types. Whole blood is 50-80% "
                     "neutrophils, which no PBMC reference contains: the EPIC-like open model's "
                     "'other' fraction is compared with the measured neutrophil fraction.")}


# --------------------------------------------------------------------------- high-resolution panel
def high_res_panel() -> dict:
    from ngx import tasks
    from ngx.core.metrics import evaluate_P
    from ngx.deconv import hierarchy
    from ngx.deconv.registry import deconvolve
    t = tasks.wholeblood_task("lm22")
    fine = deconvolve("nusvr", t.X, t.ref, markers=t.marker_genes("de")).P
    Pt, Pe = t.evaluate_frame(fine)
    # coarse-direct: average the subset profiles within each parent and deconvolve 5 types at once
    from ngx.deconv.reference import from_profiles
    rc = deconvolve("nusvr", t.X, from_profiles(hierarchy.lm22_coarse_reference(t.ref.C)))
    coarse = evaluate_P(Pt, hierarchy.restrict(rc.P, list(Pt.index)))
    m = evaluate_P(Pt, Pe)
    # LM22 has a Neutrophils subset and flow measured neutrophils: one fine subset we can validate
    from ngx.io.rds_export import load_wholeblood
    neut = load_wholeblood().meta["neutrophil_fraction"].reindex(fine.columns)
    neut_check = None
    if "Neutrophils" in fine.index:
        est = fine.loc["Neutrophils"]
        neut_check = {"pcc": float(np.corrcoef(est.values, neut.values)[0, 1]),
                      "mean_estimated": float(est.mean()), "mean_measured": float(neut.mean()),
                      "estimated": {k: float(v) for k, v in est.items()},
                      "measured": {k: float(v) for k, v in neut.items()}}
    parent = {f: hierarchy.LM22_TO_PBMC5.get(f, "not in flow panel") for f in fine.index}
    return {"fine": _frame(fine), "parent": parent, "samples": list(fine.columns),
            "aggregated": _frame(Pe), "truth": _frame(Pt),
            "fine_then_aggregate": {"pcc": m["P_pcc"], "rmse": m["P_rmse"]},
            "coarse_direct": {"pcc": coarse["P_pcc"], "rmse": coarse["P_rmse"]},
            "neutrophils": neut_check,
            "note": ("One bulk profile, 22 LM22 immune subsets (CIBERSORT-style NuSVR). Only the "
                     "5 parent lineages have flow-cytometry truth, plus the neutrophil fraction, which "
                     "LM22 also estimates. The other subsets cannot be validated on this dataset.")}


# --------------------------------------------------------------------------- deconfounded DE
def _bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def _group_test(Y: np.ndarray, group: np.ndarray, covars: np.ndarray | None) -> np.ndarray:
    """OLS per gene: y ~ 1 + group (+ covars); two-sided p for the group coefficient.
    Y is samples x genes."""
    from scipy import stats
    cols = [np.ones(len(group)), group.astype(float)]
    if covars is not None:
        cols += list(covars.T)
    D = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(D, Y, rcond=None)
    resid = Y - D @ beta
    dof = D.shape[0] - np.linalg.matrix_rank(D)
    s2 = (resid ** 2).sum(axis=0) / dof
    XtX_inv = np.linalg.pinv(D.T @ D)
    se = np.sqrt(s2 * XtX_inv[1, 1])
    tstat = beta[1] / np.where(se > 0, se, np.nan)
    return 2 * stats.t.sf(np.abs(tstat), dof)


def deconfounded_de(dataset: str = "segerstolpe", n_per_group: int = 40, shift_type: str | None = None,
                    n_planted: int = 100, fold: float = 2.0, n_genes: int = 5000, n_cells: int = 500,
                    seed: int = 0, fdr: float = 0.05) -> dict:
    from ngx import tasks
    from ngx.deconv.reference import from_cells
    from ngx.deconv.registry import deconvolve
    from ngx.io.rds_export import load_sc
    from ngx.scrna import markers as mk
    from ngx.scrna.pseudobulk import simulate_controlled, split_train_test
    rng = np.random.default_rng(seed)
    a = tasks.clean_labels(load_sc(dataset), 20)
    train, test = split_train_test(a, 0.5, seed)
    types = sorted(set(test.obs.cellType))
    vc = test.obs.cellType.value_counts()
    shift_type = shift_type or vc.index[0]
    base = np.full(len(types), 5.0)
    shifted = base.copy()
    shifted[types.index(shift_type)] *= 4     # group B: the shift type is ~4x more abundant
    PA = rng.dirichlet(base, n_per_group).T
    PB = rng.dirichlet(shifted, n_per_group).T
    props = pd.DataFrame(np.hstack([PA, PB]), index=types,
                         columns=[f"A{j}" for j in range(n_per_group)] + [f"B{j}" for j in range(n_per_group)])
    X, P = simulate_controlled(test, props, n_cells=n_cells, seed=seed)
    group = np.array([0] * n_per_group + [1] * n_per_group)

    cpm = X / X.sum(axis=0) * 1e6
    expressed = cpm.mean(axis=1).sort_values(ascending=False).index[:n_genes]
    planted = rng.choice(expressed, n_planted, replace=False)
    ref = from_cells(train, name=f"{dataset}:train")
    markers = mk.select("de", ref)
    P_est = deconvolve("nnls", X, ref, markers=markers).P.loc[types]

    scenarios = {}
    for scen in ("composition_only", "composition_plus_planted"):
        Xs = X.copy()
        if scen == "composition_plus_planted":
            Xs.loc[planted, Xs.columns[group == 1]] *= fold
        Y = np.log2(Xs.loc[expressed] / Xs.sum(axis=0) * 1e6 + 1).T.values   # samples x genes
        # drop one type: proportions sum to 1, so all of them would be collinear with the intercept
        res = {}
        for label, cov in (("naive", None), ("adjusted_estimated_P", P_est.values[1:].T),
                           ("adjusted_true_P", P.values[1:].T)):
            q = _bh(_group_test(Y, group, cov))
            called = set(np.asarray(expressed)[q < fdr])
            tp = len(called & set(planted)) if scen != "composition_only" else 0
            res[label] = {"called": len(called), "true_pos": tp, "false_pos": len(called) - tp,
                          "recall": tp / n_planted if scen != "composition_only" else None,
                          "fdp": (len(called) - tp) / len(called) if called else 0.0}
        scenarios[scen] = res
    from ngx.core.metrics import pcc
    return {"dataset": dataset, "shift_type": shift_type, "n_per_group": n_per_group, "n_genes": n_genes,
            "n_planted": n_planted, "fold": fold, "fdr": fdr, "scenarios": scenarios,
            "group_means": {"A": {t: float(P.loc[t, group == 0].mean()) for t in types},
                            "B": {t: float(P.loc[t, group == 1].mean()) for t in types}},
            "estimate_pcc": pcc(P.values, P_est.values),
            "note": ("Groups A and B differ only in cell-type composition (B has ~4x more "
                     f"{shift_type}). Every gene called in 'composition_only' is a false positive "
                     "for intrinsic DE. In the second scenario, genes are planted with a "
                     f"{fold:g}-fold change in group B. Planted genes were not excluded from the marker "
                     "set used for deconvolution.")}


# --------------------------------------------------------------------------- cohort scaling
def cohort_scaling(dataset: str = "segerstolpe", sizes=(3, 10, 30, 100, None), seeds=(0, 1, 2),
                   n_samples: int = 300, n_cells: int = 500, methods=("nnls", "wnnls")) -> dict:
    from ngx import tasks
    from ngx.core.metrics import evaluate_P
    from ngx.deconv.reference import from_cells
    from ngx.deconv.registry import deconvolve
    from ngx.io.rds_export import load_sc
    from ngx.scrna import markers as mk
    from ngx.scrna.pseudobulk import dirichlet_proportions, simulate_controlled, split_train_test
    a = tasks.clean_labels(load_sc(dataset), 20)
    train, test = split_train_test(a, 0.5, 0)
    types = sorted(set(test.obs.cellType))
    X, P = simulate_controlled(test, dirichlet_proportions(types, n_samples, seed=0), n_cells=n_cells, seed=0)
    rows = []
    min_avail = int(train.obs.cellType.value_counts().min())
    for size in sizes:
        for seed in (seeds if size else seeds[:1]):
            rng = np.random.default_rng(seed)
            if size:
                idx = np.concatenate([rng.choice(np.where(train.obs.cellType.values == t)[0],
                                                 min(size, (train.obs.cellType.values == t).sum()),
                                                 replace=False) for t in types])
                sub = train[np.sort(idx)].copy()
            else:
                sub = train
            ref = from_cells(sub, name="sub")
            markers = mk.select("profile", ref)
            for m in methods:
                r = deconvolve(m, X, ref, markers=markers)
                met = evaluate_P(*(P, r.P.loc[types]))
                rows.append({"cells_per_type": size or "all", "seed": seed, "method": m,
                             "pcc": met["P_pcc"], "rmse": met["P_rmse"],
                             "type_pcc_mean": float(np.nanmean([met[f"P_pcc[{t}]"] for t in types])),
                             "n_marker_genes": sum(len(v) for v in markers.values())})
    df = pd.DataFrame(rows)
    return {"dataset": dataset, "types": types, "n_bulk": n_samples, "min_train_cells_per_type": min_avail,
            "rows": df.to_dict(orient="records"),
            "note": ("References built from k randomly chosen training cells per type (3 seeds; "
                     "'all' uses the full training half), applied to the same 300 Dirichlet "
                     "pseudo-bulks from held-out cells. Types with fewer than k cells use all of them. "
                     "Markers are recomputed from each small reference (profile fold-change).")}


# --------------------------------------------------------------------------- driver
FUNCS = {"immune_profile": immune_profile, "high_res_panel": high_res_panel,
         "deconfounded_de": deconfounded_de, "cohort_scaling": cohort_scaling}


def out_dir() -> Path:
    d = paths.RUNS / "applications"
    d.mkdir(parents=True, exist_ok=True)
    return d


def run_all(only: list[str] | None = None, log=print) -> Path:
    d = out_dir()
    for name in only or APPS:
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = FUNCS[name]()
        res["seconds"] = round(time.time() - t0, 1)
        (d / f"{name}.json").write_text(json.dumps(_clean(res)))
        log(f"[{name}] {res['seconds']}s -> {d / (name + '.json')}")
    return d
