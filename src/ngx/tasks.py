"""Benchmark task builders: everything a deconvolution run needs, in one cached object.

    task = intra_task("segerstolpe")          # pseudo-bulk from one dataset (1:1 split)
    task = inter_task("baron", "segerstolpe")  # reference from one dataset, bulk from another
    task = mixture_task("CellLines")          # real mixtures, purified-sample reference
    task = wholeblood_task("lm22")            # real TPM bulk, flow-cytometry truth

Label harmonisation rule (documented, applied to every scRNA dataset):
  drop ambiguous labels (unknown / unclassified / unclear / hybrid / co-expression / MHC class II)
  and types with < min_cells cells; for inter-dataset pairs keep only types shared by both.
"""
from __future__ import annotations

import hashlib
import json
import pickle
import re
from dataclasses import dataclass, field

import pandas as pd

from ngx import paths
from ngx.deconv import hierarchy
from ngx.deconv.reference import Reference, from_cells, from_pure, from_profiles
from ngx.io import rds_export as io
from ngx.scrna import markers as mk
from ngx.scrna.pseudobulk import simulate_random, split_train_test

AMBIGUOUS = re.compile(r"^(unk|unknown|unclassified.*|unclear|hybrid|co\.expression|MHC.*)$", re.I)

INTRA = ["segerstolpe", "camp", "darmanis", "manno", "nestorowa"]
INTER_PAIRS = [("baron", "segerstolpe"), ("muraro", "segerstolpe"), ("baron", "muraro"),
               ("macosko", "shekhar")]


@dataclass
class Task:
    name: str
    X: pd.DataFrame                    # bulk, genes x samples
    P_true: pd.DataFrame               # types x samples
    ref: Reference
    markers: dict[str, dict[str, list[str]]] = field(default_factory=dict)  # mode -> type -> genes
    C_true: pd.DataFrame | None = None
    eval_types: list[str] | None = None      # evaluate on these types (renormalised)
    eval_map: dict[str, str] | None = None   # aggregate estimated fine types before eval
    meta: dict = field(default_factory=dict)

    def marker_genes(self, mode: str = "de") -> dict[str, list[str]]:
        if mode not in self.markers:
            self.markers[mode] = mk.select(mode, self.ref)
        return self.markers[mode]

    def evaluate_frame(self, P_est: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Map an estimate onto the evaluation space; returns (P_true_eval, P_est_eval)."""
        P = P_est
        if self.eval_map:
            P = hierarchy.aggregate(P, self.eval_map, other="other", renormalise=False)
        types = self.eval_types or list(self.P_true.index)
        return hierarchy.restrict(self.P_true, types), hierarchy.restrict(P, types)


# --------------------------------------------------------------------------- caching
CACHE_VERSION = 2   # bump when loaders / builders change what a cached task contains


def _key(kind: str, **kw) -> str:
    s = json.dumps({"kind": kind, "v": CACHE_VERSION, **kw}, sort_keys=True, default=str)
    return f"{kind}_" + hashlib.sha1(s.encode()).hexdigest()[:12]


def _cached(key: str, build):
    d = paths.CACHE / "tasks"
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{key}.pkl"
    if f.exists():
        with open(f, "rb") as fh:
            return pickle.load(fh)
    task = build()
    task.ref.cells = None          # cells are only needed to compute DE markers (done)
    with open(f, "wb") as fh:
        pickle.dump(task, fh, protocol=pickle.HIGHEST_PROTOCOL)
    return task


def clean_labels(adata, min_cells: int = 20):
    keep = ~adata.obs.cellType.str.match(AMBIGUOUS)
    a = adata[keep]
    vc = a.obs.cellType.value_counts()
    ok = vc[vc >= min_cells].index
    return a[a.obs.cellType.isin(ok)].copy()


def _finish_sc_task(name, train, test, n_samples, n_cells, seed, meta):
    ref = from_cells(train, name=f"{name}:train")
    X, P, C_true = simulate_random(test, n_samples=n_samples, n_cells=n_cells, seed=seed)
    task = Task(name=name, X=X, P_true=P, ref=ref, C_true=C_true, meta=meta)
    task.marker_genes("de")
    return task


# --------------------------------------------------------------------------- builders
def intra_task(dataset: str, n_samples: int = 1000, n_cells: int = 100, seed: int = 0,
               min_cells: int = 20) -> Task:
    def build():
        a = clean_labels(io.load_sc(dataset), min_cells)
        train, test = split_train_test(a, 0.5, seed)
        return _finish_sc_task(f"intra:{dataset}", train, test, n_samples, n_cells, seed,
                               {"kind": "intra", "dataset": dataset, "types": sorted(a.obs.cellType.unique()),
                                "n_cells_total": int(a.n_obs), "is_counts": bool(a.uns.get("is_counts"))})
    return _cached(_key("intra", d=dataset, n=n_samples, c=n_cells, s=seed, m=min_cells), build)


def inter_task(ref_ds: str, bulk_ds: str, n_samples: int = 1000, n_cells: int = 100,
               seed: int = 0, min_cells: int = 20) -> Task:
    def build():
        r = clean_labels(io.load_sc(ref_ds), min_cells)
        b = clean_labels(io.load_sc(bulk_ds), min_cells)
        types = sorted(set(r.obs.cellType) & set(b.obs.cellType))
        genes = r.var_names.intersection(b.var_names)
        r = r[r.obs.cellType.isin(types), genes].copy()
        b = b[b.obs.cellType.isin(types), genes].copy()
        return _finish_sc_task(f"inter:{ref_ds}->{bulk_ds}", r, b, n_samples, n_cells, seed,
                               {"kind": "inter", "ref": ref_ds, "bulk": bulk_ds, "types": types,
                                "n_genes_shared": int(len(genes))})
    return _cached(_key("inter", r=ref_ds, b=bulk_ds, n=n_samples, c=n_cells, s=seed, m=min_cells), build)


def mixture_task(name: str) -> Task:
    def build():
        ds = io.load_mixture(name)
        ref = from_pure(ds.pure, ds.pure_labels, name=f"{name}:pure")
        types = [t for t in ds.P_true.index if t in ref.types]
        t = Task(name=f"mixture:{name}", X=ds.X, P_true=ds.P_true.loc[types], ref=ref.subset_types(types),
                 C_true=ds.C_true[types], meta={"kind": "mixture", "types": types})
        t.markers["paper"] = {k: v for k, v in ds.markers.items() if k in types}
        # Only 2-4 purified replicates per type: a Wilcoxon test cannot reach BH p < 0.1, so
        # (as in the paper) the supplied markers stand in for 'de' on mixture data.
        t.markers["de"] = t.markers["paper"]
        return t
    return _cached(_key("mixture", n=name), build)


def wholeblood_task(ref: str = "lm22", min_cells: int = 20) -> Task:
    def build():
        ds = io.load_wholeblood()
        kind, payload = io.load_wholeblood_reference(ref)
        if kind == "profiles":
            reference = from_profiles(payload, name=f"WholeBlood:{ref}")
            emap = hierarchy.LM22_TO_PBMC5
            t = Task(name=f"wholeblood:{ref}", X=ds.X, P_true=ds.P_true, ref=reference,
                     eval_types=io.WB_TYPES, eval_map=emap, meta={"kind": "wholeblood", "ref": ref, **_wb_meta(ds)})
            t.markers["signature"] = {"all": list(payload.index)}
            t.markers["de"] = t.markers["signature"]
            return t
        cells = clean_labels(payload, min_cells)
        reference = from_cells(cells, name=f"WholeBlood:{ref}")
        t = Task(name=f"wholeblood:{ref}", X=ds.X, P_true=ds.P_true, ref=reference,
                 eval_types=io.WB_TYPES, eval_map=hierarchy.PBMC_TO_PBMC5,
                 meta={"kind": "wholeblood", "ref": ref, **_wb_meta(ds)})
        t.marker_genes("de")
        return t
    return _cached(_key("wholeblood", r=ref, m=min_cells), build)


def _wb_meta(ds):
    nf = ds.meta["neutrophil_fraction"]
    return {"neutrophil_fraction_mean": float(nf.mean()),
            "note": "Bulk contains neutrophils absent from PBMC references (a real missing-type case)."}


def build(spec: dict) -> Task:
    """Build a task from a config dict: {'kind': 'intra', 'dataset': ...} etc."""
    kind = spec["kind"]
    kw = {k: v for k, v in spec.items() if k != "kind"}
    if kind == "intra":
        return intra_task(**kw)
    if kind == "inter":
        return inter_task(**kw)
    if kind == "mixture":
        return mixture_task(**kw)
    if kind == "wholeblood":
        return wholeblood_task(**kw)
    raise ValueError(kind)


def spec_id(spec: dict) -> str:
    """The name `build(spec).name` will have, without building the task."""
    kind = spec["kind"]
    if kind == "intra":
        return f"intra:{spec['dataset']}"
    if kind == "inter":
        return f"inter:{spec['ref_ds']}->{spec['bulk_ds']}"
    if kind == "mixture":
        return f"mixture:{spec['name']}"
    if kind == "wholeblood":
        return f"wholeblood:{spec.get('ref', 'lm22')}"
    raise ValueError(kind)


def spec_slug(spec: dict) -> str:
    """File-system / workflow-wildcard safe id: 'inter:baron->muraro' -> 'inter_baron_muraro'."""
    return re.sub(r"[^0-9A-Za-z]+", "_", spec_id(spec)).strip("_")


def specs_by_slug(quick: bool = False) -> dict[str, dict]:
    out = {spec_slug(s): s for s in default_specs(quick)}
    if len(out) != len(default_specs(quick)):
        raise RuntimeError("task slugs are not unique")
    return out


def default_specs(quick: bool = False) -> list[dict]:
    n = 200 if quick else 1000
    specs = [{"kind": "intra", "dataset": d, "n_samples": n} for d in (INTRA[:2] if quick else INTRA)]
    specs += [{"kind": "inter", "ref_ds": r, "bulk_ds": b, "n_samples": n}
              for r, b in (INTER_PAIRS[:1] if quick else INTER_PAIRS)]
    specs += [{"kind": "mixture", "name": m} for m in (io.MIXTURES[:2] if quick else io.MIXTURES)]
    specs += [{"kind": "wholeblood", "ref": r} for r in io.WHOLEBLOOD_REFS]
    return specs


# --------------------------------------------------------------------------- controlled designs
def _clean_ref(adata, name):
    """Reference from cells with DE markers computed, cells dropped (picklable, small)."""
    ref = from_cells(adata, name=name)
    m = mk.select("de", ref)
    ref.cells = None
    return ref, m


def controlled_task(bulk_ds: str, ref_dss: tuple[str, ...] | None = None, n_samples: int = 300,
                    n_cells: int = 500, alpha: float = 1.0, seed: int = 0,
                    min_cells: int = 20) -> Task:
    """Pseudo-bulk with Dirichlet(alpha) proportions from the test half of `bulk_ds`.

    Unlike paper-style random sampling (every bulk ~ the same pool composition), proportions
    vary strongly between samples, so per-sample accuracy is actually tested.
    ref_dss: references to build. The bulk dataset itself uses its held-out train half; other
    datasets use all their cells. Cell types are restricted to those shared by every dataset.
    meta['refs'] = {name: (Reference, de_markers)}; task.ref is the first one.
    """
    ref_dss = tuple(ref_dss or (bulk_ds,))

    def build():
        from ngx.scrna.pseudobulk import dirichlet_proportions, simulate_controlled, type_means
        data = {d: clean_labels(io.load_sc(d), min_cells) for d in {bulk_ds, *ref_dss}}
        types = sorted(set.intersection(*[set(a.obs.cellType) for a in data.values()]))
        genes = None
        for a in data.values():
            genes = a.var_names if genes is None else genes.intersection(a.var_names)
        data = {d: a[a.obs.cellType.isin(types), genes].copy() for d, a in data.items()}
        train, test = split_train_test(data[bulk_ds], 0.5, seed)
        props = dirichlet_proportions(types, n_samples, alpha=alpha, seed=seed)
        X, P = simulate_controlled(test, props, n_cells=n_cells, seed=seed)
        refs = {}
        for d in ref_dss:
            refs[d] = _clean_ref(train if d == bulk_ds else data[d], f"{d}")
        first = refs[ref_dss[0]]
        t = Task(name=f"controlled:{bulk_ds}<-{'+'.join(ref_dss)}", X=X, P_true=P, ref=first[0],
                 C_true=type_means(test),
                 meta={"kind": "controlled", "bulk": bulk_ds, "refs": refs, "types": types,
                       "n_cells": n_cells, "alpha": alpha})
        t.markers["de"] = first[1]
        return t
    return _cached(_key("controlled", b=bulk_ds, r=list(ref_dss), n=n_samples, c=n_cells, a=alpha,
                        s=seed, m=min_cells), build)


def rare_task(dataset: str, dominant: str, rare: str,
              levels=(0.0025, 0.005, 0.01, 0.02, 0.05), n_per_level: int = 10,
              n_cells: int = 2000, seed: int = 0, min_cells: int = 20) -> Task:
    """Dominant type >= 95%, one rare type at each abundance level (n_per_level bulks each)."""
    def build():
        from ngx.scrna.pseudobulk import rare_proportions, simulate_controlled, type_means
        a = clean_labels(io.load_sc(dataset), min_cells)
        types = sorted(a.obs.cellType.unique())
        if dominant not in types or rare not in types:
            raise ValueError(f"{dominant}/{rare} not in {types}")
        train, test = split_train_test(a, 0.5, seed)
        props = rare_proportions(types, dominant, rare, list(levels), n_per_level, seed=seed)
        X, P = simulate_controlled(test, props, n_cells=n_cells, seed=seed)
        ref, m = _clean_ref(train, f"{dataset}:train")
        t = Task(name=f"rare:{dataset}:{rare}", X=X, P_true=P, ref=ref, C_true=type_means(test),
                 meta={"kind": "rare", "dataset": dataset, "dominant": dominant, "rare": rare,
                       "levels": list(levels), "n_per_level": n_per_level, "n_cells": n_cells})
        t.markers["de"] = m
        return t
    return _cached(_key("rare", d=dataset, dom=dominant, r=rare, l=list(levels), n=n_per_level,
                        c=n_cells, s=seed, m=min_cells), build)
