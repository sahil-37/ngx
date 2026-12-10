"""`ngx run <config.yaml>`: one deconvolution pipeline described by a YAML file.

Stages: load inputs -> build reference -> select genes -> deconvolve (each method)
-> evaluate (if a truth table is given) -> export. The run directory is named by a
content hash of the config and the input files, so re-running an unchanged config
reuses each method's finished output instead of recomputing it.

Config (see configs/example_*.yaml):

    name: my_run
    input:
      task: mixture_CellLines          # a benchmark task slug (`ngx tasks`), or:
      bulk: data/my_bulk.tsv           # genes x samples (TSV/CSV, gene in first column)
      reference: data/my_ref.tsv       # genes x cell types mean profiles, or:
      reference_sc: {h5ad: data/ref.h5ad, label: cell_type}   # cells with labels
      truth: data/my_truth.tsv         # optional: cell types x samples, for evaluation
    markers: de                        # all | de | profile | topn | digital
    scaling: common                    # common | none
    max_samples: 300                   # optional
    methods:
      - nnls
      - {method: dssc3, label: dssc3_lc10, params: {lc: 10}}
"""
from __future__ import annotations

import hashlib
import json
import shutil
import time
import warnings
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import yaml

from ngx import paths

RUNNER_VERSION = 1


@dataclass
class MethodSpec:
    method: str
    label: str
    params: dict


def _methods(cfg: dict) -> list[MethodSpec]:
    out = []
    for m in cfg.get("methods") or ["nnls", "dssc3"]:
        if isinstance(m, str):
            out.append(MethodSpec(m, m, {}))
        else:
            out.append(MethodSpec(m["method"], m.get("label", m["method"]), dict(m.get("params", {}))))
    labels = [m.label for m in out]
    if len(set(labels)) != len(labels):
        raise ValueError(f"method labels must be unique: {labels}")
    return out


def load_config(path: Path | str) -> dict:
    cfg = yaml.safe_load(Path(path).read_text()) or {}
    inp = cfg.get("input") or {}
    if "task" not in inp and not ("bulk" in inp and ("reference" in inp or "reference_sc" in inp)):
        raise ValueError("input needs `task`, or `bulk` plus `reference` / `reference_sc`")
    from ngx.deconv.registry import METHOD_DOCS
    for m in _methods(cfg):
        if m.method not in METHOD_DOCS:
            raise ValueError(f"unknown method {m.method!r}; see `ngx methods`")
    return cfg


def _resolve(p: str, base: Path) -> Path:
    q = Path(p)
    return q if q.is_absolute() else (base / q)


def config_hash(cfg: dict, base: Path) -> str:
    """Hash of the config plus the bytes of each input file (methods excluded: cached per method)."""
    h = hashlib.sha256()
    core = {k: v for k, v in cfg.items() if k not in ("methods", "name")}
    h.update(json.dumps(core, sort_keys=True, default=str).encode())
    h.update(str(RUNNER_VERSION).encode())
    inp = cfg["input"]
    files = [inp.get(k) for k in ("bulk", "reference", "truth")]
    if isinstance(inp.get("reference_sc"), dict):
        files.append(inp["reference_sc"].get("h5ad"))
    for f in filter(None, files):
        with open(_resolve(f, base), "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    return h.hexdigest()[:12]


def _method_key(m: MethodSpec) -> str:
    return hashlib.sha256(json.dumps([m.method, m.params], sort_keys=True).encode()).hexdigest()[:8]


def _read_table(path: Path) -> pd.DataFrame:
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(path, sep=sep, index_col=0)
    df.index = df.index.astype(str)
    return df.select_dtypes("number")


# --------------------------------------------------------------------------- stages
def stage_inputs(cfg: dict, base: Path):
    """-> (X, ref, truth, evaluate_frame, marker_fn)."""
    from ngx.deconv.reference import from_cells, from_profiles
    from ngx.scrna import markers as mk
    inp = cfg["input"]
    if "task" in inp:
        from ngx import tasks
        by = tasks.specs_by_slug(False)
        if inp["task"] not in by:
            raise ValueError(f"unknown task {inp['task']!r}; see `ngx tasks`")
        t = tasks.build(by[inp["task"]])
        return t.X, t.ref, t.P_true, t.evaluate_frame, t.marker_genes
    X = _read_table(_resolve(inp["bulk"], base))
    if "reference" in inp:
        ref = from_profiles(_read_table(_resolve(inp["reference"], base)), name="reference")
    else:
        import anndata as ad
        rs = inp["reference_sc"]
        adata = ad.read_h5ad(_resolve(rs["h5ad"], base))
        adata.obs["cellType"] = adata.obs[rs.get("label", "cellType")].astype(str)
        ref = from_cells(adata, name="reference_sc")
    truth = _read_table(_resolve(inp["truth"], base)) if inp.get("truth") else None

    def evaluate_frame(P):
        types = [t for t in truth.index if t in P.index]
        samples = [s for s in truth.columns if s in P.columns]
        return truth.loc[types, samples], P.loc[types, samples]

    cache: dict = {}

    def marker_fn(mode):
        if mode not in cache:
            cache[mode] = mk.select(mode, ref)
        return cache[mode]
    return X, ref, truth, evaluate_frame, marker_fn


def run_config(config: Path | str, out: Path | None = None, log=print) -> Path:
    config = Path(config)
    base = config.resolve().parent
    cfg = load_config(config)
    name = cfg.get("name", config.stem)
    run_dir = Path(out) if out else paths.RUNS / "pipeline" / f"{name}-{config_hash(cfg, base)}"
    run_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy(config, run_dir / "config.yaml")
    t_start = time.time()

    X, ref, truth, evaluate_frame, marker_fn = stage_inputs(cfg, base)
    if cfg.get("max_samples"):
        X = X.iloc[:, : int(cfg["max_samples"])]
    log(f"[inputs] bulk {X.shape[0]} genes x {X.shape[1]} samples; reference {ref.C.shape[1]} types")
    markers = marker_fn(cfg.get("markers", "de"))
    log(f"[genes] mode={cfg.get('markers', 'de')}: {sum(len(v) for v in markers.values())} marker entries")

    from ngx.core.metrics import evaluate_P
    from ngx.deconv.registry import deconvolve
    rows, stages = [], []
    for m in _methods(cfg):
        f = run_dir / f"P_{m.label}.tsv"
        meta = run_dir / f"P_{m.label}.json"
        key = _method_key(m)
        if f.exists() and meta.exists() and json.loads(meta.read_text()).get("key") == key:
            P = pd.read_csv(f, sep="\t", index_col=0)
            sec, cached = json.loads(meta.read_text())["seconds"], True
        else:
            t0 = time.time()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                res = deconvolve(m.method, X, ref, markers=markers, scaling=cfg.get("scaling", "common"),
                                 **m.params)
            P, sec, cached = res.P, time.time() - t0, False
            P.to_csv(f, sep="\t")
            meta.write_text(json.dumps({"key": key, "method": m.method, "params": m.params, "seconds": sec}))
        stages.append({"stage": "deconvolve", "label": m.label, "seconds": round(sec, 2), "cached": cached})
        row = {"label": m.label, "method": m.method, "seconds": sec, "cached": cached}
        if truth is not None:
            Pt, Pe = evaluate_frame(P)
            row.update({k: v for k, v in evaluate_P(Pt, Pe).items() if "[" not in k})
        rows.append(row)
        log(f"[deconvolve] {m.label:16s} {'(cached)' if cached else f'{sec:.1f}s'}"
            + (f"  P_pcc={row['P_pcc']:.3f} P_rmse={row['P_rmse']:.4f}" if "P_pcc" in row else ""))

    metrics = pd.DataFrame(rows)
    metrics.to_csv(run_dir / "metrics.tsv", sep="\t", index=False)
    (run_dir / "manifest.json").write_text(json.dumps({
        "name": name, "config": str(config), "finished": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "runner_version": RUNNER_VERSION, "n_genes": int(X.shape[0]), "n_samples": int(X.shape[1]),
        "types": list(ref.C.columns), "evaluated": truth is not None, "stages": stages,
        "seconds": round(time.time() - t_start, 2)}, indent=1))
    return run_dir
