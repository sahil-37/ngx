"""Loaders for the files written by scripts/convert_rds.R.

Single-cell data -> AnnData (cells x genes, sparse CSR counts, obs: cellType/sampleID).
Bulk benchmark data -> BulkDataset (bulk X, true P, optional true C, references).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ngx import paths

SC_GROUPS = {"Intra-data": "intra", "Inter-data": "inter"}

# Canonical scRNA dataset names -> (group dir, dir name)
SC_DATASETS = {
    "segerstolpe": ("Intra-data", "Segerstolpe"),
    "camp": ("Intra-data", "camp"),
    "darmanis": ("Intra-data", "Darmanis"),
    "manno": ("Intra-data", "Manno"),
    "nestorowa": ("Intra-data", "Nestorowa"),
    "baron": ("Inter-data", "baron"),
    "muraro": ("Inter-data", "Muraro"),
    "macosko": ("Inter-data", "Macosko"),
    "shekhar": ("Inter-data", "shekhar"),
}
MIXTURES = ["BreastBlood", "CellLines", "LiverBrainLung", "RatBrain", "Retina"]
WHOLEBLOOD_REFS = ["lm22", "3pbmcs", "5pbmcs"]


def canon(name: str) -> str:
    """Canonical cell-type name: 'IM-9' / 'IM.9' / 'im 9' -> 'IM.9'."""
    s = re.sub(r"[^0-9A-Za-z]+", ".", str(name).strip()).strip(".")
    return s


# --------------------------------------------------------------------------- low level
def read_csc(prefix: Path) -> tuple[sp.csc_matrix, list[str] | None, list[str] | None]:
    meta = pd.read_csv(f"{prefix}.meta.tsv", sep="\t")
    nr, nc = int(meta.nrow[0]), int(meta.ncol[0])
    i = np.fromfile(f"{prefix}.i.bin", dtype="<i4")
    p = np.fromfile(f"{prefix}.p.bin", dtype="<i4")
    x = np.fromfile(f"{prefix}.x.bin", dtype="<f8")
    m = sp.csc_matrix((x, i, p), shape=(nr, nc))
    rows = Path(f"{prefix}.rows.txt")
    cols = Path(f"{prefix}.cols.txt")
    rn = rows.read_text().splitlines() if rows.exists() else None
    cn = cols.read_text().splitlines() if cols.exists() else None
    return m, rn, cn


def read_tab(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    df.index = df.index.astype(str)
    return df


def _dedupe(names: list[str]) -> list[str]:
    seen: dict[str, int] = {}
    out = []
    for n in names:
        k = seen.get(n, 0)
        out.append(n if k == 0 else f"{n}-{k}")
        seen[n] = k + 1
    return out


# --------------------------------------------------------------------------- single cell
def sc_path(name: str) -> Path:
    grp, d = SC_DATASETS[name.lower()]
    return paths.RDS / "sc" / grp / d


@lru_cache(maxsize=4)
def load_sc(name: str):
    """Load a scRNA dataset as AnnData (cells x genes). Cached as .h5ad after first load."""
    import anndata as ad

    name = name.lower()
    cache = paths.CACHE / f"sc_{name}.h5ad"
    if cache.exists():
        return ad.read_h5ad(cache)
    d = sc_path(name)
    m, genes, cells = read_csc(d / "counts")
    pheno = pd.read_csv(d / "pheno.tsv", sep="\t", dtype=str)
    if cells is None:
        cells = pheno.cellID.tolist()
    pheno = pheno.set_index("cellID").reindex(cells)
    if pheno.cellType.isna().any():
        raise ValueError(f"{name}: {pheno.cellType.isna().sum()} cells without phenoData")
    obs = pd.DataFrame(
        {
            "cellType": [canon(c) for c in pheno.cellType],
            "sampleID": pheno.sampleID.fillna("NA").astype(str).values,
        },
        index=_dedupe(list(cells)),
    )
    X = m.T.tocsr().astype(np.float32)
    from ngx.scrna.normalize import detect_scale
    original = detect_scale(X, axis_sum=1)
    if original == "log":
        # camp and Nestorowa are distributed as log2(x + 1); pseudo-bulks must sum linear values
        X.data = (np.power(2.0, X.data.astype(np.float64)) - 1).astype(np.float32)
    is_int = bool(np.allclose(X.data[: min(len(X.data), 100000)] % 1, 0))
    a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=_dedupe(list(genes))))
    a.uns["dataset"] = name
    a.uns["is_counts"] = is_int
    a.uns["original_scale"] = original
    paths.CACHE.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(cache)
    return a


# --------------------------------------------------------------------------- bulk
@dataclass
class BulkDataset:
    """A bulk benchmark: X (genes x samples), P_true (types x samples)."""

    name: str
    X: pd.DataFrame
    P_true: pd.DataFrame
    C_true: pd.DataFrame | None = None
    pure: pd.DataFrame | None = None          # genes x pure samples (reference "cells")
    pure_labels: pd.Series | None = None      # pure sample -> cell type
    markers: dict[str, list[str]] = field(default_factory=dict)  # paper markers, type -> genes
    meta: dict = field(default_factory=dict)


def _bulk_dir(name: str) -> Path:
    return paths.RDS / "bulk" / name


def _markers_from(d: Path) -> dict[str, list[str]]:
    g = d / "markers1_shift" / "gene.tsv"
    c = d / "markers1_shift" / "CT.tsv"
    if not g.exists():
        return {}
    genes = read_tab(g).iloc[:, 0].astype(str).values
    cts = read_tab(c).iloc[:, 0].astype(str).values
    out: dict[str, list[str]] = {}
    for gene, ct in zip(genes, cts):
        out.setdefault(canon(ct), []).append(gene)
    return out


def load_mixture(name: str) -> BulkDataset:
    d = _bulk_dir(name)
    X = read_tab(d / "T.tsv").astype(float)
    P = read_tab(d / "P.tsv").astype(float)
    P.index = [canon(i) for i in P.index]
    C = read_tab(d / "C.tsv").astype(float)
    C.columns = [canon(c) for c in C.columns]
    pure = read_tab(d / "data.tsv").astype(float)
    ph = read_tab(d / "full_phenoData.tsv")
    lab = pd.Series([canon(c) for c in ph["Class"]], index=ph["GEO_ID"].astype(str))
    lab = lab.reindex(pure.columns)
    return BulkDataset(
        name=name, X=X, P_true=P.loc[:, X.columns], C_true=C.loc[:, P.index],
        pure=pure, pure_labels=lab, markers=_markers_from(d),
        meta={"kind": "mixture", "scale": "microarray"},
    )


WB_TYPES = ["B.cells", "Monocytes", "T.cells.CD4", "T.cells.CD8", "NK.cells"]


def load_wholeblood() -> BulkDataset:
    """WholeBlood TPM bulk (12 donors) with flow-cytometry truth for 5 PBMC types.

    Truth is renormalised over the 5 types; the bulk also contains neutrophils
    (~50-80% of cells) that no PBMC reference contains.
    """
    d = _bulk_dir("WholeBlood_lm22")
    X = read_tab(d / "T.tsv").astype(float)
    P_all = read_tab(d / "P.tsv").astype(float).T          # types x samples
    P5 = P_all.loc[WB_TYPES, X.columns]
    P5n = P5 / P5.sum(axis=0)
    return BulkDataset(
        name="WholeBlood", X=X, P_true=P5n,
        meta={"kind": "wholeblood", "scale": "tpm", "P_all": P_all,
              "neutrophil_fraction": P_all.loc["Neutrophils"]},
    )


def load_wholeblood_reference(ref: str):
    """Return (kind, payload) for a WholeBlood reference.

    lm22   -> ('profiles', DataFrame genes x 22 LM22 subsets)
    3pbmcs -> ('sc', AnnData of 3' PBMC cells, CPM)
    5pbmcs -> ('sc', AnnData of 5' PBMC cells, CPM)
    """
    import anndata as ad

    ref = ref.lower()
    if ref == "lm22":
        C = read_tab(_bulk_dir("WholeBlood_lm22") / "C" / "LM22.tsv").astype(float)
        C.columns = [canon(c) for c in C.columns]
        return "profiles", C
    tag = {"3pbmcs": "3", "5pbmcs": "5"}[ref]
    cache = paths.CACHE / f"sc_pbmc{tag}.h5ad"
    if cache.exists():
        return "sc", ad.read_h5ad(cache)
    d = _bulk_dir(f"WholeBlood_{ref}") / "C"
    m, genes, _ = read_csc(d / f"PBMCs_{tag}")
    pd_ = read_tab(d / f"PBMCs_{tag}_pData.tsv")
    obs = pd.DataFrame({"cellType": [canon(c) for c in pd_["cellType"]],
                        "sampleID": pd_["sampleID"].astype(str).values},
                       index=[f"cell{i}" for i in range(m.shape[1])])
    a = ad.AnnData(X=m.T.tocsr().astype(np.float32), obs=obs,
                   var=pd.DataFrame(index=_dedupe(list(genes))))
    a.uns["dataset"] = f"pbmc{tag}"
    a.uns["is_counts"] = False
    paths.CACHE.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(cache)
    return "sc", a


def list_datasets() -> dict:
    return {
        "scrna": {k: {"group": SC_GROUPS[v[0]], "available": sc_path(k).exists()}
                  for k, v in SC_DATASETS.items()},
        "mixtures": {m: {"available": _bulk_dir(m).exists()} for m in MIXTURES},
        "wholeblood": {"references": WHOLEBLOOD_REFS,
                       "available": _bulk_dir("WholeBlood_lm22").exists()},
    }
