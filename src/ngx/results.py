"""Benchmark results: TSV tables from `ngx bench bulk` -> a queryable SQLite database.

Schema (one database can hold many benchmark runs):

    runs(run_id, created_at, source, n_rows)
    results(id, run_id, task, kind, method, seconds, status)       one row per task x method
    metrics(result_id, metric, cell_type, value)                   long format

Metric columns such as 'P_pcc[alpha]' are split into metric='P_pcc', cell_type='alpha';
overall metrics have cell_type NULL. The view `overall` pivots the headline metrics back to
one row per (run, task, method).
"""
from __future__ import annotations

import re
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

ID_COLS = ["task", "kind", "method", "seconds", "status"]
HEADLINE = ["P_pcc", "P_rmse", "P_ccc", "P_pcc_sample_mean", "P_pcc_meanbaseline",
            "P_rmse_meanbaseline", "C_pcc"]
LOWER_IS_BETTER = {"P_rmse", "P_rmse_meanbaseline", "C_rmse"}
_METRIC = re.compile(r"^(?P<metric>[^\[]+)(\[(?P<cell>.*)\])?$")

SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    run_id     TEXT PRIMARY KEY,
    created_at TEXT NOT NULL,
    source     TEXT,
    n_rows     INTEGER
);
CREATE TABLE IF NOT EXISTS results (
    id      INTEGER PRIMARY KEY,
    run_id  TEXT NOT NULL REFERENCES runs(run_id) ON DELETE CASCADE,
    task    TEXT NOT NULL,
    kind    TEXT,
    method  TEXT NOT NULL,
    seconds REAL,
    status  TEXT,
    UNIQUE (run_id, task, method)
);
CREATE TABLE IF NOT EXISTS metrics (
    result_id INTEGER NOT NULL REFERENCES results(id) ON DELETE CASCADE,
    metric    TEXT NOT NULL,
    cell_type TEXT,
    value     REAL
);
CREATE INDEX IF NOT EXISTS metrics_by_name ON metrics(metric, cell_type);
"""


def _overall_view_sql() -> str:
    cols = ",\n  ".join(
        f"MAX(CASE WHEN m.metric = '{h}' AND m.cell_type IS NULL THEN m.value END) AS {h}"
        for h in HEADLINE)
    return (f"CREATE VIEW IF NOT EXISTS overall AS\nSELECT r.run_id, r.task, r.kind, r.method, "
            f"r.seconds, r.status,\n  {cols}\nFROM results r LEFT JOIN metrics m ON m.result_id = r.id\n"
            f"GROUP BY r.id;")


def connect(db: Path | str) -> sqlite3.Connection:
    con = sqlite3.connect(db)
    con.execute("PRAGMA foreign_keys = ON")
    con.executescript(SCHEMA)
    con.execute(_overall_view_sql())
    return con


def split_metric(col: str) -> tuple[str, str | None]:
    m = _METRIC.match(col)
    return m["metric"], m["cell"]


def read_tables(paths: list[Path | str]) -> pd.DataFrame:
    """Concatenate per-task benchmark TSVs (columns differ per task: cell types differ)."""
    frames = [pd.read_csv(p, sep="\t") for p in paths]
    return pd.concat(frames, ignore_index=True, sort=False)


def load(df: pd.DataFrame, db: Path | str, run_id: str, source: str = "") -> int:
    """Insert a benchmark table as run `run_id`, replacing any earlier run with that id."""
    missing = [c for c in ID_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"benchmark table lacks columns {missing}")
    metric_cols = [c for c in df.columns if c not in ID_COLS]
    df = df[ID_COLS + metric_cols]
    split = [split_metric(c) for c in metric_cols]
    with connect(db) as con:
        con.execute("DELETE FROM runs WHERE run_id = ?", (run_id,))
        con.execute("INSERT INTO runs VALUES (?, ?, ?, ?)",
                    (run_id, datetime.now(timezone.utc).isoformat(timespec="seconds"), source, len(df)))
        for row in df.itertuples(index=False, name=None):
            task, kind, method, seconds, status = row[:len(ID_COLS)]
            cur = con.execute(
                "INSERT INTO results (run_id, task, kind, method, seconds, status) VALUES (?,?,?,?,?,?)",
                (run_id, task, None if pd.isna(kind) else kind, method, _num(seconds), status))
            rid = cur.lastrowid
            vals = [(rid, name, cell, _num(v)) for (name, cell), v in zip(split, row[len(ID_COLS):])
                    if pd.notna(v)]
            con.executemany("INSERT INTO metrics VALUES (?, ?, ?, ?)", vals)
    return len(df)


def _num(v):
    return None if pd.isna(v) else float(v)


def runs(db: Path | str) -> pd.DataFrame:
    with connect(db) as con:
        return pd.read_sql("SELECT * FROM runs ORDER BY created_at DESC", con)


def latest_run(db: Path | str) -> str | None:
    r = runs(db)
    return None if r.empty else str(r.run_id.iloc[0])


def overall(db: Path | str, run_id: str | None = None, task: str | None = None,
            method: str | None = None) -> pd.DataFrame:
    run_id = run_id or latest_run(db)
    q, args = "SELECT * FROM overall WHERE run_id = ?", [run_id]
    if task:
        q, args = q + " AND task = ?", args + [task]
    if method:
        q, args = q + " AND method = ?", args + [method]
    with connect(db) as con:
        return pd.read_sql(q + " ORDER BY task, method", con, params=args)


def per_cell_type(db: Path | str, metric: str = "P_pcc", run_id: str | None = None) -> pd.DataFrame:
    run_id = run_id or latest_run(db)
    q = ("SELECT r.task, r.method, m.cell_type, m.value FROM results r JOIN metrics m "
         "ON m.result_id = r.id WHERE r.run_id = ? AND m.metric = ? AND m.cell_type IS NOT NULL "
         "ORDER BY r.task, m.cell_type, r.method")
    with connect(db) as con:
        return pd.read_sql(q, con, params=[run_id, metric])


def leaderboard(db: Path | str, metric: str = "P_pcc", run_id: str | None = None) -> pd.DataFrame:
    """Methods ranked across tasks: mean score, mean per-task rank, wins, failures."""
    df = overall(db, run_id)
    if df.empty:
        return df
    ok = df[df.status == "ok"]
    methods = sorted(df.method.unique())
    wide = ok.pivot(index="task", columns="method", values=metric).reindex(columns=methods)
    ranks = wide.rank(axis=1, ascending=metric in LOWER_IS_BETTER, method="min")
    out = pd.DataFrame({
        "mean": wide.mean(),
        "median": wide.median(),
        "mean_rank": ranks.mean(),
        "wins": (ranks == 1).sum(),
        "tasks": wide.notna().sum(),
        "failures": df[df.status != "ok"].groupby("method").size().reindex(methods, fill_value=0),
        "seconds_total": ok.groupby("method").seconds.sum().reindex(methods, fill_value=0.0),
    })
    out.index.name = "method"
    return out.sort_values("mean_rank", na_position="last").reset_index()


def baseline_gap(db: Path | str, run_id: str | None = None) -> pd.DataFrame:
    """Per task: the best method against an oracle that predicts the cohort-mean composition.

    The baseline gives every sample the true average composition of the test bulks, so it
    knows nothing about individual samples. Pooled P_pcc (and per-sample PCC) correlate across
    cell types, so they reward ranking types by abundance and the baseline can score high.
    P_rmse vs. P_rmse_meanbaseline, and the mean per-cell-type PCC across samples
    (`type_pcc_mean`), show whether a method tracks sample-to-sample variation.
    """
    run_id = run_id or latest_run(db)
    df = overall(db, run_id)
    ok = df[df.status == "ok"].copy()
    ct = per_cell_type(db, "P_pcc", run_id)
    ok = ok.merge(ct.groupby(["task", "method"]).value.mean().rename("type_pcc_mean").reset_index(),
                  on=["task", "method"], how="left")
    cols = ["task", "kind", "method", "P_rmse", "P_rmse_meanbaseline", "P_pcc", "P_pcc_meanbaseline",
            "type_pcc_mean"]
    best = ok.loc[ok.groupby("task").P_rmse.idxmin(), cols].rename(columns={"method": "best_method"})
    best["rmse_vs_baseline"] = best.P_rmse / best.P_rmse_meanbaseline
    best["pooled_pcc_beats_baseline"] = best.P_pcc > best.P_pcc_meanbaseline
    return best.sort_values(["kind", "task"]).reset_index(drop=True)
