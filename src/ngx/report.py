"""Static HTML results page for one benchmark run (Plotly, loads plotly.js from a CDN)."""
from __future__ import annotations

import html
from pathlib import Path

import plotly.graph_objects as go

from ngx import results as R

_CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;max-width:1100px;margin:2rem auto;
padding:0 1rem;color:#1f2328;line-height:1.5}
h1{font-size:1.6rem;margin-bottom:.2rem} h2{font-size:1.2rem;margin-top:2.2rem}
.meta{color:#59636e;font-size:.9rem}
table{border-collapse:collapse;font-size:.88rem;margin:.6rem 0}
th,td{padding:.3rem .7rem;border-bottom:1px solid #d1d9e0;text-align:right}
th:first-child,td:first-child{text-align:left}
th{background:#f6f8fa} p.note{max-width:75ch}
"""


def _table(df, floatfmt="{:.3f}") -> str:
    def fmt(v):
        if isinstance(v, float):
            return floatfmt.format(v)
        return html.escape(str(v))
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in df.columns)
    body = "".join("<tr>" + "".join(f"<td>{fmt(v)}</td>" for v in row) + "</tr>"
                   for row in df.itertuples(index=False, name=None))
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def _heatmap(db, run_id, metric: str) -> go.Figure:
    df = R.overall(db, run_id)
    wide = df.pivot(index="task", columns="method", values=metric)
    order = R.leaderboard(db, metric, run_id).method.tolist()
    wide = wide[[m for m in order if m in wide.columns]]
    reverse = metric in R.LOWER_IS_BETTER
    fig = go.Figure(go.Heatmap(
        z=wide.values, x=list(wide.columns), y=list(wide.index),
        colorscale="Viridis", reversescale=reverse, colorbar={"title": metric},
        text=[[f"{v:.3f}" if v == v else "" for v in r] for r in wide.values],
        texttemplate="%{text}", hovertemplate="%{y}<br>%{x}: %{z:.4f}<extra></extra>"))
    fig.update_layout(height=40 + 28 * len(wide), margin={"l": 10, "r": 10, "t": 10, "b": 10},
                      yaxis={"autorange": "reversed"})
    return fig


def _baseline_fig(gap) -> go.Figure:
    fig = go.Figure([
        go.Bar(name="best method: pooled P_pcc", y=gap.task, x=gap.P_pcc, orientation="h"),
        go.Bar(name="oracle mean baseline: pooled P_pcc", y=gap.task, x=gap.P_pcc_meanbaseline,
               orientation="h"),
        go.Bar(name="best method: mean per-cell-type PCC", y=gap.task, x=gap.type_pcc_mean,
               orientation="h"),
    ])
    fig.update_layout(barmode="group", height=60 + 42 * len(gap), xaxis={"range": [-0.2, 1]},
                      margin={"l": 10, "r": 10, "t": 10, "b": 10}, legend={"orientation": "h", "y": 1.02},
                      yaxis={"autorange": "reversed"})
    return fig


def build(db: Path | str, out: Path | str, run_id: str | None = None) -> Path:
    run_id = run_id or R.latest_run(db)
    if run_id is None:
        raise ValueError(f"no runs in {db}")
    info = R.runs(db).set_index("run_id").loc[run_id]
    lb = R.leaderboard(db, "P_pcc", run_id)
    gap = R.baseline_gap(db, run_id)
    n_lose = int((~gap.pooled_pcc_beats_baseline).sum())
    n_rmse = int((gap.rmse_vs_baseline < 1).sum())
    fig_html = lambda f, first=False: f.to_html(full_html=False, include_plotlyjs="cdn" if first else False)  # noqa: E731

    parts = [
        "<h1>ngx bulk deconvolution benchmark</h1>",
        f"<p class='meta'>run <b>{html.escape(run_id)}</b> · {info.n_rows} task×method results · "
        f"created {html.escape(str(info.created_at))}</p>",
        "<h2>Leaderboard (pooled P_pcc, higher is better)</h2>",
        _table(lb),
        "<p class='note'>mean_rank: average rank across tasks (1 = best). wins: tasks where the "
        "method ranks first.</p>",
        "<h2>P_pcc by task</h2>", fig_html(_heatmap(db, run_id, "P_pcc"), first=True),
        "<h2>P_rmse by task (lower is better)</h2>", fig_html(_heatmap(db, run_id, "P_rmse")),
        "<h2>Is pooled P_pcc measuring the right thing?</h2>",
        f"<p class='note'>The oracle baseline gives every sample the true cohort-average "
        f"composition, so it knows nothing about individual samples. On {n_lose} of {len(gap)} "
        f"tasks it matches or beats the best method on pooled P_pcc, because pooled "
        f"correlation mostly rewards ranking cell types by abundance. On RMSE the best method "
        f"beats the baseline on {n_rmse} of {len(gap)} tasks (rmse_vs_baseline &lt; 1). "
        f"The mean per-cell-type PCC across samples asks whether a method tracks "
        f"sample-to-sample variation.</p>",
        fig_html(_baseline_fig(gap)),
        _table(gap.assign(pooled_pcc_beats_baseline=gap.pooled_pcc_beats_baseline.map(
            {True: "yes", False: "no"}))),
    ]
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
                   f"<meta name='viewport' content='width=device-width,initial-scale=1'>"
                   f"<title>ngx benchmark: {html.escape(run_id)}</title><style>{_CSS}</style></head>"
                   f"<body>{''.join(parts)}</body></html>")
    return out
