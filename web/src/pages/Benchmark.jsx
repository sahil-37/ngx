import { useMemo, useState } from "react";
import Plot from "../Plot";
import { fmt, tokens } from "../theme";
import { Status, Table, useGet } from "../ui";

const METRICS = ["P_pcc", "P_rmse", "P_ccc", "P_pcc_sample_mean"];
const LOWER = new Set(["P_rmse"]);

// Sequential = one hue, light -> dark (blue ramp of the reference palette).
const SEQ = [[0, "#eaf2fc"], [0.5, "#7fb0ec"], [1, "#0d4f9c"]];
const SEQ_DARK = [[0, "#1d2a3a"], [0.5, "#2f6fbf"], [1, "#a9cdf7"]];

export default function Benchmark() {
  const [metric, setMetric] = useState("P_pcc");
  const board = useGet(`/leaderboard?metric=${metric}`);
  const results = useGet("/results");
  const gap = useGet("/baseline-gap");

  return (
    <div className="page">
      <section className="intro">
        <h1>Benchmark</h1>
        <p>
          Every method on every benchmark task from the reproducible workflow
          (<code>snakemake -s workflow/Snakefile</code>): intra- and inter-dataset pseudo-bulk, the five
          true mixtures and WholeBlood with flow-cytometry truth.
        </p>
      </section>
      <div className="toolbar">
        <label>Metric{" "}
          <select value={metric} onChange={(e) => setMetric(e.target.value)}>
            {METRICS.map((m) => <option key={m}>{m}</option>)}
          </select>
        </label>
        <span className="muted">{LOWER.has(metric) ? "Lower is better." : "Higher is better."}</span>
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Leaderboard · {metric}</h3>
          <Status {...board}>
            <Table rows={board.data} columns={[
              { key: "method", label: "Method" },
              { key: "mean_rank", label: "Mean rank", render: (r) => fmt(r.mean_rank, 2) },
              { key: "mean", label: "Mean", render: (r) => fmt(r.mean) },
              { key: "wins", label: "Wins" },
              { key: "tasks", label: "Tasks" },
              { key: "failures", label: "Failures" },
              { key: "seconds_total", label: "Time (s)", render: (r) => fmt(r.seconds_total, 0) },
            ]} />
          </Status>
        </section>
        <section className="card">
          <h3>Task × method · {metric}</h3>
          <Status {...results}>{results.data && <Heat rows={results.data} metric={metric} />}</Status>
        </section>
      </div>
      <section className="card">
        <h3>Does the best method beat a mean-composition baseline?</h3>
        <p className="muted">
          The baseline gives every bulk sample the true <i>average</i> composition. On paper-style
          pseudo-bulk it already reaches a high pooled PCC, so pooled PCC alone overstates accuracy.
          An RMSE ratio below 1 means the method tracks sample-to-sample variation.
        </p>
        <Status {...gap}>
          <Table rows={gap.data} columns={[
            { key: "task", label: "Task" },
            { key: "best_method", label: "Best (by RMSE)" },
            { key: "P_rmse", label: "RMSE", render: (r) => fmt(r.P_rmse, 4) },
            { key: "P_rmse_meanbaseline", label: "Baseline RMSE", render: (r) => fmt(r.P_rmse_meanbaseline, 4) },
            { key: "rmse_vs_baseline", label: "Ratio", render: (r) => fmt(r.rmse_vs_baseline, 2) },
            { key: "P_pcc", label: "PCC", render: (r) => fmt(r.P_pcc) },
            { key: "P_pcc_meanbaseline", label: "Baseline PCC", render: (r) => fmt(r.P_pcc_meanbaseline) },
            { key: "type_pcc_mean", label: "Mean per-type PCC", render: (r) => fmt(r.type_pcc_mean) },
          ]} />
        </Status>
      </section>
    </div>
  );
}

function Heat({ rows, metric }) {
  const t = tokens();
  const dark = t.surface !== "#ffffff";
  const { tasks, methods, z } = useMemo(() => {
    const ok = rows.filter((r) => r.status === "ok");
    const tasks = [...new Set(ok.map((r) => r.task))].sort();
    const methods = [...new Set(ok.map((r) => r.method))].sort();
    const idx = Object.fromEntries(ok.map((r) => [`${r.task}|${r.method}`, r[metric]]));
    return { tasks, methods, z: tasks.map((tk) => methods.map((m) => idx[`${tk}|${m}`] ?? null)) };
  }, [rows, metric]);
  const data = [{
    type: "heatmap", x: methods, y: tasks, z, xgap: 2, ygap: 2,
    colorscale: dark ? SEQ_DARK : SEQ, reversescale: LOWER.has(metric),
    colorbar: { thickness: 10, outlinewidth: 0, tickfont: { color: t.ink2, size: 10 } },
    hovertemplate: "%{y}<br>%{x}: %{z:.3f}<extra></extra>",
  }];
  return (
    <>
      <Plot data={data} height={Math.max(280, 22 * tasks.length + 120)} ariaLabel={`${metric} for each task and method`}
        layout={{ margin: { l: 200, r: 16, t: 8, b: 90 }, xaxis: { tickangle: -35, showgrid: false },
          yaxis: { autorange: "reversed", showgrid: false } }} />
      <details><summary>Table view</summary>
        <Table rows={tasks.map((tk, i) => ({ task: tk, ...Object.fromEntries(methods.map((m, j) => [m, fmt(z[i][j])])) }))} />
      </details>
    </>
  );
}
