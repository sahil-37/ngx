import { useMemo, useState } from "react";
import Plot from "../Plot";
import { colorMap, fmt, tokens } from "../theme";
import { Status, Table, useGet } from "../ui";

const VIEWS = [
  ["immune_profile", "Immune profiling"],
  ["high_res_panel", "High-resolution panel"],
  ["deconfounded_de", "Deconfounded DE"],
  ["cohort_scaling", "Cohort scaling"],
];

export default function Applications() {
  const q = new URLSearchParams(window.location.hash.split("?")[1] || "");
  const [view, setViewState] = useState(VIEWS.some((v) => v[0] === q.get("view")) ? q.get("view") : VIEWS[0][0]);
  const setView = (v) => { setViewState(v); window.history.replaceState(null, "", `#/applications?view=${v}`); };
  const st = useGet(`/applications/${view}`);
  const Body = { immune_profile: Immune, high_res_panel: HighRes, deconfounded_de: DE, cohort_scaling: Scaling }[view];
  return (
    <div className="page">
      <section className="intro">
        <h1>Applications</h1>
        <p>Deconvolution used the way a study would use it, on the local benchmark data.</p>
      </section>
      <nav className="tabs" role="tablist">
        {VIEWS.map(([id, label]) => (
          <button key={id} role="tab" aria-selected={view === id} className={view === id ? "tab active" : "tab"}
            onClick={() => setView(id)}>{label}</button>
        ))}
      </nav>
      <Status {...st}>{st.data && <Body d={st.data} />}</Status>
      {st.error && <p className="muted">Compute the views with <code>ngx bench applications</code>.</p>}
    </div>
  );
}

function Note({ children }) { return <p className="explain">{children}</p>; }

function Stat({ label, value, sub }) {
  return <div className="stat"><div className="stat-label">{label}</div><div className="stat-value">{value}</div>{sub && <div className="muted">{sub}</div>}</div>;
}

// ---------------------------------------------------------------- immune profiling
function Immune({ d }) {
  const arms = Object.keys(d.arms);
  const [arm, setArm] = useState(arms[0]);
  const a = d.arms[arm];
  const t = tokens();
  const cmap = colorMap(d.types);
  const scatter = [
    { type: "scatter", mode: "lines", x: [0, 0.8], y: [0, 0.8], line: { color: t.axis, width: 1 }, hoverinfo: "skip", showlegend: false },
    ...d.types.map((ty) => ({
      type: "scatter", mode: "markers", name: ty,
      x: d.samples.map((s) => d.truth[ty][s]), y: d.samples.map((s) => a.P[ty]?.[s] ?? null),
      marker: { size: 9, color: cmap[ty].color, line: { color: t.surface, width: 2 } },
      text: d.samples, hovertemplate: `${ty}<br>%{text}<br>flow %{x:.3f} · estimated %{y:.3f}<extra></extra>`,
    })),
  ];
  const other = Object.values(d.arms).find((x) => x.other);
  return (
    <>
      <Note>{d.note}</Note>
      <div className="grid-2">
        <section className="card">
          <h3>Accuracy against flow cytometry (12 donors)</h3>
          <Table rows={arms.map((k) => ({ arm: k, pcc: fmt(d.arms[k].pcc), rmse: fmt(d.arms[k].rmse, 4),
            ...Object.fromEntries(d.types.map((ty) => [ty, d.arms[k].type_pcc[ty] == null ? "n/a*" : fmt(d.arms[k].type_pcc[ty], 2)])) }))} />
          <p className="muted">Per-type columns: PCC across donors. *n/a: the method estimated the same value (usually 0) for every
            donor, so the correlation is undefined. The method missed that type entirely.</p>
        </section>
        <section className="card">
          <div className="card-head">
            <h3>Flow vs estimated, per donor</h3>
            <select value={arm} onChange={(e) => setArm(e.target.value)} aria-label="Reference and method">{arms.map((x) => <option key={x}>{x}</option>)}</select>
          </div>
          <Plot data={scatter} height={340} ariaLabel="Flow cytometry versus estimated fraction per donor and type"
            layout={{ xaxis: { title: { text: "Flow cytometry fraction" } }, yaxis: { title: { text: "Estimated fraction" } } }} />
        </section>
      </div>
      {other && (
        <section className="card">
          <h3>The missing neutrophils: open model's “other” vs measured neutrophil fraction</h3>
          <Plot height={300} ariaLabel="Open model other fraction versus measured neutrophil fraction"
            data={[
              { type: "scatter", mode: "lines", x: [0.3, 0.9], y: [0.3, 0.9], line: { color: t.axis, width: 1 }, hoverinfo: "skip", showlegend: false },
              { type: "scatter", mode: "markers", name: "donor", x: d.samples.map((s) => d.neutrophil_fraction[s]),
                y: d.samples.map((s) => other.other[s]), text: d.samples,
                marker: { size: 9, color: t.series[0], line: { color: t.surface, width: 2 } },
                hovertemplate: "%{text}<br>neutrophils %{x:.2f} · other %{y:.2f}<extra></extra>" }]}
            layout={{ showlegend: false, xaxis: { title: { text: "Measured neutrophil fraction" } }, yaxis: { title: { text: "“other” (EPIC-like, 3′ PBMC reference)" } } }} />
          <p className="muted">
            On average the open model sets aside a share of the right size, but it does not track which donors have more
            neutrophils (the points do not rise along the diagonal).
          </p>
        </section>
      )}
    </>
  );
}

// ---------------------------------------------------------------- high-resolution panel
function HighRes({ d }) {
  const t = tokens();
  const dark = t.surface !== "#ffffff";
  const fine = Object.keys(d.fine).sort((a, b) => (d.parent[a] + a).localeCompare(d.parent[b] + b));
  const z = fine.map((f) => d.samples.map((s) => d.fine[f][s]));
  return (
    <>
      <Note>{d.note}</Note>
      <div className="stats">
        <Stat label="Fine-then-aggregate (22 → 5)" value={fmt(d.fine_then_aggregate.pcc)} sub={`PCC · RMSE ${fmt(d.fine_then_aggregate.rmse, 4)}`} />
        <Stat label="Coarse-direct (5 averaged profiles)" value={fmt(d.coarse_direct.pcc)} sub={`PCC · RMSE ${fmt(d.coarse_direct.rmse, 4)}`} />
        {d.neutrophils && <Stat label="LM22 Neutrophils vs flow, across donors" value={`r = ${fmt(d.neutrophils.pcc, 2)}`}
          sub={`mean ${fmt(d.neutrophils.mean_estimated, 2)} estimated vs ${fmt(d.neutrophils.mean_measured, 2)} measured: estimates are mRNA fractions, and neutrophils carry little mRNA per cell`} />}
      </div>
      <section className="card">
        <h3>22 LM22 subsets per donor</h3>
        <Plot height={620} ariaLabel="Estimated fraction of each LM22 subset per donor"
          data={[{ type: "heatmap", x: d.samples, y: fine.map((f) => `${f} (${d.parent[f]})`), z, xgap: 2, ygap: 2,
            colorscale: dark ? [[0, "#1d2a3a"], [1, "#a9cdf7"]] : [[0, "#eaf2fc"], [1, "#0d4f9c"]],
            colorbar: { thickness: 10, outlinewidth: 0, tickformat: ".0%" },
            hovertemplate: "%{y}<br>%{x}: %{z:.1%}<extra></extra>" }]}
          layout={{ margin: { l: 300, r: 16, t: 8, b: 80 }, xaxis: { tickangle: -40, showgrid: false }, yaxis: { autorange: "reversed", showgrid: false } }} />
        <details><summary>Table view</summary>
          <Table rows={fine.map((f) => ({ subset: f, parent: d.parent[f], ...Object.fromEntries(d.samples.map((s) => [s, fmt(d.fine[f][s])])) }))} />
        </details>
      </section>
    </>
  );
}

// ---------------------------------------------------------------- deconfounded DE
const TESTS = [["naive", "Naive (group only)"], ["adjusted_estimated_P", "Adjusted for estimated P"], ["adjusted_true_P", "Adjusted for true P"]];

function DE({ d }) {
  const t = tokens();
  const sc = d.scenarios;
  const bars = (scen) => [
    { type: "bar", name: "false positives", x: TESTS.map((x) => x[1]), y: TESTS.map(([k]) => sc[scen][k].false_pos),
      marker: { color: t.series[1] }, hovertemplate: "%{x}: %{y} false positives<extra></extra>" },
    ...(scen === "composition_plus_planted" ? [{ type: "bar", name: "planted genes recovered", x: TESTS.map((x) => x[1]),
      y: TESTS.map(([k]) => sc[scen][k].true_pos), marker: { color: t.series[0] }, hovertemplate: "%{x}: %{y} true positives<extra></extra>" }] : []),
  ];
  const types = Object.keys(d.group_means.A);
  return (
    <>
      <Note>{d.note}</Note>
      <div className="stats">
        <Stat label="Naive: genes called, composition only" value={sc.composition_only.naive.called} sub={`of ${d.n_genes} tested · all false`} />
        <Stat label="Adjusted (estimated P)" value={sc.composition_only.adjusted_estimated_P.called} sub="genes called, composition only" />
        <Stat label="Planted recovered, adjusted" value={`${sc.composition_plus_planted.adjusted_estimated_P.true_pos}/${d.n_planted}`}
          sub={`false discovery proportion ${fmt(sc.composition_plus_planted.adjusted_estimated_P.fdp, 2)} (target ${d.fdr})`} />
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Groups differ only in composition</h3>
          <Plot data={bars("composition_only")} height={300} ariaLabel="Genes called per test, composition-only scenario"
            layout={{ showlegend: false, yaxis: { title: { text: `Genes called at FDR ${d.fdr}` } } }} />
        </section>
        <section className="card">
          <h3>Plus {d.n_planted} planted {d.fold}-fold DE genes</h3>
          <Plot data={bars("composition_plus_planted")} height={300} ariaLabel="Genes called per test, planted scenario"
            layout={{ barmode: "stack", yaxis: { title: { text: `Genes called at FDR ${d.fdr}` } } }} />
        </section>
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Results</h3>
          <Table rows={Object.entries(sc).flatMap(([s, r]) => TESTS.map(([k, label]) => ({ scenario: s.replaceAll("_", " "), test: label,
            called: r[k].called, "true +": r[k].true_pos, "false +": r[k].false_pos, FDP: fmt(r[k].fdp, 3) })))} />
          <p className="muted">
            Proportions estimated by NNLS (PCC {fmt(d.estimate_pcc)} to truth). Adjusted tests still exceed the nominal FDR when
            genes are planted. One likely reason: planting raises group B's library size, which shifts every other gene's CPM.
            This is a normalisation artefact, not a composition one.
          </p>
        </section>
        <section className="card">
          <h3>Mean composition per group</h3>
          <Table rows={types.map((ty) => ({ type: ty, "group A": fmt(d.group_means.A[ty]), "group B": fmt(d.group_means.B[ty]) }))} />
        </section>
      </div>
    </>
  );
}

// ---------------------------------------------------------------- cohort scaling
function Scaling({ d }) {
  const t = tokens();
  const [metric, setMetric] = useState("rmse");
  const sizes = [...new Set(d.rows.map((r) => String(r.cells_per_type)))];
  const methods = [...new Set(d.rows.map((r) => r.method))];
  const cmap = colorMap(methods);
  const agg = useMemo(() => methods.map((m) => sizes.map((s) => {
    const v = d.rows.filter((r) => r.method === m && String(r.cells_per_type) === s).map((r) => r[metric]);
    const mean = v.reduce((a, b) => a + b, 0) / v.length;
    const sd = Math.sqrt(v.reduce((a, b) => a + (b - mean) ** 2, 0) / Math.max(1, v.length - 1));
    return { mean, sd };
  })), [d, metric]); // eslint-disable-line
  const data = methods.map((m, i) => ({
    type: "scatter", mode: "lines+markers", name: m, x: sizes, y: agg[i].map((a) => a.mean),
    error_y: { type: "data", array: agg[i].map((a) => a.sd), color: cmap[m].color, thickness: 1, width: 4 },
    line: { color: cmap[m].color, width: 2 }, marker: { size: 8, color: cmap[m].color, line: { color: t.surface, width: 2 } },
    hovertemplate: `${m}<br>%{x} cells/type: %{y:.3f}<extra></extra>`,
  }));
  return (
    <>
      <Note>{d.note}</Note>
      <section className="card">
        <div className="card-head">
          <h3>Accuracy vs reference size ({d.dataset}, {d.types.length} types, {d.n_bulk} bulks)</h3>
          <select value={metric} onChange={(e) => setMetric(e.target.value)} aria-label="Metric">
            <option value="rmse">RMSE (lower is better)</option><option value="pcc">PCC</option><option value="type_pcc_mean">mean per-type PCC</option>
          </select>
        </div>
        <Plot data={data} height={340} ariaLabel="Accuracy versus cells per type in the reference"
          layout={{ xaxis: { type: "category", title: { text: "Cells per type in the reference" } }, yaxis: { title: { text: metric } } }} />
        <p className="muted">Error bars: SD over 3 random subsamples. The smallest type in the training half has {d.min_train_cells_per_type} cells.</p>
        <details><summary>Table view</summary>
          <Table rows={methods.flatMap((m, i) => sizes.map((s, j) => ({ method: m, cells_per_type: s, mean: fmt(agg[i][j].mean, 4), sd: fmt(agg[i][j].sd, 4) })))} />
        </details>
      </section>
    </>
  );
}
