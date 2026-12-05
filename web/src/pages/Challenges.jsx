import DOMPurify from "dompurify";
import { marked } from "marked";
import { useEffect, useMemo, useState } from "react";
import Plot from "../Plot";
import { colorMap, fmt, fmtSigned, tokens } from "../theme";
import { Status, Table, Verdict, useGet } from "../ui";

export default function Challenges() {
  const defs = useGet("/challenges");
  const runs = useGet("/challenges/runs");
  const [run, setRun] = useState("");
  const [cid, setCid] = useState("");

  useEffect(() => {
    if (!run && runs.data?.length) {
      const full = runs.data.find((r) => !r.quick && r.challenges.length);
      setRun((full || runs.data[0]).run);
    }
  }, [runs.data, run]);

  const current = runs.data?.find((r) => r.run === run);
  useEffect(() => {
    if (current && !current.challenges.includes(cid)) setCid(current.challenges[0] || "");
  }, [current, cid]);

  return (
    <div className="page">
      <section className="intro">
        <h1>Challenges × mitigations</h1>
        <p>
          Each challenge deliberately induces one known failure mode of deconvolution (the{" "}
          <i>stressor</i>), then compares a baseline method against mitigation strategies on the local
          benchmark data. Δ is paired per unit (dataset × stressor level × seed) with a 95% bootstrap CI
          over bulk samples.
        </p>
      </section>
      <Status {...runs}>
        {!runs.data?.length ? (
          <div className="card">No challenge runs yet. Run <code>ngx bench challenges --quick</code>.</div>
        ) : (
          <>
            <div className="toolbar">
              <label>Run{" "}
                <select value={run} onChange={(e) => { setRun(e.target.value); setCid(""); }}>
                  {runs.data.map((r) => (
                    <option key={r.run} value={r.run}>
                      {r.run} {r.quick ? "(quick)" : ""} {r.complete ? "" : "· in progress"}
                    </option>
                  ))}
                </select>
              </label>
              {current && !current.complete && (
                <span className="muted">This run is still in progress; finished challenges are shown.</span>
              )}
            </div>
            <nav className="tabs" role="tablist">
              {(defs.data || []).map((d) => {
                const avail = current?.challenges.includes(d.id);
                return (
                  <button key={d.id} role="tab" aria-selected={cid === d.id} disabled={!avail}
                    className={cid === d.id ? "tab active" : "tab"} onClick={() => setCid(d.id)}>
                    {d.key.toUpperCase()} · {d.title}
                  </button>
                );
              })}
            </nav>
            {cid && <ChallengeView key={run + cid} run={run} cid={cid} />}
            {current?.complete && <ReportView run={run} />}
          </>
        )}
      </Status>
    </div>
  );
}

function ChallengeView({ run, cid }) {
  const st = useGet(`/challenges/runs/${run}/${cid}`);
  return <Status {...st}>{st.data && <ChallengeBody d={st.data} />}</Status>;
}

function ChallengeBody({ d }) {
  const s = d.summary;
  const primary = s.primary || [];
  const [metric, setMetric] = useState(primary[0]);
  const verdicts = (s.verdicts || []).filter((v) => v.metric === metric);

  return (
    <div>
      <section className="card">
        <h2>{s.title}</h2>
        <p><b>Question.</b> {s.question}</p>
        <p className="muted">Baseline arm: <code>{s.baseline}</code> · runtime {Math.round(s.seconds)} s</p>
        <details>
          <summary>Sanity check: does the stressor actually hurt the baseline?</summary>
          <pre className="json">{JSON.stringify(s.sanity, null, 1)}</pre>
        </details>
        {s.notes?.length > 0 && <ul className="notes">{s.notes.map((n, i) => <li key={i}>{n}</li>)}</ul>}
      </section>

      <div className="toolbar">
        <label>Metric{" "}
          <select value={metric} onChange={(e) => setMetric(e.target.value)}>
            {primary.map((m) => <option key={m}>{m}</option>)}
          </select>
        </label>
      </div>

      <div className="grid-2">
        <section className="card">
          <h3>Verdicts · {metric}</h3>
          <Table rows={verdicts} columns={[
            { key: "arm", label: "Arm" },
            { key: "mean_delta", label: "Mean Δ", render: (r) => fmtSigned(r.mean_delta) },
            { key: "units", label: "Helped / hurt / units", render: (r) => `${r.helps} / ${r.hurts} / ${r.n_units}` },
            { key: "overall", label: "Overall", render: (r) => <Verdict v={r.overall} /> },
          ]} />
        </section>
        <section className="card">
          <h3>Δ vs baseline per unit · {metric}</h3>
          <DeltaDots deltas={d.deltas.filter((x) => x.metric === metric)} />
        </section>
      </div>

      <Curves plots={d.plots} means={d.means} metric={metric} baseline={s.baseline} />
      <Extras id={s.id} plots={d.plots} />
    </div>
  );
}

// One series (unit-level Δ) per arm row; the zero line is the baseline. Single colour: no legend.
function DeltaDots({ deltas }) {
  const t = tokens();
  if (!deltas.length) return <div className="muted">No paired comparisons for this metric.</div>;
  const arms = [...new Set(deltas.map((x) => x.arm))].sort();
  const hib = deltas[0].higher_is_better;
  const data = [
    {
      type: "scatter", mode: "markers", name: "unit Δ",
      x: deltas.map((x) => x.delta), y: deltas.map((x) => x.arm),
      error_x: { type: "data", symmetric: false, visible: true, color: t.axis, thickness: 1, width: 0,
        array: deltas.map((x) => (x.hi ?? x.delta) - x.delta), arrayminus: deltas.map((x) => x.delta - (x.lo ?? x.delta)) },
      marker: { size: 8, color: t.series[0], opacity: 0.75, line: { color: t.surface, width: 2 } },
      text: deltas.map((x) => `${x.dataset} · ${x.stressor}=${x.level} · seed ${x.seed}<br>Δ ${fmtSigned(x.delta)} [${fmt(x.lo)}, ${fmt(x.hi)}] · ${x.verdict}`),
      hovertemplate: "%{text}<extra>%{y}</extra>",
    },
  ];
  return (
    <>
      <Plot data={data} height={Math.max(220, 46 * arms.length + 80)} ariaLabel="Per-unit difference from baseline"
        layout={{
          showlegend: false, margin: { l: 130, r: 16, t: 12, b: 44 },
          xaxis: { title: { text: `Δ vs baseline (${hib ? "right" : "left"} is better)` }, zeroline: true, zerolinewidth: 1 },
          yaxis: { categoryorder: "array", categoryarray: arms.slice().reverse() },
        }} />
      <p className="muted">Each dot is one unit with its 95% bootstrap CI. Units whose CI crosses zero are inconclusive.</p>
    </>
  );
}

function Curves({ plots, means, metric, baseline }) {
  const curves = plots?.curves?.[metric] || plots?.by_type?.[metric] || {};
  const panels = Object.keys(curves);
  const [panel, setPanel] = useState(panels[0]);
  useEffect(() => { if (!panels.includes(panel)) setPanel(panels[0]); }, [metric]); // eslint-disable-line
  if (!panels.length) return null;
  const series = curves[panel] || {};
  const arms = Object.keys(series).sort((a, b) => (a === baseline ? -1 : b === baseline ? 1 : a.localeCompare(b)));
  const cmap = colorMap(arms, baseline.split(" | ")[0].trim());
  baseline.split(" | ").forEach((b) => { if (cmap[b.trim()]) cmap[b.trim()] = { color: tokens().ink2, dash: "dash" }; });
  const shown = arms.filter((a) => cmap[a]);
  const folded = arms.filter((a) => !cmap[a]);
  const numeric = shown.every((a) => series[a].x.every((x) => !Number.isNaN(Number(x))));
  const data = shown.map((a) => ({
    type: "scatter", mode: "lines+markers", name: a,
    x: series[a].x, y: series[a].y,
    line: { color: cmap[a].color, width: 2, dash: cmap[a].dash, shape: "linear" },
    marker: { size: 8, color: cmap[a].color, line: { color: tokens().surface, width: 2 } },
    hovertemplate: `${a}<br>level %{x}: %{y:.3f}<extra></extra>`,
  }));
  const [ds, stressor] = panel?.split(" | ") || [];
  const tableRows = means.filter((m) => m.metric === metric && m.dataset === ds && m.stressor === stressor)
    .map((m) => ({ level: m.level, arm: m.arm, value: fmt(m.value) }));
  return (
    <section className="card">
      <div className="card-head">
        <h3>Stressor curve · {metric}</h3>
        <select value={panel} onChange={(e) => setPanel(e.target.value)} aria-label="Dataset and stressor">
          {panels.map((p) => <option key={p}>{p}</option>)}
        </select>
      </div>
      <Plot data={data} height={340} ariaLabel={`${metric} by stressor level for each arm`}
        layout={{ xaxis: { title: { text: stressor || "level" }, type: numeric ? "linear" : "category" },
          yaxis: { title: { text: metric } }, hovermode: "x unified" }} />
      {folded.length > 0 && <p className="muted">Not drawn (more than 8 arms): {folded.join(", ")}. See the table.</p>}
      <details><summary>Table view</summary><Table rows={tableRows} /></details>
    </section>
  );
}

function Extras({ id, plots }) {
  if (id === "c5_rare_types" && plots.detection_curves) return <Detection curves={plots.detection_curves} />;
  if (id === "c6_ref_free_stability" && plots.k_hat)
    return <section className="card"><h3>Estimating k from the SVD spectrum</h3>
      <p className="muted">Each row is one dataset at one cohort size. The elbow estimate is the default.</p>
      <Table rows={dedupe(plots.k_hat)} columns={["dataset", "n", "k_true", "elbow", "gavish_donoho", "cumvar"]} /></section>;
  if (id === "c3_missing_types" && plots.capture)
    return <section className="card"><h3>How much of the missing type each arm captures</h3>
      <Table rows={plots.capture.map((r) => ({ ...r, missing_abs_err: fmt(r.missing_abs_err), missing_pcc: fmt(r.missing_pcc) }))} /></section>;
  if (id === "c1_reference_sensitivity" && plots.spread)
    return <section className="card"><h3>Spread of single-reference NNLS estimates across references</h3>
      <Table rows={plots.spread.map((r) => ({ dataset: r.dataset, spread: fmt(r.spread, 4), references: (r.references || []).join(", ") }))} /></section>;
  if (id === "c4_subtypes" && plots.condition_numbers)
    return <section className="card"><h3>Reference condition numbers (collinearity)</h3>
      <pre className="json">{JSON.stringify(plots.condition_numbers, (k, v) => (typeof v === "number" ? Number(v.toPrecision(4)) : v), 1)}</pre></section>;
  return null;
}

function dedupe(rows) {
  const seen = new Set();
  return rows.filter((r) => { const k = `${r.dataset}|${r.n}`; if (seen.has(k)) return false; seen.add(k); return true; });
}

function Detection({ curves }) {
  const keys = Object.keys(curves);
  const [k, setK] = useState(keys[0]);
  const arms = Object.keys(curves[k] || {}).sort((a, b) => (a === "nnls_de" ? -1 : b === "nnls_de" ? 1 : a.localeCompare(b)));
  const cmap = colorMap(arms, "nnls_de");
  const t = tokens();
  const levels = Object.keys(curves[k]?.[arms[0]] || {}).map(Number).sort((a, b) => a - b);
  const data = [
    { type: "scatter", mode: "lines", name: "perfect (estimate = truth)", x: levels, y: levels,
      line: { color: t.axis, width: 1 }, hoverinfo: "skip" },
    ...arms.filter((a) => cmap[a]).map((a) => ({
      type: "scatter", mode: "lines+markers", name: a, x: levels, y: levels.map((l) => curves[k][a][String(l)]),
      line: { color: cmap[a].color, width: 2, dash: cmap[a].dash },
      marker: { size: 8, color: cmap[a].color, line: { color: t.surface, width: 2 } },
      hovertemplate: `${a}<br>planted %{x:.2%} → estimated %{y:.2%}<extra></extra>`,
    })),
  ];
  return (
    <section className="card">
      <div className="card-head">
        <h3>Detection limit: estimated vs planted rare fraction</h3>
        <select value={k} onChange={(e) => setK(e.target.value)} aria-label="Design">{keys.map((x) => <option key={x}>{x}</option>)}</select>
      </div>
      <Plot data={data} height={340} ariaLabel="Estimated versus planted rare-type fraction"
        layout={{ xaxis: { type: "log", title: { text: "Planted fraction" }, tickformat: ".2%" },
          yaxis: { type: "log", title: { text: "Mean estimated fraction" }, tickformat: ".2%" } }} />
      <details><summary>Table view</summary>
        <Table rows={levels.map((l) => ({ planted: `${(l * 100).toFixed(2)}%`,
          ...Object.fromEntries(arms.map((a) => [a, `${(curves[k][a][String(l)] * 100).toFixed(3)}%`])) }))} />
      </details>
    </section>
  );
}

function ReportView({ run }) {
  const st = useGet(`/challenges/runs/${run}/report`);
  const html = useMemo(() => (st.data ? DOMPurify.sanitize(marked.parse(st.data.markdown)) : ""), [st.data]);
  return (
    <details className="card">
      <summary>Full Markdown report for this run</summary>
      <Status {...st}><div className="markdown" dangerouslySetInnerHTML={{ __html: html }} /></Status>
    </details>
  );
}
