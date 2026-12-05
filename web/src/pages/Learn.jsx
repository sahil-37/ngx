import { useEffect, useMemo, useState } from "react";
import { post } from "../api";
import Plot from "../Plot";
import { colorMap, fmt, tokens } from "../theme";
import { Table } from "../ui";

const TYPES = ["T cell", "B cell", "Monocyte", "Neutrophil"];
const METHODS = { nnls: "NNLS", dssc3: "DSSC3", epic_open: "Open (EPIC-like)" };

export default function Learn() {
  const [props, setProps] = useState({ "T cell": 40, "B cell": 20, Monocyte: 30, Neutrophil: 10 });
  const [noise, setNoise] = useState(0.05);
  const [missing, setMissing] = useState("");
  const [similarity, setSimilarity] = useState(0);
  const [res, setRes] = useState(null);
  const [err, setErr] = useState(null);

  useEffect(() => {
    const id = setTimeout(() => {
      post("/learn/mix", {
        proportions: Object.fromEntries(TYPES.map((t) => [t, props[t] / 100])),
        noise, missing_type: missing || null, similarity,
      }).then((r) => { setRes(r); setErr(null); }).catch(setErr);
    }, 150);
    return () => clearTimeout(id);
  }, [props, noise, missing, similarity]);

  const total = TYPES.reduce((s, t) => s + props[t], 0);
  const typeColors = useMemo(() => colorMap(TYPES), []);

  const bulkPlot = useMemo(() => {
    if (!res) return null;
    const genes = Object.keys(res.bulk);
    return TYPES.map((t) => ({
      type: "bar", name: t, x: genes, y: res.contributions[t],
      marker: { color: typeColors[t].color, line: { color: tokens().surface, width: 1 } },
      hovertemplate: `%{x}<br>${t}: %{y:.1f}<extra></extra>`,
    }));
  }, [res, typeColors]);

  const compare = useMemo(() => {
    if (!res) return null;
    const cats = [...TYPES, "other"];
    const t = tokens();
    const traces = [{
      type: "bar", name: "Truth (hidden from the methods)", x: cats,
      y: cats.map((c) => res.truth[c] ?? 0), marker: { color: t.ink2 },
      hovertemplate: "%{x}: %{y:.3f}<extra>Truth</extra>",
    }];
    Object.entries(METHODS).forEach(([m, label], i) => traces.push({
      type: "bar", name: label, x: cats, y: cats.map((c) => res.estimates[m]?.[c] ?? 0),
      marker: { color: t.series[i] }, hovertemplate: `%{x}: %{y:.3f}<extra>${label}</extra>`,
    }));
    return traces;
  }, [res]);

  return (
    <div className="page">
      <section className="intro">
        <h1>Un-blending the smoothie</h1>
        <p>
          A tissue sample is a smoothie of cell types; bulk RNA-seq tastes the blend. Each cell
          type has its own gene-expression profile, and the bulk is their weighted sum:
          <b> bulk = profiles × proportions</b>. Deconvolution solves that equation backwards for the
          proportions, which must be non-negative and sum to 1.
        </p>
        <p className="muted">
          Set the true mix below, then switch on a challenge and watch the estimates react.
          This is a 40-gene toy model computed live on the server.
        </p>
      </section>

      <div className="grid-2">
        <section className="card">
          <h2>1 · Choose the true mix</h2>
          {TYPES.map((t) => (
            <label key={t} className="slider">
              <span className="swatch" style={{ background: typeColors[t].color }} />
              <span className="slider-name">{t}</span>
              <input type="range" min="0" max="100" value={props[t]}
                onChange={(e) => setProps({ ...props, [t]: Number(e.target.value) })} />
              <span className="num">{total ? Math.round((props[t] / total) * 100) : 0}%</span>
            </label>
          ))}
          <h2>2 · Switch on a challenge</h2>
          <label className="slider">
            <span className="slider-name">Measurement noise</span>
            <input type="range" min="0" max="0.6" step="0.01" value={noise}
              onChange={(e) => setNoise(Number(e.target.value))} />
            <span className="num">{Math.round(noise * 100)}%</span>
          </label>
          <label className="slider">
            <span className="slider-name">B looks like T</span>
            <input type="range" min="0" max="0.95" step="0.05" value={similarity}
              onChange={(e) => setSimilarity(Number(e.target.value))} />
            <span className="num">{Math.round(similarity * 100)}%</span>
          </label>
          <label className="select-row">
            <span className="slider-name">Missing from reference</span>
            <select value={missing} onChange={(e) => setMissing(e.target.value)}>
              <option value="">none</option>
              {TYPES.map((t) => <option key={t}>{t}</option>)}
            </select>
          </label>
          {res && <p className="explain">{res.explain}</p>}
          {err && <div className="error">{err.message}</div>}
        </section>

        <section className="card">
          <h2>3 · What the methods recover</h2>
          {compare && <Plot data={compare} height={300} ariaLabel="True versus estimated proportions"
            layout={{ barmode: "group", yaxis: { title: { text: "Proportion" }, range: [0, 1] } }} />}
          {res && <Table caption="Proportions: truth and each method's estimate"
            rows={[...TYPES, "other"].map((c) => ({
              type: c, truth: fmt(res.truth[c] ?? 0),
              ...Object.fromEntries(Object.entries(METHODS).map(([m, l]) => [l, fmt(res.estimates[m]?.[c] ?? 0)])),
            }))} />}
        </section>
      </div>

      <section className="card">
        <h2>What bulk RNA-seq actually measures</h2>
        <p className="muted">
          Each column is one gene. Its height is the bulk signal, and the stacked segments show which cell
          type contributed it (invisible in a real experiment). Genes G00–G31 are markers, eight per type;
          G32–G39 are housekeeping genes expressed similarly by every type, so they carry no information
          about the mix.
        </p>
        {bulkPlot && <Plot data={bulkPlot} height={300} ariaLabel="Bulk expression by gene, split by contributing cell type"
          layout={{ barmode: "stack", bargap: 0.15, yaxis: { title: { text: "Expression" } } }} />}
      </section>
    </div>
  );
}
