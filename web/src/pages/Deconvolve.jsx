import { useEffect, useMemo, useState } from "react";
import { get, post, postForm } from "../api";
import Plot from "../Plot";
import { colorMap, fmt, tokens } from "../theme";
import { Status, Table, useGet } from "../ui";

const DEFAULT_METHODS = ["nnls", "wnnls", "trimmed_nnls", "dssc3", "epic_open"];

export default function Deconvolve() {
  const [mode, setMode] = useState("task");
  return (
    <div className="page">
      <section className="intro">
        <h1>Deconvolve</h1>
        <p>
          Run methods on a benchmark task with known truth (as a background job), or upload your own bulk
          matrix and reference profiles.
        </p>
      </section>
      <nav className="tabs" role="tablist">
        <button role="tab" className={mode === "task" ? "tab active" : "tab"} aria-selected={mode === "task"}
          onClick={() => setMode("task")}>Benchmark task</button>
        <button role="tab" className={mode === "upload" ? "tab active" : "tab"} aria-selected={mode === "upload"}
          onClick={() => setMode("upload")}>Upload your data</button>
      </nav>
      {mode === "task" ? <TaskRun /> : <Upload />}
    </div>
  );
}

function MethodPicker({ methods, chosen, setChosen }) {
  return (
    <fieldset className="methods">
      <legend>Methods</legend>
      {methods.map((m) => (
        <label key={m.name} title={m.doc}>
          <input type="checkbox" checked={chosen.includes(m.name)}
            onChange={(e) => setChosen(e.target.checked ? [...chosen, m.name] : chosen.filter((x) => x !== m.name))} />
          {" "}{m.name}
        </label>
      ))}
    </fieldset>
  );
}

function useMethods() {
  const st = useGet("/methods");
  // GET /methods returns {name: one-line doc}
  return Object.entries(st.data || {}).map(([name, doc]) => ({ name, doc }));
}

function TaskRun() {
  const ds = useGet("/datasets");
  const methods = useMethods();
  const [task, setTask] = useState("");
  const [chosen, setChosen] = useState(["nnls", "dssc3", "epic_open"]);
  const [maxSamples, setMaxSamples] = useState(200);
  const [job, setJob] = useState(null);
  const [err, setErr] = useState(null);

  useEffect(() => { if (!task && ds.data?.tasks?.length) setTask(ds.data.tasks.find((t) => t.kind === "mixture")?.slug || ds.data.tasks[0].slug); }, [ds.data, task]);

  useEffect(() => {
    if (!job || ["done", "failed"].includes(job.status)) return;
    const id = setInterval(() => get(`/jobs/${job.id}`).then(setJob).catch(setErr), 1500);
    return () => clearInterval(id);
  }, [job]);

  const submit = () => {
    setErr(null);
    post("/jobs", { kind: "deconvolve", params: { task, methods: chosen, max_samples: maxSamples } })
      .then((j) => setJob({ ...j, params: { task } })).catch(setErr);
  };

  return (
    <>
      <section className="card">
        <Status {...ds}>
          <div className="form-row">
            <label>Task{" "}
              <select value={task} onChange={(e) => setTask(e.target.value)}>
                {(ds.data?.tasks || []).map((t) => <option key={t.slug} value={t.slug}>{t.kind} · {t.slug}</option>)}
              </select>
            </label>
            <label>Max samples{" "}
              <input type="number" min="5" max="1000" value={maxSamples} onChange={(e) => setMaxSamples(Number(e.target.value))} />
            </label>
          </div>
          <MethodPicker methods={methods.length ? methods : DEFAULT_METHODS.map((name) => ({ name }))} chosen={chosen} setChosen={setChosen} />
          <button className="primary" disabled={!task || !chosen.length || (job && !["done", "failed"].includes(job.status))}
            onClick={submit}>Run</button>
          {job && <span className="muted"> Job {job.id}: {job.status}</span>}
          {err && <div className="error">{err.message}</div>}
          {job?.status === "failed" && <pre className="error">{job.error}</pre>}
        </Status>
      </section>
      {job?.result && <TaskResult result={job.result} />}
    </>
  );
}

export function TaskResult({ result }) {
  const methods = result.metrics.map((m) => m.method);
  return (
    <>
      <section className="card">
        <h3>{result.task}: accuracy against the known truth</h3>
        <Table rows={result.metrics} columns={[
          { key: "method", label: "Method" },
          ...["P_pcc", "P_rmse", "P_ccc", "P_pcc_sample_mean", "P_rmse_meanbaseline"].map((k) => ({ key: k, label: k, render: (r) => fmt(r[k], 4) })),
        ]} />
      </section>
      <section className="card">
        <h3>True vs estimated proportion, one panel per method</h3>
        <p className="muted">Each dot is one cell type in one sample; points on the diagonal are exact.</p>
        <div className="multiples">
          {methods.map((m) => <Scatter key={m} method={m} truth={result.truth} est={result.estimates[m]} />)}
        </div>
      </section>
    </>
  );
}

// estimates/truth are {type: {sample: value}} (pandas to_dict on types x samples)
function Scatter({ method, truth, est }) {
  const t = tokens();
  const types = Object.keys(truth);
  const cmap = useMemo(() => colorMap(types), [types.join()]); // eslint-disable-line
  const shown = types.filter((ty) => cmap[ty]);
  const data = [
    { type: "scatter", mode: "lines", x: [0, 1], y: [0, 1], line: { color: t.axis, width: 1 }, hoverinfo: "skip", showlegend: false },
    ...shown.map((ty) => {
      const samples = Object.keys(truth[ty]);
      return {
        type: "scatter", mode: "markers", name: ty,
        x: samples.map((s) => truth[ty][s]), y: samples.map((s) => est?.[ty]?.[s] ?? null),
        marker: { size: 6, color: cmap[ty].color, opacity: 0.7 },
        hovertemplate: `${ty}<br>true %{x:.3f} · est %{y:.3f}<extra></extra>`,
      };
    }),
  ];
  return (
    <div>
      <h4>{method}</h4>
      <Plot data={data} height={300} ariaLabel={`${method}: true versus estimated proportions`}
        layout={{ margin: { l: 44, r: 8, t: 8, b: 40 }, showlegend: true, legend: { font: { size: 10 } },
          xaxis: { title: { text: "true" }, range: [0, 1] }, yaxis: { title: { text: "estimated" }, range: [0, 1] } }} />
      {types.length > shown.length && <p className="muted">{types.length - shown.length} more types not drawn.</p>}
    </div>
  );
}

function Upload() {
  const methods = useMethods();
  const [chosen, setChosen] = useState(["nnls", "dssc3", "epic_open"]);
  const [scaling, setScaling] = useState("common");
  const [markerMode, setMarkerMode] = useState("profile");
  const [files, setFiles] = useState({ bulk: null, reference: null });
  const [res, setRes] = useState(null);
  const [err, setErr] = useState(null);
  const [busy, setBusy] = useState(false);

  const submit = () => {
    const f = new FormData();
    f.append("bulk", files.bulk);
    f.append("reference", files.reference);
    f.append("methods", chosen.join(","));
    f.append("scaling", scaling);
    f.append("marker_mode", markerMode);
    setBusy(true); setErr(null);
    postForm("/deconvolve", f).then(setRes).catch(setErr).finally(() => setBusy(false));
  };

  return (
    <>
      <section className="card">
        <p className="muted">
          Bulk: genes × samples. Reference: genes × cell types (mean expression per type). TSV or CSV, with
          gene names in the first column. Up to 50 MB and 2000 samples; use the CLI for more.
        </p>
        <div className="form-row">
          <label>Bulk <input type="file" accept=".tsv,.txt,.csv" onChange={(e) => setFiles({ ...files, bulk: e.target.files[0] })} /></label>
          <label>Reference <input type="file" accept=".tsv,.txt,.csv" onChange={(e) => setFiles({ ...files, reference: e.target.files[0] })} /></label>
        </div>
        <div className="form-row">
          <label>Scaling{" "}
            <select value={scaling} onChange={(e) => setScaling(e.target.value)}>
              <option value="common">common (unlog, CPM bulk, one factor for reference)</option>
              <option value="none">none (inputs already on one scale)</option>
            </select>
          </label>
          <label>Genes{" "}
            <select value={markerMode} onChange={(e) => setMarkerMode(e.target.value)}>
              <option value="profile">profile markers</option>
              <option value="topn">top-N by fold change</option>
              <option value="digital">zero-background (digital) markers</option>
              <option value="all">all shared genes</option>
            </select>
          </label>
        </div>
        <MethodPicker methods={methods.length ? methods : DEFAULT_METHODS.map((name) => ({ name }))} chosen={chosen} setChosen={setChosen} />
        <button className="primary" disabled={busy || !files.bulk || !files.reference || !chosen.length} onClick={submit}>
          {busy ? "Running…" : "Deconvolve"}</button>
        {err && <div className="error">{err.message}</div>}
      </section>
      {res && <UploadResult res={res} />}
    </>
  );
}

function UploadResult({ res }) {
  const methods = Object.keys(res.results);
  const [m, setM] = useState(methods[0]);
  const t = tokens();
  const P = res.results[m]?.P || {};
  const types = Object.keys(P);
  const cmap = colorMap(types);
  const shown = types.filter((ty) => cmap[ty]);
  const samples = res.samples.slice(0, 60);
  const data = shown.map((ty) => ({
    type: "bar", name: ty, x: samples, y: samples.map((s) => P[ty][s]),
    marker: { color: cmap[ty].color, line: { color: t.surface, width: 1 } },
    hovertemplate: `%{x}<br>${ty}: %{y:.3f}<extra></extra>`,
  }));
  return (
    <section className="card">
      <div className="card-head">
        <h3>Estimated composition per sample</h3>
        <select value={m} onChange={(e) => setM(e.target.value)} aria-label="Method">{methods.map((x) => <option key={x}>{x}</option>)}</select>
      </div>
      {types.length > 8 && <p className="muted">More than 8 types: only the first 8 are drawn; all are in the table.</p>}
      {res.samples.length > 60 && <p className="muted">Showing the first 60 of {res.samples.length} samples.</p>}
      <Plot data={data} height={360} ariaLabel="Stacked estimated composition per sample"
        layout={{ barmode: "stack", bargap: 0.15, yaxis: { title: { text: "Proportion" } } }} />
      <p className="muted">{res.results[m]?.n_genes} genes used.</p>
      <details><summary>Table view</summary>
        <Table rows={res.samples.map((s) => ({ sample: s, ...Object.fromEntries(types.map((ty) => [ty, fmt(P[ty][s])])) }))} />
      </details>
    </section>
  );
}
