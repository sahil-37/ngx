import { useEffect, useState } from "react";
import { get, post } from "../api";
import { Status, Table } from "../ui";
import { TaskResult } from "./Deconvolve";

const CHALLENGES = ["c1", "c2", "c3", "c4", "c5", "c6"];

export default function Jobs() {
  const [jobs, setJobs] = useState({ data: null, error: null, loading: true });
  const [sel, setSel] = useState(null);
  const [only, setOnly] = useState(["c3"]);
  const [err, setErr] = useState(null);

  const refresh = () => get("/jobs").then((data) => setJobs({ data, error: null, loading: false }))
    .catch((error) => setJobs({ data: null, error, loading: false }));
  useEffect(() => { refresh(); const id = setInterval(refresh, 3000); return () => clearInterval(id); }, []);
  useEffect(() => {
    if (!sel) return;
    get(`/jobs/${sel.id}`).then(setSel).catch(setErr);
  }, [sel?.id, jobs.data?.find((j) => j.id === sel?.id)?.status]); // eslint-disable-line

  const runChallenges = () => post("/jobs", { kind: "challenges", params: { only, quick: true } })
    .then(refresh).catch(setErr);

  return (
    <div className="page">
      <section className="intro">
        <h1>Jobs</h1>
        <p>Background runs. Job history is kept in <code>runs/jobs.sqlite</code> and survives API restarts.</p>
      </section>
      <section className="card">
        <h3>Run challenges (quick mode)</h3>
        <div className="form-row">
          {CHALLENGES.map((c) => (
            <label key={c}><input type="checkbox" checked={only.includes(c)}
              onChange={(e) => setOnly(e.target.checked ? [...only, c] : only.filter((x) => x !== c))} /> {c.toUpperCase()}</label>
          ))}
          <button className="primary" disabled={!only.length} onClick={runChallenges}>Start</button>
        </div>
        <p className="muted">Quick mode uses 1 seed and fewer samples (minutes). The full suite runs from the CLI: <code>ngx bench challenges</code>.</p>
        {err && <div className="error">{err.message}</div>}
      </section>
      <section className="card">
        <h3>History</h3>
        <Status {...jobs}>
          <Table rows={jobs.data} columns={[
            { key: "id", label: "Job", render: (j) => <button className="link" onClick={() => setSel(j)}>{j.id}</button> },
            { key: "kind", label: "Kind" },
            { key: "params", label: "Parameters", render: (j) => <code>{JSON.stringify(j.params)}</code> },
            { key: "status", label: "Status", render: (j) => <span className={`status s-${j.status}`}>{j.status}</span> },
            { key: "created", label: "Created" },
            { key: "finished", label: "Finished" },
          ]} />
        </Status>
      </section>
      {sel && (
        <section className="card">
          <h3>Job {sel.id}</h3>
          {sel.error && <pre className="error">{sel.error}</pre>}
          {sel.challenge_run && <p>Results: open the <a href="#/challenges">Challenges</a> page and pick run <code>{sel.challenge_run}</code>.</p>}
          {sel.status !== "done" && !sel.error && <p className="muted">Status: {sel.status}</p>}
        </section>
      )}
      {sel?.result && <TaskResult result={sel.result} />}
    </div>
  );
}
