import { useEffect, useState } from "react";
import { get } from "./api";

export function useGet(path, deps = []) {
  const [state, set] = useState({ data: null, error: null, loading: true });
  useEffect(() => {
    if (!path) { set({ data: null, error: null, loading: false }); return; }
    let live = true;
    set((s) => ({ ...s, loading: true }));
    get(path).then((data) => live && set({ data, error: null, loading: false }))
      .catch((error) => live && set({ data: null, error, loading: false }));
    return () => { live = false; };
  }, [path, ...deps]);
  return state;
}

export function Status({ loading, error, children }) {
  if (error) return <div className="error">Could not load: {error.message}</div>;
  if (loading) return <div className="muted">Loading…</div>;
  return children;
}

// A table view for every chart: identity and values never depend on colour alone.
export function Table({ rows, columns, caption, max = 200 }) {
  if (!rows?.length) return <div className="muted">No rows.</div>;
  const cols = columns || Object.keys(rows[0]);
  return (
    <div className="table-wrap">
      <table>
        {caption && <caption>{caption}</caption>}
        <thead><tr>{cols.map((c) => {
          const k = c.key || c;
          const isNum = rows.slice(0, max).every((r) => r[k] == null || typeof r[k] === "number");
          return <th key={k} className={isNum ? "num" : ""}>{c.label || c}</th>;
        })}</tr></thead>
        <tbody>
          {rows.slice(0, max).map((r, i) => (
            <tr key={i}>{cols.map((c) => {
              const k = c.key || c;
              const v = c.render ? c.render(r) : r[k];
              return <td key={k} className={typeof r[k] === "number" ? "num" : ""}>{v ?? "–"}</td>;
            })}</tr>
          ))}
        </tbody>
      </table>
      {rows.length > max && <div className="muted">Showing {max} of {rows.length} rows.</div>}
    </div>
  );
}

export function Verdict({ v }) {
  const cls = v === "helps" ? "v-good" : v === "hurts" ? "v-bad" : "v-mixed";
  const icon = v === "helps" ? "▲" : v === "hurts" ? "▼" : "◆";
  return <span className={`verdict ${cls}`}><span aria-hidden="true">{icon}</span> {v}</span>;
}
