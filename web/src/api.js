const BASE = import.meta.env.DEV ? "/api" : "";

async function handle(r) {
  if (!r.ok) {
    let msg = `${r.status} ${r.statusText}`;
    try { const j = await r.json(); msg = j.detail ? JSON.stringify(j.detail) : msg; } catch { /* not json */ }
    throw new Error(msg);
  }
  return r.json();
}

export const get = (path) => fetch(BASE + path).then(handle);
export const post = (path, body) =>
  fetch(BASE + path, { method: "POST", headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body) }).then(handle);
export const postForm = (path, form) => fetch(BASE + path, { method: "POST", body: form }).then(handle);
