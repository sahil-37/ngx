"""Run the challenge suite and write results + a Markdown report."""
from __future__ import annotations

import json
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from ngx import paths
from ngx.challenges import (batch_mismatch, missing_types, rare_types, ref_free_stability,
                            reference_sensitivity, subtypes)
from ngx.challenges.base import ChallengeOutput, verdict_table, write_output

CHALLENGES = {
    "c1": reference_sensitivity,
    "c2": batch_mismatch,
    "c3": missing_types,
    "c4": subtypes,
    "c5": rare_types,
    "c6": ref_free_stability,
}


def describe() -> list[dict]:
    return [{"key": k, "id": m.ID, "title": m.TITLE, "question": m.QUESTION,
             "doc": (m.__doc__ or "").strip()} for k, m in CHALLENGES.items()]


def run_suite(only: list[str] | None = None, quick: bool = False, out_root: Path | None = None,
              cfg: dict | None = None, log=print) -> Path:
    keys = only or list(CHALLENGES)
    run_id = datetime.now().strftime("%Y%m%d-%H%M%S") + ("-quick" if quick else "")
    root = Path(out_root or paths.RUNS / "challenges" / run_id)
    root.mkdir(parents=True, exist_ok=True)
    outputs = []
    for k in keys:
        mod = CHALLENGES[k]
        log(f"[{k}] {mod.TITLE} ...")
        t0 = time.time()
        out = mod.run((cfg or {}).get(k), quick=quick, log=log)
        write_output(out, root)
        outputs.append(out)
        log(f"[{k}] done in {time.time() - t0:.0f}s")
    (root / "report.md").write_text(render_report(outputs, quick))
    (root / "manifest.json").write_text(json.dumps(
        {"run_id": run_id, "quick": quick, "challenges": [o.id for o in outputs],
         "created": datetime.now().isoformat(timespec="seconds")}, indent=2))
    return root


# --------------------------------------------------------------------------- report

def _fmt(x, nd=3):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "–"
    if isinstance(x, (float, np.floating)):
        return f"{x:+.{nd}f}" if abs(x) < 1e4 else f"{x:.2e}"
    return str(x)


def _verdict_md(out: ChallengeOutput) -> str:
    tab = verdict_table(out)
    if tab.empty:
        return "_no paired comparisons_\n"
    lines = ["| arm | metric | mean Δ vs baseline | units helped / hurt / total | overall |",
             "|---|---|---|---|---|"]
    for _, r in tab.sort_values(["metric", "arm"]).iterrows():
        better = "↑" if r.metric in _HIB(out) else "↓"
        lines.append(f"| {r.arm} | {r.metric} ({better} better) | {_fmt(r.mean_delta)} | "
                     f"{r.helps} / {r.hurts} / {r.n_units} | **{r.overall}** |")
    return "\n".join(lines) + "\n"


def _HIB(out):
    d = out.deltas
    if d.empty:
        return set()
    return set(d[d.higher_is_better].metric.unique())


def _baseline_md(out: ChallengeOutput) -> str:
    r = out.results
    roles = r[r.metric.isin(out.primary)]
    piv = roles.groupby(["stressor", "level", "arm", "metric"])["value"].mean().unstack("metric")
    if piv.empty:
        return ""
    piv = piv.reset_index()
    cols = ["stressor", "level", "arm"] + [m for m in out.primary if m in piv.columns]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, row in piv[cols].iterrows():
        vals = [str(row[c]) if c in ("stressor", "level", "arm") else
                (f"{row[c]:.3f}" if pd.notna(row[c]) else "–") for c in cols]
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines) + "\n"


def render_report(outputs: list[ChallengeOutput], quick: bool) -> str:
    md = [f"# Deconvolution challenge × mitigation report{' (quick mode)' if quick else ''}",
          "",
          f"Generated {datetime.now():%Y-%m-%d %H:%M}. Each challenge induces a known failure mode "
          "(the *stressor*) and compares a baseline arm against mitigation arms. Δ is paired per "
          "unit (dataset × stressor level × seed); a unit counts as *helped* / *hurt* when the "
          "95% paired-bootstrap CI over bulk samples excludes zero. **overall** = helps/hurts "
          "when that holds in ≥ 1/3 of units, outnumbers the opposite, and the mean Δ points "
          "the same way; otherwise mixed. Read verdicts per stressor level in the detail tables: "
          "a mitigation aimed at one level (e.g. un-logging a log reference) is neutral elsewhere.",
          ""]
    if quick:
        md += ["> Quick mode: 1 seed, reduced datasets/levels. Treat as a smoke test, not evidence.", ""]
    for out in outputs:
        md += [f"## {out.title} (`{out.id}`)", "", f"**Question.** {out.question}", "",
               f"Baseline: `{out.baseline}`. Runtime {out.seconds:.0f}s.", "",
               "**Sanity check (does the stressor hurt the baseline?)**", "",
               "```json", json.dumps(out.sanity, indent=1, default=str)[:3000], "```", "",
               "**Verdicts (primary metrics)**", "", _verdict_md(out),
               "<details><summary>Mean metric per stressor level and arm</summary>", "",
               _baseline_md(out), "</details>", ""]
        if out.notes:
            md += ["Notes: " + " ".join(f"- {n}" for n in out.notes), ""]
    return "\n".join(md)
