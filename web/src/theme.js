// Chart tokens: the validated reference palette (dataviz skill, references/palette.md).
// Categorical slots are assigned in FIXED order and never cycled; the baseline arm of a
// challenge is drawn in neutral ink (dashed), so mitigations own the colours.
const LIGHT = {
  surface: "#ffffff", page: "#f9f9f9", ink: "#191919", ink2: "#666666",
  grid: "#e7e7e7", axis: "#c2c2c2",
  series: ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"],
  good: "#006c10", bad: "#dc3c3d",
};
const DARK = {
  surface: "#191919", page: "#0b0b0b", ink: "#efefef", ink2: "#9c9c9c",
  grid: "#303030", axis: "#474747",
  series: ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"],
  good: "#53c556", bad: "#eb6263",
};

export function tokens() {
  const dark = window.matchMedia?.("(prefers-color-scheme: dark)").matches;
  return dark ? DARK : LIGHT;
}

// Stable entity -> slot map. More than 8 entities never get generated hues: callers fold or facet.
export function colorMap(names, baseline) {
  const t = tokens();
  const map = {};
  let i = 0;
  for (const n of names) {
    if (n === baseline) map[n] = { color: t.ink2, dash: "dash" };
    else map[n] = i < 8 ? { color: t.series[i++], dash: "solid" } : null;
  }
  return map;
}

export function baseLayout(extra = {}) {
  const t = tokens();
  const axis = {
    gridcolor: t.grid, gridwidth: 1, linecolor: t.axis, zerolinecolor: t.axis,
    tickfont: { color: t.ink2, size: 11 }, title: { font: { color: t.ink2, size: 12 } },
    automargin: true,
  };
  return {
    paper_bgcolor: t.surface, plot_bgcolor: t.surface,
    font: { family: 'system-ui, -apple-system, "Segoe UI", sans-serif', color: t.ink, size: 12 },
    margin: { l: 56, r: 16, t: 28, b: 48 },
    hoverlabel: { bgcolor: t.surface, bordercolor: t.axis, font: { color: t.ink } },
    // legend above the plot: never collides with the x-axis title
    legend: { orientation: "h", x: 0, xanchor: "left", y: 1.02, yanchor: "bottom", font: { color: t.ink2 } },
    bargap: 0.35, bargroupgap: 0.08,
    ...extra,
    xaxis: { ...axis, ...(extra.xaxis || {}) },
    yaxis: { ...axis, ...(extra.yaxis || {}) },
  };
}

export const fmt = (v, d = 3) =>
  v === null || v === undefined || Number.isNaN(v) ? "–" : Number(v).toFixed(d);
export const fmtSigned = (v, d = 3) =>
  v === null || v === undefined || Number.isNaN(v) ? "–" : (v > 0 ? "+" : "") + Number(v).toFixed(d);
