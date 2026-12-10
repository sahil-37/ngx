import { useMemo, useState } from "react";
import Plot from "../Plot";
import { colorMap, fmt, tokens } from "../theme";
import { Status, Table, useGet } from "../ui";
import DnaReal from "./DnaReal";

const VIEWS = [
  ["pooled", "Pooled carriers"],
  ["cnv", "Low-pass CNV"],
  ["mosaic", "Mosaic SNVs"],
  ["real", "On real data"],
];

export default function Dna() {
  const q = new URLSearchParams(window.location.hash.split("?")[1] || "");
  const [view, setViewState] = useState(VIEWS.some((v) => v[0] === q.get("view")) ? q.get("view") : "pooled");
  const setView = (v) => { setViewState(v); window.history.replaceState(null, "", `#/dna?view=${v}`); };
  const st = useGet(`/dna/${view === "real" ? "pooled" : view}`);
  const Body = { pooled: Pooled, cnv: Cnv, mosaic: Mosaic }[view];
  return (
    <div className="page">
      <section className="intro">
        <h1>DNA: pooled carriers, low-pass CNV, mosaic SNVs</h1>
        <p>
          The same idea as expression deconvolution, applied to DNA: an observed mixture (a DNA pool, a bin's read
          count, a site's reads) is decomposed into what produced it. Each module has a simulator that knows the truth, so
          every decoder is scored. The last tab checks each module against public data with an independent truth set.
        </p>
      </section>
      <nav className="tabs" role="tablist">
        {VIEWS.map(([id, label]) => (
          <button key={id} role="tab" aria-selected={view === id} className={view === id ? "tab active" : "tab"}
            onClick={() => setView(id)}>{label}</button>
        ))}
      </nav>
      {view === "real" ? <DnaReal /> : (
        <>
          <Status {...st}>{st.data && <Body d={st.data} />}</Status>
          {st.error && <p className="muted">Compute with <code>ngx bench dna</code>.</p>}
        </>
      )}
    </div>
  );
}

function Note({ children, quick }) {
  return <p className="explain">{children}{quick ? " (Quick run: few repetitions.)" : ""}</p>;
}

function lines(rows, { x, y, series, cmap, xLog = false, fmtY = ".2f" }) {
  const t = tokens();
  return Object.keys(cmap).filter((s) => cmap[s]).map((s) => {
    const r = rows.filter((row) => row[series] === s).sort((a, b) => a[x] - b[x]);
    return {
      type: "scatter", mode: "lines+markers", name: s, x: r.map((v) => v[x]), y: r.map((v) => v[y]),
      line: { color: cmap[s].color, width: 2, dash: cmap[s].dash },
      marker: { size: 8, color: cmap[s].color, line: { color: t.surface, width: 2 } },
      hovertemplate: `${s}<br>${x} %{x}: %{y:${fmtY}}<extra></extra>`,
      _xLog: xLog,
    };
  });
}

// ---------------------------------------------------------------- pooled
function Pooled({ d }) {
  const [carriers, setCarriers] = useState(1);
  const [metric, setMetric] = useState("exact_rate");
  const depths = [...new Set(d.rows.map((r) => r.depth))].sort((a, b) => a - b);
  const decoders = ["nnls", "lasso", "comp", "dd", "mle"].filter((x) => d.rows.some((r) => r.decoder === x));
  const cmap = colorMap(decoders);
  const allCarriers = [...new Set(d.rows.map((r) => r.carriers))];
  return (
    <>
      <Note quick={d.quick}>{d.note}</Note>
      <div className="toolbar">
        <label>Carriers per variant{" "}
          <select value={carriers} onChange={(e) => setCarriers(Number(e.target.value))}>
            {allCarriers.map((c) => <option key={c}>{c}</option>)}
          </select>
        </label>
        <label>Metric{" "}
          <select value={metric} onChange={(e) => setMetric(e.target.value)}>
            <option value="exact_rate">exact carrier set</option><option value="genotype_exact_rate">exact genotypes (het/hom)</option>
            <option value="precision">precision</option><option value="recall">recall</option>
          </select>
        </label>
      </div>
      <div className="multiples">
        {depths.map((depth) => (
          <section key={depth} className="card">
            <h4>{depth} reads per pool</h4>
            <Plot height={280} ariaLabel={`${metric} versus number of pools at depth ${depth}`}
              data={lines(d.rows.filter((r) => r.depth === depth && r.carriers === carriers), { x: "pools", y: metric, series: "decoder", cmap })}
              layout={{ margin: { l: 44, r: 8, t: 8, b: 40 }, xaxis: { title: { text: "pools (people = 100)" } },
                yaxis: { range: [0, 1.05], title: { text: metric } } }} />
          </section>
        ))}
      </div>
      <p className="muted">Where decoders tie (often at 1.0), their lines overlap and only the last one drawn is visible.</p>
      <div className="grid-2">
        <section className="card">
          <h3>Decoders</h3>
          <Table rows={[
            { decoder: "nnls", idea: "least squares on pool alt-allele counts, ≥ 0, rounded" },
            { decoder: "lasso", idea: "non-negative L1: carriers are rare" },
            { decoder: "comp", idea: "group testing: clear everyone in a pool with no evidence (high recall)" },
            { decoder: "dd", idea: "definite defectives: the sole possible member of a positive pool (high precision)" },
            { decoder: "mle", idea: "exact binomial likelihood search over carrier sets (+ greedy/swap)" },
          ]} />
        </section>
        <section className="card">
          <h3>Pool designs: can every person be told apart?</h3>
          <Table rows={d.designs.map((x) => ({ pools: x.m, design: x.distinct ? "low-overlap" : "naive random",
            "pool size": fmt(x.pool_size_mean, 1), "max shared pools": x.max_pair_overlap, "indistinguishable pairs": x.indistinguishable_pairs }))} />
          <p className="muted">Two people placed in the same pools give identical data at any depth. The benchmark uses the low-overlap design.</p>
        </section>
      </div>
    </>
  );
}

// ---------------------------------------------------------------- CNV
function Cnv({ d }) {
  const t = tokens();
  const covs = [...new Set(d.sensitivity.map((r) => r.coverage))].sort((a, b) => a - b);
  const [cov, setCov] = useState(covs[0]);
  const [pon, setPon] = useState(true);
  const methods = [...new Set(d.sensitivity.map((r) => r.method))];
  const cmap = colorMap(methods);
  const sens = d.sensitivity.filter((r) => r.coverage === cov && r.pon === pon);
  return (
    <>
      <Note quick={d.quick}>{d.note}</Note>
      <Profile ex={d.example} binKb={d.bin_kb} />
      <div className="toolbar">
        <label>Coverage{" "}
          <select value={cov} onChange={(e) => setCov(Number(e.target.value))}>{covs.map((c) => <option key={c} value={c}>{c}×</option>)}</select>
        </label>
        <label><input type="checkbox" checked={pon} onChange={(e) => setPon(e.target.checked)} /> panel of normals</label>
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Sensitivity by event size · {cov}× {pon ? "with" : "without"} PoN</h3>
          <Plot height={300} ariaLabel="Sensitivity versus event size per segmentation method"
            data={lines(sens, { x: "size_mb", y: "found", series: "method", cmap })}
            layout={{ xaxis: { type: "log", title: { text: "event size (Mb)" }, tickvals: [1, 2, 5, 10, 20] },
              yaxis: { range: [0, 1.05], title: { text: "events found" }, tickformat: ".0%" } }} />
        </section>
        <section className="card">
          <h3>False calls per genome and noise</h3>
          <Table rows={d.false_calls.map((r) => ({ coverage: `${r.coverage}×`, method: r.method, PoN: r.pon ? "yes" : "no",
            "false calls / genome": fmt(r.false_calls, 2), "noise SD (log2)": fmt(r.noise_sd, 3) }))} />
        </section>
      </div>
      <section className="card">
        <h3>Mosaic events (50% of cells), with PoN</h3>
        <Table rows={d.mosaic_sensitivity.map((r) => ({ coverage: `${r.coverage}×`, size_mb: r.size_mb, method: r.method, found: fmt(r.found, 2) }))} />
        <p className="muted">A mosaic loss in half the cells shifts log2 by −0.42 instead of −1; the HMM is told the purity.</p>
      </section>
      <p className="muted" style={{ color: t.ink2 }} />
    </>
  );
}

function Profile({ ex, binKb }) {
  const t = tokens();
  const [chrom, setChrom] = useState("all");
  const data = useMemo(() => {
    const idx = ex.bin.map((_, i) => i).filter((i) => chrom === "all" || ex.chrom[i] === Number(chrom));
    return [{
      type: "scatter", mode: "markers", name: "bins", x: idx.map((i) => ex.bin[i]), y: idx.map((i) => ex.log2[i]),
      marker: { size: 3, color: t.ink2, opacity: 0.6 }, hovertemplate: "bin %{x}: %{y:.2f}<extra></extra>",
    }];
  }, [ex, chrom]); // eslint-disable-line
  const inView = (c) => chrom === "all" || c === Number(chrom);
  const shapes = [
    ...ex.events.filter((e) => inView(e.chrom)).map((e) => ({ type: "rect", xref: "x", yref: "paper", x0: e.start, x1: e.end, y0: 0, y1: 1,
      fillcolor: e.cn > 2 ? t.series[0] : t.series[1], opacity: 0.15, line: { width: 0 } })),
    ...ex.calls.filter((c) => inView(c.chrom)).map((c) => ({ type: "line", x0: c.start, x1: c.end, y0: c.log2, y1: c.log2,
      line: { color: c.direction === "gain" ? t.series[0] : t.series[1], width: 3 } })),
  ];
  return (
    <section className="card">
      <div className="card-head">
        <h3>Example genome at {ex.coverage}× ({binKb} kb bins), HMM calls</h3>
        <select value={chrom} onChange={(e) => setChrom(e.target.value)} aria-label="Chromosome">
          <option value="all">all chromosomes</option>
          {[...new Set(ex.chrom)].map((c) => <option key={c} value={c}>chr{c + 1}</option>)}
        </select>
      </div>
      <Plot data={data} height={300} ariaLabel="Log2 copy ratio per bin with true events and calls"
        layout={{ showlegend: false, shapes, xaxis: { title: { text: "genome bin" } }, yaxis: { title: { text: "log2 ratio" }, range: [-2.2, 1.2] } }} />
      <p className="muted">Shaded: planted events (blue gains, orange losses). Bars: called segments at their mean log2 ratio. Homozygous deletions fall below the plotted range.</p>
    </section>
  );
}

// ---------------------------------------------------------------- mosaic
const ARMS = ["all_candidates", "hard_filters", "phasing_rf", "refined_rf", "oracle_rf"];
const CLASSES = ["mosaic", "het", "refhom", "repeat"];

function mean(xs) { return xs.reduce((a, b) => a + b, 0) / xs.length; }

function Mosaic({ d }) {
  const t = tokens();
  const depths = [...new Set(d.rows.map((r) => r.depth))].sort((a, b) => a - b);
  const [depth, setDepth] = useState(depths[depths.length > 1 ? 1 : 0]);
  const arms = ARMS.filter((a) => d.rows.some((r) => r.arm === a));
  const cmap = colorMap(arms, "all_candidates");
  const agg = arms.flatMap((a) => depths.map((dp) => {
    const r = d.rows.filter((x) => x.arm === a && x.depth === dp);
    return { arm: a, depth: dp, precision: mean(r.map((x) => x.precision)), recall: mean(r.map((x) => x.recall)), f1: mean(r.map((x) => x.f1)) };
  }));
  const hap = d.hap_table.filter((h) => h.depth === depth);
  const ccol = colorMap(CLASSES);
  const hapData = CLASSES.map((c) => ({
    type: "bar", name: c, x: hap.map((h) => h.hap), y: hap.map((h) => h[c] / CLASSES.reduce((s, k) => s + h[k], 0)),
    marker: { color: ccol[c].color, line: { color: t.surface, width: 1 } }, hovertemplate: `${c}: %{y:.0%}<extra>%{x}</extra>`,
  }));
  const bins = [...new Set(d.by_vaf.map((r) => r.vaf_bin))];
  const vafRows = arms.flatMap((a) => bins.map((b) => {
    const r = d.by_vaf.filter((x) => x.arm === a && x.vaf_bin === b && x.depth === depth);
    return { arm: a, vaf_bin: b, recall: mean(r.map((x) => x.recall ?? 0)), precision: mean(r.map((x) => x.precision ?? 0)) };
  }));
  const imp = Object.entries(d.importances[String(depth)] || {}).reverse();
  return (
    <>
      <Note quick={d.quick}>{d.note}</Note>
      <div className="grid-2">
        <section className="card">
          <h3>Precision of mosaic calls vs depth</h3>
          <Plot height={300} ariaLabel="Precision versus depth per approach"
            data={lines(agg, { x: "depth", y: "precision", series: "arm", cmap })}
            layout={{ xaxis: { type: "log", title: { text: "sequencing depth" }, tickvals: depths }, yaxis: { range: [0, 1.02], title: { text: "precision" } } }} />
        </section>
        <section className="card">
          <h3>Recall vs depth</h3>
          <Plot height={300} ariaLabel="Recall versus depth per approach"
            data={lines(agg, { x: "depth", y: "recall", series: "arm", cmap })}
            layout={{ xaxis: { type: "log", title: { text: "sequencing depth" }, tickvals: depths }, yaxis: { range: [0, 1.02], title: { text: "recall" } } }} />
        </section>
      </div>
      <div className="toolbar">
        <label>Depth{" "}
          <select value={depth} onChange={(e) => setDepth(Number(e.target.value))}>{depths.map((x) => <option key={x} value={x}>{x}×</option>)}</select>
        </label>
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>What each haplotype label really is (phasable sites, {depth}×)</h3>
          <Plot data={hapData} height={300} ariaLabel="True class composition of each haplotype category"
            layout={{ barmode: "stack", bargap: 0.4, yaxis: { tickformat: ".0%", title: { text: "share of sites" } } }} />
          <p className="muted">As in the paper: hap=3 is enriched for mosaics but far from pure, which is why a refinement step helps.</p>
        </section>
        <section className="card">
          <h3>Top features of the refined forest ({depth}×)</h3>
          <Plot height={300} ariaLabel="Feature importance of the refined random forest"
            data={[{ type: "bar", orientation: "h", x: imp.map((e) => e[1]), y: imp.map((e) => e[0]), marker: { color: t.series[0] },
              hovertemplate: "%{y}: %{x:.3f}<extra></extra>" }]}
            layout={{ showlegend: false, margin: { l: 140, r: 16, t: 8, b: 40 }, xaxis: { title: { text: "importance" } } }} />
        </section>
      </div>
      <section className="card">
        <h3>Recall by observed VAF ({depth}×)</h3>
        <Table rows={arms.map((a) => ({ arm: a, ...Object.fromEntries(bins.map((b) => [b, fmt(vafRows.find((r) => r.arm === a && r.vaf_bin === b)?.recall, 2)])) }))} />
        <Table caption="Mean over seeds, all depths" rows={agg.filter((r) => r.depth === depth).map((r) => ({ arm: r.arm, precision: fmt(r.precision), recall: fmt(r.recall), F1: fmt(r.f1) }))} />
      </section>
    </>
  );
}
