import { useState } from "react";
import Plot from "../Plot";
import { colorMap, fmt, tokens } from "../theme";
import { Status, Table, useGet } from "../ui";

// Real-data validation of the three DNA modules (GIAB, 1000 Genomes). Each section loads its own
// result file, so a module that has not been run yet does not hide the others.

const mean = (xs) => (xs.length ? xs.reduce((a, b) => a + b, 0) / xs.length : NaN);
const pct = (x) => (Number.isFinite(x) ? `${(100 * x).toFixed(0)}%` : "–");

function Stat({ label, value, sub }) {
  return <div className="stat"><div className="stat-label">{label}</div><div className="stat-value">{value}</div>{sub && <div className="muted">{sub}</div>}</div>;
}

function series(rows, { x, y, by, cmap, cats }) {
  const t = tokens();
  return Object.keys(cmap).map((s) => {
    const r = rows.filter((v) => v[by] === s);
    const xs = cats || [...new Set(r.map((v) => v[x]))].sort((a, b) => a - b);
    return {
      type: "scatter", mode: "lines+markers", name: s, x: xs.map(String),
      y: xs.map((xv) => mean(r.filter((v) => v[x] === xv).map((v) => v[y]).filter(Number.isFinite))),
      line: { color: cmap[s].color, width: 2, dash: cmap[s].dash },
      marker: { size: 8, color: cmap[s].color, line: { color: t.surface, width: 2 } },
      hovertemplate: `${s}<br>${x} %{x}: %{y:.2f}<extra></extra>`,
    };
  });
}

export default function DnaReal() {
  return (
    <>
      <p className="explain">
        The simulators above know the truth by construction. Here each module runs on public sequencing data with an
        independent truth set: GIAB's HG002 mosaic benchmark, 1000 Genomes genotypes and the 1000 Genomes high-coverage SV
        callset. Everything is fetched as index files and read slices; no whole genome is downloaded.
      </p>
      <Section name="real_mosaic" title="Mosaic SNVs: GIAB HG002 300× vs the GIAB mosaic benchmark" Body={MosaicReal} />
      <Section name="real_cnv" title="Low-pass CNV: 1000 Genomes genomes thinned to low pass" Body={CnvReal} />
      <Section name="real_pooled" title="Pooled carriers: in-silico pools of 100 people's real reads" Body={PooledReal} />
    </>
  );
}

function Section({ name, title, Body }) {
  const st = useGet(`/dna/${name}`);
  return (
    <section className="real-section">
      <h2>{title}</h2>
      <Status {...st}>{st.data && <Body d={st.data} />}</Status>
      {st.error && <p className="muted">Compute with <code>ngx bench dna-real --only {name}</code>.</p>}
    </section>
  );
}

// ---------------------------------------------------------------- mosaic
const MOSAIC_ARMS = ["all_candidates", "hard_filters", "phasing_rf", "refined_rf", "oracle_rf"];

function MosaicReal({ d }) {
  const t = tokens();
  const order = ["50", "100", "200", "full"];
  const depths = order.filter((x) => d.rows.some((r) => r.depth === x));
  const label = (x) => (x === "full" ? `${Math.round(d.full_depth)}× (all reads)` : `${x}×`);
  const arms = MOSAIC_ARMS.filter((a) => d.rows.some((r) => r.arm === a));
  const cmap = colorMap(arms, "all_candidates");
  const [depth, setDepth] = useState(depths.includes("100") ? "100" : depths[0]);
  const plotRows = d.rows.map((r) => ({ ...r, depth: label(r.depth) }));
  const cats = depths.map(label);
  const hap = d.hap_table.filter((h) => h.depth === depth);
  const classes = ["mosaic", "het", "refhom"];
  const ccol = colorMap(classes);
  const hapData = classes.map((c) => ({
    type: "bar", name: c === "refhom" ? "artifact" : c, x: hap.map((h) => h.hap),
    y: hap.map((h) => h[c]), marker: { color: ccol[c].color, line: { color: t.surface, width: 1 } },
    hovertemplate: `${c}: %{y} sites<extra>%{x}</extra>`,
  }));
  const s = d.strata;
  const tab = arms.map((a) => {
    const r = d.rows.filter((x) => x.arm === a && x.depth === depth);
    return { arm: a, precision: fmt(mean(r.map((x) => x.precision).filter(Number.isFinite)), 3),
      recall: fmt(mean(r.map((x) => x.recall)), 2), "true mosaics called": fmt(mean(r.map((x) => x.tp)), 1),
      "false calls (weighted)": fmt(mean(r.map((x) => x.fp_weighted)), 0) };
  });
  return (
    <>
      <div className="stats">
        <Stat label="Candidates at 300× (alt ≥ 3, VAF 2–40%)" value={s.n_candidates_300x.toLocaleString()} sub={`${s.n_mosaic} are benchmark mosaics (${(100 * s.n_mosaic / s.n_candidates_300x).toFixed(2)}%)`} />
        <Stat label="Sites with reads fetched" value={(s.n_mosaic + s.n_neg_sampled + s.n_het_sampled).toLocaleString()} sub={`all mosaics, ${s.n_neg_sampled.toLocaleString()} other candidates, ${s.n_het_sampled.toLocaleString()} germline hets`} />
        <Stat label="Germline het SNVs in the regions" value={`${(s.n_het_population / 1e6).toFixed(2)} M`} sub="each fetched het stands for ~900; they become candidates when depth is low" />
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Precision vs depth (weighted to all candidates)</h3>
          <Plot height={300} ariaLabel="Precision versus depth per approach on GIAB HG002"
            data={series(plotRows, { x: "depth", y: "precision", by: "arm", cmap, cats })}
            layout={{ xaxis: { type: "category", title: { text: "depth (reads per site)" } }, yaxis: { range: [0, 1.02], title: { text: "precision" } } }} />
        </section>
        <section className="card">
          <h3>Recall vs depth (benchmark mosaics in the test set)</h3>
          <Plot height={300} ariaLabel="Recall versus depth per approach on GIAB HG002"
            data={series(plotRows, { x: "depth", y: "recall", by: "arm", cmap, cats })}
            layout={{ xaxis: { type: "category", title: { text: "depth (reads per site)" } }, yaxis: { range: [0, 1.02], title: { text: "recall" } } }} />
        </section>
      </div>
      <div className="toolbar">
        <label>Depth{" "}
          <select value={depth} onChange={(e) => setDepth(e.target.value)}>{depths.map((x) => <option key={x} value={x}>{label(x)}</option>)}</select>
        </label>
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Phasable sites: what each haplotype count really is ({label(depth)})</h3>
          <Plot data={hapData} height={300} ariaLabel="True class of phasable candidate sites by haplotype count"
            layout={{ barmode: "stack", bargap: 0.4, yaxis: { title: { text: "fetched sites" } } }} />
          <p className="muted">Counts of fetched sites (not weighted). Real mosaics show three haplotypes; so do many artifacts.</p>
        </section>
        <section className="card">
          <h3>Calls on non-phasable sites ({label(depth)})</h3>
          <Table rows={tab} />
          <p className="muted">Mean over 3 downsampling seeds. A false call at a sampled artifact counts ~3 times and at a
            sampled germline het ~900 times, the number of candidates each one stands for.</p>
        </section>
      </div>
    </>
  );
}

// ---------------------------------------------------------------- CNV
const SIZE_BINS = [[0.5, 1, "0.5–1 Mb"], [1, 2, "1–2 Mb"], [2, 5, "2–5 Mb"], [5, 1e9, "≥ 5 Mb"]];

function CnvReal({ d }) {
  const t = tokens();
  const ev = d.rows.filter((r) => r.kind === "event" && r.usable_bins >= 2);
  const gen = d.rows.filter((r) => r.kind === "genome");
  const covs = [...new Set(gen.map((r) => r.coverage))].sort((a, b) => a - b);
  const methods = [...new Set(gen.map((r) => r.method))];
  const [method, setMethod] = useState(methods.includes("cbs") ? "cbs" : methods[0]);
  const [rule, setRule] = useState("found");
  const bins = SIZE_BINS.filter(([lo, hi]) => ev.some((r) => r.size_mb >= lo && r.size_mb < hi));
  const cmap = colorMap(bins.map((b) => b[2]));
  const sensRows = bins.flatMap(([lo, hi, lab]) => covs.map((c) => {
    const r = ev.filter((x) => x.method === method && x.coverage === c && x.size_mb >= lo && x.size_mb < hi);
    return { size: lab, coverage: c, found: mean(r.map((x) => (x[rule] ? 1 : 0))), n: r.length };
  }));
  const fcRows = covs.flatMap((c) => methods.map((m) => {
    const r = gen.filter((x) => x.coverage === c && x.method === m);
    const nr = r.filter((x) => x.role === "normal");
    return { coverage: `${c}×`, method: m, "false calls / genome (normals)": fmt(mean(nr.map((x) => x.false_calls)), 2),
      "false calls / genome (carriers)": fmt(mean(r.filter((x) => x.role === "carrier").map((x) => x.false_calls)), 2),
      "calls on smaller or common CNVs": fmt(mean(r.map((x) => x.calls_on_smaller_or_common_cnv)), 2),
      "noise SD (log2)": fmt(mean(r.map((x) => x.noise_sd)), 3) };
  }));
  const group = (x) => (x.sex === "male" ? "male" : (x.x_del_mb ?? 0) >= 10 || (x.x_dup_mb ?? 0) >= 10 ? "female, X loss/gain in 30× callset" : "female");
  const groups = ["female", "male", "female, X loss/gain in 30× callset"];
  const sexCol = colorMap(groups);
  const sexData = groups.map((s) => {
    const r = d.sex.filter((x) => group(x) === s);
    return { type: "scatter", mode: "markers", name: s, x: r.map((x) => `${x.coverage}×`), y: r.map((x) => x.chrX_log2),
      marker: { size: 8, color: sexCol[s].color, opacity: 0.7, line: { color: t.surface, width: 1 } },
      hovertemplate: `${s}<br>%{x}: chrX log2 %{y:.2f}<extra></extra>` };
  });
  // expected chrX dosage: pedigree sex, unless the 30× callset itself shows a large X loss or gain
  const expected = (x) => (x.sex === "male" ? "1 copy" : (x.x_del_mb ?? 0) >= 10 ? "lost X (callset)" : (x.x_dup_mb ?? 0) >= 10 ? "gained X (callset)" : "2 copies");
  const observed = (x) => (x.chrX_log2 < -0.5 ? "low" : x.chrX_log2 > 0.35 ? "high" : "2");
  const agrees = (x) => ({ "1 copy": "low", "lost X (callset)": "low", "gained X (callset)": "high", "2 copies": "2" })[expected(x)] === observed(x);
  const sexAcc = covs.map((c) => {
    const r = d.sex.filter((x) => x.coverage === c);
    const plain = r.filter((x) => expected(x) === "1 copy" || expected(x) === "2 copies");
    const odd = r.filter((x) => !plain.includes(x));
    return { coverage: `${c}×`, "genomes (normal X)": plain.length, "dosage right": pct(mean(plain.map((x) => (agrees(x) ? 1 : 0)))),
      "cell-line X loss/gain": odd.length, "seen at low pass": pct(mean(odd.map((x) => (agrees(x) ? 1 : 0)))) };
  });
  const n = d.n_samples;
  return (
    <>
      <div className="stats">
        <Stat label="Genomes" value={(n.pon + n.normal + n.carrier).toString()} sub={`${n.carrier} carry a rare large DEL/DUP, ${n.normal} carry none, ${n.pon} form the panel of normals`} />
        <Stat label="Autosomal 500 kb bins kept" value={`${d.bins_kept.toLocaleString()} / ${d.bins_total.toLocaleString()}`} sub="data-driven blacklist from the panel of normals" />
        <Stat label="Truth" value="30× SV calls" sub="scored: rare PASS DEL/DUP ≥ 500 kb; any CNV ≥ 100 kb explains a call" />
      </div>
      <div className="toolbar">
        <label>Segmentation{" "}
          <select value={method} onChange={(e) => setMethod(e.target.value)}>{methods.map((m) => <option key={m}>{m}</option>)}</select>
        </label>
        <label>Found when{" "}
          <select value={rule} onChange={(e) => setRule(e.target.value)}>
            <option value="found">calls cover ≥ 50% of the event</option>
            <option value="found_reciprocal">50% reciprocal overlap</option>
          </select>
        </label>
      </div>
      <div className="grid-2">
        <section className="card">
          <h3>Known large CNVs found vs coverage · {method}</h3>
          <Plot height={300} ariaLabel="Share of known large CNVs found versus coverage, by event size"
            data={series(sensRows, { x: "coverage", y: "found", by: "size", cmap })}
            layout={{ xaxis: { type: "category", title: { text: "coverage (×)" } }, yaxis: { range: [0, 1.05], tickformat: ".0%", title: { text: "events found" } } }} />
          <p className="muted">Found = same-direction calls cover at least half of the event's usable bins. Reciprocal overlap
            undercounts here: the 30× callset splits whole-chromosome gains (cell-line trisomies) into pieces, and a correct
            whole-chromosome call is then more than twice the size of each piece. Events with fewer than 2 usable bins are left out.
            Events per size class: {bins.map(([lo, hi, lab]) => `${lab}: ${ev.filter((x) => x.method === method && x.coverage === covs[0] && x.size_mb >= lo && x.size_mb < hi).length}`).join(", ")}.</p>
        </section>
        <section className="card">
          <h3>chrX dosage vs sex (female panel of normals)</h3>
          <Plot height={300} ariaLabel="Median chrX log2 ratio per genome by coverage and sex" data={sexData}
            layout={{ xaxis: { type: "category", title: { text: "coverage" } }, yaxis: { title: { text: "chrX median log2 ratio" }, range: [-1.5, 0.9] },
              shapes: [{ type: "line", xref: "paper", x0: 0, x1: 1, y0: -0.5, y1: -0.5, line: { color: t.ink2, dash: "dot", width: 1 } }] }} />
          <Table rows={sexAcc} />
        </section>
      </div>
      <section className="card">
        <h3>False calls per genome</h3>
        <Table rows={fcRows} />
        <p className="muted">A false call overlaps no deletion, duplication or multi-allelic CNV of 100 kb or more that the 30×
          callset gives that genome. Calls that land on such a smaller or common CNV are real copy-number changes, counted in
          their own column. Cell-line artifacts the callset filtered can still sit behind some false calls.</p>
      </section>
      {Object.keys(d.examples || {}).length > 0 && <Example examples={d.examples} />}
    </>
  );
}

function Example({ examples }) {
  const t = tokens();
  const names = Object.keys(examples);
  const [name, setName] = useState(names[0]);
  const ex = examples[name];
  const chroms = [...new Set(ex.events.map((e) => e.chrom))];
  const [chrom, setChrom] = useState("events");
  const show = (c) => chrom === "all" || (chrom === "events" ? chroms.includes(c) : c === Number(chrom));
  const idx = ex.bin.map((_, i) => i).filter((i) => show(ex.chrom[i]));
  const shapes = [
    ...ex.events.filter((e) => show(e.chrom)).map((e) => ({ type: "rect", xref: "x", yref: "paper", x0: e.start, x1: e.end, y0: 0, y1: 1,
      fillcolor: e.cn > 2 ? t.series[0] : t.series[1], opacity: 0.18, line: { width: 0 } })),
    ...ex.calls.filter((c) => show(c.chrom)).map((c) => ({ type: "line", x0: c.start, x1: c.end, y0: c.log2, y1: c.log2,
      line: { color: c.direction === "gain" ? t.series[0] : t.series[1], width: 3 } })),
  ];
  return (
    <section className="card">
      <div className="card-head">
        <h3>A real genome at 0.1× ({name}), CBS calls</h3>
        <div className="toolbar" style={{ margin: 0 }}>
          <select value={name} onChange={(e) => { setName(e.target.value); setChrom("events"); }} aria-label="Genome">{names.map((n) => <option key={n}>{n}</option>)}</select>
          <select value={chrom} onChange={(e) => setChrom(e.target.value)} aria-label="Chromosome">
            <option value="events">chromosomes with a known event</option><option value="all">all autosomes</option>
            {[...new Set(ex.chrom)].map((c) => <option key={c} value={c}>chr{c + 1}</option>)}
          </select>
        </div>
      </div>
      <Plot height={300} ariaLabel="Log2 copy ratio per bin with known events and calls"
        data={[{ type: "scatter", mode: "markers", x: idx.map((i) => ex.bin[i]), y: idx.map((i) => ex.log2[i]),
          marker: { size: 3, color: t.ink2, opacity: 0.6 }, hovertemplate: "bin %{x}: %{y:.2f}<extra></extra>" }]}
        layout={{ showlegend: false, shapes, xaxis: { title: { text: "genome bin (500 kb)" } }, yaxis: { title: { text: "log2 ratio" }, range: [-2.2, 1.5] } }} />
      <p className="muted">Shaded: CNVs in the 30× SV callset (blue gains, orange losses). Bars: segments called from 0.1× at their mean log2 ratio.</p>
    </section>
  );
}

// ---------------------------------------------------------------- pooled
const DECODERS = ["nnls", "lasso", "comp", "dd", "mle"];

function PooledReal({ d }) {
  const t = tokens();
  const rows = d.rows.filter((r) => r.kind === "carrier");
  const depths = [...new Set(rows.map((r) => r.depth))].sort((a, b) => a - b);
  const pools = [...new Set(rows.map((r) => r.pools))].sort((a, b) => a - b);
  const decoders = DECODERS.filter((x) => rows.some((r) => r.decoder === x));
  const cmap = colorMap(decoders);
  const [carriers, setCarriers] = useState(1);
  const [m, setM] = useState(pools.includes(20) ? 20 : pools[0]);
  const [depth, setDepth] = useState(depths.includes(300) ? 300 : depths[0]);
  const pick = (arm, cv, dec, kind = "carrier") => d.rows.find((r) => r.arm === arm && r.share_cv === cv && r.decoder === dec && r.kind === kind
    && r.pools === m && r.depth === depth && (kind === "null" || r.carriers === carriers));
  const cmp = decoders.map((dec) => ({ decoder: dec,
    "ideal reads": fmt(pick("ideal", 0, dec)?.exact_rate, 2), "real reads": fmt(pick("real", 0, dec)?.exact_rate, 2),
    "real + 20% pipetting": fmt(pick("real", 0.2, dec)?.exact_rate, 2),
    "false carriers / null site (real)": fmt(pick("real", 0, dec, "null")?.false_per_site, 3) }));
  const rs = d.read_stats;
  const nc = d.n_carrier_sites;
  return (
    <>
      <div className="stats">
        <Stat label="Real rare variants (1–3 carriers among 100)" value={Object.values(nc).reduce((a, b) => a + b, 0).toString()}
          sub={`${Object.entries(nc).map(([k, v]) => `${v} with ${k}`).join(", ")}; ${d.hom_carriers} homozygous carriers; ${d.n_null_sites} null sites`} />
        <Stat label="Het carriers: alt fraction of their reads" value={fmt(rs.het_alt_frac_mean, 3)} sub={`SD ${fmt(rs.het_alt_frac_sd, 3)} across carriers (ideal 0.5, SD 0)`} />
        <Stat label="Non-carriers: alt reads (sequencing error)" value={`${(rs.noncarrier_alt_rate * 100).toFixed(3)}%`} sub={`${pct(rs.noncarrier_any_alt)} of non-carrier sites show ≥ 1 alt read`} />
      </div>
      <div className="toolbar">
        <label>Carriers per variant{" "}
          <select value={carriers} onChange={(e) => setCarriers(Number(e.target.value))}>{[1, 2, 3].map((c) => <option key={c}>{c}</option>)}</select>
        </label>
      </div>
      <div className="multiples">
        {depths.map((dp) => (
          <section key={dp} className="card">
            <h4>{dp} reads per pool · real reads</h4>
            <Plot height={260} ariaLabel={`Exact carrier recovery versus pools at depth ${dp} on real reads`}
              data={series(rows.filter((r) => r.depth === dp && r.carriers === carriers && r.arm === "real" && r.share_cv === 0),
                { x: "pools", y: "exact_rate", by: "decoder", cmap, cats: pools })}
              layout={{ margin: { l: 44, r: 8, t: 8, b: 40 }, xaxis: { type: "category", title: { text: "pools (people = 100)" } },
                yaxis: { range: [0, 1.05], title: { text: "exact carrier set" } } }} />
          </section>
        ))}
      </div>
      <p className="muted">Where decoders tie (comp and dd often do), their lines overlap and only the last one drawn is visible.</p>
      <section className="card">
        <div className="card-head">
          <h3>Real reads vs ideal binomial reads · exact carrier set</h3>
          <div className="toolbar" style={{ margin: 0 }}>
            <select value={m} onChange={(e) => setM(Number(e.target.value))} aria-label="Pools">{pools.map((p) => <option key={p} value={p}>{p} pools</option>)}</select>
            <select value={depth} onChange={(e) => setDepth(Number(e.target.value))} aria-label="Depth">{depths.map((p) => <option key={p} value={p}>{p} reads/pool</option>)}</select>
          </div>
        </div>
        <Table rows={cmp} />
        <p className="muted" style={{ color: t.ink2 }}>Same people, variants and pool designs. "Ideal" draws reads from the
          genotype-implied pool fraction; "real" from members' actual reads, so it carries allelic imbalance, mapping bias,
          errors and each person's 30× sampling noise. Pipetting noise gives each member a log-normal share of the pool's DNA.</p>
      </section>
    </>
  );
}
