# API, web app and CLI

[← README](../README.md)

## API

| Endpoint | Returns |
|---|---|
| `GET /runs` | benchmark runs in the database |
| `GET /results?task=&method=` | headline metrics per task × method |
| `GET /results/cell-types?metric=P_pcc` | per-cell-type values |
| `GET /leaderboard?metric=P_rmse` | methods ranked across tasks |
| `GET /baseline-gap` | best method vs. the oracle mean baseline, per task |
| `GET /report` | the HTML results page |
| `POST /learn/mix` | the interactive toy mixture behind the Learn page |
| `GET /challenges`, `/challenges/runs`, `/challenges/runs/{run}/{id}` | challenge definitions, runs, verdicts and plot data |
| `GET /applications/{name}` | precomputed application views |
| `GET /dna`, `GET /dna/{name}` | Phase 2 DNA results: `pooled`, `cnv`, `mosaic` (simulated) and `real_pooled`, `real_cnv`, `real_mosaic` |
| `POST /jobs`, `GET /jobs/{id}` | background deconvolution / challenge / application runs (state in `runs/jobs.sqlite`) |
| `POST /deconvolve` | deconvolve an uploaded bulk matrix against uploaded reference profiles |

## Web app

```bash
cd web && npm install && npm run build && cd ..
uvicorn api.app:app --port 8000          # serves the API and the built UI at http://127.0.0.1:8000
# development: `npm run dev` in web/ (proxies /api to port 8000)
```

| Page | What it shows |
|---|---|
| Learn | the "smoothie" explainer: set a true mix, switch on noise / similar types / a missing type, watch NNLS, DSSC3 and an open model react |
| Challenges | one tab per challenge: verdicts, per-unit Δ vs baseline with CIs, stressor curves, detection limits (links: `#/challenges?run=…&c=…`) |
| Applications | immune profiling vs flow cytometry, the 22-subset LM22 panel, deconfounded DE, reference-size scaling |
| DNA | pooled carrier decoding, low-pass CNV (example genome, sensitivity by size), mosaic SNV calling; an "On real data" tab with the GIAB / 1000 Genomes validation |
| Benchmark | leaderboard, task × method heat map, the mean-composition baseline check |
| Deconvolve | run methods on a benchmark task (as a job) or on uploaded files |
| Jobs | job history; start quick challenge runs |

## Single pipeline runs and the rest of the CLI

```bash
ngx run configs/pipeline/celllines.yaml      # YAML: inputs (task slug or your own files), markers, methods
ngx bench challenges [--only c3] [--quick]   # challenge × mitigation suite -> runs/challenges/<id>/report.md
ngx bench applications                       # application views -> runs/applications/*.json
ngx bench dna [--quick]                      # Phase 2 DNA benchmarks -> runs/dna/*.json
ngx bench dna-real [--only …] [--quick]      # the same modules on public reads -> runs/dna/real_*.json
```

`ngx run` writes `P_<method>.tsv`, `metrics.tsv` (when a truth table is given) and a manifest to
`runs/pipeline/<name>-<hash>/`. The hash covers the config and the input files' bytes, and each
method's output is reused until its parameters change.
