# ngx: a reproducible benchmark for bulk RNA-seq deconvolution

[![ci](https://github.com/sahil-37/ngx/actions/workflows/ci.yml/badge.svg)](https://github.com/sahil-37/ngx/actions/workflows/ci.yml)

Bulk RNA-seq measures a tissue as a whole, but the signal is a mixture of cell types. Deconvolution
estimates each sample's cell-type proportions from a reference, here built from single-cell
RNA-seq or purified samples. Getting the composition right matters downstream. In blood, a shift
in neutrophil or lymphocyte fractions can masquerade as a change in gene expression.

`ngx` reimplements DSSC, a similarity-regularised deconvolution method, alongside baseline
methods. It evaluates all of them on 17 benchmark tasks:

| Kind | Tasks | Ground truth |
|---|---|---|
| `intra` | 5 scRNA datasets (pancreas, brain, haematopoiesis…) | pseudo-bulk from held-out cells |
| `inter` | 4 dataset pairs (reference from one study, bulk from another) | pseudo-bulk, cross-study batch effect |
| `mixture` | 5 designed mixtures of purified tissues or cell lines | known mixing proportions |
| `wholeblood` | 12 whole-blood samples × 3 references (LM22, 3 or 5 PBMC scRNA) | flow cytometry |

## What the project demonstrates

- **A workflow, not a notebook.** Snakemake runs the data conversion (R), one job per task, and a
  gather step. It runs on a laptop or a Slurm cluster with only a profile change.
- **Reproducible environments.** The conda env, a Docker image (Python + R), and an Apptainer
  definition for HPC. CI runs lint, tests, a workflow dry-run and an image build.
- **Results as data.** Every run loads into SQLite (runs → results → long-format metrics). The
  database feeds a static HTML report and a read-only FastAPI service.
- **Verified, not just claimed.** The Docker image rebuilt the published results table from the raw
  data on Linux. See [Reproducibility](#reproducibility).
- **Evaluation that questions its own metric.** See the findings below.

## Results (run `core`: 4 methods × 17 tasks, 300 bulk samples per task)

| method | pooled P_pcc (mean) | mean rank (P_pcc) | tasks won | P_rmse (mean) | mean rank (RMSE) | CPU seconds |
|:--|--:|--:|--:|--:|--:|--:|
| trimmed_nnls | 0.876 | 1.94 | 9 | 0.081 | 2.00 | 45.8 |
| wnnls | 0.844 | 2.18 | 5 | 0.082 | 2.18 | 29.4 |
| nnls | 0.815 | 2.82 | 1 | 0.088 | 2.53 | 6.4 |
| dssc3 | 0.682 | 3.06 | 2 | 0.142 | 3.29 | 25.5 |

Per-task heatmaps and per-cell-type numbers are in [runs/core/report.html](runs/core/report.html).
The merged table is [runs/core/bulk.tsv](runs/core/bulk.tsv).

### Findings

1. **Robust regression beats the method being reproduced.** `trimmed_nnls` (FARDEEP-style) refits
   NNLS after dropping genes whose residual is more than 3 robust SDs (MAD) from the median. It ranks first on both correlation and
   error. DSSC (`dssc3`) ranks last on average in this configuration.
2. **The headline metric is misleading on pseudo-bulk data.** Each task also scores an *oracle
   baseline*: it gives every sample the true cohort-average composition, so it knows nothing about
   individual samples. Pooled P_pcc correlates across cell types and samples together, so it
   mostly rewards ranking cell types by abundance. On error, the best method beats this baseline on
   **5 of 5 designed mixtures**, but only on **2 of 9 scRNA pseudo-bulk tasks** and **0 of 3
   whole-blood tasks**.
   - Paper-style pseudo-bulks sample cells at random from a pool, so every bulk has nearly the
     same composition. There is little sample-to-sample variation to recover. Mean per-cell-type
     correlation across samples (shown in the report) is the more honest number.
   - In whole blood, the PBMC references contain no neutrophils, which make up most of blood.
     That missing cell type pushes error above the baseline whatever the method.
3. **Practical consequence.** Report error against the mean baseline and per-cell-type
   correlation, not pooled correlation alone. Test with pseudo-bulks whose proportions vary
   (Dirichlet designs). `ngx.tasks.controlled_task` builds these.

## Quickstart

```bash
conda env create -f environment.yml && conda activate ngx
pip install -e .
pytest -m "not data"                       # unit tests, no data needed

# Data: put the DSSC benchmark .rds files under datasets/
# (Intra-data/, Inter-data/, trueData/). R with the Matrix package is needed once, to convert them.
snakemake --profile workflow/profiles/local                    # full benchmark -> runs/core/
snakemake --profile workflow/profiles/local --config quick=true  # smaller task set

NGX_RESULTS_DB=runs/core/results.sqlite uvicorn api.app:app    # http://localhost:8000/docs
```

The web app and the rest of the CLI are in [docs/interfaces.md](docs/interfaces.md).

### Workflow

```mermaid
flowchart LR
  A[datasets/*.rds] -->|convert<br/>R, once| B[data/processed/rds]
  B --> C1[bench: intra_camp]
  B --> C2[bench: inter_baron_muraro]
  B --> C3[bench: … 17 tasks]
  C1 & C2 & C3 -->|results| D[(results.sqlite<br/>bulk.tsv)]
  D -->|report| E[report.html]
  D --> F[FastAPI]
```

Settings are in [workflow/config.yaml](workflow/config.yaml): methods, samples per task, paths.
Each benchmark job runs `ngx bench bulk --task <slug>`, so any task can be rerun by hand
(`ngx tasks` lists them).

### Running elsewhere

| Where | How |
|---|---|
| Docker | `docker build -t ngx:0.1 .` then `docker run --rm -v "$PWD/datasets:/app/datasets:ro" -v "$PWD/data:/app/data" -v "$PWD/runs:/app/runs" ngx:0.1 snakemake --profile workflow/profiles/local` |
| Slurm | `pip install snakemake-executor-plugin-slurm`, set `slurm_account`/`slurm_partition` in [workflow/profiles/slurm/config.yaml](workflow/profiles/slurm/config.yaml), then `snakemake --profile workflow/profiles/slurm` |
| Apptainer | `apptainer build ngx.sif containers/ngx.def` (from the local Docker image) |

## Reproducibility

- Task construction and the methods are seeded. Rerunning a task gives bit-identical metrics;
  only wall-clock `seconds` changes.
- **Checked across platforms (2026-12-10).** The Docker image rebuilt the whole `core` benchmark from
  the original `.rds` files, with empty `data/` and `runs/` mounts, in 2.4 minutes (`--cores 2`, since
  Docker's VM had 8 GB of memory). Against the published [runs/core/bulk.tsv](runs/core/bulk.tsv),
  made on macOS:
  - all 68 method × task rows were rebuilt;
  - 20,026 of 20,740 metric values are bit-identical;
  - the rest differ by at most 1.4 × 10⁻⁹, which is floating-point summation order (Linux OpenBLAS vs
    macOS Accelerate);
  - every ranking and table in this README is unchanged.
- Built tasks are cached under `data/processed/cache/tasks/`, keyed by their parameters and
  `CACHE_VERSION`. Bump `CACHE_VERSION` in `src/ngx/tasks.py` when a loader or builder changes.

## Beyond the benchmark

Each of these has its own page with the full tables, methods and caveats.

- **[Challenges × mitigations](docs/challenges.md).** Six experiments each induce a known failure mode
  (wrong reference, batch effects, a missing cell type, close subtypes, a rare type, reference-free
  NMF) and test the usual fixes with paired bootstrap CIs.
  - Cheap, robust fixes worked: ensembling across references (+0.17 PCC), trimmed NNLS under batch
    effects (+0.10), and an open "other" compartment for a missing type.
  - Changing the objective (similarity regularisation, reference anchoring) never beat plain NNLS.
- **[Applications](docs/applications.md).** Immune profiling against flow cytometry, the 22-subset
  LM22 panel, differential expression adjusted for composition, and how small a reference can be.
  - Composition alone produced 3,489 false DE calls out of 5,000 genes. Adjusting for estimated
    proportions removed all of them.
- **[DNA modules](docs/dna.md).** Pooled rare-variant carriers, low-pass CNV and mosaic SNVs. Each is
  built on a simulator with known truth, then rerun on public reads with independent truth sets
  (GIAB HG002, 1000 Genomes).
  - Low-pass CNV finds events of 1 Mb and larger from 0.1× coverage.
  - The exact-likelihood pool decoder keeps most of its accuracy on real reads.
  - For mosaic SNVs, phasing labels that worked in simulation fail on real data. A 100-site
    validated set brings precision back to 0.4–0.7.

## API, web app and CLI

- A read-only FastAPI service serves results from SQLite.
- A Vite + React app has pages for the benchmark, challenges, applications, DNA modules, uploads
  and background jobs.
- The `ngx` CLI runs single pipelines and every benchmark.

Endpoints, pages and commands are listed in [docs/interfaces.md](docs/interfaces.md).

## Layout

```
src/ngx/
  io/          readers for the converted .rds exports (sparse CSC, TSV)
  scrna/       QC, normalisation, marker genes, pseudo-bulk simulation
  deconv/      methods (NNLS family, NuSVR, MuSiC-lite, DSSC, NMF) behind one registry
  core/        metrics, factorisation, similarity
  tasks.py     benchmark task builders (cached)
  bench.py     method × task loop
  results.py   SQLite schema, leaderboard, baseline analysis
  report.py    static HTML report
  challenges/  six challenge × mitigation experiments, paired bootstrap Δ, suite + report
  applications/  immune profiling, LM22 panel, deconfounded DE, reference-size scaling
  pipeline/    CLI (`ngx`) and the YAML runner (`ngx run`)
  dna/         Phase 2: pooled carriers, low-pass CNV, mosaic SNVs (simulators + methods + bench);
               real_*.py validate them on GIAB / 1000 Genomes reads
api/           FastAPI: results, learn, challenges, applications, jobs, uploads
web/           Vite + React + Plotly UI
configs/       pipeline configs
workflow/      Snakefile, config, local + slurm profiles
scripts/       convert_rds.R
docs/          challenges, applications, DNA modules, API / web / CLI
```
