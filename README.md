# ngx: a reproducible benchmark for bulk RNA-seq deconvolution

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

### API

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

### Web app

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

### Single pipeline runs and the rest of the CLI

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

## Challenges × mitigations (full run)

`ngx bench challenges` builds six experiments. Each one deliberately induces a known failure mode
(the *stressor*) and compares a baseline against the mitigations usually proposed for it.

- **How Δ is scored.** Δ is paired per unit (dataset × stressor level × seed), with a 95% bootstrap
  CI over bulk samples.
- **How a verdict is reached.** An arm is called *helps* or *hurts* only when its CI excludes zero
  in at least a third of units, those units outnumber the opposite direction, and the mean Δ
  agrees.
- **Caveat.** Paired CIs are tight, so a few verdicts rest on a mean Δ of about 0.001. Those
  effects are detectable but too small to matter, and are marked "(negligible)" below.

The full run took about 2.4 h. Results are in
[runs/challenges/full/report.md](runs/challenges/full/report.md) and on the **Challenges** page.

| # | Stressor | What helped | What did not |
|---|---|---|---|
| C1 | Reference choice: 3 pancreas references; LM22 vs 3′/5′ PBMC for blood | **Ensembles across references**: RMSE-weighted mean +0.172 PCC over a single reference (helps in 10/12 units); plain mean +0.141 | DSSC with CV-tuned λc is mixed: CV picks λc = 0 on pancreas and collapses to PCC 0.08 on WholeBlood with the 5′ reference. Fixed high λc ≈ NNLS |
| C2 | Batch: per-gene multipliers on a fraction f of genes; mismatched scales | **Trimmed NNLS** +0.104 PCC (32/36 units); at f = 0.4, 0.86 vs 0.59. On natural cross-study batch: 0.81 vs 0.59 (Baron), 0.88 vs 0.81 (Muraro). **Common scaling** fixes a log-scale reference (0.62 → 0.96) | Common scaling cannot undo double normalisation (0.61); trimmed NNLS handles it (0.87). NuSVR helps modestly (+0.016); weighted NNLS +0.001 (negligible). Ss/Sg anchoring stops DSSC collapsing (0.36 vs 0.04 at f = 0.4) but stays at or below NNLS |
| C3 | Leave one type out of the reference | **Open (EPIC-like) model**: missing-type error 0.14 vs 0.30, known-type error lower in 23/25 units. DSSC + unknown column: missing error 0.20 | DSSC's unknown column lowers renormalised known-type PCC in 14/25 units; adaptive C hurts. On WholeBlood (neutrophils missing from PBMC refs) neither open model tracks donors' neutrophil fraction |
| C4 | Close subtypes: LM22 CD4/CD8 etc.; a synthetic blend sweep that raises collinearity | **Fine-then-aggregate** on LM22 (NuSVR 0.851 vs coarse 0.527); NuSVR vs OLS on LM22 (0.851 vs 0.467). Strict markers cut the anti-correlated CD4↔CD8 error in 13/16 units | Strict markers *raise* pair RMSE and lower PCC on the blend sweep: they drop the few genes that separate the pair (condition number 1.7 vs 25 for all genes, but less information). Ridge and elastic net do not help |
| C5 | One rare type at 0.25–5% under a 95% dominant type | Nothing beat the baseline in a way that matters. NNLS on DE markers already estimates 0.25% as 0.21–0.29% (12–18% relative error) | Weighted NNLS, MuSiC-lite and cohort Ss move estimates by < 0.01 points (negligible). **Zero-background "digital" markers hurt** (17/18 units): Baron has almost no genes with zero background for α/β/δ cells. Caveat: same-study pseudo-bulk is the best case |
| C6 | Reference-free NMF: n = 10…1000 samples, k mis-set by ±1, 3 seeds | **Best-of-5 seeds by fit** raises seed agreement (+0.061) at equal accuracy. The **SVD elbow** recovers k in 9/10 settings (misses only Camp at n = 10) | 5-seed consensus averaging raises agreement (+0.077) but costs accuracy (−0.025 PCC). A DE-marker prefilter hurts NMF (−0.067; the top-2000 variable genes do better). Ss/Sg-regularised DSSC2 is no better (−0.040). Gavish–Donoho and cumulative-variance estimates of k grow with n (up to 479 for k = 7) |

What the suite says overall:

- **Errors from the reference** (choice of reference, batch, missing types) respond to cheap,
  robust fixes: ensembling, trimming outlier genes and an open compartment.
- **Changing the objective** with similarity regularisation or reference anchoring did not beat
  plain NNLS on any stressor here.
- **Two of the sanity checks did not behave as planned**, and the report says so:
  - The C2 baseline is not monotone in f.
  - NMF seed agreement at small n (0.72–0.79) is barely below its value at n = 1000 (0.84–0.89),
    so "instability" at small n is mostly lost accuracy, not disagreement.
- **Giving NMF one extra component (k + 1) raised PCC** (0.92 vs 0.82 on Camp): the spare
  component absorbs residual structure and is dropped when components are matched to types.

## Applications (findings on the local data)

- **Deconfounded DE** (Segerstolpe pseudo-bulk, 40 vs 40 samples that differ only in composition):
  a naive per-gene test calls 3489 of 5000 genes at FDR 0.05, all false. Adding NNLS-estimated
  proportions as covariates calls 0. With 100 planted 2-fold genes, the adjusted test recovers all
  100 but its false discovery proportion is 0.19 (0.09 with the true proportions), above the
  nominal 0.05. A likely cause is that planting changes library size and so every gene's CPM.
- **Fine-then-aggregate:** NuSVR on all 22 LM22 subsets, summed to the 5 flow-measured lineages,
  gives PCC 0.851. Deconvolving 5 averaged lineage profiles directly gives 0.527. LM22's neutrophil
  estimate tracks measured neutrophils across donors (r = 0.88) at about half the level
  (0.35 vs 0.64), as expected for mRNA fractions of a low-mRNA cell type.
- **Reference size:** on Segerstolpe, a reference built from 30 cells per type reaches RMSE 0.031,
  against 0.027 for the full training half. With 3 cells per type the RMSE is 0.118.
- **Missing neutrophils:** with a PBMC reference, the open (EPIC-like) model sets aside 47% as
  "other" on average (measured neutrophils: 64%), but this does not track neutrophil fraction
  across donors (r = −0.26).

## Phase 2: DNA modules (simulated data)

`ngx bench dna` runs three benchmarks in about 7 minutes. Each one uses a simulator that knows the
truth (`src/ngx/dna/`), and each is shown on the **DNA** page. The next section checks all three
against real public sequencing data.

**Pooled rare-variant carriers** (`pooled.py`): 100 people, each in 3 of m pools. The pool VAF is
A·g / 2n, read with binomial noise. Over 40 variants per setting:

| pools | depth | carriers | NNLS exact | exact likelihood (MLE) exact | group testing (DD) exact |
|---|---|---|---|---|---|
| 20 | 300× | 3 | 0.38 | 0.82 | 0.15 |
| 30 | 100× | 3 | 0.55 | 1.00 | 0.32 |
| 30 | 300× | 1–3 | 0.98 | 1.00 | 0.97 |

- With a naive random design, 34 pairs of people land in identical pools (100 people, 10 pools),
  so they cannot be told apart at any depth. The low-overlap design leaves none.
- Group-testing decoders are precise (DD precision 0.92) but miss carriers at low depth, because
  a single heterozygote in a 30-person pool gives ~1.7% VAF.

**Low-pass CNV** (`cnv.py`): 500 kb bins and GC-LOWESS correction, then CBS, PELT or a 5-state
HMM. Each simulated genome carries 10 events of 1–20 Mb.

- Events of 2 Mb and larger are found at every coverage from 0.05×.
- At 0.05× with a panel of normals, 1 Mb events are found 92% of the time (CBS, PELT) and 67%
  (HMM).
- The panel of normals removes the bin effects shared across samples. It cuts the noise SD at
  1× from 0.10 to 0.06, and false calls per genome from up to 0.8 to 0 (PELT at 0.05×: 0.33).
- Mosaic events (50% of cells) at 0.1×: 1–2 Mb events are found 50–67% of the time.

**Mosaic SNVs, MosaicForecast-style** (`mosaic.py`):

- The simulator produces read-level data for mosaics, germline hets, heterogeneous sequencing
  artifacts (random subsets of error signatures, 15% with none) and paralog/CNV repeats.
- The features are 26 of the paper's read-level features, including its four genotype
  likelihoods. Phasing uses a nearby germline SNP (hap = 2 / 3 / > 3).
- Models are trained on phasable sites and scored on non-phasable ones (3 seeds).

Precision and F1 of mosaic calls:

| depth | all candidates | hard filters | phasing-label RF | refined RF (100 validated) | oracle RF |
|---|---|---|---|---|---|
| 50× | 0.28 / 0.44 | 0.47 / 0.62 | 0.42 / 0.50 | 0.67 / 0.71 | 0.71 / 0.72 |
| 100× | 0.31 / 0.48 | 0.52 / 0.67 | 0.52 / 0.62 | 0.71 / 0.73 | 0.73 / 0.79 |
| 250× | 0.33 / 0.49 | 0.55 / 0.70 | 0.66 / 0.77 | 0.76 / 0.82 | 0.77 / 0.82 |

- As in the paper, hap=3 sites are enriched for mosaics but are not pure: 48% mosaic at 50×,
  80% at 250× (the paper reports 50% at 250×). That is why the refinement step pays off.
- At 250× the simulated phasing is cleaner than real data. The simulated artifacts spread alt
  reads evenly over both homologs, so at depth they become hap>3 more reliably than real
  artifacts do.
- `features_from_bam` computes the same features from a real BAM through pysam. pysam is not in
  the default environment.

## Phase 2 on real data

`ngx bench dna-real [--only real_mosaic,real_cnv,real_pooled] [--quick]` reruns the three DNA
modules on public reads with independent truth sets, and writes `runs/dna/real_*.json`. Results
are on the **DNA → On real data** tab. Reads are streamed from public servers, so nothing large is
downloaded: `data/real/` holds about 1 GB of truth sets, indexes and cached read counts. A cold
run takes about 1–2 h, most of it spent fetching reads. Needs `pysam` and `bcftools`
(`environment.yml`).

| Module | Reads | Truth |
|---|---|---|
| Mosaic SNVs (`real_mosaic.py`) | GIAB HG002 300× Illumina BAM (GRCh38) | GIAB HG002 mosaic SNV benchmark v1.1 (85 SNVs, 2.46 Gb of benchmark regions) |
| Low-pass CNV (`real_cnv.py`) | read positions from the `.crai` indexes of 140 1000 Genomes 30× CRAMs, thinned to 0.05–1× | 1000 Genomes high-coverage SV callset (rare PASS DEL/DUP ≥ 500 kb) |
| Pooled carriers (`real_pooled.py`) | 100 unrelated EUR 1000 Genomes 30× CRAMs, chr22:40.00–40.15 Mb | 1000 Genomes 2022 phased genotypes |

**Mosaic SNVs.**

- Candidates are scored as MosaicForecast would see them in one sample (alt ≥ 3, 0.02 ≤ VAF < 0.4):
  - the 85 benchmark mosaics;
  - a weighted sample of the 25,958 other Strelka2 candidates in the benchmark regions;
  - a weighted sample of the 1.79 M germline hets, which become candidates when downsampling pushes
    their VAF under 0.4.
- That is 29,311 candidates, 0.29% of them mosaic. Precision is weighted by those sampling rates.
- Lower depths are made by dropping whole fragments from the 288× reads.

Weighted precision / recall (3 seeds):

| depth | all candidates | hard filters | phasing-label RF | refined RF (100 validated) | oracle RF |
|---|---|---|---|---|---|
| 50× | 0.001 / 1.00 | 0.001 / 0.86 | 0.006 / 0.89 | 0.40 / 0.59 | 0.45 / 0.89 |
| 100× | 0.001 / 1.00 | 0.002 / 0.95 | 0.005 / 0.93 | 0.71 / 0.58 | 0.73 / 0.95 |
| 200× | 0.002 / 1.00 | 0.02 / 0.95 | 0.005 / 1.00 | 0.45 / 0.89 | 0.68 / 0.97 |
| 288× (all reads) | 0.002 / 1.00 | 0.07 / 0.98 | 0.005 / 1.00 | 0.43 / 0.96 | 0.59 / 0.96 |

- **Phasing labels alone do not work on real data.**
  - At full depth, hap=3 holds 41 mosaics and 848 artifacts.
  - Part of this is mechanical: with only 2–3 phased alt reads, an artifact looks like hap=3 by
    construction.
  - Even with more than 10 phased alt reads, it is 14 mosaics vs 103 artifacts.
  - In the simulator, the phasing-label RF reached 0.42–0.66 precision. The simulated artifacts
    were too easy to phase away (as the simulated-data section already suspected).
  - What does hold: no mosaic was ever hap=2 or hap>3, so hap>3 reliably means "not mosaic".
- **A small validated set rescues it.** The refined RF uses 100 validated phasable sites, drawn
  by hap class (`validate="by_hap"`) so that rare hap=3 mosaics are included. It reaches
  0.4–0.7 precision, close to the oracle.
- The informative features are the genotype likelihood ratios (mosaic vs ref-hom, mosaic vs het)
  and the VAF.
- **Caveats.**
  - These candidates are harsher than MosaicForecast's: raw Strelka2 low-evidence calls, with no
    panel of normals or repeat filtering.
  - Each run has only 44–60 test positives.
  - One false germline het weighs about 900, so precision is noisy (0.71 at 100× against 0.45 at
    200× is within that noise).

**Low-pass CNV.**

- A `.crai` slice holds 10,000 reads, so the CRAM indexes alone give read counts in 500 kb bins,
  with no reads fetched (the goleft-indexcov idea). Binomial thinning turns them into 0.05–1×.
- Samples:
  - 100 carriers of rare large DEL/DUP;
  - 20 normal genomes;
  - a 20-person female panel of normals.
- The panel of normals also defines a data-driven blacklist. It keeps 5,283 of the 5,760
  autosomal bins.
- An event counts as found when same-direction calls cover at least half its usable bins.
  Reciprocal overlap is also stored (`found_reciprocal`). The callset splits whole-chromosome
  gains into fragments, so reciprocal overlap undercounts them.

87 rare events with at least 2 usable bins (28 of 0.5–1 Mb, 22 of 1–2 Mb, 24 of 2–5 Mb, 13 of
≥ 5 Mb). Share found by CBS (PELT is within a few points; HMM in brackets):

| true size | 0.05× | 0.1× | 0.25× | 1× |
|---|---|---|---|---|
| 0.5–1 Mb | 0.61 (0.50) | 0.75 (0.50) | 0.96 (0.61) | 0.96 (0.61) |
| 1–2 Mb | 0.95 (0.73) | 1.00 (0.95) | 1.00 (0.86) | 1.00 (0.95) |
| 2–5 Mb | 1.00 (0.96) | 1.00 (1.00) | 1.00 (1.00) | 0.96 (1.00) |
| ≥ 5 Mb | 1.00 (0.85) | 1.00 (0.77) | 1.00 (0.92) | 1.00 (0.85) |

| per normal genome | 0.05× | 0.1× | 0.25× | 1× |
|---|---|---|---|---|
| CBS calls not on any known CNV ≥ 100 kb | 0.05 | 0.05 | 0.35 | 0.55 |
| HMM calls not on any known CNV ≥ 100 kb | 0 | 0 | 0 | 0 |
| noise SD (log2, 500 kb bins) | 0.12 | 0.085 | 0.055 | 0.030 |

- **Events of 1 Mb and larger are found from 0.1×.** This matches the simulator.
  - 0.5–1 Mb events (1–2 usable bins) need about 0.25×.
  - The one 2–5 Mb miss at 1× is a 2.0 Mb deletion on chr7 (HG04054) that CBS covers only at 40%.
- **Reciprocal overlap undercounts.** Under it, the ≥ 2 Mb classes stall at 0.79–0.85. The
  missing events are whole-chromosome gains that the callset breaks into pieces: a chr12
  trisomy (63.5 Mb), and chr14 and chr15 gains. Their log2 shift is about +0.57 and the
  segmenters call the whole chromosome.
- **HMM is the conservative choice.** It makes no false calls on any normal genome at any
  coverage, but finds 50–61% of 0.5–1 Mb events where CBS/PELT find 61–96%.
- **False calls grow with coverage.** CBS and PELT reach about 0.5 per normal genome at 1×.
  Most of the extra calls sit on smaller or common CNVs (column `calls_on_smaller_or_common_cnv`).
  They are real biology below the truth threshold, not noise.
- **Sex chromosomes.** The panel of normals is female, so chrX dosage is read directly.
  - All 108 genomes whose chrX is normal in the 30× callset get the right dosage at every
    coverage, 0.05× included.
  - 11 female cell lines have lost most of one X (38–45 Mb of chrX deletion in the callset), and
    one has an extra X. Low-pass sees all 12.
  - These cell-line karyotype changes would look like sex errors if the pedigree sex were taken
    as truth.
- Only autosomal events are scored for sensitivity.

**Pooled carriers.**

- In-silico pools: each pool's alt reads are drawn from its members' real per-site alt fractions.
  That carries real allelic imbalance, mapping bias and sequencing errors.
- The "ideal" arm decodes the same sites and designs, with the fractions the genotypes imply.
- Sites: 2,933 SNVs in the window. 220 have 1–3 carriers among the 100 people (6 of the carriers
  are homozygous), and 200 null sites are carried only by other people.
- Per-person reads: 35× mean. Het alt fraction 0.495 (SD 0.092). Non-carrier alt rate 0.04%.

| 20 pools, 300× | ideal | real reads | real + 20% pipetting CV |
|---|---|---|---|
| NNLS exact | 0.95 | 0.84 | 0.78 |
| MLE exact | 1.00 | 0.92 | 0.92 |

- The exact-likelihood decoder keeps most of its simulated accuracy. With 40 pools at 1000×,
  single carriers are recovered exactly 93% of the time (ideal: 100%).
- **The remaining misses are truth/read disagreements, not decoder failures.** Of the 13 MLE
  failures at 40 pools and 1000×, every one is a site where the reads contradict the phased
  genotypes:
  - non-carriers with 67–173 alt reads;
  - "carriers" at 4–14% alt.

  Three of them cluster near 40.13 Mb.
- COMP (group testing) makes 0.44–0.61 false carriers per null site at 1000× with real reads,
  because real errors light up pools. DD and Lasso stay near 0.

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
```

## Reproducibility notes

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
