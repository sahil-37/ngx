# DNA modules: pooled carriers, low-pass CNV and mosaic SNVs

[← README](../README.md)

- [On simulated data](#on-simulated-data)
- [On real data](#on-real-data)

## On simulated data

`ngx bench dna` runs three benchmarks in about 7 minutes. Each one uses a simulator that knows the
truth (`src/ngx/dna/`), and each is shown on the **DNA** page. The second half of this page checks all
three against real public sequencing data.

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

## On real data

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
