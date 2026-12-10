"""ngx command line.

    ngx convert                              export datasets/*.rds (needs R)
    ngx datasets                             list available datasets
    ngx methods                              list deconvolution methods
    ngx run configs/bulk_dssc.yaml           run a YAML-configured pipeline
    ngx bench bulk [--quick]                 every method on every task
    ngx bench challenges [--only c1,c3] [--quick]
"""
from __future__ import annotations

import json
import subprocess
import warnings
from pathlib import Path

import typer

from ngx import paths

app = typer.Typer(add_completion=False, help="Deconvolution-first genomics pipeline")
bench = typer.Typer(help="Benchmarks")
app.add_typer(bench, name="bench")


@app.command()
def convert(datasets: Path = paths.ROOT / "datasets", out: Path = paths.RDS):
    """Export the DSSC .rds files with scripts/convert_rds.R."""
    subprocess.run(["Rscript", str(paths.ROOT / "scripts" / "convert_rds.R"), str(datasets), str(out)],
                   check=True)


@app.command()
def datasets():
    from ngx.io.rds_export import list_datasets
    typer.echo(json.dumps(list_datasets(), indent=2))


@app.command()
def methods():
    from ngx.deconv.registry import list_methods
    for k, v in list_methods().items():
        typer.echo(f"{k:14s} {v}")


@app.command()
def run(config: Path, out: Path = typer.Option(None, help="output directory")):
    """Run a pipeline described by a YAML config."""
    from ngx.pipeline.runner import run_config
    warnings.filterwarnings("ignore")
    d = run_config(config, out)
    typer.echo(f"results in {d}")


@app.command("tasks")
def list_tasks(quick: bool = False):
    """List benchmark tasks as '<slug>\\t<task id>' (slugs are workflow wildcards)."""
    from ngx.tasks import spec_id, specs_by_slug
    for slug, spec in specs_by_slug(quick).items():
        typer.echo(f"{slug}\t{spec_id(spec)}")


@bench.command("bulk")
def bench_bulk(quick: bool = False, methods: str = typer.Option(None, help="comma-separated"),
               max_samples: int = 300,
               task: str = typer.Option(None, help="comma-separated task slugs (see `ngx tasks`)"),
               out: Path = typer.Option(None, help="output TSV (default runs/bench/bulk[_quick].tsv)")):
    from ngx import tasks
    from ngx.bench import DEFAULT_METHODS, run_bulk
    warnings.filterwarnings("ignore")
    ms = methods.split(",") if methods else DEFAULT_METHODS
    by_slug = tasks.specs_by_slug(quick)
    if task:
        unknown = [t for t in task.split(",") if t not in by_slug]
        if unknown:
            raise typer.BadParameter(f"unknown task(s) {unknown}; see `ngx tasks`", param_hint="--task")
        specs = [by_slug[t] for t in task.split(",")]
    else:
        specs = list(by_slug.values())
    df = run_bulk(specs, ms, max_samples=max_samples)
    f = out or paths.RUNS / "bench" / ("bulk_quick.tsv" if quick else "bulk.tsv")
    f.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(f, sep="\t", index=False)
    typer.echo(f"wrote {f}")


results = typer.Typer(help="Benchmark results database and report")
app.add_typer(results, name="results")


@results.command("load")
def results_load(tables: list[Path], db: Path = typer.Option(..., help="SQLite file"),
                 run_id: str = typer.Option(..., help="name for this run; replaces an existing one"),
                 merged: Path = typer.Option(None, help="also write the merged table here")):
    """Merge per-task benchmark TSVs and load them into SQLite."""
    from ngx import results as R
    df = R.read_tables(tables)
    if merged:
        merged.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(merged, sep="\t", index=False)
    db.parent.mkdir(parents=True, exist_ok=True)
    n = R.load(df, db, run_id, source=",".join(str(t) for t in tables))
    typer.echo(f"loaded {n} rows as run '{run_id}' into {db}")


@results.command("leaderboard")
def results_leaderboard(db: Path, metric: str = "P_pcc", run_id: str = typer.Option(None)):
    from ngx import results as R
    typer.echo(R.leaderboard(db, metric, run_id).to_string(index=False, float_format="%.3f"))


@results.command("report")
def results_report(db: Path, out: Path, run_id: str = typer.Option(None)):
    """Write a static HTML results page."""
    from ngx.report import build
    typer.echo(f"wrote {build(db, out, run_id)}")


@bench.command("challenges")
def bench_challenges(only: str = typer.Option(None, help="e.g. c1,c3"), quick: bool = False):
    from ngx.challenges.suite import run_suite
    warnings.filterwarnings("ignore")
    keys = only.split(",") if only else None
    d = run_suite(keys, quick=quick)
    typer.echo(f"report: {d / 'report.md'}")



@bench.command("applications")
def bench_applications(only: str = typer.Option(None, help="comma-separated: immune_profile,"
                                                           "high_res_panel,deconfounded_de,cohort_scaling")):
    """Compute the application views into runs/applications/<name>.json."""
    from ngx.applications import run_all
    warnings.filterwarnings("ignore")
    run_all(only.split(",") if only else None, log=typer.echo)


@bench.command("dna")
def bench_dna(only: str = typer.Option(None, help="comma-separated: pooled,cnv,mosaic"),
              quick: bool = False):
    """Phase 2 DNA benchmarks -> runs/dna/<name>.json, then print the headline tables."""
    from ngx.dna.bench import run_all, summary_tables
    warnings.filterwarnings("ignore")
    d = run_all(only.split(",") if only else None, quick=quick, log=typer.echo)
    for name, tab in summary_tables(d).items():
        typer.echo(f"\n== {name}\n{tab.to_string()}")


@bench.command("dna-real")
def bench_dna_real(only: str = typer.Option(None, help="comma-separated: real_pooled,real_cnv,real_mosaic"),
                   quick: bool = False):
    """Validate the DNA modules on public data (GIAB, 1000 Genomes) -> runs/dna/real_*.json.
    Downloads index files and read slices on first use (see README: Phase 2 on real data)."""
    from ngx.dna.bench import REAL, run_all
    warnings.filterwarnings("ignore")
    run_all(only.split(",") if only else REAL, quick=quick, log=typer.echo)


if __name__ == "__main__":
    app()
