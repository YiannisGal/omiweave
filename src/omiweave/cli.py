"""Command-line interface.

  omiweave demo     <dir> [--which gut]         write a synthetic demo dataset
  omiweave validate <config.yaml>               check a project configuration
  omiweave build    <config.yaml> -o p.h5mu     import all layers into one MuData file
  omiweave analyse  <p.h5mu> -o results/        run every applicable analysis
  omiweave report   <p.h5mu> results/           write the HTML report
  omiweave run      <config.yaml> -o results/   build + analyse + report
  omiweave app                                  start the web app
"""
from __future__ import annotations

import logging
import os
import subprocess
import sys
import warnings

import typer

app = typer.Typer(add_completion=False, help="OmiWeave: multi-omics exploration and integration.")
warnings.filterwarnings("ignore")


def _version(value: bool):
    if value:
        from . import __version__
        typer.echo(f"omiweave {__version__}")
        raise typer.Exit()


@app.callback()
def main(version: bool = typer.Option(False, "--version", callback=_version, is_eager=True, help="Show version and exit.")):
    """OmiWeave: multi-omics exploration and integration."""


def _counts(idx) -> str:
    n = {k: sum(e["status"] == k for e in idx) for k in ["ok", "skipped", "failed"]}
    return f"{n['ok']} analyses ok, {n['skipped']} skipped (not applicable), {n['failed']} failed"


def _log(verbose: bool):
    logging.basicConfig(level=logging.INFO if verbose else logging.WARNING, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")


@app.command()
def demo(outdir: str = typer.Argument("omiweave_demo"),
         which: str = typer.Option("sediment", "--which", "-w", help="sediment (environmental gradient) or gut (case-control cohort with repeated visits)")):
    """Write a synthetic multi-omics demo dataset and its config."""
    from .demo import DEMOS, write_demo
    path = write_demo(outdir, which)
    typer.echo(f"{DEMOS[which][0]}\ndemo config: {path}\nnext: omiweave run {path} -o {os.path.join(outdir, 'results')} --offline")


@app.command()
def scan(folder: str = typer.Argument(..., help="results folder of an upstream pipeline (nf-core/ampliseq, "
                                                  "taxprofiler, mag, Emu, HUMAnN, or any folder of tables)"),
         samples: str = typer.Option(None, "--samples", "-s", help="sample table; with --write, a project file is written"),
         write: str = typer.Option(None, "--write", "-w", help="folder to write the project file omiweave.yaml into"),
         detect_all: bool = typer.Option(False, "--detect-all", help="also add every other table recognised by its "
                                                                     "content (off inside a pipeline's results)")):
    """List the layers OmiWeave finds in a pipeline results folder (and optionally write a project file)."""
    from .upstream import platform_hints, sample_table
    from .upstream import scan as do_scan
    from .wizard import layer_entry, make_config, save_config
    found, notes = do_scan(folder, detect_all=True if detect_all else None)
    notes += platform_hints(folder, found)
    if not found:
        typer.echo("No layers found.")
    for f in found:
        files = ", ".join(f"{k}={os.path.relpath(v if isinstance(v, str) else v[0], folder)}"
                          for k, v in f.files.items() if v)
        typer.echo(f"{f.name:<20} {f.label}  [{f.pipeline}]\n{'':<20} {files}" + (f"\n{'':<20} {f.note}" if f.note else ""))
    for n in notes:
        typer.echo(f"note: {n}")
    if write and not samples:
        table, source = sample_table(folder)
        if table is None:
            raise typer.BadParameter("no samplesheet found in the run folder: give the sample table with --samples")
        os.makedirs(write, exist_ok=True)
        samples = os.path.join(write, "samples.tsv")
        table.to_csv(samples, sep="\t", index=False)
        typer.echo(f"sample table from {source}: {samples} ({len(table)} samples; add your groups and measurements)")
    if write:
        from .wizard import column_roles, guess_id_column, read_table_preview
        layers = {f.name: layer_entry(f.dtype, f.files, options=f.options) for f in found}
        st = read_table_preview(samples)
        idc = guess_id_column(st)
        roles = column_roles(st, idc)            # ST-018 G20: groups and variables from the sample table
        root = os.path.abspath(folder)
        name = os.path.basename(os.path.dirname(root)) if os.path.basename(root) in {"results", "output", "outdir"} \
            else os.path.basename(root)
        cfg = make_config(name or "project", samples, idc, roles["groups"], roles["numeric"], layers,
                          {"permutations": 199}, base=write)
        if not roles["groups"]:
            typer.echo("note: no groups set: no column of the sample table has two or more categories with at least "
                       "two samples each. Add `groups:` by hand if you want group comparisons.")
        path = save_config(cfg, write)
        typer.echo(f"project file: {path}\nEdit groups, environment and marker/target, then: omiweave validate {path}")


@app.command()
def prepare(reads: str = typer.Argument(..., help="reads table: sample, data (amplicon|metagenome), platform, fastq_1 "
                                                  "[, fastq_2, run, group]"),
            outdir: str = typer.Option("omiweave_runs", "-o", "--outdir", help="one run folder per pipeline is written here"),
            samples: str = typer.Option(None, "--samples", "-s", help="sample table (first column = sample ID)"),
            databases: str = typer.Option(None, "--databases", help="nf-core/taxprofiler databases sheet "
                                                                    "(tool,db_name,db_params,db_path)"),
            taxonomy_dir: str = typer.Option(None, "--taxonomy-dir", help="NCBI taxdump folder: taxpasta tables get names and ranks"),
            primer_fwd: str = typer.Option(None, "--primer-fwd"), primer_rev: str = typer.Option(None, "--primer-rev"),
            skip_cutadapt: bool = typer.Option(False, "--skip-cutadapt", help="amplicon reads without primers"),
            amplicon_db: str = typer.Option(None, "--amplicon-db", help="ampliseq --dada_ref_taxonomy, e.g. silva or gtdb"),
            pipelines: str = typer.Option("ampliseq,taxprofiler,mag", "--pipelines"),
            sylph_taxonomy: str = typer.Option(None, "--sylph-taxonomy", help="taxprofiler --sylph_taxonomy, needed "
                                                                              "when the databases sheet has sylph")):
    """Write nf-core samplesheets, parameters and a run script per pipeline; each script runs the pipeline and
    imports its results into an OmiWeave project."""
    from .launch import ReadsError
    from .launch import prepare as do_prepare
    try:
        notes = do_prepare(reads, outdir, samples, databases, primer_fwd, primer_rev, skip_cutadapt, amplicon_db,
                           taxonomy_dir, [x.strip() for x in pipelines.split(",") if x.strip()], sylph_taxonomy)
    except ReadsError as e:
        raise typer.BadParameter(str(e))
    for n in notes:
        typer.echo(n)


def _prepare_opts(databases, taxonomy_dir, primer_fwd, primer_rev, skip_cutadapt, amplicon_db, pipelines,
                  sylph_taxonomy) -> dict:
    return dict(databases=databases, taxonomy_dir=taxonomy_dir, primer_fwd=primer_fwd, primer_rev=primer_rev,
                skip_cutadapt=skip_cutadapt, amplicon_db=amplicon_db, sylph_taxonomy=sylph_taxonomy,
                pipelines=[x.strip() for x in pipelines.split(",") if x.strip()])


@app.command()
def auto(reads: str = typer.Argument(..., help="reads table (as for omiweave prepare)"),
         samples: str = typer.Option(..., "--samples", "-s", help="sample table (first column = sample ID)"),
         outdir: str = typer.Option("omiweave_auto", "-o", "--outdir"),
         name: str = typer.Option(None, "--name", help="project name (default: the output folder name)"),
         profile: str = typer.Option(None, "--profile", help="Nextflow profile: docker (default), singularity, conda"),
         nf_config: str = typer.Option(None, "--nf-config", help="extra Nextflow config, e.g. CPU and memory limits"),
         parallel: bool = typer.Option(False, "--parallel", help="run the pipelines at the same time"),
         databases: str = typer.Option(None, "--databases"), taxonomy_dir: str = typer.Option(None, "--taxonomy-dir"),
         primer_fwd: str = typer.Option(None, "--primer-fwd"), primer_rev: str = typer.Option(None, "--primer-rev"),
         skip_cutadapt: bool = typer.Option(False, "--skip-cutadapt"), amplicon_db: str = typer.Option(None, "--amplicon-db"),
         pipelines: str = typer.Option("ampliseq,taxprofiler,mag", "--pipelines"),
         sylph_taxonomy: str = typer.Option(None, "--sylph-taxonomy")):
    """Unattended: reads → nf-core pipelines → one project → every analysis → HTML report. Progress and the
    outcome are in <outdir>/status.json and SUMMARY.md. Start it in tmux or with nohup on a server."""
    from .auto import auto as do_auto
    from .launch import ReadsError
    try:
        s = do_auto(reads, samples, outdir, name=name, profile=profile,
                    nextflow_args=["-c", os.path.abspath(nf_config)] if nf_config else [], parallel=parallel,
                    **_prepare_opts(databases, taxonomy_dir, primer_fwd, primer_rev, skip_cutadapt, amplicon_db,
                                    pipelines, sylph_taxonomy))
    except ReadsError as e:
        raise typer.BadParameter(str(e))
    typer.echo(open(os.path.join(outdir, "SUMMARY.md"), encoding="utf-8").read())
    raise typer.Exit(0 if s["ok"] else 1)


@app.command()
def watch(inbox: str = typer.Argument(..., help="folder where new FASTQ files (or a reads.tsv) arrive"),
          samples: str = typer.Option(..., "--samples", "-s", help="sample table; samples not in it yet wait"),
          outdir: str = typer.Option("omiweave_auto", "-o", "--outdir"),
          data: str = typer.Option("metagenome", "--data", help="amplicon or metagenome (without a reads.tsv)"),
          platform: str = typer.Option("illumina", "--platform", help="platform of the reads (without a reads.tsv)"),
          settle: float = typer.Option(10, "--settle", help="minutes without changes before a run starts"),
          interval: float = typer.Option(5, "--interval", help="minutes between checks"),
          once: bool = typer.Option(False, "--once", help="check once and exit (for cron or a systemd timer)"),
          profile: str = typer.Option(None, "--profile"), nf_config: str = typer.Option(None, "--nf-config"),
          databases: str = typer.Option(None, "--databases"), taxonomy_dir: str = typer.Option(None, "--taxonomy-dir"),
          primer_fwd: str = typer.Option(None, "--primer-fwd"), primer_rev: str = typer.Option(None, "--primer-rev"),
          skip_cutadapt: bool = typer.Option(False, "--skip-cutadapt"), amplicon_db: str = typer.Option(None, "--amplicon-db"),
          pipelines: str = typer.Option("ampliseq,taxprofiler,mag", "--pipelines"),
          sylph_taxonomy: str = typer.Option(None, "--sylph-taxonomy")):
    """Watch a folder: when new reads have arrived and nothing changed for --settle minutes (or a file named READY
    appears), run `omiweave auto` on all reads there. Work already done is reused (Nextflow -resume)."""
    from .auto import watch as do_watch
    last = do_watch(inbox, samples, outdir, data=data, platform=platform, settle_minutes=settle, interval_minutes=interval,
             once=once, profile=profile, nextflow_args=["-c", os.path.abspath(nf_config)] if nf_config else [],
             log=typer.echo, **_prepare_opts(databases, taxonomy_dir, primer_fwd, primer_rev, skip_cutadapt,
                                             amplicon_db, pipelines, sylph_taxonomy))
    if once and last is not None and not last["ok"]:
        raise typer.Exit(1)                     # cron/systemd see a failed run (ST-028 W3)


@app.command()
def status(outdir: str = typer.Argument(..., help="output folder of omiweave auto or watch")):
    """How far an unattended run has got: one line per pipeline, then the analyses."""
    from .auto import progress
    p = progress(outdir)
    if p is None:
        raise typer.BadParameter(f"no status.json in {outdir}")
    typer.echo(f"{p['phase']}: {p['overall']:.0%} overall (started {p['started']})")
    for r in p["runs"]:
        typer.echo(f"  {r['name']:<20} {r['state']:<8} {r['done']}/{r['started']} tasks"
                   + (f"  now: {r['current'][:60]}" if r["state"] == "running" and r["current"] else ""))
    a = p["analyses"]
    typer.echo(f"  {'analyses':<20} " + (f"{a['counts']['ok']} done, {a['counts']['skipped']} not applicable, "
                                         f"{a['counts']['failed']} failed" if a["counts"] else f"{a['fraction']:.0%} {a['step']}"))


@app.command()
def setup(install: str = typer.Option(None, "--install", help="comma-separated: nextflow, conda, pipelines, kraken2, "
                                                              "taxdump, or 'needed' for everything missing")):
    """Check what running the pipelines needs on this computer, and install it into ~/.omiweave (no admin rights)."""
    from . import tools
    rows = tools.check_all()
    for r in rows:
        mark = "ok " if r["ok"] else ("-- " if (r["group"] and any(x["ok"] for x in rows if x["group"] == r["group"]))
                                      or not r["required"] else "NO ")
        typer.echo(f"{mark} {r['label']:<42} {r['detail'][:70]}")
    typer.echo("ready to run the pipelines" if tools.ready(rows) else "not ready: run `omiweave setup --install needed`")
    if install:
        keys = tools.needed(rows) if install == "needed" else [k.strip() for k in install.split(",") if k.strip()]
        for k in keys:
            typer.echo(f"installing {k} (log: {tools._log(k)})")
            code = tools.install(k, background=False)
            ok, detail = {i.key: i for i in tools.items()}[k].check()
            typer.echo((f"done: {k} ({detail})" if code == 0 and ok else
                        f"FAILED: {k} (exit {code}; {detail}); last lines of the log:\n{tools.log_tail(k)}"))


@app.command("protein-db")
def protein_db(outdir: str = typer.Option(..., "-o", "--outdir", help="folder for the databases"),
               mag: str = typer.Option(None, "--mag", help="nf-core/mag results folder: proteins per sample"),
               source: str = typer.Option("assembly", "--source", help="assembly (all contigs; recommended) or bins "
                                                                       "(MAGs only; each protein linked to its MAG)"),
               fasta: list[str] = typer.Option(None, "--fasta", help="your own protein FASTA, added to every sample"),
               uniprot: list[str] = typer.Option(None, "--uniprot", help="UniProt proteome ID (UP…) or query, added to "
                                                                         "every sample"),
               contaminants: str = typer.Option("crap", "--contaminants", help="crap (download), a FASTA path, or none"),
               samples: str = typer.Option(None, "--samples", help="comma-separated: only these samples")):
    """Build metaproteome search databases: one per sample (its own assembly or MAG proteins, plus shared proteomes
    and contaminants) and one pooled, with a protein → sample/MAG map."""
    from .protdb import build, warnings_for
    cont: bool | str = {"crap": True, "none": False}.get(contaminants, contaminants)
    try:
        summ = build(outdir, mag_results=mag, mag_source=source, shared=list(fasta or []), uniprot=list(uniprot or []),
                     contaminants=cont, samples=[x.strip() for x in samples.split(",")] if samples else None)
    except (ValueError, RuntimeError) as e:
        raise typer.BadParameter(str(e))
    typer.echo(summ.to_string(index=False))
    for w in warnings_for(summ):
        typer.echo(f"warning: {w}")
    typer.echo(f"Databases in {outdir}: <sample>.fasta per sample, all_samples.fasta pooled, protein_map.tsv. "
               "Decoys are added by the search engine (quantms: --add_decoys).")


@app.command()
def validate(config: str):
    """Check a configuration; exit code 1 on errors."""
    from .config import load_config, validate_config
    errors, warns = validate_config(load_config(config))
    for w in warns:
        typer.echo(f"WARNING  {w}")
    for e in errors:
        typer.echo(f"ERROR    {e}")
    if errors:
        raise typer.Exit(1)
    typer.echo("configuration OK")


@app.command()
def build(config: str, output: str = typer.Option("project.h5mu", "-o", "--output"), verbose: bool = True):
    """Import every layer into one MuData (.h5mu) file."""
    _log(verbose)
    from .config import load_config
    from .model import build_project, save_project
    m = build_project(load_config(config))
    for line in m.uns["omiweave"]["build_log"]:
        typer.echo(f"  {line}")
    save_project(m, output)
    typer.echo(f"project written: {output}")


@app.command()
def analyse(project: str, outdir: str = typer.Option("results", "-o", "--outdir"),
            only: str = typer.Option("", help="comma-separated analysis names to run"), verbose: bool = True):
    """Run every applicable analysis and write tables + figures."""
    _log(verbose)
    from .model import load_project
    from .pipeline import run_all
    idx = run_all(load_project(project), outdir, only=[x for x in only.split(",") if x] or None)
    typer.echo(f"{_counts(idx)} -> {outdir}/run_summary.tsv")


@app.command()
def report(project: str, outdir: str = typer.Argument("results"), offline: bool = typer.Option(False, help="embed plotly.js (works without internet)")):
    """Write the interactive HTML report for a results directory."""
    from .model import load_project
    from .report import build_report
    typer.echo(f"report: {build_report(load_project(project), outdir, offline=offline)}")


@app.command()
def run(config: str, outdir: str = typer.Option("results", "-o", "--outdir"), offline: bool = False, verbose: bool = True):
    """Build, analyse and report in one step."""
    _log(verbose)
    from .config import load_config
    from .model import build_project, save_project
    from .pipeline import run_all
    from .report import build_report
    os.makedirs(outdir, exist_ok=True)
    m = build_project(load_config(config))
    if verbose:
        for line in m.uns["omiweave"]["build_log"]:
            typer.echo(f"build: {line}")
    save_project(m, os.path.join(outdir, "project.h5mu"))
    idx = run_all(m, outdir)
    path = build_report(m, outdir, offline=offline)
    typer.echo(f"{_counts(idx)}; report: {path}")


@app.command(name="app")
def web_app(results: str = typer.Argument(None, help="Results folder of omiweave run (or a project.h5mu) to open directly"),
            port: int = typer.Option(8501, help="Port"),
            host: str = typer.Option("127.0.0.1", help="Address to listen on. The default accepts only connections from "
                                                       "this computer (use an SSH tunnel from elsewhere); 0.0.0.0 opens "
                                                       "the app to the network without a login.")):
    """Start the web app; optionally open a results folder straight away."""
    from .app import ui
    script = os.path.join(os.path.dirname(__file__), "app", "streamlit_app.py")
    flags = ["--server.port", str(port), "--server.address", host, "--server.headless", "true",
             "--browser.gatherUsageStats", "false", "--server.enableStaticServing", "true",
             "--client.toolbarMode", "minimal", "--theme.base", "light", "--theme.primaryColor", ui.LAGOON,
             "--theme.backgroundColor", ui.PAPER, "--theme.secondaryBackgroundColor", ui.PANEL, "--theme.textColor", ui.INK]
    env = dict(os.environ)
    if results:
        env["OMIWEAVE_OPEN"] = os.path.abspath(os.path.expanduser(results))
    typer.echo(f"OmiWeave app on http://{'localhost' if host in {'127.0.0.1', 'localhost'} else host}:{port}  (Ctrl-C to stop)")
    subprocess.run([sys.executable, "-m", "streamlit", "run", script, *flags], check=False, env=env)


if __name__ == "__main__":
    app()
