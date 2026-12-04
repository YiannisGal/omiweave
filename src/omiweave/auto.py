"""Unattended runs (D-044): reads → nf-core pipelines → one project → every analysis → report, and a watched folder
that repeats this when new reads arrive.

`auto(reads, samples, outdir, ...)`
    1. `launch.prepare` writes the run folders (D-038) into <outdir>/runs/.
    2. each run.sh is executed (Nextflow `-resume`, so finished work is reused); its log goes to the run folder.
    3. every run that finished is scanned (D-033–D-043); the layers of all runs go into ONE project file
       (<outdir>/project/omiweave.yaml) with the user's sample table.
    4. the project is built, every analysis is run and the HTML report is written (<outdir>/project/results/).
    5. <outdir>/status.json and <outdir>/SUMMARY.md say what ran, what failed and where everything is.
    A failed pipeline does not stop the others; the project is built from the runs that finished.

`watch(inbox, samples, outdir, ...)`
    Polls <inbox> for FASTQ files (or a reads table). When files were added or changed and nothing has changed for
    `settle` minutes (or a file named READY exists), it runs `auto` on all reads in the inbox. Nextflow's resume
    re-uses the work for reads already processed. State: <outdir>/watch_state.json. `once=True` checks one time
    (for cron or a systemd timer).
"""
from __future__ import annotations

import datetime as _dt
import glob
import json
import os
import subprocess
import time
from typing import Callable

import pandas as pd

from . import launch

READS_EXT = (".fastq.gz", ".fq.gz")


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def run_script(run_dir: str, extra_args: list[str], profile: str | None, log: str) -> int:
    """Run <run_dir>/run.sh with bash; stdout and stderr go to `log`. Returns the exit code."""
    from .tools import env as tool_env
    env = tool_env()                  # OmiWeave's own Nextflow / Conda first on PATH (D-045)
    if profile:
        env["PROFILE"] = profile
    with open(log, "w", encoding="utf-8") as fh:
        return subprocess.call(["bash", os.path.join(run_dir, "run.sh"), *extra_args], cwd=run_dir, env=env,
                               stdout=fh, stderr=subprocess.STDOUT)


def project_from_results(results: dict[str, str], samples: str, outdir: str, name: str) -> tuple[str, list[str]]:
    """One project file from several results folders ({run name: results folder}). Layer names that repeat across
    runs get the run name in front. Returns (path of omiweave.yaml, notes)."""
    from .upstream import platform_hints, scan
    from .wizard import column_roles, guess_id_column, layer_entry, make_config, read_table_preview, save_config
    layers, notes = {}, []
    for run, folder in results.items():
        found, n = scan(folder)
        notes += [f"{run}: {x}" for x in n + platform_hints(folder, found)]
        if not found:
            notes.append(f"{run}: no layers found in {folder}")
        for f in found:
            key = f.name if f.name not in layers else f"{run}_{f.name}"
            layers[key] = layer_entry(f.dtype, f.files, options=f.options)
    if not layers:
        raise RuntimeError("no layers found in any finished run")
    st = read_table_preview(samples)
    idc = guess_id_column(st)
    roles = column_roles(st, idc)
    if not roles["groups"]:
        notes.append("no groups set: no column of the sample table has two or more categories with at least two "
                     "samples each; group comparisons are skipped")
    os.makedirs(outdir, exist_ok=True)
    cfg = make_config(name, samples, idc, roles["groups"], roles["numeric"], layers, {"permutations": 199},
                      base=outdir)
    return save_config(cfg, outdir), notes


def auto(reads: str, samples: str, outdir: str, *, name: str | None = None, profile: str | None = None,
         nextflow_args: list[str] | None = None, parallel: bool = False, offline: bool = True,
         execute: Callable[[str, list[str], str | None, str], int] | None = None,
         **prepare_options) -> dict:
    """Reads → pipelines → one project → all analyses → report. Returns the status (also in <outdir>/status.json).
    `prepare_options` go to launch.prepare (databases, primer_fwd, primer_rev, skip_cutadapt, amplicon_db,
    taxonomy_dir, pipelines, sylph_taxonomy). `execute` replaces running run.sh (tests)."""
    from .wizard import run_project
    execute = execute or run_script
    outdir = os.path.abspath(outdir)
    runs_dir = os.path.join(outdir, "runs")
    status = {"started": _now(), "reads": os.path.abspath(reads), "samples": os.path.abspath(samples),
              "runs": {}, "project": None, "analyses": None, "finished": None, "ok": False, "notes": []}

    def save():
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir, "status.json"), "w", encoding="utf-8") as fh:
            json.dump(status, fh, indent=1)
        _summary(outdir, status)

    status["notes"] += launch.prepare(reads, runs_dir, samples, **prepare_options)
    run_dirs = sorted(d for d in glob.glob(os.path.join(runs_dir, "*")) if os.path.isfile(os.path.join(d, "run.sh")))
    for d in run_dirs:
        status["runs"][os.path.basename(d)] = {"state": "waiting", "log": os.path.join(d, "pipeline.log")}
    save()

    def one(d):
        r = status["runs"][os.path.basename(d)]
        r.update(state="running", started=_now())
        save()
        code = execute(d, list(nextflow_args or []), profile, r["log"])
        ok = code == 0 and os.path.isdir(os.path.join(d, "results"))
        r.update(state="done" if ok else "failed", exit_code=code, finished=_now())
        save()

    if parallel and len(run_dirs) > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(len(run_dirs)) as pool:
            list(pool.map(one, run_dirs))
    else:
        for d in run_dirs:
            one(d)

    done = {k: os.path.join(runs_dir, k, "results") for k, v in status["runs"].items() if v["state"] == "done"}
    if "mag" in done:                 # metaproteome search databases from each sample's assembly (D-047)
        from .protdb import build, warnings_for
        try:
            known = list(pd.read_csv(samples, sep="," if samples.endswith(".csv") else "\t", dtype=str).iloc[:, 0])
            from .protdb import mag_proteins
            have = set(mag_proteins(done["mag"], "assembly"))
            summ = build(os.path.join(outdir, "protein_db"), mag_results=done["mag"], mag_source="assembly",
                         samples=sorted(have & set(known)) or None)
            status["protein_db"] = os.path.join(outdir, "protein_db")
            status["notes"].append(f"metaproteome search databases: {len(summ) - 1} samples in {status['protein_db']}")
            status["notes"] += warnings_for(summ)
        except (ValueError, RuntimeError, OSError) as exc:
            status["notes"].append(f"metaproteome search databases not built: {exc}")
        save()
    if not done:
        status.update(finished=_now(), notes=status["notes"] + ["no pipeline finished: no project built"])
        save()
        return status
    try:
        proj = os.path.join(outdir, "project")
        path, notes = project_from_results(done, samples, proj, name or os.path.basename(outdir))
        status["notes"] += notes
        status["project"] = path
        save()
        status["phase"] = "analyses"

        def analysis_progress(i, n, label):
            status["analysis_progress"] = [i, n, label]
            save()
        idx = run_project(path, os.path.join(proj, "results"), progress=analysis_progress, offline=offline)
        status["layers"] = _layer_lines(path, os.path.join(proj, "results"))
        counts = pd.Series([e.get("status") for e in idx]).value_counts().to_dict()
        status["analyses"] = {k: int(counts.get(k, 0)) for k in ["ok", "skipped", "failed"]}
        status["results"] = os.path.join(proj, "results")
        status["ok"] = all(v["state"] == "done" for v in status["runs"].values()) and status["analyses"]["failed"] == 0
    except Exception as exc:  # noqa: BLE001 - recorded for the person who reads status.json later
        status["notes"].append(f"project step stopped: {type(exc).__name__}: {exc}")
    status["finished"] = _now()
    status["phase"] = "finished"
    save()
    return status


def _pipeline_tasks(run_dir: str) -> tuple[int, int, str]:
    """(tasks finished, tasks started, last process) of the latest Nextflow run in run_dir, from its plain log
    (`Submitted process >` lines) and trace file (COMPLETED / CACHED rows). Nextflow adds tasks as it goes, so the
    number started grows during a run."""
    import re
    hashes, last = set(), ""
    log = os.path.join(run_dir, "pipeline.log")
    if os.path.exists(log):
        with open(log, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                # Nextflow ≥ 26 with -ansi-log false: "[PROCESS 5e/c6c2ad] NFCORE_…:STEP (sample)" (ST-028 A2, ST-029 G2);
                # older releases: "[5e/c6c2ad] Submitted process > NFCORE_…" / "Cached process >"
                m = re.match(r"^\[(?:PROCESS )?([0-9a-f]{2}/[0-9a-f]{6})\] (?:(?:Submitted|Cached) process > )?(\S.*)$",
                             ln.rstrip())
                if m:
                    hashes.add(m.group(1))
                    last = m.group(2)
    done = 0
    traces = sorted(glob.glob(os.path.join(run_dir, "trace_*.txt")))
    if traces:
        try:
            t = pd.read_csv(traces[-1], sep="\t", usecols=["status"])
            done = int(t["status"].notna().sum())     # finished tasks: completed, cached, or failed (retried/ignored)
        except (ValueError, OSError, pd.errors.EmptyDataError):
            pass
    return done, max(len(hashes), done), last


def progress(outdir: str) -> dict | None:
    """Progress of an `auto` run, for the app and `omiweave status`: overall fraction, one entry per pipeline
    (state, tasks finished/started, current process) and the analyses. None if outdir has no status.json."""
    path = os.path.join(outdir, "status.json")
    if not os.path.exists(path):
        return None
    try:
        s = json.load(open(path, encoding="utf-8"))
    except (OSError, ValueError):                 # being rewritten this moment
        return None
    runs = []
    for name, r in s.get("runs", {}).items():
        done, started, last = _pipeline_tasks(os.path.join(outdir, "runs", name))
        frac = 1.0 if r["state"] in {"done", "failed"} else (done / started if started else 0.0)
        runs.append({"name": name, "state": r["state"], "done": done, "started": started, "current": last,
                     "fraction": frac, "log": r.get("log")})
    i, n, label = (s.get("analysis_progress") or [0, 0, ""])
    a_frac = 1.0 if s.get("analyses") else (i / n if n else 0.0)
    # weights: each pipeline 1, building + analysing the project 1
    parts = [r["fraction"] for r in runs] + [a_frac]
    return {"phase": s.get("phase") or ("finished" if s.get("finished") else "pipelines"), "overall": sum(parts) / len(parts),
            "runs": runs, "analyses": {"fraction": a_frac, "step": label, "counts": s.get("analyses")},
            "finished": s.get("finished"), "ok": s.get("ok"), "results": s.get("results"),
            "notes": s.get("notes", []), "started": s.get("started")}


def start_background(args: list[str], outdir: str) -> int:
    """Start `omiweave auto <args>` as a separate process that keeps running when the app or browser is closed.
    Its console output goes to <outdir>/auto.log. Returns the process id."""
    import sys
    os.makedirs(outdir, exist_ok=True)
    log = open(os.path.join(outdir, "auto.log"), "a", encoding="utf-8")
    kw = {"start_new_session": True} if os.name != "nt" else {"creationflags": 0x00000200}  # new process group
    from .tools import env as tool_env
    p = subprocess.Popen([sys.executable, "-m", "omiweave.cli", "auto", *args, "-o", outdir], stdout=log,
                         stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=tool_env(), **kw)
    with open(os.path.join(outdir, "auto.pid"), "w") as fh:
        fh.write(str(p.pid))
    return p.pid


def _layer_lines(config_path: str, results: str) -> dict[str, str]:
    """{layer: 'samples × features' or why it is not in the project} (ST-028 A4)."""
    from .config import load_config
    out = {}
    try:
        import mudata
        h5 = glob.glob(os.path.join(results, "*.h5mu"))
        m = mudata.read_h5mu(h5[0]) if h5 else None
        for lay in load_config(config_path).layers:
            if m is not None and lay.name in m.mod:
                out[lay.name] = f"{m.mod[lay.name].n_obs} samples × {m.mod[lay.name].n_vars} features"
            else:
                out[lay.name] = "not in the project (empty: no classified reads or no data; see the build log)"
    except Exception as exc:  # noqa: BLE001 - the summary must not fail the run
        out["(layers)"] = f"could not be listed: {exc}"
    return out


def _summary(outdir: str, s: dict) -> None:
    lines = [f"# OmiWeave unattended run — {'finished' if s.get('finished') else 'in progress'}", "",
             f"Started {s['started']}" + (f", finished {s['finished']}" if s.get("finished") else "") + ".", "",
             "| Pipeline run | State | Log |", "| --- | --- | --- |"]
    for k, v in s["runs"].items():
        lines.append(f"| {k} | {v['state']}" + (f" (exit {v['exit_code']})" if v.get("exit_code") else "")
                     + f" | {v['log']} |")
    if s.get("analyses"):
        a = s["analyses"]
        lines += ["", f"Analyses: {a['ok']} done, {a['skipped']} not applicable, {a['failed']} failed.",
                  f"Report: {os.path.join(s['results'], 'omiweave_report.html')}",
                  f"Open in the app: omiweave app {s['results']}"]
    if s.get("layers"):
        lines += ["", "## Layers", ""] + [f"- {k}: {v}" for k, v in s["layers"].items()]
    if s.get("notes"):
        lines += ["", "## Notes", ""] + [f"- {n}" for n in s["notes"]]
    with open(os.path.join(outdir, "SUMMARY.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# ------------------------------------------------------------------------------------------------ watch
def _snapshot(inbox: str) -> dict[str, list]:
    out = {}
    for root, _, files in os.walk(inbox):
        for f in files:
            if f.endswith(READS_EXT) or f in {"reads.tsv", "reads.csv", "READY"}:
                p = os.path.join(root, f)
                st = os.stat(p)
                out[os.path.relpath(p, inbox)] = [st.st_size, int(st.st_mtime)]
    return out


def inbox_reads(inbox: str, data: str, platform: str, outdir: str) -> str:
    """The reads table for the inbox: <inbox>/reads.tsv if present, else one built from the FASTQ files
    (`launch.reads_from_folder`, every subfolder too)."""
    for n in ("reads.tsv", "reads.csv"):
        if os.path.isfile(os.path.join(inbox, n)):
            return os.path.join(inbox, n)
    folders = sorted({os.path.dirname(os.path.join(inbox, p)) for p in _snapshot(inbox) if p.endswith(READS_EXT)})
    t = pd.concat([launch.reads_from_folder(f, data, platform) for f in folders], ignore_index=True) \
        if folders else pd.DataFrame()
    path = os.path.join(outdir, "reads_from_inbox.tsv")
    os.makedirs(outdir, exist_ok=True)
    t.to_csv(path, sep="\t", index=False)
    return path


def watch(inbox: str, samples: str, outdir: str, *, data: str = "metagenome", platform: str = "illumina",
          settle_minutes: float = 10, interval_minutes: float = 5, once: bool = False,
          log: Callable[[str], None] = print, **auto_options) -> dict | None:
    """Run `auto` on everything in `inbox` whenever it changed and then stayed unchanged for `settle_minutes`, or a
    file named READY appears (READY always starts a run). Files count as processed only after a run in which every
    pipeline finished, and only for samples that were in the sample table; editing the sample table counts as a change,
    so a sample added later is run then (ST-028 W2, W4). A failed run is retried when files or the sample table change,
    or with READY. Returns the last status (once=True: None if nothing ran)."""
    inbox, samples, outdir = (os.path.abspath(os.path.expanduser(x)) for x in (inbox, samples, outdir))  # ST-028 W1
    state_path = os.path.join(outdir, "watch_state.json")
    os.makedirs(outdir, exist_ok=True)
    state = json.load(open(state_path, encoding="utf-8")) if os.path.exists(state_path) else {"processed": {}, "seen": {}}
    last = None
    while True:
        snap = _snapshot(inbox)
        st_mtime = int(os.path.getmtime(samples)) if os.path.exists(samples) else 0
        seen = {"files": snap, "samples_mtime": st_mtime}
        if seen != state.get("seen"):
            state["seen"], state["changed_at"] = seen, time.time()
        quiet = time.time() - state.get("changed_at", 0) >= settle_minutes * 60
        waiting = set(state.get("left_out") or [])          # files of samples not in the table yet are not "new"
        new = {k: v for k, v in snap.items()
               if state["processed"].get(k) != v and k != "READY" and not _sample_of(k, waiting)}
        table_changed = st_mtime != state.get("samples_mtime_run")
        after_failure = state.get("failed_seen") == seen       # unchanged since a failed run: wait for a change/READY
        ready = "READY" in snap
        if ready or (quiet and not after_failure and (new or (table_changed and state.get("left_out")))):
            why = [f"{len(new)} new or changed file(s) in {inbox}"] if new else []
            if table_changed and state.get("left_out"):
                why.append(f"sample table changed (waiting for {', '.join(state['left_out'])})")   # ST-032 N3
            if ready:
                why.append("READY")
            log(f"{_now()} {'; '.join(why) or 'run'}: running")
            reads = inbox_reads(inbox, data, platform, outdir)
            reads, used, left_out = _known_samples(reads, samples, outdir, log)
            state["samples_mtime_run"] = st_mtime
            state["left_out"] = left_out
            if reads:
                last = auto(reads, samples, outdir, **auto_options)
                ok = all(r["state"] == "done" for r in last["runs"].values())
                log(f"{_now()} run {'finished' if last['ok'] else 'finished with problems'}: "
                    f"{os.path.join(outdir, 'SUMMARY.md')}")
                if ok:                                  # only now are these files done (W2)
                    state["processed"] = {k: v for k, v in snap.items() if k != "READY" and _sample_of(k, used)}
                    state["failed_seen"] = None
                else:
                    state["failed_seen"] = seen
                    log(f"{_now()} not every pipeline finished: the run is repeated when files or the sample table "
                        "change, or when a file named READY is put in the inbox")
            if ready:
                try:
                    os.remove(os.path.join(inbox, "READY"))
                except OSError:
                    pass
        elif new and not after_failure:
            log(f"{_now()} {len(new)} new file(s); waiting until nothing changes for {settle_minutes:g} min "
                "(or a READY file appears)")
        else:
            log(f"{_now()} nothing new" + (" since the failed run (put a file named READY in the inbox to repeat it)"
                                           if after_failure else "") + (f"; waiting for {', '.join(state['left_out'])} in the sample table"
                                           if state.get("left_out") else ""))   # W5
        with open(state_path, "w", encoding="utf-8") as fh:
            json.dump(state, fh, indent=1)
        if once:
            return last
        time.sleep(interval_minutes * 60)


def _sample_of(relpath: str, used: set[str]) -> bool:
    """True if this inbox file belongs to a sample that was run (file names start with the sample ID)."""
    base = os.path.basename(relpath)
    return any(base == s or base.startswith(s + "_") or base.startswith(s + ".") for s in used)


def _known_samples(reads: str, samples: str, outdir: str, log) -> tuple[str | None, set[str], list[str]]:
    """Drop reads of samples that are not in the sample table yet (they are run once the table has them).
    Returns (reads table to use or None, samples used, samples left out)."""
    t = pd.read_csv(reads, sep="," if reads.endswith(".csv") else "\t", dtype=str, keep_default_na=False)
    st = pd.read_csv(samples, sep="," if samples.endswith(".csv") else "\t", dtype=str, keep_default_na=False)
    known = set(st.iloc[:, 0])
    missing = sorted(set(t["sample"]) - known)
    if missing:
        log(f"{_now()} not in the sample table yet, left out: {', '.join(missing)}")
        t = t[t["sample"].isin(known)]
    if t.empty:
        log(f"{_now()} no reads of samples in the sample table")
        return None, set(), missing
    path = os.path.join(outdir, "reads_used.tsv")
    t.to_csv(path, sep="\t", index=False)
    return path, set(t["sample"]), missing
