"""What running the pipelines needs on this computer, checked and installed (D-045).

Everything is installed into the user's folder (`~/.omiweave`, or $OMIWEAVE_HOME), so no administrator rights are
needed. Docker is the exception (it needs them); Conda (Miniforge) or Singularity/Apptainer can replace it.
Sources (checked 2026-12-04):
- Nextflow self-install with bundled Java: `curl -s https://get.nextflow.io | NXF_JAVA_BUNDLE=true bash`
  (docs.seqera.io/nextflow/install; Linux and macOS; Windows only through WSL; Java 17–26 otherwise).
- Miniforge: https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh,
  batch install `bash <installer> -b -p <prefix>` (github.com/conda-forge/miniforge).
- Kraken2/Bracken Standard-8 (5.5 GB archive, 7.5 GB index, Bracken files for 50–300-mers included), build of
  2026-10-22: https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20261022.tar.gz
  (benlangmead.github.io/aws-indexes/k2).
- NCBI taxonomy dump (taxon names in taxpasta tables): https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
"""
from __future__ import annotations

import glob
import os
import platform
import shutil
import subprocess
from dataclasses import dataclass, field
from typing import Callable

from .launch import VERSIONS

NXF_VER = "26.10.7"        # tested end to end in ST-029; a newer Nextflow may change the log format (progress)
K2_URL = "https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20261022.tar.gz"
K2_NAME = "k2_standard_08_GB_20261022"
TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
MINIFORGE_URL = "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"


def home() -> str:
    return os.path.abspath(os.path.expanduser(os.environ.get("OMIWEAVE_HOME", "~/.omiweave")))


def bin_dir() -> str:
    return os.path.join(home(), "bin")


def conda_dir() -> str:
    return os.path.join(home(), "miniforge")


def db_dir() -> str:
    return os.path.join(home(), "databases")


def env() -> dict:
    """The environment for running pipelines: OmiWeave's own tool folders first on PATH."""
    e = dict(os.environ)
    import sys
    # OmiWeave's own folders first; the Python running OmiWeave too, so run.sh finds `omiweave` (ST-029 G7)
    e["PATH"] = os.pathsep.join([bin_dir(), os.path.join(conda_dir(), "bin"), os.path.dirname(sys.executable),
                                 e.get("PATH", "")])
    return e


def which(tool: str) -> str | None:
    return shutil.which(tool, path=env()["PATH"])


def _ok(cmd: list[str], timeout: int = 60) -> tuple[bool, str]:
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env())
        return r.returncode == 0, (r.stdout + r.stderr).strip()
    except (OSError, subprocess.TimeoutExpired) as exc:
        return False, str(exc)


@dataclass
class Item:
    key: str
    label: str
    why: str
    check: Callable[[], tuple[bool, str]]
    script: str | None = None          # bash; None = cannot be installed from here (see `manual`)
    manual: str = ""
    size: str = ""
    required: bool = True
    group: str = ""                    # items of one group: one of them is enough
    after: list[str] = field(default_factory=list)


def _nextflow() -> tuple[bool, str]:
    nf = which("nextflow")
    if not nf:
        return False, "not found"
    ok, out = _ok([nf, "-version"])
    ver = next((ln.strip() for ln in out.splitlines() if "version" in ln.lower()), out[-120:])
    return ok, ver if ok else f"found at {nf} but does not start: {out[-200:]}"


def _docker() -> tuple[bool, str]:
    if not which("docker"):
        return False, "not installed"
    ok, out = _ok(["docker", "info", "--format", "{{.ServerVersion}}"], 30)
    return ok, f"Docker {out}" if ok else "installed, but not running or no permission (is Docker Desktop started? "\
                                          "on Linux: is your user in the docker group?)"


def _singularity() -> tuple[bool, str]:
    t = which("apptainer") or which("singularity")
    return (True, os.path.basename(t)) if t else (False, "not installed")


def _conda() -> tuple[bool, str]:
    t = which("conda") or which("mamba")
    return (True, t) if t else (False, "not installed")


def _pipelines() -> tuple[bool, str]:
    nxf = os.path.expanduser(os.environ.get("NXF_HOME", "~/.nextflow"))
    # Nextflow < 25 keeps pulls in assets/<org>/<name>, newer ones in assets/.repos/<org>/<name> (ST-029 G1)
    have = [p for p in VERSIONS if any(os.path.isdir(os.path.join(nxf, "assets", sub, "nf-core", p)) for sub in ("", ".repos"))]
    missing = [p for p in VERSIONS if p not in have]
    return (not missing), ("downloaded: " + ", ".join(have) if have else "none downloaded") + \
        (f"; missing: {', '.join(missing)}" if missing else "")


def kraken2_db() -> str | None:
    p = os.path.join(db_dir(), f"{K2_NAME}.tar.gz")
    return p if os.path.exists(p) and not os.path.exists(p + ".part") else None


def databases_sheet() -> str | None:
    """A taxprofiler databases sheet for the downloaded Kraken2/Bracken database (written by the install)."""
    p = os.path.join(db_dir(), "taxprofiler_databases.csv")
    return p if os.path.exists(p) and kraken2_db() else None


def taxdump_dir() -> str | None:
    d = os.path.join(db_dir(), "taxdump")
    return d if os.path.exists(os.path.join(d, "names.dmp")) else None


def _windows() -> bool:
    return platform.system() == "Windows"


def items() -> list[Item]:
    pulls = " && ".join(f"nextflow pull nf-core/{p} -r {v}" for p, v in VERSIONS.items())
    sheet = os.path.join(db_dir(), "taxprofiler_databases.csv")
    return [
        Item("system", "Linux or macOS", "Nextflow runs on Linux and macOS; on Windows only inside WSL.",
             lambda: (not _windows(), platform.system() + (" (use WSL: install Ubuntu from the Microsoft Store and "
                                                            "run OmiWeave there)" if _windows() else ""))),
        Item("curl", "curl", "Downloads the tools below.", lambda: (bool(which("curl")), which("curl") or "not found"),
             manual="Install curl with your system's package manager."),
        Item("nextflow", "Nextflow (with its own Java)", "Runs the nf-core pipelines.", _nextflow,
             script=f'mkdir -p "{bin_dir()}" && cd "{bin_dir()}" && curl -fsSL https://get.nextflow.io '
                    f'| NXF_VER={NXF_VER} NXF_JAVA_BUNDLE=true bash && chmod +x nextflow && ./nextflow -version',
             size=f"version {NXF_VER} (the one OmiWeave was tested with); about 50 MB, in ~/.nextflow"),
        Item("docker", "Docker", "Gives every pipeline step its exact software (recommended).", _docker,
             manual="Docker needs administrator rights: install Docker Desktop (https://docs.docker.com/get-docker/), "
                    "start it, then check again. Or use Conda below.", group="engine"),
        Item("singularity", "Singularity / Apptainer", "Containers on servers without Docker.", _singularity,
             manual="Usually installed by the server's administrators.", group="engine"),
        Item("conda", "Conda (Miniforge)", "Installs each step's software without administrator rights. Slower to "
             "start than containers, and a few pipeline steps have no Conda package.", _conda,
             script=f'curl -fsSL -o "{home()}/miniforge.sh" "{MINIFORGE_URL}" && '
                    f'bash "{home()}/miniforge.sh" -b -p "{conda_dir()}" && rm -f "{home()}/miniforge.sh"',
             size="about 0.7 GB; grows by several GB as the pipelines' environments are installed", group="engine"),
        Item("pipelines", "nf-core pipelines", "ampliseq, taxprofiler and mag at the versions OmiWeave reads.",
             _pipelines, script=pulls, size="a few MB (their software is downloaded on first run)",
             after=["nextflow"]),
        Item("kraken2", "Kraken2/Bracken database (Standard-8)", "Read profiles for taxprofiler: bacteria, archaea, "
             "viruses, human and plasmids, capped at 8 GB. Kraken2 classifies, Bracken re-estimates species abundances.",
             lambda: (bool(databases_sheet()), databases_sheet() or "not downloaded"),
             script=f'mkdir -p "{db_dir()}" && cd "{db_dir()}" && {{ [ -s "{K2_NAME}.tar.gz" ] || '
                    f'{{ curl -fL -C - -o "{K2_NAME}.tar.gz.part" "{K2_URL}" && '
                    f'mv "{K2_NAME}.tar.gz.part" "{K2_NAME}.tar.gz"; }}; }} && printf '
                    f'"tool,db_name,db_params,db_path\\nbracken,k2std8,;-r 150,{db_dir()}/{K2_NAME}.tar.gz\\n" '
                    f'> "{sheet}"',
             size="5.5 GB download (7.5 GB unpacked by the pipeline)", required=False),
        Item("taxdump", "NCBI taxonomy (taxon names)", "Names and ranks in taxprofiler's standardised tables.",
             lambda: (bool(taxdump_dir()), taxdump_dir() or "not downloaded"),
             script=f'mkdir -p "{db_dir()}/taxdump" && cd "{db_dir()}/taxdump" && curl -fL -o taxdump.tar.gz '
                    f'"{TAXDUMP_URL}" && tar -xzf taxdump.tar.gz && rm taxdump.tar.gz',
             size="about 70 MB", required=False),
    ]


def check_all() -> list[dict]:
    """One row per item: key, label, why, ok, detail, can_install, manual, size, required, group, installing."""
    rows = []
    for it in items():
        ok, detail = it.check()
        rows.append(dict(key=it.key, label=it.label, why=it.why, ok=ok, detail=detail,
                         can_install=bool(it.script) and not _windows(), manual=it.manual, size=it.size,
                         required=it.required, group=it.group, installing=installing(it.key)))
    return rows


def ready(rows: list[dict] | None = None) -> bool:
    """Can pipelines run here? Every required item, and one container/package engine."""
    rows = rows or check_all()
    need = [r for r in rows if r["required"] and not r["group"]]
    return all(r["ok"] for r in need) and any(r["ok"] for r in rows if r["group"] == "engine")


def _log(key: str) -> str:
    return os.path.join(home(), "logs", f"install_{key}.log")


def installing(key: str) -> bool:
    pid = os.path.join(home(), "logs", f"install_{key}.pid")
    if not os.path.exists(pid):
        return False
    try:
        os.kill(int(open(pid).read()), 0)
        return True
    except (OSError, ValueError):
        return False


def install(key: str, background: bool = True) -> int | None:
    """Run the install script of `key` (log: ~/.omiweave/logs/install_<key>.log). Background: returns at once with
    the process id; foreground: returns the exit code. OMIWEAVE_INSTALL_DRYRUN=1 only writes the script to the log."""
    it = {i.key: i for i in items()}[key]
    if not it.script:
        raise ValueError(f"{it.label} cannot be installed from OmiWeave: {it.manual}")
    os.makedirs(os.path.dirname(_log(key)), exist_ok=True)
    # a failure anywhere in the && chain (pipefail: also in `curl | bash`) must end the script with an error
    script = f"set -uo pipefail\n( {it.script} ) || {{ echo 'OmiWeave: FAILED {it.label}'; exit 1; }}\n" \
             f"echo 'OmiWeave: installed {it.label}'\n"
    if os.environ.get("OMIWEAVE_INSTALL_DRYRUN"):
        script = "cat <<'OMIWEAVE_EOF'\n" + script + "OMIWEAVE_EOF\n"
    log = open(_log(key), "w", encoding="utf-8")
    p = subprocess.Popen(["bash", "-c", script], stdout=log, stderr=subprocess.STDOUT, env=env(),
                         stdin=subprocess.DEVNULL, **({"start_new_session": True} if background else {}))
    with open(os.path.join(home(), "logs", f"install_{key}.pid"), "w") as fh:
        fh.write(str(p.pid))
    return p.pid if background else p.wait()


def install_many(keys: list[str]) -> int:
    """Install several items one after the other in one background process (log: install_all.log; each item also
    writes its own .pid, so the checklist shows it as installing)."""
    its = {i.key: i for i in items()}
    parts = []
    for k in keys:
        it = its[k]
        if not it.script:
            continue
        pidf = os.path.join(home(), "logs", f"install_{k}.pid")
        parts.append(f'echo "== {it.label}"; echo $$ > "{pidf}"; ( {it.script} ) && echo "OmiWeave: installed {it.label}"'
                     f' || echo "OmiWeave: FAILED {it.label}"')
    os.makedirs(os.path.join(home(), "logs"), exist_ok=True)
    script = "set -o pipefail\n" + "\n".join(parts)
    if os.environ.get("OMIWEAVE_INSTALL_DRYRUN"):
        script = "cat <<'OMIWEAVE_EOF'\n" + script + "\nOMIWEAVE_EOF\n"
    log = open(_log("all"), "w", encoding="utf-8")
    p = subprocess.Popen(["bash", "-c", script], stdout=log, stderr=subprocess.STDOUT, env=env(),
                         stdin=subprocess.DEVNULL, start_new_session=True)
    for k in keys:
        with open(os.path.join(home(), "logs", f"install_{k}.pid"), "w") as fh:
            fh.write(str(p.pid))
    return p.pid


def needed(rows: list[dict] | None = None) -> list[str]:
    """What 'Install everything needed' installs: missing required items that can be installed, plus Conda when no
    engine is available, in a working order."""
    rows = rows or check_all()
    by = {r["key"]: r for r in rows}
    out = [k for k in ["nextflow"] if not by[k]["ok"] and by[k]["can_install"]]
    if not any(r["ok"] for r in rows if r["group"] == "engine") and by["conda"]["can_install"]:
        out.append("conda")
    if not by["pipelines"]["ok"]:
        out.append("pipelines")
    return out


def log_tail(key: str, n: int = 400) -> str:
    p = _log(key)
    return open(p, encoding="utf-8", errors="replace").read()[-n:] if os.path.exists(p) else ""


def default_profile(rows: list[dict] | None = None) -> str | None:
    """The Nextflow profile to use: docker, then apptainer/singularity, then conda."""
    rows = {r["key"]: r for r in (rows or check_all())}
    if rows["docker"]["ok"]:
        return "docker"
    if rows["singularity"]["ok"]:
        return "apptainer" if which("apptainer") else "singularity"
    if rows["conda"]["ok"]:
        return "conda"
    return None


def installed_files() -> list[str]:
    return sorted(glob.glob(os.path.join(home(), "**"), recursive=False))
