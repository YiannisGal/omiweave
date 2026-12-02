"""Single-file interactive HTML report from a results directory."""
from __future__ import annotations

import datetime
import json
import os

import plotly.io as pio
from jinja2 import Environment, FileSystemLoader

from . import __version__
from .model import layer_info, settings


def _mark_svg() -> str:
    """The OmiWeave mark, inlined so the report stays one self-contained file."""
    from markupsafe import Markup
    path = os.path.join(os.path.dirname(__file__), "app", "static", "brand", "omiweave-mark.svg")
    try:
        with open(path, encoding="utf-8") as fh:
            return Markup(fh.read())
    except OSError:
        return Markup("")


def build_report(mdata, outdir: str, path: str | None = None, offline: bool = False) -> str:
    with open(os.path.join(outdir, "results_index.json"), encoding="utf-8") as fh:
        index = json.load(fh)
    st = settings(mdata)
    groups = []
    for lay in mdata.mod:
        groups.append((f"Layer: {lay}", [e for e in index if e["section"] == "layers" and
                                          (e["params"].get("layer") == lay or e["params"].get("layers") == [lay])]))
    groups.append(("Integration", [e for e in index if e["section"] == "integration"]))
    sections = []
    skipped = [dict(analysis=e["analysis"], tag=e.get("tag") or "", reason=e.get("error", "")) for e in index if e["status"] == "skipped"]
    k = 0
    for title, entries in groups:
        items = []
        for e in entries:
            if e["status"] == "skipped":
                continue
            k += 1
            e = dict(e, id=k)
            tag = e.get("tag") or ""
            lay = e["params"].get("layer", "")
            rest = tag[len(lay) + 1:] if lay and tag.startswith(lay + "_") else ("" if tag == lay else tag)
            e["short"] = e["analysis"] + (f" · {rest}" if rest else "")
            e["fig_html"] = []
            for fp in e.get("figures", []):
                fig = pio.from_json(open(os.path.join(outdir, fp), encoding="utf-8").read())
                e["fig_html"].append(fig.to_html(full_html=False, include_plotlyjs=False,
                                                 config={"toImageButtonOptions": {"format": "svg", "scale": 2}}))
            items.append(e)
        if items:
            sections.append((title, items))
    layers = [dict(name=n, n_obs=mdata.mod[n].n_obs, n_vars=mdata.mod[n].n_vars, **layer_info(mdata, n)) for n in mdata.mod]
    if offline:
        from plotly.offline import get_plotlyjs
        js = f"<script>{get_plotlyjs()}</script>"
    else:
        js = '<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>'
    env = Environment(loader=FileSystemLoader(os.path.join(os.path.dirname(__file__), "templates")), autoescape=True)
    html = env.get_template("report.html.j2").render(
        project=st["project"], generated=datetime.date.today().isoformat(), version=__version__, sections=sections,
        layers=layers, n_samples=mdata.n_obs, skipped=skipped,
        counts={st: sum(e["status"] == st for e in index) for st in ["ok", "skipped", "failed"]}, groups=st["groups"], env=st["environment"], plotly_js=js,
        build_log=list(mdata.uns.get("omiweave", {}).get("build_log", [])), outdir=os.path.abspath(outdir),
        mark=_mark_svg())
    path = path or os.path.join(outdir, "omiweave_report.html")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(html)
    return path
