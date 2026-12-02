"""Run every applicable analysis for a project and write results to disk."""
from __future__ import annotations

import json
import logging
import os
import time
import traceback

import pandas as pd

from .analysis import Result, Skip
from .analysis import composition as comp
from .analysis import diversity, environment, integration
from .analysis import network as netw
from .model import layer_info, settings

log = logging.getLogger("omiweave")


def _layers_for_joint(mdata, min_shared: int) -> list[str]:
    """Largest set of layers sharing >= min_shared samples (greedy: drop the
    layer with fewest samples until the condition holds)."""
    lays = sorted(mdata.mod, key=lambda n: mdata.mod[n].n_obs, reverse=True)
    while len(lays) >= 2:
        shared = set.intersection(*[set(mdata.mod[n].obs_names) for n in lays])
        if len(shared) >= min_shared:
            return lays
        lays = lays[:-1]
    return []


def plan(mdata) -> list[tuple[str, str, dict]]:
    """List of (section, function name, kwargs) that apply to this project. Analyses that
    compare groups run once per column in `groups` (ST-002 B3); the first group column is
    used for colouring the other analyses."""
    st = settings(mdata)
    a, groups, env = st["analysis"], st["groups"], st["environment"]
    group = groups[0] if groups else None
    rank = a.get("rank", "genus")
    perm = int(a.get("permutations", 999))
    seed = int(a.get("seed", 42))
    minprev = float(a.get("min_prevalence", 0.1))
    unit = str(a.get("env_unit", "auto"))
    refs = a.get("reference") or []
    refs = [refs] if isinstance(refs, dict) else list(refs)
    net_methods = a.get("network_method", "spearman")
    net_methods = [net_methods] if isinstance(net_methods, str) else list(net_methods)
    net_kw = dict(condition_on=list(a.get("network_condition_on") or []), rank=rank,
                  top_features=int(a.get("network_top_features", 50)),
                  min_stability=float(a.get("network_min_stability", 0.5)),
                  robustness_on=list(a.get("network_robustness_on") or []) or None,
                  exclude_same_source=bool(a.get("network_exclude_same_source", False)),
                  min_prevalence=float(a.get("network_min_prevalence", 0.2)),
                  min_abs_r=float(a.get("network_min_abs_r", a.get("network_min_rho", 0.6))),
                  env=env, env_unit=unit, seed=seed)
    steps = []
    for lay in mdata.mod:
        ft = layer_info(mdata, lay).get("feature_type")
        r = rank if ft in {"taxon", "genome"} else None
        steps.append(("layers", "composition", dict(layer=lay, rank=r, top_n=int(a.get("top_n", 15)), group=group)))
        for g in groups or [None]:
            steps.append(("layers", "alpha", dict(layer=lay, group=g, env=env, env_unit=unit, strata=a.get("strata"))))
            steps.append(("layers", "beta", dict(layer=lay, metrics=list(a.get("beta_metrics", [])), group=g,
                                                 permutations=perm, seed=seed, strata=a.get("strata"))))
        for g in groups:
            steps.append(("layers", "differential", dict(layer=lay, group=g, rank=r, method="kruskal", min_prevalence=minprev,
                                                         strata=a.get("strata"), permutations=perm)))
            steps.append(("layers", "differential", dict(layer=lay, group=g, rank=r, method="clr", min_prevalence=minprev,
                                                         strata=a.get("strata"), permutations=perm)))
            steps.append(("layers", "lefse", dict(layer=lay, group=g, rank=r, lda_threshold=float(a.get("lefse_lda", 2.0)),
                                                  strata=a.get("strata"))))
        steps.append(("layers", "core", dict(layer=lay, group=group, rank=r, prevalence=float(a.get("core_prevalence", 0.8)),
                                             abundance=float(a.get("core_abundance", 0.001)))))
        if ft in {"taxon", "genome", "function"} and a.get("network", True):
            for meth in net_methods:
                steps.append(("layers", "network", dict(layers=[lay], method=meth, **net_kw)))
        for ref in refs:
            steps.append(("layers", "reference_distance", dict(layer=lay, reference=ref, rank=r, group=group, env=env,
                                                               env_unit=unit)))
        if env:
            steps.append(("layers", "environment", dict(layer=lay, env=env, rank=r, permutations=perm, seed=seed, group=group,
                                                        unit=unit)))
    if len(mdata.mod) >= 2:
        steps.append(("integration", "concordance", dict(permutations=perm, seed=seed)))
        from .preprocess import taxon_layers
        tl = taxon_layers(mdata)
        for i, la in enumerate(tl):
            for lb in tl[i + 1:]:
                steps.append(("integration", "method_comparison", dict(layer_a=la, layer_b=lb, rank=rank)))
        if tl:
            steps.append(("integration", "taxon_evidence", dict(rank=rank)))
        steps.append(("integration", "activity", {}))
        joint = _layers_for_joint(mdata, 8)
        if len(joint) >= 2:
            for meth in net_methods:
                steps.append(("integration", "network", dict(layers=joint, method=meth, **net_kw)))
        steps.append(("integration", "mfa", dict(layers=joint, n_components=5, rank=rank, group=group)))
        if a.get("mofa", True):
            steps.append(("integration", "mofa", dict(n_factors=int(a.get("mofa_factors", 5)), rank=rank, seed=seed)))
    return steps


FUNCS = {
    "composition": comp.composition, "differential": comp.differential, "core": comp.core, "lefse": comp.lefse,
    "alpha": diversity.alpha, "beta": diversity.beta, "reference_distance": diversity.reference_distance, "environment": environment.environment,
    "concordance": integration.concordance, "method_comparison": integration.method_comparison,
    "taxon_evidence": integration.taxon_evidence, "activity": integration.activity,
    "network": netw.network, "mfa": integration.mfa, "mofa": integration.mofa,
}


def run_all(mdata, outdir: str, only: list[str] | None = None, progress=None) -> list[dict]:
    """Run every planned analysis; `progress(i, n, label)` is called before each one (web app)."""
    os.makedirs(outdir, exist_ok=True)
    index = []
    steps = [st for st in plan(mdata) if not only or st[1] in only]
    for i, (section, fname, kw) in enumerate(steps):
        if progress:
            progress(i, len(steps), f"{fname} {kw.get('layer') or ', '.join(kw.get('layers', [])) or ''}".strip())
        t0 = time.time()
        multi = len(settings(mdata)["groups"]) > 1 and fname in {"alpha", "beta", "differential", "lefse"}
        tag = "_".join(str(v) for k, v in kw.items() if k in {"layer", "layer_a", "layer_b", "method"} or (multi and k == "group" and v))
        if fname == "network":
            tag = ("_".join(kw["layers"]) if section == "layers" else "cross_layer") + f"_{kw['method']}"
        if fname == "reference_distance":
            tag += "_" + str(kw["reference"].get("name", "reference"))
        entry = {"section": section, "analysis": fname, "params": {k: v for k, v in kw.items() if k != "env"}, "tag": tag}
        try:
            res: Result = FUNCS[fname](mdata, **kw)
            sub = os.path.join(outdir, section, fname, tag or "all")
            os.makedirs(sub, exist_ok=True)
            files = []
            for tname, t in res.tables.items():
                p = os.path.join(sub, f"{tname}.tsv")
                if tname.startswith("graphml"):
                    p = os.path.join(sub, "network" + tname[len("graphml"):] + ".graphml")
                    with open(p, "w", encoding="utf-8") as fh:
                        fh.write(t.iloc[0, 0])
                else:
                    t.to_csv(p, sep="\t")
                files.append(os.path.relpath(p, outdir))
            figs = []
            for fn, fig in res.figures.items():
                p = os.path.join(sub, f"{fn}.json")
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write(fig.to_json())
                figs.append(os.path.relpath(p, outdir))
            entry.update(title=res.title, summary=res.summary, caveats=res.caveats, tables=files, figures=figs, status="ok",
                         result_params=res.params)
        except Skip as why:
            entry.update(title=f"{fname} {tag}", status="skipped", error=str(why), summary=[], caveats=[], tables=[], figures=[])
        except Exception as exc:  # noqa: BLE001  one failing analysis must not stop the run
            entry.update(title=f"{fname} {tag}", status="failed", error=f"{type(exc).__name__}: {exc}",
                         traceback=traceback.format_exc(limit=3), summary=[], caveats=[], tables=[], figures=[])
            log.warning("%s %s failed: %s", fname, tag, exc)
        entry["seconds"] = round(time.time() - t0, 2)
        index.append(entry)
        log.info("%-18s %-40s %s (%.1fs)", fname, tag, entry["status"], entry["seconds"])
    counts = pd.Series([e["status"] for e in index]).value_counts().to_dict() if index else {}
    log.info("analyses: %s", ", ".join(f"{v} {k}" for k, v in counts.items()))
    with open(os.path.join(outdir, "results_index.json"), "w", encoding="utf-8") as fh:
        json.dump(index, fh, indent=1, default=str)
    pd.DataFrame([{k: e.get(k) for k in ["section", "analysis", "tag", "status", "seconds", "error"]} for e in index]).rename(
        columns={"error": "reason_or_error"}).to_csv(
        os.path.join(outdir, "run_summary.tsv"), sep="\t", index=False)
    return index
