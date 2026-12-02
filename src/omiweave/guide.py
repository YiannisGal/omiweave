"""The user guide: one source for the web app's Guide page and docs/guide.md.

The text lives in app/guide_template.md; two parts are generated from the code so they cannot
drift: the table of input files (omiweave.catalog) and "how to read each analysis"
(ANALYSIS_HELP, also shown next to every result in the app).

    python -m omiweave.guide > docs/guide.md      # regenerate the docs copy (a test checks it)
"""
from __future__ import annotations

import os

from .catalog import DATA_TYPES

# analysis name -> (question it answers, how to read it, watch out)
ANALYSIS_HELP: dict[str, tuple[str, str, str]] = {
    "composition": (
        "What is in my samples, and in what proportions?",
        "Stacked bars show the most abundant taxa (or functions) per sample, the rest pooled as 'Other'. The "
        "heatmap shows the mean per group. Start here to see whether a few taxa dominate and whether groups look "
        "different at all.",
        "Proportions are relative: if one taxon grows, all others shrink on the plot even if their cell numbers did "
        "not change."),
    "alpha": (
        "How diverse is each sample?",
        "Observed = number of features detected; Shannon and Simpson also weigh how evenly reads are spread. "
        "Chao1/ACE estimate unseen features and are only computed for raw counts. Faith's PD needs a tree. Groups "
        "are compared with Kruskal–Wallis; measured variables with Spearman correlation.",
        "Richness depends on sequencing depth; compare samples of similar depth, and do not compare richness "
        "between layers (different methods detect different numbers of features). With repeated samples ('strata'), "
        "groups that change within a subject are tested within subjects (table 'within_block_tests')."),
    "beta": (
        "Do communities differ between groups?",
        "Each point of the ordination (PCoA) is a sample; close points have similar communities. PERMANOVA tests "
        "whether group centres differ (R² = share of variation explained by the groups, p from permutations). "
        "PERMDISP tests whether groups differ in spread. Bray–Curtis uses abundances, Jaccard presence/absence, "
        "Aitchison is the compositionally valid distance (on CLR values).",
        "A significant PERMANOVA with a significant PERMDISP may reflect different spread, not a shift. With "
        "repeated samples per subject or site, set 'strata' so the subjects, not the samples, are the replicates; "
        "'distinct_splits' tells you the smallest p-value the design allows."),
    "differential": (
        "Which taxa or functions differ between groups?",
        "Each feature is tested with Kruskal–Wallis (then pairwise Wilcoxon). q is the p-value corrected for "
        "testing many features (Benjamini–Hochberg); use q < 0.05. 'enriched_in' names the group with the highest "
        "mean. The 'clr' version tests centred log-ratios, which respects the compositional nature of the data; "
        "trust features found by both versions most.",
        "With several samples per subject or site (set 'strata'): a group that is fixed per subject (e.g. diagnosis) "
        "is tested on one mean per subject; a group that changes within subjects (e.g. visit, before/after) is tested "
        "by comparing each subject with itself (permutation within subject; table 'within_block'). Small groups give "
        "few significant features even when effects are real."),
    "lefse": (
        "Which features best characterise each group (biomarkers)?",
        "Features that differ (Kruskal–Wallis and consistent pairwise Wilcoxon) are ranked by an LDA effect size "
        "(log10 scale). Larger bars = stronger, more consistent difference.",
        "A re-implementation without LEfSe's subclass and bootstrap steps; scores compare within this run, not "
        "with published LEfSe values."),
    "core": (
        "Which features are present almost everywhere?",
        "A feature is 'core' if it reaches the abundance threshold in at least the prevalence threshold of samples "
        "(defaults: 0.1 % in 80 % of samples), overall and per group. The intersections show which core members "
        "groups share.",
        "Core membership depends on the thresholds and on sequencing depth."),
    "reference_distance": (
        "How far is each sample from a reference state?",
        "Each sample gets the median distance to the reference samples (e.g. controls, unimpacted sites, time "
        "zero). Samples beyond the 90th percentile of the references' own scores are flagged. Plots show scores per "
        "group and against measured variables.",
        "The score depends on which samples you call reference; references from the same subject are not used when "
        "'subject' is set."),
    "environment": (
        "Which measured variables go with community changes?",
        "Mantel: do samples that differ more in a variable also differ more in community? envfit: arrows of "
        "variables fitted onto the ordination. db-RDA: share of community variation explained by the variables "
        "together. BIO-ENV: the subset of variables that best matches the community. The heatmap shows Spearman "
        "correlations of the main taxa with each variable.",
        "Variables that change together (e.g. depth, sulfide and methane) cannot be separated by these tests. When "
        "several samples share one measurement (replicates), the tests use one mean community per measurement; the "
        "caveats say how many units were tested."),
    "network": (
        "Which features co-occur or exclude each other?",
        "Nodes are features, edges significant associations: attraction (+, co-occurrence) and repulsion (−). "
        "Modules are groups of features that are densely linked (possible guilds); roles mark hubs and connectors. "
        "The properties table compares modularity and clustering with random networks of the same size; 'robust' "
        "edges are found again under a stricter control.",
        "An edge is a statistical association, not an interaction. Features that respond to the same gradient or "
        "treatment are linked unless you remove that response first ('network_condition_on'). Networks need many "
        "samples (at least ~20 for stable edges)."),
    "concordance": (
        "Do two layers tell the same story about the samples?",
        "For each pair of layers, Mantel r and Procrustes correlation compare the sample-to-sample distances "
        "measured by each layer on their shared samples. High values: both layers order the samples alike.",
        "Layers built from the same reads (e.g. MetaPhlAn and HUMAnN) are not independent evidence."),
    "method_comparison": (
        "Do two methods measuring the same community agree?",
        "For two taxonomic layers of compatible markers (e.g. Illumina 16S vs Nanopore 16S, or 16S vs shotgun), "
        "taxa are matched by name at the chosen rank; the tables show detection overlap and abundance correlation.",
        "Differences come from primers, databases and read length as much as from biology."),
    "taxon_evidence": (
        "For each taxon, which layers and isolates support it?",
        "One row per taxon: prevalence and mean abundance in every taxonomic layer and the cultured isolates "
        "assigned to it. Names are harmonised across SILVA, NCBI and GTDB.",
        "Harmonisation is name-based and conservative; check unexpected mismatches by hand."),
    "activity": (
        "Are functions more expressed than their gene copies suggest?",
        "For function layers sharing IDs (e.g. KOs): RNA/DNA, protein/RNA and protein/DNA ratios of relative "
        "abundance per sample.",
        "Ratios of relative abundances, not absolute expression; needs DNA and RNA (or protein) for the same "
        "samples."),
    "mfa": (
        "What is the shared structure across layers?",
        "Multiple factor analysis: each layer is scaled so that none dominates, then one ordination is computed for "
        "all layers on their shared samples. Layer contributions show which layer drives each axis.",
        "Uses only samples present in every included layer."),
    "mofa": (
        "Which hidden factors explain variation across layers?",
        "MOFA+ finds factors shared by several layers or specific to one; the variance-explained table shows which "
        "layers each factor involves. Tolerates samples missing from some layers.",
        "Factors are not ranked by biological importance; interpret them through their top-loading features."),
}


def analysis_help_md(name: str) -> str:
    q, how, watch = ANALYSIS_HELP[name]
    return f"**Question.** {q}\n\n**How to read it.** {how}\n\n**Watch out.** {watch}"


def inputs_table_md() -> str:
    rows = ["| Data type | Written by | Files OmiWeave uses |", "|---|---|---|"]
    for dt in DATA_TYPES.values():
        files = "; ".join(f"{s.label}" + ("" if s.required else " (optional)") for s in dt.files)
        rows.append(f"| **{dt.label}** | {dt.tools} | {files} |")
    return "\n".join(rows)


def analyses_md() -> str:
    names = {"composition": "Composition", "alpha": "Alpha diversity", "beta": "Beta diversity",
             "differential": "Differential abundance", "lefse": "Biomarkers (LEfSe-style)", "core": "Core features",
             "reference_distance": "Reference distance", "environment": "Environment",
             "network": "Networks", "concordance": "Layer concordance", "method_comparison": "Method comparison",
             "taxon_evidence": "Taxon evidence", "activity": "Activity ratios", "mfa": "Multiple factor analysis (MFA)",
             "mofa": "MOFA+"}
    return "\n\n".join(f"### {names[k]}\n\n{analysis_help_md(k)}" for k in ANALYSIS_HELP)


def template_path() -> str:
    return os.path.join(os.path.dirname(__file__), "app", "guide_template.md")


def render() -> str:
    with open(template_path(), encoding="utf-8") as fh:
        text = fh.read()
    return (text.replace("<!-- INPUTS -->", inputs_table_md())
                .replace("<!-- ANALYSES -->", analyses_md()))


def sections(text: str | None = None) -> list[tuple[str, str]]:
    """(heading, body) for every '## ' section of the rendered guide."""
    text = text or render()
    out, head, buf = [], None, []
    for line in text.splitlines():
        if line.startswith("## "):
            if head:
                out.append((head, "\n".join(buf).strip()))
            head, buf = line[3:].strip(), []
        elif head:
            buf.append(line)
    if head:
        out.append((head, "\n".join(buf).strip()))
    return out


if __name__ == "__main__":
    print(render(), end="")
