# Project configuration (`omiweave.yaml`)

A project is one sample table, any number of layers (one table of one omic from one method,
D-003), an optional isolate table and analysis settings. Relative paths are resolved from the
YAML file's folder. Check a file with `omiweave validate omiweave.yaml`.

```yaml
project: river_sediments
samples:                              # a path, or a mapping:
  table: samples.tsv                  #   first column (or `id`) = sample ID
  id: sample_id                       #   optional ID column
  where: {data_type: metagenomics}    #   optional: keep rows matching every condition
  join:                               #   optional: add columns measured per group of samples
    - {table: site_chemistry.tsv, by: site}   # `by` (or `on`) = sample-table column to match
groups: [site, season]                # categorical columns; group analyses run for each
environment: [pH, temperature_C, nitrate_uM]   # numeric columns
isolates: isolates.tsv                # isolate_id, taxonomy (GTDB/SILVA lineage), linked_mag, ...
analysis:
  rank: genus
  permutations: 999
  env_unit: auto                      # auto | samples | <sample-table column> (see "Replicates" below)
  strata: core                        # optional: several samples per core/subject/plot (see "Repeated samples")
  reference:                          # optional; one or a list of reference states (see "Reference distance")
    - {name: upstream, site: upstream}
  network_method: [spearman, glasso]  # spearman | pearson | proportionality | glasso (one or a list)
  network_condition_on: [season]      # remove the shared response to these variables; categorical = group means
  network_top_features: 50            # most abundant features per layer
  network_min_stability: 0.5          # glasso: keep edges selected in >= 50 % of StARS subsamples
  network_robustness_on: [site]       # optional: re-check every edge under a stricter conditioning (column 'robust')
  network_exclude_same_source: false  # true: drop cross-layer edges between layers made from the same reads
  network_min_prevalence: 0.2
  network_min_abs_r: 0.6
layers:
  amp16s_ont:
    format: emu
    table: emu-combined-genus-counts.tsv
    sample_map: barcode_to_sample.tsv
    assay: amplicon
    omic: DNA
    platform: ONT
    read_type: long
    marker: 16S
    target: Prokaryotes
    min_count: 1                      # Emu: estimated counts below 1 read are set to 0
  mags:
    format: coverm
    table: [site_A_coverm.tsv, site_B_coverm.tsv]    # list or glob of per-sample CoverM files
    sample_map: readfile_to_sample.tsv
    checkm2: quality_report.tsv
    gtdbtk: [gtdbtk.bac120.summary.tsv, gtdbtk.ar53.summary.tsv]
    genome_functions: ko_matrix_counts.tsv          # DRAM annotations.tsv or a KO x genome matrix
    feature_map: mag_names.tsv                        # working name -> curated ID
    assay: mag
    omic: DNA
    feature_type: genome
    marker: shotgun
```

The web app's **New project** wizard writes this file for you; the demos (`omiweave demo DIR --which gut`
or `--which sediment`) contain complete examples.

## Layer keys

| Key | Meaning |
|---|---|
| `format` | reader: `emu`/`ont16s`, `otu_table`/`feature_table`/`ko_table`/`gene_table`/`metabolite_table`, `bracken`, `metaphlan`, `taxpasta` (nf-core/taxprofiler standardised tables; option `level`), `melon` (per-sample tables, list), `coverm`, `mag_depths` (nf-core/mag bin depths), `featurecounts`, `salmon`, `metatdenovo` (options `stats`: overall_stats file; `annotation` + `function`: ko, cazy or cog; `kofam`: threshold (default) or best; `min_tools`: dbCAN tools, default 2), `maxquant`, `fragpipe`, `mztab` (option `design`: OpenMS experimental design), `humann` |
| `table` | the table; `.gz` is read directly. `coverm` and `bracken` also accept a list or a glob of per-sample files |
| `omic`, `assay`, `feature_type`, `platform`, `read_type` | layer descriptors; they decide which methods are valid (compositional → CLR/Aitchison; intensities → log2, missing ≠ 0; Chao1/ACE/Faith only on integer counts) |
| `marker`, `target` | what the layer measures, e.g. `16S` / `Prokaryotes`, `ITS` / `Fungi`, `shotgun`. Layers with different amplicon markers or non-overlapping targets are not compared in `method_comparison` (D-016) |
| `kind` | override the value kind: `counts`, `estimated_counts`, `relative`, `intensity`, `coverage`, `presence`, `spectral_counts` (D-014) |
| `taxonomy`, `tree` | taxonomy table (ID + lineage or rank columns) and Newick tree for OTU/ASV layers |
| `sample_map` | two columns: sample ID in the table → sample ID in the sample table |
| `feature_map` | two columns: feature ID in the table → ID to use (also applied to `genome_functions`) |
| `feature_annotation`, `aggregate_by` | annotation table and the column to sum features by (e.g. gene → KO) |
| `protein_taxonomy` | metaproteome layers: `protein_taxonomy.tsv` from `omiweave protein-db --mag …` (with GTDB-Tk). Adds `mag` and the GTDB lineage to each protein group (LCA when its proteins come from different MAGs); `aggregate_by: mag` or a rank (`genus`, …) sums intensities per MAG / taxon (D-051) |
| `checkm2`, `gtdbtk` | MAG quality and taxonomy; one file or a list |
| `genome_functions` (alias `dram`) | genome × function annotation for a MAG layer; adds a derived `<layer>_ko` layer (community-weighted KO profile) |
| `split_feature_id`, `drop_features` | `feature_table`: split `K00003: description` at the separator; remove rows such as `UNGROUPED` |
| `min_count` | `emu`: floor for estimated counts (default 1) |
| `sample_rename` | mapping `{name in file: sample ID}` applied after `sample_suffix` (scan sets it, e.g. sylph read-file columns, metatdenovo `<sample>_1`) |
| `sample_suffix` | text (or list) removed from the end of sample names before `sample_map`, e.g. `_db1.bracken.tsv` for nf-core/taxprofiler (scan sets it). A value starting with `re:` is a regular expression, e.g. `re:_db1\..*` |
| `binning_set` | `mag_depths`: keep only bins of this assembler-binner set (e.g. `MEGAHIT-MetaBAT2`; a list for several); without it a warning lists the sets mixed in the table |
| `keep_unbinned` | `mag_depths`: keep `unbinned`/`noclass` contig sets (default: removed) |
| `busco` | `mag_depths`: BUSCO summary used for bin quality when there is no CheckM2 table |
| `exclude_taxa` | remove features assigned to these names at any rank, e.g. `[Chloroplast, Mitochondria]`; the removed share is logged |
| `stratified` | `humann`: keep `|`-stratified rows (default false) |

## What OmiWeave does with the values

- **Placeholder taxa** (`Incertae_Sedis`, `uncultured`, `*_gen_Incertae_sedis`, mothur `_unclassified`):
  treated as missing at that rank; the feature is labelled by its deepest real assignment, e.g.
  `Bathyarchaeia (class) unclassified`, and analysed as a group like any taxon. Only features with
  nothing below domain are pooled as `Unassigned`, which is excluded from tests and networks (D-013).
- **Samples with no non-zero value** in a layer are treated as not measured in that layer.
- **CoverM `unmapped`** is removed from the features; the mapped fraction per sample is kept and
  reported, because MAG profiles are relative to the reads the genomes recruit.
- **Replicates** (`analysis.env_unit`, D-015): environmental statistics (Mantel, envfit, db-RDA,
  BIO-ENV, feature–environment and alpha–environment correlations) need independent environmental
  observations. When several samples share one measurement — replicate cores per site, plots per
  treatment, subsamples of a depth slice, technical replicates — OmiWeave averages the community
  per measurement unit and tests the units:
  - `auto` (default): the unit is the sample-table column with the fewest values within which
    every environmental variable is constant (e.g. `site`, `plot`, `slice`, `timepoint`). Samples
    that only happen to share values (two sites with the same pH) are not merged. If values repeat
    but no column explains it, samples stay independent and the result says so.
  - `<column>`: use that column as the unit; variables that differ within a unit are averaged.
  - `samples`: every sample is an independent observation (e.g. environment measured per sample).
  The unit used and the number of units are written in each result's caveats.
- **Not applicable** analyses (too few samples or groups, no shared samples, incompatible layers)
  are recorded as `skipped` with the reason and listed at the end of the report (D-012).

- **Column names with `/`** (e.g. `TOC (% w/w dw)`) cannot be stored in the project file; `/` is
  replaced by the look-alike `∕` (U+2215) and logged. Names in `environment:`/`groups:` are converted
  the same way, so you can write them as in your table.
- **PERMANOVA** is OmiWeave's own deterministic implementation (D-017); pairwise tables give
  `distinct_splits`, the number of distinct ways to split the two groups. With 5 vs 5 samples there
  are only 126, so p cannot fall below ~0.008 however many permutations are run.
- **Method comparison** needs ≥ 10 taxa detected in both layers (`min_shared_taxa`), otherwise it is skipped.

## Reference distance (`analysis.reference`)
Scores every sample by its median distance (Bray–Curtis by default) to a set of reference samples,
e.g. surface sediment, unimpacted sites, healthy controls or time zero, and flags samples beyond the
90th percentile of the reference samples' own scores. This is the dysbiosis score of Lloyd-Price et al.
(2019) in a general form. Keys: conditions (`column: value` or `column: [values]`, all must hold),
plus optional `name`, `subject` (site/participant column: a sample is never compared with references
from the same subject), `metric`, `percentile`. Results: per-sample score table, scores by group,
score vs environment (per replicate unit).

## Networks (`analysis.network_*`)
One network per layer and one cross-layer network (only edges between layers) per method:
- `spearman` / `pearson`: correlations of CLR values (log-intensity for proteomes), BH-corrected;
  edges with q < 0.05 and |r| ≥ `network_min_abs_r`.
- `proportionality`: ρp on CLR values (compositionally valid co-variation); edges with ρp ≥ the threshold.
- `glasso`: graphical lasso with StARS stability selection (as SPIEC-EASI): partial correlations, i.e.
  direct associations after accounting for all other features; `stability` = edge frequency.
- `network_condition_on`: the effect of these variables is removed from every feature first (numeric: linear
  trend; categorical, e.g. `zone`, `site`, `treatment`: group means), so taxa that only share a response to
  depth, pH, time, site or disease state are not linked. A step change (e.g. surface vs subsurface) needs a
  categorical variable; a linear term does not remove it. Strongly
  recommended along gradients; without it the result carries a caveat.
**Attraction and repulsion.** Positive edges (co-occurrence, "attraction") and negative edges
(co-exclusion, "repulsion") are analysed as two networks as well as together: modules (guilds) and
Zi–Pi roles come from the attraction network; the repulsion network shows which features, and which
guilds, exclude each other (`repulsion_between_modules.tsv`). Global properties (modularity on topology,
clustering, path length, small-world σ) are given for all / attraction / repulsion, each against random
networks with the same number of nodes and edges (for cross-layer networks: the same number of edges
between each pair of layers).
Outputs: `edges.tsv` (`sign`, `same_feature`), `nodes.tsv` (degree, degree_attraction, degree_repulsion,
betweenness, module, Zi, Pi, role), `network_properties.tsv`, `modules.tsv`, `repulsion_between_modules.tsv`,
`module_eigengenes.tsv`, `module_environment.tsv`, `network.graphml`, `network_attraction.graphml`,
`network_repulsion.graphml` (Cytoscape/Gephi; edges carry `sign`). Cross-layer networks drop edges that join
the same feature name in two layers (the same taxon measured twice). Set `network: false` to switch networks off.

## Repeated or nested samples (`analysis.strata`)
When several samples come from one subject, core, site or plot, set `strata` to that column. PERMANOVA
then permutes **whole blocks** if the tested group is constant within each block (e.g. diagnosis per
participant: the participants, not the samples, are the replicates), or permutes **within blocks** if the
group varies inside them (e.g. time points per participant). The table reports `permutation` and
`n_blocks`; with few blocks the smallest attainable p is large (`distinct_splits`). Reference distance has
its own `subject` key (references from the same subject are not used).

## Network robustness (`analysis.network_robustness_on`)
Recomputes every network with the given columns as conditioning variables (e.g. `site`, `plot`, `subject`:
all differences between their groups removed) and marks each edge of the main network that is found again
with the same sign (`robust` in `edges.tsv`; counts in the summary). Typical use: main network conditioned
on the gradient (depth + zone), robustness on the replicate unit.

## YAML note
YAML 1.1 reads a bare `on:` key as `true`. OmiWeave accepts it in `samples.join`, but `by:` is safer.
