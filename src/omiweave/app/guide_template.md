# The OmiWeave guide

This guide takes you from nothing to read results, with no programming. It is also in the web app
(page **Guide**). Words in **bold** are explained under "Words you will meet".

## What OmiWeave does

You have studied a microbial community with one or more methods: amplicon sequencing (16S, 18S,
ITS), shotgun metagenomics, genomes recovered from metagenomes (MAGs), cultured isolates,
metatranscriptomics, metaproteomics, metabolomics, plus measurements of the samples themselves
(pH, temperature, depth, treatment, diagnosis, time point …).

Each method was processed by its own pipeline (QIIME 2, DADA2, Kraken2/Bracken, MetaPhlAn,
CoverM, HUMAnN, MaxQuant …). OmiWeave starts **after** those pipelines. It reads their output
tables as they are, puts them into one project, and then:

- analyses every table on its own, as amplicon tools such as MetaXplore do: composition,
  diversity, group differences, biomarkers, core members, links with measured variables, networks;
- compares and combines the tables: do two methods agree, which taxa are supported by several
  methods, which functions are expressed, what structure is shared by all layers.

Every result comes with a plain-language summary and a list of **what the result does not show**.
Read that list: it is where the statistics are honest about their limits.

OmiWeave does not process raw reads. If you still have FASTQ files, run your usual pipeline first
(docs/upstream.md lists which outputs to keep).

## Words you will meet

- **Sample**: one thing you measured (one sediment slice, one stool sample, one water filter).
- **Sample table**: a spreadsheet with one row per sample, saved as tab-separated text or CSV.
  One column holds the sample IDs; the others describe the samples.
- **Layer**: one table of one kind of data from one method, e.g. "16S ASVs from Illumina" or
  "proteins from MaxQuant". A project has one or more layers; they need not cover the same samples.
- **Feature**: a row of a layer: an ASV, a species, a MAG, a KO function, a protein, a metabolite.
- **Group**: a category you want to compare (treatment, site, diagnosis, season).
- **Measured variable**: a number per sample (pH, depth, temperature, calprotectin, age).
- **Repeated samples**: several samples from the same subject, site, core or plot. They are not
  independent, so tests must treat the subject (site, core, plot) as the replicate. In OmiWeave
  this is the **strata** setting.
- **Relative abundance**: the share of a feature in a sample (all features sum to 100 %).
- **Compositional data**: sequencing gives shares, not absolute amounts. If one taxon doubles, all
  others drop in share. OmiWeave uses methods made for this (CLR transform, Aitchison distance)
  next to the classic ones.
- **CLR (centred log-ratio)**: log of each feature relative to the sample's average; turns shares
  into values that can be compared fairly.
- **p and q**: p is the chance of a result at least this strong if nothing were going on; q is p
  corrected for testing many features at once. Use q < 0.05 for lists of features.
- **Permutation test**: p is found by shuffling the sample labels many times and seeing how often
  the shuffled data look as extreme as the real data.

## Run everything on your own computer

OmiWeave can take raw reads to a finished report on the computer it runs on, with no server of ours involved.

1. Open **Set up this computer**. It checks what the pipelines need: Linux or macOS (Windows: inside WSL),
   Nextflow, and one way to get the pipeline steps' software (Docker, Singularity or Conda). **Install everything
   needed** downloads Nextflow (with its own Java), Conda and the nf-core pipelines into your own folder; no
   administrator rights are needed. Docker needs them, so it is the only item you install yourself. A ready
   Kraken2/Bracken database (5.5 GB) and the NCBI taxonomy are optional downloads on the same page.
2. Open **Run the pipelines**, add your reads (a folder of FASTQ files) and your sample table, and click
   **Run everything**. Progress bars show each pipeline (tasks done of tasks started so far) and then the analyses.
   You can close the page: the run continues, and **Follow a run started earlier** finds it again.
3. When it finishes, **Open the results**.

Assembly and binning (nf-core/mag) need a lot of memory (tens of GB) and time; amplicons and read profiles run on a
strong laptop.

## Step by step: try a demo

The demos are made-up data with known effects built in, so you can see what results look like
before using your own.

1. Start the app (see "Install and start" below) and open it in your browser.
2. On **Home**, in the card *See what OmiWeave does*, pick a demo:
   - **Gut cohort**: 16 people (cases and controls) sampled at three visits; 16S, MetaPhlAn,
     HUMAnN and metabolites. Cases have fewer butyrate producers and more Enterobacteriaceae.
   - **Sediment core**: 24 samples along a chemical gradient; seven layers from 16S to proteins.
3. Click **Open the demo**. The app moves to the project's **Overview**: the coloured bands show the
   layers, and the table says what each one is.
4. Click **Run every analysis** (20 seconds for the gut cohort, about a minute for the sediment core),
   then **Read the results**: pick a layer and an analysis.
5. To change a setting and recompute one analysis, go to **Explore a layer**. Choose a layer and an analysis, e.g. *Differential abundance* with
   "Compare groups by: diagnosis". Read the summary, then open "What this result does not show".
6. Try **Networks** and **Integration** the same way. Settings such as the grouping column are in the
   sidebar under **Analysis settings**.

From the command line the same demo is:

```bash
omiweave demo gut_demo --which gut
omiweave run gut_demo/omiweave.yaml -o gut_demo/results --offline
omiweave app gut_demo/results
```

## Step by step: your own data

**Before you start**, collect:

- the **sample table** (see below);
- for each method, the **final table** your pipeline wrote (see "Which files OmiWeave reads"),
  plus its extras where you have them: taxonomy and tree for amplicons; CheckM2, GTDB-Tk and DRAM
  for MAGs; a gene → function table for transcripts or proteins.

**1. Prepare the sample table.** One row per sample. The ID column must contain the sample names
exactly as they appear as column headers in your data tables (letters, digits, `_`, `-`).
Add one column per grouping and per measured variable:

```
sample_id   site   treatment   pH    temperature_C
S01         A      control     7.1   14.2
S02         A      warmed      6.9   17.8
S03         B      control     7.4   13.9
```

If your data tables use other names (e.g. Nanopore barcodes), make a two-column **sample map**
(`barcode01 → S01`) and add it to the layer.

If a measurement applies to a group of samples (e.g. one chemistry value per site), put it in the
sample table as a column and repeat the value for every sample of that site. (In the project file
it can also be kept in its own table and joined; see docs/configuration.md, `samples.join`.) Avoid
`/` in column names; it is replaced by a look-alike character.

**2. Open New project** in the app (left menu). It has five steps:

1. *Project*: a name and a folder. Everything is saved there.
2. *Samples*: upload the sample table (or type its path), then tell OmiWeave which column holds the
   IDs, which columns are groups, which are measured variables, and whether samples are repeated
   per subject, site, core or plot. Check the preselected groups: a group has a few categories
   (treatment, site, diagnosis); a column with one value per subject or per barcode is not a group.
3. *Layers*: if a pipeline wrote all your tables into one results folder (nf-core/ampliseq,
   nf-core/taxprofiler, nf-core/mag, Emu, HUMAnN), open **Add layers from a pipeline results
   folder**, type the folder's path and tick the layers to add. Otherwise add one table at a time. OmiWeave recognises the common formats and fills in what the
   table is; check the data type, add the optional extra files, and press **Check and add this
   layer**. It reads the file exactly as the final build will and tells you how many samples
   matched. If none match, the sample IDs differ between the table and the sample table. Columns of
   the file that are not in your sample table are ignored (normal when you use part of a public
   dataset). For a function table, say whether it comes from a metagenome, a metatranscriptome or a
   metaproteome: activity ratios (RNA/DNA, protein/RNA) need this. For 16S, chloroplast and
   mitochondria are removed unless you untick the box.
4. *Settings*: the taxonomic rank, permutations, networks, and optionally a reference group (e.g.
   controls) for the reference-distance score.
5. *Run*: OmiWeave writes `omiweave.yaml`, builds the project and runs every analysis. Keep the
   tab open. When it finishes, the results open in the app and an HTML report is in the
   `results` folder.

Files larger than a few hundred MB are better given as a path than uploaded.

**3. Read the results.** Start with **Overview** (what was loaded), then **Results** (every
analysis, already computed, with the project's settings). Use **Explore a layer**, **Networks** and **Integration** to change
settings and recompute; the settings in the sidebar apply to these recomputations only. Each result
has a "How to read this" note.

**4. Re-run later.** The folder holds `omiweave.yaml`; `omiweave run omiweave.yaml -o results`
repeats everything. Edit the YAML for options the wizard does not show (docs/configuration.md).

## Which files OmiWeave reads

<!-- INPUTS -->

All tables may be tab-separated or CSV, and gzipped (`.gz`). Samples in columns, features in rows.

## How to read each analysis

<!-- ANALYSES -->

## Designs: gradients, groups, repeated samples

- **Groups only** (e.g. treatments): set the group columns; differential abundance, PERMANOVA and
  biomarkers compare them.
- **Gradients** (depth, distance, time, a concentration): list the variables as measured variables.
  Environment tests and networks use them. For networks along a gradient, remove the shared response
  first (Settings → "Remove the shared response to these variables"), or taxa are linked only because
  they follow the same gradient.
- **Repeated samples** (several per subject, site, core or plot): name the column in step 2. Tests of
  groups that are constant within a subject (e.g. diagnosis) then use the subjects as replicates.
  For groups that change within a subject (e.g. visit, before and after a treatment), each
  subject is compared with itself: subject differences do not enter, and the labels are shuffled
  only within subjects for the p-value.
- **Replicates of one measurement** (several samples share one chemistry value): environment tests
  average the community per measurement automatically and say so in the caveats.

## Do I need a server?

Usually not. The heavy work (read processing, assembly, binning, annotation) happens upstream, before
OmiWeave. OmiWeave itself works on the final tables, which are small. If you start from raw reads, the page **Run the pipelines** (or `omiweave prepare`)
writes ready-to-run nf-core/ampliseq, taxprofiler and mag runs for your server (see the README, *Starting from raw
reads*); each run ends by writing an OmiWeave project you can copy to your laptop. Two real projects, measured on
our server (one process; a laptop core is usually somewhat slower):

| Project | Samples × layers | Full run (999 permutations, 3 network methods) | Memory |
|---|---|---|---|
| Sediment study: 4 amplicon layers, MAGs, geochemistry | 70 × 6 | 8 min (5 min of it one glasso network) | 0.4 GB |
| Human gut cohort: metagenome, metatranscriptome, proteome | 187 × 6 | 4 min | under 1 GB |

On a laptop:

- Keep **Quick first look** on in New project (199 permutations, Spearman networks, no MOFA). Then run
  the slower methods one at a time from the Networks and Integration pages, only where you need them.
- Large public tables (thousands of samples) are fine: OmiWeave reads only the samples listed in your
  sample table.
- Use fewer features in networks (`network_top_features`) if a network takes long.

A bigger computer helps when you want many glasso networks, 999+ permutations on hundreds of samples,
or MOFA on many layers. Then run `omiweave run` there and copy the `results` folder to your laptop:
`omiweave app results` opens it without recomputing anything.

## Install and start

```bash
git clone https://github.com/YiannisGal/omiweave && cd omiweave
pip install -e ".[app,mofa]"      # Python 3.10 or newer
omiweave app                     # then open http://localhost:8501
```

On a remote server, start the app there and open a tunnel from your laptop:

```bash
omiweave app --port 8501                         # on the server
ssh -N -L 8501:localhost:8501 you@server          # on your laptop, then open http://localhost:8501
```

The app listens only on the computer it runs on (`127.0.0.1`), so it is not visible to others on
the network. Use `--host 0.0.0.0` only on a trusted network: the app has no password.

## Questions and problems

**"None of the sample columns match"** — the column headers of the data table are not the IDs in
the sample table. Compare the two (spaces, `-` vs `_`, prefixes such as `barcode`). Use a sample map
or rename the columns.

**"N columns are not in your sample table"** — the file has more samples than your project (common
with public datasets). Those columns are ignored; nothing to do unless you expected them to match.

**I cannot choose my subject column for repeated samples** — the wizard offers columns where at
least half of the samples share their value with another sample and that have at least five
values. Otherwise write `strata: <column>` under `analysis:` in `omiweave.yaml` and re-run.

**An analysis says "Not applicable"** — it lists why (too few samples, only one group, no shared
samples between layers). This is not an error.

**PERMANOVA p is never below 0.01** — with few samples or few subjects there are only so many ways
to shuffle them; `distinct_splits` in the table gives the number. More permutations do not help.

**The networks look like hairballs** — use fewer features (`network_top_features`), a stricter
threshold (`network_min_abs_r`), glasso, or remove the shared response to gradients.

**Taxa have names such as "Bathyarchaeia (class) unclassified"** — the feature was not assigned at
the chosen rank; it is grouped under its deepest known rank instead of being dropped.

**Different databases name the same taxon differently** (SILVA, NCBI, GTDB) — OmiWeave harmonises
names when it compares layers (e.g. `Bacillus_A` and `Bacillus`), and keeps the original names in
each layer.

**Where is everything written?** — in the project folder: `omiweave.yaml`, `inputs/` (uploads),
`results/` (`project.h5mu`, `omiweave_report.html`, one folder per analysis with TSV tables and
figures, `run_summary.tsv`).
