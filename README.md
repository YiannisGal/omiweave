<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/omiweave-logo-dark.png">
    <img src="docs/images/omiweave-logo.png" alt="OmiWeave" width="340">
  </picture>
</h1>

**Explore and combine the omics data of a microbial community, in your browser.**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24741559.svg)](https://doi.org/10.5281/zenodo.24741559)
[![tests](https://github.com/YiannisGal/omiweave/actions/workflows/tests.yml/badge.svg)](https://github.com/YiannisGal/omiweave/actions/workflows/tests.yml)
![Python 3.10–3.14](https://img.shields.io/badge/python-3.10–3.14-blue)
![Linux | Windows | macOS](https://img.shields.io/badge/os-Linux%20%7C%20Windows%20%7C%20macOS-lightgrey)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

You studied a microbial community with one or more methods (16S/18S/ITS amplicons, shotgun metagenomes,
genomes from metagenomes (MAGs), isolates, metatranscriptomes, metaproteomes, metabolomes) and recorded
facts about your samples (treatment, site, pH, depth, time, diagnosis …). Your pipelines (QIIME 2, DADA2,
Emu, Kraken2/Bracken, MetaPhlAn, CoverM, HUMAnN, MaxQuant …) have written their final tables.

OmiWeave takes those tables as they are, puts them into one project and analyses each of them and all of
them together. Every result says in plain words what it found **and what it does not show**. No
programming is needed: a step-by-step wizard in the app plugs your files in.

![The overview of a project: one band per data layer](docs/images/overview.png)

**Contents:** [What it answers](#what-it-answers) · [What your computer needs](#what-your-computer-needs) ·
[Install](#install) · [Start the app](#start-the-app) · [Use it with your data](#use-it-with-your-data) ·
[Command line](#command-line) · [Input files](#input-files) · [Results](#what-you-get) ·
[Problems](#if-something-goes-wrong) · [Cite](#how-to-cite)

> Status: version 0.1, in active development. Tested on synthetic data and on two real multi-omics
> datasets (an environmental sediment study and a public human gut cohort). Results and options may still
> change between versions; please report problems as GitHub issues.

## What it answers

| Question | Analysis |
|---|---|
| What is in my samples? | composition (bars, heatmaps), core members |
| How diverse are they? | alpha diversity, compared between groups and against measured variables |
| Do groups differ? | beta diversity (PCoA, PERMANOVA, PERMDISP), differential abundance, biomarkers (LEfSe-style) |
| What goes with my measurements? | Mantel, envfit, db-RDA, BIO-ENV, taxon–variable correlations |
| How far is each sample from a reference state? | distance to reference samples (e.g. controls, unimpacted sites, time zero) |
| What co-occurs, what excludes? | attraction and repulsion networks (correlation, proportionality, graphical lasso), modules, hubs |
| Do my methods agree? | layer concordance, method comparison, taxon evidence across layers and isolates |
| What is active? | RNA/DNA and protein/RNA ratios of shared functions |
| What structure is shared by all data? | multiple factor analysis (MFA), MOFA+ |

It handles the common study designs: **groups** (treatments, sites, cases and controls), **gradients**
(depth, distance, time, concentrations), **repeated samples** (several per subject, site, core or plot:
the subjects, not the samples, are the replicates) and **replicates of one measurement** (several samples
sharing one chemistry value). Data are treated as compositional where they are (CLR, Aitchison distance),
and proteomic or metabolomic intensities as intensities, with missing values kept missing.

## What your computer needs

| | Minimum | Recommended |
|---|---|---|
| System | Windows 10 or 11, macOS, or Linux (64-bit) | |
| Python | 3.10 to 3.14 | 3.12 |
| Memory (RAM) | 4 GB | 8 GB for many layers or hundreds of samples |
| Disk | about 1 GB for OmiWeave and the libraries it uses, plus your data | |
| Processor | any from the last 10 years | |
| Browser | a current Chrome, Firefox, Edge or Safari | |
| Internet | only to install | |

You do **not** need a server for usual projects. The heavy steps (read processing, assembly, binning,
annotation) happen in your upstream pipelines; OmiWeave works on their final tables. Two real projects,
measured on our server with every analysis switched on:

| Project | Samples × layers | Time | Memory |
|---|---|---|---|
| Sediment study (four amplicon layers, MAGs, geochemistry) | 70 × 6 | 8 min, 5 of them for one glasso network | 0.4 GB |
| Human gut cohort (metagenome, metatranscriptome, metaproteome) | 187 × 6 | 4 min | under 1 GB |

The app's default **Quick first look** (199 permutations, Spearman networks, no MOFA) is faster still; the
slower methods can be run one at a time afterwards. For very large projects you can run OmiWeave on a
bigger computer and open the results on your laptop (see [Command line](#command-line)).

All tests run automatically on Linux, Windows and macOS for every change.

## Install

You install OmiWeave once. It takes about five minutes.

### 1. Install Python (if you do not have it)

Check first: open a terminal (Windows: *PowerShell*; macOS: *Terminal*; Linux: any terminal) and type
`python --version` (Windows) or `python3 --version` (macOS, Linux). If it prints 3.10 or higher, go to step 2.

- **Windows:** download Python 3.12 from [python.org/downloads](https://www.python.org/downloads/) and
  run the installer. On the first screen tick **"Add python.exe to PATH"**. Then close and reopen PowerShell.
- **macOS:** download Python 3.12 from [python.org/downloads](https://www.python.org/downloads/) and run
  the installer (or `brew install python@3.12` if you use Homebrew).
- **Linux:** use your package manager, e.g. on Ubuntu/Debian `sudo apt install python3 python3-venv python3-pip`.

Using conda instead? `conda create -n omiweave python=3.12 && conda activate omiweave`, then go to step 3.

### 2. Make a separate environment for OmiWeave

This keeps OmiWeave and its libraries apart from everything else on your computer.

Windows (PowerShell):
```powershell
py -3.12 -m venv omiweave-env
omiweave-env\Scripts\activate
```
If PowerShell refuses to run the activation script, run once
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` and try again.

macOS and Linux:
```bash
python3 -m venv omiweave-env
source omiweave-env/bin/activate
```

Your prompt now starts with `(omiweave-env)`.

### 3. Install OmiWeave

With Git installed:
```bash
pip install "omiweave[app,mofa] @ git+https://github.com/YiannisGal/omiweave"
```

Without Git: on this page click **Code → Download ZIP**, unzip it, then in the terminal go into the
unzipped folder (`cd omiweave-main`) and run:
```bash
pip install ".[app,mofa]"
```

`app` installs the web app, `mofa` the MOFA+ integration. Check the installation:
```bash
omiweave --version
```

**Later, every time you want to use it:** open a terminal, activate the environment (step 2, second
line only) and start the app.

## Start the app

```bash
omiweave app
```

Open <http://localhost:8501> in your browser. The app runs on your computer only; your data do not
leave it. Stop it with `Ctrl+C` in the terminal.

![The Home page: three ways in, depending on where your data are](docs/images/home.png)

**First time?** On the *Home* page pick one of the two demos and click *Open the demo*; on the project's
Overview click *Run every analysis*, then *Read the results*:

- **Gut cohort**: 16 people (cases and controls) sampled at three visits; 16S, MetaPhlAn, HUMAnN and
  metabolites. Cases have fewer butyrate producers and more Enterobacteriaceae.
- **Sediment core**: 24 samples along a chemical gradient; seven layers from 16S to proteins.

The demos are made-up data with known effects built in, so you can see what each result looks like.
The **Guide** page in the app explains every word and every result; the same text is in
[docs/guide.md](docs/guide.md).

![Differential abundance in the app, with the summary, caveats and a "How to read this" note](docs/images/explore.png)

## Use it with your data

### Before you start, prepare

1. **A sample table**: one row per sample, saved as tab-separated text (`.tsv`/`.txt`) or CSV. One column
   holds the sample IDs **exactly as they appear as column names in your data tables**; the other columns
   describe the samples: groups to compare and measured variables.

   ```
   sample_id   site   treatment   pH    temperature_C
   S01         A      control     7.1   14.2
   S02         A      warmed      6.9   17.8
   S03         B      control     7.4   13.9
   ```

   If your data tables use other names (e.g. Nanopore barcodes or read-file names), make a two-column
   *sample name map* (`barcode01 → S01`); you add it with the layer. Values measured per site, plot or
   depth (e.g. chemistry) go into the sample table as columns, repeated for every sample of that site.
   Avoid `/` in column names (it is replaced by a look-alike character).

2. **The final tables of your pipelines** (see [Input files](#input-files)), with their extras where you
   have them: taxonomy and tree for amplicons; CheckM2, GTDB-Tk and DRAM for MAGs; a gene → function
   table for transcripts or proteins.

### Then, in the app: New project

![Step 2 of New project: the sample table](docs/images/new_project.png)

1. **Project.** Give it a name and a folder; everything is saved there.
2. **Samples.** Upload the sample table (or type its path). Choose the ID column, the groups, the
   measured variables, and whether several samples come from the same subject, site, core or plot.
3. **Layers.** Point to a pipeline results folder (nf-core/ampliseq, taxprofiler, mag, Emu, HUMAnN) to
   add all its layers at once, or add one table at a time. OmiWeave recognises the common formats from the file itself and
   fills in what the table is; check the data type, add the optional files and press **Check and add this
   layer**. It reads the file exactly as the final build will and tells you how many samples matched.
4. **Settings.** Keep *Quick first look* on for a first pass. Optionally choose network settings and a
   reference group (e.g. controls).
5. **Run.** OmiWeave writes the project file (`omiweave.yaml`), builds the project and runs every analysis
   with a progress bar. The results open in the app; an HTML report is saved in the `results` folder.

For files larger than a few hundred MB, type the path instead of uploading.

### Read the results

- **Overview**: what was loaded, per layer.
- **Results**: every analysis, already computed. Each has a summary, the figures, the tables (download
  as TSV), *What this result does not show*, and *How to read this*.
- **Explore a layer**, **Networks**, **Integration**: change settings and recompute single analyses;
  the slower methods (glasso networks, MOFA) are here.

![An attraction network of the sediment demo, two modules](docs/images/networks.png)

## Command line

Everything the app does is also available in the terminal, for scripts, servers and pipelines:

```bash
omiweave demo gut_demo --which gut                                # or: --which sediment
omiweave validate gut_demo/omiweave.yaml                           # check a project file
omiweave scan path/to/pipeline/results -w my_project              # find layers, write a project file
omiweave prepare reads.tsv -s samples.tsv -o runs --skip-cutadapt # nf-core samplesheets + run scripts (below)
omiweave run gut_demo/omiweave.yaml -o gut_demo/results --offline  # all analyses + HTML report
omiweave app gut_demo/results                                      # open the results in the app
```

The project file written by the app is the same one you could write by hand; every option is described
in [docs/configuration.md](docs/configuration.md).

**Starting from raw reads:** OmiWeave does not process reads itself, but it prepares the nf-core runs that do.
List your read files in one table (`sample`, `data` = amplicon or metagenome, `platform` = illumina, ont,
pacbio_hifi, …, `fastq_1`, optional `fastq_2`) and run `omiweave prepare`, or use the page *Run the pipelines* in the app, which also builds the table from a
folder of FASTQ files. It writes one folder per pipeline
(nf-core/ampliseq for amplicons; nf-core/taxprofiler, short and long reads separately, and nf-core/mag for
metagenomes) with the samplesheet, the parameters and a `run.sh`. Each `run.sh` runs the pipeline (needs Nextflow
and Docker, Singularity or Conda; `PROFILE=singularity bash run.sh`) and then writes an OmiWeave project from its
results. taxprofiler needs your databases sheet (`--databases`); ampliseq needs the primers (`--primer-fwd`,
`--primer-rev`). Details: [docs/upstream.md](docs/upstream.md). These pipelines need a server or a large workstation.

**Set up a computer for the pipelines:** the app's *Set up this computer* page (or `omiweave setup`) checks Nextflow,
Docker/Singularity/Conda and the nf-core pipelines, and installs what is missing into `~/.omiweave` with one click,
without administrator rights (Docker excepted). It can also download a ready Kraken2/Bracken database. Then *Run the
pipelines → Run everything* starts the whole chain on that computer, with progress bars.

**Metaproteomics:** `omiweave protein-db` builds a search database per sample from the sample's own assembly or MAGs
(plus UniProt proteomes, your FASTA and the cRAP contaminants), a pooled one, and a map from every protein to its
sample and MAG.

**Unattended:** `omiweave auto reads.tsv -s samples.tsv -o out …` runs every pipeline, merges the results into one
project, runs every analysis and writes the report, with `out/SUMMARY.md` saying how it went. `omiweave watch inbox/
-s samples.tsv -o out …` does the same whenever new reads arrive in a folder (or from cron with `--once`).

**Running on a server or a big workstation:** install OmiWeave there in the same way, run
`omiweave run ... -o results`, copy the `results` folder to your laptop and open it with
`omiweave app results`; nothing is recomputed. To use the app running on a server from your laptop, open
an SSH tunnel:

```bash
omiweave app /path/to/results --port 8501         # on the server
ssh -N -L 8501:localhost:8501 you@server           # on your laptop, then open http://localhost:8501
```

The app has no password and by default listens only on the computer it runs on; do not expose it to
the internet. A Nextflow wrapper and a Dockerfile are included for pipelines (`nextflow/`, `docker/`).

## Input files

| Data | Files OmiWeave reads |
|---|---|
| Amplicons (16S, 18S, ITS) | OTU/ASV table (+ taxonomy, + tree) from QIIME 2, DADA2, mothur, nf-core/ampliseq, USEARCH; Emu tables for Nanopore 16S |
| Shotgun read profiles | Kraken2/Bracken (combined or per sample), MetaPhlAn 2–4 |
| MAGs | CoverM genome tables (+ CheckM2, GTDB-Tk, DRAM or a KO × genome table) |
| Functions | HUMAnN pathways or gene families; KO/EC/COG tables (eggNOG-mapper, DRAM, …) |
| Transcripts | featureCounts, Salmon (+ gene → function table) |
| Proteins | MaxQuant `proteinGroups.txt`, FragPipe `combined_protein.tsv` (+ protein → function table) |
| Metabolites | any peak or compound table (MZmine, MS-DIAL, XCMS, …) |
| Isolates | a table of isolate IDs and their taxonomy (optional link to MAGs) |
| Sample information | a sample table; per-group tables (e.g. chemistry per site) can be joined |

Tables may be tab-separated or CSV and gzipped (`.gz`). Layers do not need to cover the same samples. The
full list with what each file looks like: [docs/guide.md](docs/guide.md#which-files-omiweave-reads).
OmiWeave does not process raw reads; [docs/upstream.md](docs/upstream.md) lists which outputs to keep from
common pipelines.

## What you get

In the project folder:

```
my_project/
├── omiweave.yaml            the project file (re-run with: omiweave run omiweave.yaml -o results)
├── inputs/                  files you uploaded in the app
└── results/
    ├── omiweave_report.html one interactive report with every result
    ├── project.h5mu         the project (all layers + sample table), opened by the app
    ├── run_summary.tsv      every analysis: ok / not applicable (with the reason) / failed
    ├── layers/              one folder per analysis and layer: TSV tables + figures
    └── integration/         analyses across layers
```

## If something goes wrong

| Problem | What to do |
|---|---|
| `omiweave: command not found` / not recognised | Activate the environment first (Install, step 2). |
| `pip` says the Python version is not supported | Use Python 3.10–3.14 (Install, step 1). |
| "N columns are not in your sample table" | Normal when your project uses part of a larger table (e.g. a public dataset); those columns are ignored. |
| "None of the sample columns match" | The column names of the data table differ from the IDs in the sample table (spaces, `-` vs `_`, prefixes). Add a sample name map or rename. |
| An analysis says "Not applicable" | It says why (too few samples, one group only, no shared samples). This is not an error. |
| The page does not load | Check the terminal for the address. If the port is busy: `omiweave app --port 8502`. |
| A run takes long | Keep *Quick first look* on; use fewer network features; run glasso and MOFA only where needed. |

More in the guide: [Questions and problems](docs/guide.md#questions-and-problems). Anything else: open an
issue on GitHub with the error message and `omiweave --version`.

## Documentation

- [docs/guide.md](docs/guide.md): the user guide (concepts, step by step, how to read every result, FAQ)
- [docs/configuration.md](docs/configuration.md): the project file, every option
- [docs/upstream.md](docs/upstream.md): inputs per data type and platform
- [docs/roadmap.md](docs/roadmap.md): what comes next

## How to cite

There is no paper yet. Please cite the software with the version you used (`omiweave --version`):

> Galiatsatos I. OmiWeave: exploration and integration of microbial multi-omics data. Zenodo.
> doi:[10.5281/zenodo.24741559](https://doi.org/10.5281/zenodo.24741559)

[CITATION.cff](CITATION.cff) has the details; GitHub's *Cite this repository* button formats them.

OmiWeave builds on the analysis design of MetaXplore; please also cite: Bel Mokhtar N, Asimakis E,
Galiatsatos I, Maurady A, Stathopoulou P, Tsiamis G (2024) Development of MetaXplore: an interactive tool
for targeted metagenomic analysis. *Curr. Issues Mol. Biol.* 46:4803–4814. doi:10.3390/cimb46050289

## License

MIT (see [LICENSE](LICENSE)). The OmiWeave mark (three data layers woven by two threads) is in
`src/omiweave/app/static/brand/`. Fonts: IBM Plex Sans and Spectral (SIL Open Font License), bundled so the
app works offline.
