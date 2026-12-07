# Upstream pipelines → OmiWeave inputs

OmiWeave starts where read processing ends (D-001). Each row is one **layer** in the project YAML.

| Data | Platform / reads | Upstream pipeline (suggested) | Output file | `format` | `omic` / `assay` / `feature_type` |
|---|---|---|---|---|---|
| 16S/18S/ITS full-length amplicons | ONT, long | ont16s (Emu) | `emu/emu-combined-genus-counts.tsv` | `emu` | DNA / amplicon / taxon |
| 16S/ITS amplicons | Illumina, short | nf-core/ampliseq, QIIME2, DADA2, MetaXplore inputs | ASV/OTU table (+ taxonomy, tree) | `otu_table` | DNA / amplicon / taxon |
| 16S full-length amplicons | PacBio HiFi, long | nf-core/ampliseq (`--pacbio`), DADA2 | ASV table (+ taxonomy) | `otu_table` | DNA / amplicon / taxon |
| Metagenome read profiles | any | Kraken2+Bracken / MetaPhlAn / sylph | Bracken combined or per-sample files / MetaPhlAn merged (2–4, .gz) / table | `bracken` / `metaphlan` / `feature_table` | DNA / metagenome / taxon |
| MAG abundance + quality + taxonomy | ONT (ont-mag-workflow), Illumina or hybrid (nf-core/mag) | CoverM, CheckM2, GTDB-Tk | `coverm genome` table, `quality_report.tsv`, `gtdbtk.*.summary.tsv` | `coverm` (+`checkm2`, `gtdbtk`) | DNA / mag / genome |
| MAG functions | any | DRAM, KofamScan | DRAM `annotations.tsv` or a KO × genome count matrix → derived `<layer>_ko` | `genome_functions:` (alias `dram:`) on the MAG layer | DNA / mag / function |
| Metagenome functions | any | HUMAnN, eggNOG/KofamScan + counts | KO/pathway table | `humann` / `ko_table` | DNA / metagenome / function |
| Metatranscriptome | Illumina, ONT cDNA | nf-core/metatdenovo, SqueezeMeta, HUMAnN | metatdenovo `summary_tables/<assembly>.<set>.counts.tsv.gz` (+ `overall_stats`); gene counts + gene→KO, or KO table | `metatdenovo`, or `featurecounts`/`salmon` + `feature_annotation` + `aggregate_by: KO`, or `humann` | RNA / metatranscriptome / gene or function |
| Isolate / single-species transcriptome | any | nf-core/rnaseq | featureCounts / Salmon | `featurecounts` / `salmon` | RNA / transcriptome / gene |
| Metaproteome / proteome | MS | MaxQuant, FragPipe, nf-core/quantms | `proteinGroups.txt` / `combined_protein.tsv` / quantms `proteomicslfq/*_openms.mzTab` (+ OpenMS design) (+ protein→KO) | `maxquant` / `fragpipe` / `mztab` | protein / metaproteome / protein |
| Metabolome | MS/NMR | any | feature table | `metabolite_table` | metabolite / metabolome / metabolite |
| Isolates | — | culturomics + genome QC | isolate table (`isolate_id`, `taxonomy`, optional `linked_mag`, `best_otu`) | `isolates:` key | — |
| Environment | — | — | sample table columns | `samples:` + `environment:` | — |

**Finding the layers automatically:** `omiweave scan <results folder>` (or *Add layers from a pipeline
results folder* in the app) looks for the documented outputs of nf-core/ampliseq
(`qiime2/abundance_tables/feature-table.tsv`, `qiime2/taxonomy/taxonomy.tsv`, `qiime2/phylogenetic_tree/tree.nwk`,
or `dada2/ASV_table.tsv`; taxonomy from QIIME 2 if it ran, otherwise DADA2's `dada2/ASV_tax_species.<db>.tsv` or `ASV_tax.<db>.tsv`, which use the same ASV IDs), nf-core/taxprofiler
(`bracken/<db>/bracken_<db>_combined_reports.txt`, `metaphlan/metaphlan_<db>_combined_reports.txt`, and `taxpasta/<tool>_<db>.tsv` for the other profilers, e.g. Kraken2, Kaiju, Centrifuge, mOTUs, KMCP, ganon; format `taxpasta`; `sylph/sylph_<db>_combined_reports.tsv`, read as MetaPhlAn with read-file columns mapped to samples through the samplesheet; `melon/<db>/<sample>_<db>/*.tsv`, format `melon`), nf-core/mag
(`GenomeBinning/depths/bins/bin_depths_summary.tsv`, `GenomeBinning/QC/checkm2_summary.tsv`,
`Taxonomy/GTDB-Tk/gtdbtk_summary.tsv`; format `mag_depths`), nf-core/metatdenovo (`summary_tables/<assembly>.locus_consolidate.counts.tsv.gz`, else the ORF caller's table, + `overall_stats`; format `metatdenovo`; samples merged from several runs, written as `<sample>_1`, are renamed back), function layers from its annotation summaries: `<assembly>.<set>.kofamscan.tsv.gz` → KO (score ≥ the KO's threshold), `dbcan.tsv.gz` → CAZy families (≥ 2 tools), `emapper.tsv.gz` → COG categories; reads of each ORF summed per function, D-048), nf-core/quantms (`proteomicslfq/*_openms.mzTab` with the experimental design from `pipeline_info/`; format `mztab`), Emu (`emu-combined-<rank>-counts.tsv`) and HUMAnN
joined tables, and recognises other tables by their content. With `-w <folder>` it writes a project file; the sample
table is `-s samples.tsv`, or, if not given, taken from the run itself: the nf-core run parameters
(`pipeline_info/params_*.json`) point to the samplesheet and, for nf-core/ampliseq, to the `--metadata` table (ID
column), which is used as is. File columns of the samplesheet are dropped. The run parameters also set the platform:
ampliseq `--sequencing_type` pacbio/nanopore/iontorrent, taxprofiler `instrument_platform`, nf-core/mag long and short
reads (hybrid).

**Running the pipelines from OmiWeave (D-038):** `omiweave prepare reads.tsv -s samples.tsv -o runs` writes
`runs/<pipeline>/{samplesheet.csv, params.yaml, run.sh}` for the pinned releases nf-core/ampliseq 3.1.0,
taxprofiler 2.0.1 and mag 5.5.0. The reads table has one row per FASTQ file or pair:

| column | meaning |
|---|---|
| `sample` | sample ID, as in the first column of the sample table (ampliseq: letters, digits, `_`, starting with a letter) |
| `data` | `amplicon` → ampliseq; `metagenome` → taxprofiler and mag |
| `platform` | `illumina`, `ont`, `ont_hq`, `pacbio_hifi`, `pacbio_clr`, `iontorrent`, `bgiseq`/`dnbseq`, `element` |
| `fastq_1`, `fastq_2` | gzipped reads; `fastq_2` only for paired short reads; paths relative to the table are allowed |
| `run` | optional; several files of one sample need different run IDs (merged by the pipelines) |
| `group` | optional; nf-core/mag co-binning group (default: samples with the same short/long platforms form one group) |

- ampliseq: one platform and one read layout per run; `--sequencing_type` is set from the platform; primers are
  required (or `--skip-cutadapt`); `--metadata` is the sample table when it has a non-numeric column with
  repeated values; `--amplicon-db` sets `--dada_ref_taxonomy`.
- taxprofiler: short and long reads go to separate runs (`taxprofiler_short`, `taxprofiler_long`), as its documentation
  advises; `--run_<tool>` is set for every tool in the databases sheet (rows filtered by `db_type` if present);
  `--run_profile_standardisation` writes the taxpasta tables; `--perform_runmerging` gives one profile per sample; sylph needs `--sylph-taxonomy` (otherwise it is left out); `--taxonomy-dir` (NCBI taxdump) adds names and ranks.
- mag: short and long reads of the same sample and run share one row (hybrid); `--run_checkm2` is on. Without a
  `group` column, samples with the same short/long platforms form one group (mag needs one platform combination per
  group). Sample IDs made only of digits are rejected by mag's schema: rename them (e.g. `S2611`).
- Each `run.sh` runs `nextflow run nf-core/<pipeline> -r <version> -profile ${PROFILE:-docker} -params-file
  params.yaml -resume "$@"` (extra Nextflow options pass through, e.g. `-c resources.config`), then
  `omiweave scan results -s samples.tsv -w project` (`samples.tsv` in the run folder holds only that run's samples).

**Hybrid and mixed read types:** a hybrid MAG set is one layer with `read_type: hybrid`.
The same samples sequenced on two platforms are two layers; `method_comparison` then quantifies
how they differ at a shared rank.

**Making function layers comparable across DNA, RNA and protein:** annotate all three to the same
identifiers (KEGG KO recommended) so `activity` can compute RNA/DNA and protein/RNA ratios.

**Unattended runs (D-044).** `omiweave auto reads.tsv -s samples.tsv -o out [prepare options] [--nf-config limits.config]
[--profile singularity] [--parallel]` does everything in one go: `prepare` → each `run.sh` (Nextflow `-resume`; log in
`out/runs/<pipeline>/pipeline.log`) → the layers of all finished runs merged into one project (`out/project/omiweave.yaml`)
→ every analysis and the HTML report (`out/project/results/`). A failed pipeline does not stop the others.
`out/status.json` (machine-readable) and `out/SUMMARY.md` say what ran, what failed and where the report is; the exit
code is 0 only when every pipeline finished and no analysis failed. Start it in `tmux` or with `nohup` on the server.

`omiweave watch inbox/ -s samples.tsv -o out [same options]` checks the inbox every `--interval` minutes (default 5).
When FASTQ files (or a `reads.tsv`) were added or changed and nothing has changed for `--settle` minutes (default 10),
or a file named `READY` appears, it runs `auto` on everything in the inbox; Nextflow reuses the work already done.
Without a `reads.tsv` the reads table is built from the file names (`--data`, `--platform`). Reads of samples not yet
in the sample table wait until they are added. `--once` checks one time, for cron, e.g.
`*/15 * * * * omiweave watch /data/inbox -s /data/samples.tsv -o /data/auto --once >> /data/auto/watch.log 2>&1`.
Note: mag bins per group across samples, so a new sample re-runs the binning of its group. A sample whose reads arrive before it is in the sample table is left out and run as soon as the table lists it. A
failed run is repeated when the inbox or the sample table changes, or when a file named `READY` is put in the inbox
(`READY` also starts a run without waiting for the inbox to settle); `--once` exits 1 after a failed run.

**Metaproteome search databases (D-047).** `omiweave protein-db -o db --mag <mag results> [--source assembly|bins]
[--uniprot UP000005640] [--fasta own.faa] [--contaminants crap|<fasta>|none] [--samples S1,S2]` (or *Run the pipelines →
Metaproteome: build the search database* in the app) writes one database per sample: the proteins predicted on that
sample's own assembly (`Annotation/Prodigal/<assembler>/<sample>/<assembler>-<sample>_prodigal.faa.gz` in mag 5.5, all contigs; recommended) or on its MAGs
(`Annotation/Prokka/<assembler>/<bin>/*.faa`), plus shared proteomes (UniProt, own FASTA) and the cRAP contaminants
(`CONTAM_` prefix). `--uniprot` takes a proteome ID or any UniProtKB query; add `AND reviewed:true` for Swiss-Prot only (e.g. `organism_id:9606 AND reviewed:true`: about 20 000 instead of 83 000 human proteins). Identical sequences are written once; `all_samples.fasta` pools all samples; `protein_map.tsv` says
which sample, source and MAG every protein comes from (`also_in`: other bins with the identical protein); `protein_taxonomy.tsv` (when mag ran GTDB-Tk) gives each MAG protein its MAG(s) and GTDB lineage — set it as `protein_taxonomy:` on the quantms layer to see which genomes the detected proteins come from; `database_summary.tsv` counts them and warns above 2 million
proteins. Decoys are left to the search engine (quantms `--add_decoys`). quantms searches one database per run: the
pooled one for a single run, or one run per sample with its own database. `omiweave auto` builds these databases from
the assemblies whenever its mag run finishes (`<out>/protein_db/`).

**Practical notes from the test runs (ST-022, ST-024):**
- ampliseq: DADA2 taxonomy assignment needs about 20 GB RAM with the default reference; with less it runs for hours.
- mag: give decimal parameters (e.g. `gtdbtk_min_completeness`) in `params.yaml` or a `-c` config, not on the command
  line (mag 5.5.0 compares them as text). On test-size data mag fails on empty assemblies and tiny bins; its own
  `test_hybrid` profile adds `--skip_flye --skip_metamdbg --skip_comebin --skip_gtdbtk`. Real data normally need none.
- quantms: the current nf-core release (1.2.0, 2023) runs only with Nextflow < 24 (`NXF_VER=23.10.1 nextflow run …`).
  It writes no MSstats protein table; OmiWeave reads the protein abundances from the mzTab file. TMT and DIA runs: OmiWeave reads the MSstats table (`out_msstats.csv`; peptides → proteins per BioReplicate by median polish; TMT mixtures are not normalised to each other) and, for DIA, DIA-NN's `*.pg_matrix.tsv` (preferred; DIA-NN's own MaxLFQ). `prepare` does not
  write quantms runs yet.
- metatdenovo: function layers need its annotation steps (`--skip_kofamscan false --skip_dbcan false --skip_eggnog false`);
  their databases take about 62 GB (eggNOG 48, KOfam 7.3, dbCAN 7.0) and the KOfam host is slow (ST-027).
