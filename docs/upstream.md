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
| Metatranscriptome | Illumina, ONT cDNA | nf-core/metatdenovo, SqueezeMeta, HUMAnN | gene counts + gene→KO, or KO table | `featurecounts`/`salmon` + `feature_annotation` + `aggregate_by: KO`, or `humann` | RNA / metatranscriptome / function |
| Isolate / single-species transcriptome | any | nf-core/rnaseq | featureCounts / Salmon | `featurecounts` / `salmon` | RNA / transcriptome / gene |
| Metaproteome / proteome | MS | MaxQuant, FragPipe, quantms | `proteinGroups.txt` / `combined_protein.tsv` (+ protein→KO) | `maxquant` / `fragpipe` | protein / metaproteome / function |
| Metabolome | MS/NMR | any | feature table | `metabolite_table` | metabolite / metabolome / metabolite |
| Isolates | — | culturomics + genome QC | isolate table (`isolate_id`, `taxonomy`, optional `linked_mag`, `best_otu`) | `isolates:` key | — |
| Environment | — | — | sample table columns | `samples:` + `environment:` | — |

**Finding the layers automatically:** `omiweave scan <results folder>` (or *Add layers from a pipeline
results folder* in the app) looks for the documented outputs of nf-core/ampliseq
(`qiime2/abundance_tables/feature-table.tsv`, `qiime2/taxonomy/taxonomy.tsv`, `qiime2/phylogenetic_tree/tree.nwk`,
or `dada2/ASV_table.tsv` + `dada2/ASV_tax.<db>.tsv`), nf-core/taxprofiler
(`bracken/<db>/bracken_<db>_combined_reports.txt`, `metaphlan/metaphlan_<db>_combined_reports.txt`, and `taxpasta/<tool>_<db>.tsv` for the other profilers, e.g. Kraken2, Kaiju, Centrifuge, mOTUs, KMCP, ganon; format `taxpasta`), nf-core/mag
(`GenomeBinning/depths/bins/bin_depths_summary.tsv`, `GenomeBinning/QC/checkm2_summary.tsv`,
`Taxonomy/GTDB-Tk/gtdbtk_summary.tsv`; format `mag_depths`), Emu (`emu-combined-<rank>-counts.tsv`) and HUMAnN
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
| `group` | optional; nf-core/mag co-binning group (default: all samples in group 0) |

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
  `omiweave scan results -s ../samples.tsv -w project`.

**Hybrid and mixed read types:** a hybrid MAG set is one layer with `read_type: hybrid`.
The same samples sequenced on two platforms are two layers; `method_comparison` then quantifies
how they differ at a shared rank.

**Making function layers comparable across DNA, RNA and protein:** annotate all three to the same
identifiers (KEGG KO recommended) so `activity` can compute RNA/DNA and protein/RNA ratios.
