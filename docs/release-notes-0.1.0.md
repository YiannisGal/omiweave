First public release of OmiWeave: explore and combine the omics data of a microbial community in your browser.

**What's in it**
- Reads the final tables of common pipelines: amplicon OTU/ASV tables (QIIME 2, DADA2, mothur, Emu), Kraken2/Bracken, MetaPhlAn, CoverM + CheckM2 + GTDB-Tk + DRAM, HUMAnN, KO/EC tables, featureCounts, Salmon, MaxQuant, FragPipe, metabolite tables.
- Per layer: composition, alpha and beta diversity (PERMANOVA, PERMDISP), differential abundance, LEfSe-style biomarkers, core members, environment tests (Mantel, envfit, db-RDA, BIO-ENV), reference distance, attraction/repulsion networks.
- Across layers: concordance, method comparison, taxon evidence, activity ratios, MFA, MOFA+.
- Designs: groups, gradients, repeated samples (subject-level and within-subject tests), replicates of one measurement.
- Web app with a step-by-step New project wizard and a built-in guide; command line, HTML report, Nextflow wrapper and Dockerfile.
- Runs on a laptop (Linux, Windows, macOS; Python 3.10–3.13).

**Install**
```
pip install "omiweave[app,mofa] @ git+https://github.com/YiannisGal/omiweave@v0.1.0"
omiweave app
```
See the README for step-by-step instructions per system.
