# Roadmap

| Milestone | Content | Server tasks |
|---|---|---|
| **M0** (done) | Package, readers, analyses, CLI, report, app, Nextflow wrapper, tests on synthetic data | — |
| **M1** First real data | First real datasets: an environmental sediment study (amplicons, MAGs, isolates, geochemistry) and a public gut cohort (DNA, RNA, protein); fix reader gaps | ST-001, ST-002, ST-003 |
| **M2** Upstream | Nextflow subworkflows that call ont16s, ont-mag-workflow, nf-core/ampliseq, nf-core/mag (short/long/hybrid), nf-core/metatdenovo, quantms, and write the OmiWeave config automatically; samplesheet with platform/read type per run | ST-004+ |
| **M3** Methods | Partial correlations (condition on depth/env), variance partitioning, ALDEx2-style Monte-Carlo CLR, DIABLO-like supervised integration, genome-resolved activity (metaT reads mapped to MAGs → per-MAG RNA/DNA), isolate ↔ OTU ↔ MAG linking by sequence identity/ANI | — |
| **M4** Release | Docs site, CI on GitHub Actions, container on GHCR, Zenodo DOI, public web deployment (like metaxplore.eu), manuscript | — |
