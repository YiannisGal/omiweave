#!/usr/bin/env nextflow
/*
 * OmiWeave Nextflow wrapper.
 *
 * Runs the OmiWeave steps as separate, cached, resumable processes:
 *   VALIDATE -> BUILD (all layers -> project.h5mu) -> ANALYSE (per-layer + integration) -> REPORT
 *
 * The project directory (the folder that holds the YAML and, ideally, all tables it
 * references with relative paths) is staged as one input, so the run works in Docker.
 *
 *   nextflow run nextflow/main.nf -profile docker --config_yaml /path/to/project/omiweave.yaml --outdir results
 *
 * Upstream read processing (ONT/Illumina/PacBio amplicons, metagenomes, metatranscriptomes,
 * proteomics) is done by dedicated pipelines; see docs/upstream.md for which pipeline
 * produces which OmiWeave input.
 */
nextflow.enable.dsl = 2

params.config_yaml = null
params.outdir      = 'results'
params.offline     = true
params.only        = ''

process VALIDATE {
    tag "${cfg.name}"
    input:
    tuple path(projdir), val(cfg)
    output:
    path 'validate.txt'
    script:
    """
    omiweave validate ${projdir}/${cfg.name} | tee validate.txt
    """
}

process BUILD {
    tag "${cfg.name}"
    publishDir "${params.outdir}", mode: 'copy'
    input:
    tuple path(projdir), val(cfg)
    path validated
    output:
    path 'project.h5mu', emit: project
    path 'build_log.txt'
    script:
    """
    omiweave build ${projdir}/${cfg.name} -o project.h5mu | tee build_log.txt
    """
}

process ANALYSE {
    publishDir "${params.outdir}", mode: 'copy'
    cpus 4
    input:
    path project
    output:
    path 'results', emit: results
    script:
    def only = params.only ? "--only ${params.only}" : ''
    """
    omiweave analyse ${project} -o results ${only}
    """
}

process REPORT {
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path project
    path results
    output:
    path 'omiweave_report.html'
    script:
    def off = params.offline ? '--offline' : ''
    """
    omiweave report ${project} ${results} ${off}
    cp ${results}/omiweave_report.html .
    """
}

workflow {
    if (!params.config_yaml) { error "Provide --config_yaml /path/to/omiweave.yaml" }
    def cfg = file(params.config_yaml, checkIfExists: true)
    def ch = Channel.of(tuple(cfg.parent, cfg))
    VALIDATE(ch)
    BUILD(ch, VALIDATE.out)
    ANALYSE(BUILD.out.project)
    REPORT(BUILD.out.project, ANALYSE.out.results)
}
