#!/usr/bin/env nextflow

/*
 * Runs multiomics on one sample and publishes its output directory.
 *
 *   nextflow run workflows/multiomics.nf \
 *     --genomics sample.vcf.gz --transcriptomics tpm.tsv --epigenomics meth.bed \
 *     --output results
 *
 * Any subset of the inputs works. To use a container, build the image
 * (docker build -t multiomics .) and add -profile docker.
 */

nextflow.enable.dsl = 2

params.genomics        = null   // VCF
params.transcriptomics = null   // expression matrix TSV
params.epigenomics     = null   // methylation BED, bedGraph, Bismark .cov or bedMethyl
params.reference       = null   // reference FASTA
params.atac            = null   // ENCODE narrowPeak
params.cnv             = null   // VCF with copy-number calls
params.gmt             = null   // GMT gene sets
params.output          = "multiomics_out"
params.threads         = 4
params.raw_counts      = false
params.json_only       = false
params.no_ml           = false
params.extra_args      = ""     // any other command-line options

process MULTIOMICS {
    cpus params.threads
    publishDir params.output, mode: "copy", saveAs: { it - "out/" }

    input:
    path genomics,        stageAs: "genomics/*"
    path transcriptomics, stageAs: "transcriptomics/*"
    path epigenomics,     stageAs: "epigenomics/*"
    path reference,       stageAs: "reference/*"
    path atac,            stageAs: "atac/*"
    path cnv,             stageAs: "cnv/*"
    path gmt,             stageAs: "gmt/*"

    output:
    path "out/multiqc_multiomics.json", emit: json
    path "out/report.html",             emit: html, optional: true
    path "out/*",                       emit: all

    script:
    def inputs = [
        genomics: genomics, transcriptomics: transcriptomics, epigenomics: epigenomics,
        reference: reference, atac: atac, cnv: cnv, gmt: gmt,
    ].findAll { it.value }.collect { "--${it.key} '${it.value}'" }.join(" ")
    def flags = [
        params.raw_counts ? "--raw-counts" : "",
        params.json_only  ? "--json"       : "",
        params.no_ml      ? "--no-ml"      : "",
        params.extra_args,
    ].join(" ")
    """
    multiomics ${inputs} ${flags} --no-tui --threads ${task.cpus} --output out
    """
}

// An empty list stands for an input that was not given.
def optional(path) {
    path ? file(path, checkIfExists: true) : []
}

workflow {
    if (![params.genomics, params.transcriptomics, params.epigenomics, params.atac, params.cnv].any()) {
        error "Give at least one of --genomics, --transcriptomics, --epigenomics, --atac and --cnv"
    }
    MULTIOMICS(
        optional(params.genomics),
        optional(params.transcriptomics),
        optional(params.epigenomics),
        optional(params.reference),
        optional(params.atac),
        optional(params.cnv),
        optional(params.gmt),
    )
}
