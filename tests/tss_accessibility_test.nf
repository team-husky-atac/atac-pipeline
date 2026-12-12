#!/usr/bin/env nextflow

include { EXTRACT_TSS; TSS_MATRIX; TSS_PROFILE } \
    from '../modules/local/tss_accessibility'

params.bigwig_dir = null
params.gtf = null

workflow {

    if (!params.bigwig_dir) {
        error "Missing --bigwig_dir"
    }

    if (!params.gtf) {
        error "Missing --gtf"
    }

    bigwigs = channel
        .fromPath(
            "${params.bigwig_dir}/*.cpm.bw",
            checkIfExists: true
        )
        .collect()

    EXTRACT_TSS(
        file(params.gtf, checkIfExists: true),
        bigwigs
    )

    TSS_MATRIX(
        EXTRACT_TSS.out.bed,
        bigwigs
    )

    TSS_PROFILE(
        TSS_MATRIX.out.matrix
    )
}
