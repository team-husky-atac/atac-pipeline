#!/usr/bin/env nextflow

include { BAM_COVERAGE } from '../modules/local/bam_coverage'

params.bam_dir = null

workflow {

    if (!params.bam_dir) {
        error "Missing --bam_dir"
    }

    bams = channel
        .fromPath(
            "${params.bam_dir}/*.filtered.bam",
            checkIfExists: true
        )
        .map { bam ->
            def sample = bam.name.replaceFirst(
                /\.filtered\.bam$/, ''
            )

            def meta = [id: sample]

            def bai = file(
                "${bam}.bai",
                checkIfExists: true
            )

            tuple(meta, bam, bai)
        }

    BAM_COVERAGE(bams)
}
