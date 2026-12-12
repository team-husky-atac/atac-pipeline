#!/usr/bin/env nextflow

include { FRAGMENT_LENGTH; PLOT_FRAGMENT_LENGTHS } \
    from '../modules/local/fragment_length'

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

    FRAGMENT_LENGTH(bams)

    histograms = FRAGMENT_LENGTH.out.histogram
        .map { meta, histogram -> histogram }
        .collect()

    PLOT_FRAGMENT_LENGTHS(histograms)
}
