nextflow.enable.dsl=2

include { CONSENSUS_PEAKS } from '../modules/local/consensus_peaks'
include { COUNT_FRAGMENTS } from '../modules/local/count_fragments'

params.peaks_dir = null
params.bams_dir = null

workflow {

    if (!params.peaks_dir || !params.bams_dir) {
        error "Missing --peaks_dir or --bams_dir"
    }

    peaks = Channel
        .fromPath(
            "${params.peaks_dir}/*.narrowPeak",
            checkIfExists: true
        )
        .collect()

    bams = Channel
        .fromPath(
            "${params.bams_dir}/*.filtered.bam",
            checkIfExists: true
        )
        .collect(sort: true)

    CONSENSUS_PEAKS(peaks, 2)

    COUNT_FRAGMENTS(
        CONSENSUS_PEAKS.out.saf,
        bams
    )

    COUNT_FRAGMENTS.out.counts.view {
        "COUNT_MATRIX: ${it}"
    }

    COUNT_FRAGMENTS.out.summary.view {
        "COUNT_SUMMARY: ${it}"
    }
}
