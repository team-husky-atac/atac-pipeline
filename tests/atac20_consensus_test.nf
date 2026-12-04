nextflow.enable.dsl=2

include { CONSENSUS_PEAKS } from '../modules/local/consensus_peaks'

params.peaks_dir = null

workflow {

    if (!params.peaks_dir) {
        error "Missing --peaks_dir"
    }

    peaks = Channel
        .fromPath(
            "${params.peaks_dir}/*.narrowPeak",
            checkIfExists: true
        )
        .collect()

    CONSENSUS_PEAKS(peaks, 2)

    CONSENSUS_PEAKS.out.bed.view()
    CONSENSUS_PEAKS.out.saf.view()
}
