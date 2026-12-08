process CONSENSUS_PEAKS {
    publishDir "${params.outdir}/consensus", mode: 'copy'

    tag "consensus_peaks"

    input:
    path peak_files
    val min_samples

    output:
    path "consensus_peaks.bed", emit: bed
    path "consensus_peaks.saf", emit: saf

    script:
    def peak_args = peak_files.collect { peak ->
        def sample_id = peak.name.replaceFirst(/_peaks\.narrowPeak$/, '')
                                 .replaceFirst(/\.narrowPeak$/, '')
        "--peak '${sample_id}=${peak.name}'"
    }.join(' ')

    """
    consensus_peaks.py \
        ${peak_args} \
        --min-samples ${min_samples} \
        --bed consensus_peaks.bed \
        --saf consensus_peaks.saf
    """
}
