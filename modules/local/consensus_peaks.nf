process CONSENSUS_PEAKS {
    publishDir "${params.outdir}/consensus", mode: 'copy'

    tag "consensus_peaks"

    input:
    path peak_files
    val min_samples

    output:
    path "consensus_peaks.bed", emit: bed
    path "consensus_peaks.saf", emit: saf
    path "consensus_summary.tsv", emit: summary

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

    printf 'min_samples\\tn_samples\\tconsensus_peaks\\n' > consensus_summary.tsv

    printf '%s\\t%s\\t%s\\n' \
        ${min_samples} \
        ${peak_files.size()} \
        "\$(awk 'END {print NR+0}' consensus_peaks.bed)" \
        >> consensus_summary.tsv

    """
}
