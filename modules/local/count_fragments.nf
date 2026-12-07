process COUNT_FRAGMENTS {
    publishDir "${params.outdir}/counts", mode: 'copy'

    tag "fragment_quantification"

    cpus 2

    input:
    path saf
    path bams

    output:
    path "peak_counts.tsv", emit: counts
    path "featurecounts.tsv", emit: raw_counts
    path "featurecounts.tsv.summary", emit: summary

    script:
    def bam_args = bams.collect { bam ->
        "'${bam.name}'"
    }.join(' ')

    """
    count_fragments.sh \
        '${saf.name}' \
        . \
        ${task.cpus} \
        ${bam_args}

    format_peak_counts.py \
        featurecounts.tsv \
        peak_counts.tsv
    """
}
