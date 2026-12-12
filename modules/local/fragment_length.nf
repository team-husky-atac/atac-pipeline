process FRAGMENT_LENGTH {

    tag "${meta.id}"

    cpus 1

    publishDir "${params.outdir}/fragment_lengths", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.fragment_lengths.tsv"), emit: histogram
    path "${meta.id}.fragment_summary.tsv", emit: summary
    path "${meta.id}.fragment_length.png", emit: plot

    script:
    """
    fragment_length.py \
        --bam '${bam}' \
        --sample-id '${meta.id}' \
        --outdir .
    """
}


process PLOT_FRAGMENT_LENGTHS {

    tag "all_samples"

    cpus 1

    publishDir "${params.outdir}/fragment_lengths", mode: 'copy'

    input:
    path histograms

    output:
    path "fragment_lengths.tsv", emit: combined_histogram
    path "fragment_length_distribution.png", emit: plot

    script:
    """
    plot_fragment_lengths.py \
        --histograms *.fragment_lengths.tsv \
        --outdir .
    """
}
