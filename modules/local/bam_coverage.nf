process BAM_COVERAGE {

    tag "${meta.id}"

    cpus 2

    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.cpm.bw"), emit: bigwig

    script:
    """
    bamCoverage \
        --bam '${bam}' \
        --outFileName '${meta.id}.cpm.bw' \
        --outFileFormat bigwig \
        --normalizeUsing CPM \
        --binSize 10 \
        --numberOfProcessors ${task.cpus}
    """
}
