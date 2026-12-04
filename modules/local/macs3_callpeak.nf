process MACS3_CALLPEAK {
    tag "${meta.id}"
    publishDir "${params.outdir}/peaks", mode: 'copy'
    
    input:
    tuple val(meta), path(bam), path(bai)
    val gsize

    output:
    tuple val(meta), path("${meta.id}_peaks.narrowPeak"), emit: peaks
    tuple val(meta), path("${meta.id}_peaks.xls"),        emit: xls
    path "${meta.id}_frip.tsv",                            emit: frip

    script:
    """
    macs3 callpeak \\
        -t ${bam} \\
        -f BAMPE \\
        -g ${gsize} \\
        -q 0.01 \\
        -n ${meta.id} \\
        --outdir .

    frip_from_peaks.sh ${meta.id} ${bam} ${meta.id}_peaks.narrowPeak ${task.cpus} \\
        > ${meta.id}_frip.tsv
    """
}
