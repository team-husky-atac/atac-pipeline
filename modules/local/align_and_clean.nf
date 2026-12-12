process ALIGN_AND_CLEAN {
    tag "${meta.id}"
    cpus 4
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path bt2_index_files
    val bt2_prefix

    output:
    tuple val(meta), path("filtered/${meta.id}.filtered.bam"), path("filtered/${meta.id}.filtered.bam.bai"), emit: bam
    path "align/${meta.id}.qc.tsv", emit: qc
    path "align/${meta.id}.bowtie2.log", emit: bowtie2_log
    path "trim/${meta.id}.fastp.json", emit: fastp_json
    path "trim/${meta.id}.fastp.html", emit: fastp_html

    script:
    """
    align_and_clean.sh ${meta.id} ${reads[0]} ${reads[1]} ${bt2_prefix} . ${task.cpus}
    """
}
