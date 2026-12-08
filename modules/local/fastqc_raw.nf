process FASTQC_RAW {
    tag "${meta.id}"
    
    publishDir "${params.outdir}", mode: 'copy' 

    input:
    tuple val(meta), path(reads)

    output:
    path "qc_raw/*_fastqc.html", emit: html
    path "qc_raw/*_fastqc.zip",  emit: zip

    script:
    """
    fastqc_raw.sh ${meta.id} ${reads[0]} ${reads[1]} .
    """
}
