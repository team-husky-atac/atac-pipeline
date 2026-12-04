process CHECK_SAMPLESHEET {
    tag "${samplesheet.name}"
    
    publishDir "${params.outdir}/samplesheet", mode: 'copy'    

    input:
    path samplesheet

    output:
    path samplesheet, emit: csv

    script:
    """
    validate_samplesheet.sh ${samplesheet}
    """
}
