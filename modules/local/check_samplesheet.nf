process CHECK_SAMPLESHEET {
    tag "${samplesheet.name}"

    input:
    path samplesheet

    output: 
    path samplesheet, emit: csv

    script:
    """
    check_samplesheet.py ${samplesheet} 
    """
}