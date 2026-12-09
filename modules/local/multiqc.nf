process MULTIQC {
    tag "All Samples"

    publishDir "${params.outdir}/multiqc", mode: 'copy'
    
    input:
    path qc_files

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_data', emit: data

    script:
    '''
    multiqc . 
    '''



}