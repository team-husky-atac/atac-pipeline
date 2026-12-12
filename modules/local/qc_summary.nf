process QC_SUMMARY {
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    path qc_files
    path frip
    path fragment_length
    path tss_accessibility

    output:
    path 'qc_summary.tsv', emit: qc_summary

    script:
    """
    qc_summary.py \
        --qc ${qc_files} \
        --frip ${frip} \
        --fraglen ${fragment_length} \
        --tss ${tss_accessibility} \
        --out qc_summary.tsv
    """
}