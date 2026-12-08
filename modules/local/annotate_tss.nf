process ANNOTATE_TSS {
    publishDir "${params.outdir}/annotation", mode: 'copy'

    tag "nearest_tss_annotation"

    input:
    path bed
    path gtf

    output:
    path "peak_annotations.tsv", emit: annotations

    script:
    """
    annotate_tss.py \
        --bed '${bed.name}' \
        --gtf '${gtf.name}' \
        --output peak_annotations.tsv
    """
}
