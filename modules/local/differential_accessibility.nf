process DIFFERENTIAL_ACCESSIBILITY {
    publishDir "${params.outdir}/differential", mode: 'copy'

    tag "E2_vs_vehicle"

    cpus 2

    input:
    path counts
    path samplesheet
    path annotations

    output:
    path "differential_accessibility.tsv", emit: differential
    path "normalized_counts.tsv", emit: normalized
    path "pca_scores.tsv", emit: pca_scores
    path "pca_variance.tsv", emit: pca_variance
    path "pca.png", emit: pca_plot
    path "opening_peaks.bed", emit: opening
    path "closing_peaks.bed", emit: closing

    script:
    """
    differential_accessibility.py \
        --counts '${counts.name}' \
        --samplesheet '${samplesheet.name}' \
        --annotations '${annotations.name}' \
        --outdir . \
        --threads ${task.cpus}
    """
}
