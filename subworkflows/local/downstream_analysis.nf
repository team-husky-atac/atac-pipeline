include { CONSENSUS_PEAKS } from '../../modules/local/consensus_peaks'
include { COUNT_FRAGMENTS } from '../../modules/local/count_fragments'
include { ANNOTATE_TSS } from '../../modules/local/annotate_tss'
include { DIFFERENTIAL_ACCESSIBILITY } from '../../modules/local/differential_accessibility'
include { MOTIF_ENRICHMENT } from '../../modules/local/motif_enrichment'

workflow DOWNSTREAM_ANALYSIS {

    take:
    peaks
    filtered_bams
    samplesheet
    gtf
    reference
    motifs
    min_samples

    main:

    peak_files = peaks
        .map { meta, peak -> peak }
        .collect()

    bam_files = filtered_bams
        .map { meta, bam, bai -> bam }
        .collect()

    CONSENSUS_PEAKS(
        peak_files,
        min_samples
    )

    COUNT_FRAGMENTS(
        CONSENSUS_PEAKS.out.saf,
        bam_files
    )

    ANNOTATE_TSS(
        CONSENSUS_PEAKS.out.bed,
        gtf
    )

    DIFFERENTIAL_ACCESSIBILITY(
        COUNT_FRAGMENTS.out.counts,
        samplesheet,
        ANNOTATE_TSS.out.annotations
    )

    MOTIF_ENRICHMENT(
        DIFFERENTIAL_ACCESSIBILITY.out.differential,
        reference,
        motifs
    )

    emit:
    consensus_bed = CONSENSUS_PEAKS.out.bed
    consensus_saf = CONSENSUS_PEAKS.out.saf
    consensus_summary = CONSENSUS_PEAKS.out.summary

    counts = COUNT_FRAGMENTS.out.counts
    raw_counts = COUNT_FRAGMENTS.out.raw_counts
    count_summary = COUNT_FRAGMENTS.out.summary

    annotations = ANNOTATE_TSS.out.annotations

    differential = DIFFERENTIAL_ACCESSIBILITY.out.differential
    normalized = DIFFERENTIAL_ACCESSIBILITY.out.normalized
    pca_scores = DIFFERENTIAL_ACCESSIBILITY.out.pca_scores
    pca_variance = DIFFERENTIAL_ACCESSIBILITY.out.pca_variance
    pca_plot = DIFFERENTIAL_ACCESSIBILITY.out.pca_plot
    opening = DIFFERENTIAL_ACCESSIBILITY.out.opening
    closing = DIFFERENTIAL_ACCESSIBILITY.out.closing

    foreground_bed = MOTIF_ENRICHMENT.out.foreground_bed
    background_bed = MOTIF_ENRICHMENT.out.background_bed
    foreground_fasta = MOTIF_ENRICHMENT.out.foreground_fasta
    background_fasta = MOTIF_ENRICHMENT.out.background_fasta
    raw_motifs = MOTIF_ENRICHMENT.out.raw_results
    motif_enrichment = MOTIF_ENRICHMENT.out.enrichment
    motif_summary = MOTIF_ENRICHMENT.out.summary
}
