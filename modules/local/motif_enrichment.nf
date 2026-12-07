process MOTIF_ENRICHMENT {
    publishDir "${params.outdir}/motifs", mode: 'copy'

    tag "opening_peak_motifs"

    cpus 1

    input:
    path differential
    path reference
    path motifs

    output:
    path "foreground.bed", emit: foreground_bed
    path "background.bed", emit: background_bed
    path "foreground.fa", emit: foreground_fasta
    path "background.fa", emit: background_fasta
    path "sea.tsv", emit: raw_results
    path "motif_enrichment.tsv", emit: enrichment
    path "motif_summary.tsv", emit: summary

    script:
    """
    motif_enrichment.py \
        --results '${differential.name}' \
        --reference '${reference.name}' \
        --motifs '${motifs.name}' \
        --outdir .
    """
}
