process EXTRACT_TSS {

    tag "reference"

    cpus 1

    publishDir "${params.outdir}/tss", mode: 'copy'

    input:
    path gtf
    path bigwigs

    output:
    path "tss.bed", emit: bed
    path "tss_regions_summary.tsv", emit: summary

    script:
    """
    extract_tss.py \
        --gtf '${gtf}' \
        --bigwig *.cpm.bw \
        --outdir . \
        --flank 2000
    """
}


process TSS_MATRIX {

    tag "all_samples"

    cpus 2

    publishDir "${params.outdir}/tss", mode: 'copy'

    input:
    path tss_bed
    path bigwigs

    output:
    path "tss_matrix.gz", emit: matrix
    path "tss_matrix.tsv", emit: raw_matrix

    script:
    def tracks = bigwigs instanceof List ? bigwigs : [bigwigs]
    def ordered = tracks.sort { it.name }
    def files = ordered.collect { "'${it}'" }.join(' ')
    def labels = ordered.collect {
        "'${it.name.replaceFirst(/\.cpm\.bw$/, '')}'"
    }.join(' ')

    """
    computeMatrix reference-point \
        --referencePoint TSS \
        --regionsFileName '${tss_bed}' \
        --scoreFileName ${files} \
        --samplesLabel ${labels} \
        --beforeRegionStartLength 2000 \
        --afterRegionStartLength 2000 \
        --binSize 10 \
        --averageTypeBins mean \
        --missingDataAsZero \
        --sortRegions keep \
        --numberOfProcessors ${task.cpus} \
        --outFileName tss_matrix.gz \
        --outFileNameMatrix tss_matrix.tsv
    """
}


process TSS_PROFILE {

    tag "all_samples"

    cpus 1

    publishDir "${params.outdir}/tss", mode: 'copy'

    input:
    path matrix

    output:
    path "tss_accessibility.png", emit: plot
    path "tss_profile_raw.tsv", emit: raw_profile
    path "tss_profile.tsv", emit: profile
    path "tss_enrichment.tsv", emit: enrichment

    script:
    """
    plotProfile \
        --matrixFile '${matrix}' \
        --outFileName tss_accessibility.png \
        --outFileNameData tss_profile_raw.tsv \
        --averageType mean \
        --plotType lines \
        --perGroup \
        --refPointLabel TSS \
        --yAxisLabel 'Mean CPM coverage' \
        --plotTitle 'ATAC-seq TSS accessibility' \
        --plotFileFormat png \
        --dpi 180

    calculate_tss_enrichment.py \
        --matrix '${matrix}' \
        --outdir .
    """
}
