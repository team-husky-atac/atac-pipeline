#!/usr/bin/env nextflow
/*
* ATAC-seq pipeline - MCF-7, E2 vs vehicle at 30 minutes
* team Husky
*/

// Includes: one line per module
include { CHECK_SAMPLESHEET } from './modules/local/check_samplesheet'
include { FASTQC_RAW }        from './modules/local/fastqc_raw'
include { BOWTIE2_BUILD }     from './modules/local/bowtie2_build'
include { ALIGN_AND_CLEAN }   from './modules/local/align_and_clean'
include { MACS3_CALLPEAK }    from './modules/local/macs3_callpeak'


include { MULTIQC } from './modules/local/multiqc'
include { QC_SUMMARY } from './modules/local/qc_summary'
include { DOWNSTREAM_ANALYSIS } from './subworkflows/local/downstream_analysis'

include { FRAGMENT_LENGTH; PLOT_FRAGMENT_LENGTHS } from './modules/local/fragment_length'
include { BAM_COVERAGE } from './modules/local/bam_coverage'
include { EXTRACT_TSS; TSS_MATRIX; TSS_PROFILE } from './modules/local/tss_accessibility'

// Workflow
workflow {

    // param checks
    if (!params.samplesheet) error "Missing --samplesheet"
    if (!params.fasta) error "Missing --fasta"
    if (!params.gtf) error "Missing --gtf"
    if (!params.motifs) error "Missing --motifs"

    // Validate the configurable consensus support threshold
    def min_samples_text = params.min_samples.toString()

    if (!(min_samples_text ==~ /[1-9][0-9]*/)) {
        error "Invalid --min_samples: expected a positive integer"
    }

    def min_samples = min_samples_text.toInteger()

    log.info "Consensus minimum sample support: ${min_samples}"


    def base_dir = params.base_path ? file(params.base_path) : file(params.samplesheet).parent

    // 1. validate samplesheet, build reads channel
    CHECK_SAMPLESHEET(file(params.samplesheet, checkIfExists: true))

    reads = CHECK_SAMPLESHEET.out.csv
        .splitCsv(header: true)
        .map { row ->
            def meta = [id: row.sample_id, condition: row.condition, replicate: row.replicate]
            def r1 = file("${base_dir.toUriString()}/${row.fastq_1}", checkIfExists: true)
            def r2 = file("${base_dir.toUriString()}/${row.fastq_2}", checkIfExists: true)
            [meta, [r1, r2]]
        }

    // 2. QC + trimming (fastp runs inside ALIGN_AND_CLEAN)
    FASTQC_RAW(reads)

    // 3. Alignment + cleanup
    // Index: prebuilt files if given (full data), otherwise built from the FASTA (smoke set)
    def bt2_index
    if (params.bt2_index && params.bt2_index != 'none') {
        bt2_index = channel.fromPath(params.bt2_index, checkIfExists: true).collect()
    } else {
        if (!params.fasta) error "Give --bt2_index (prebuilt index) or --fasta (to build one)"
        BOWTIE2_BUILD(file(params.fasta, checkIfExists: true), params.bt2_prefix)
        bt2_index = BOWTIE2_BUILD.out.index.collect()
    }
    ALIGN_AND_CLEAN(reads, bt2_index, params.bt2_prefix)

    // Fragment length analysis (ATAC-45)
    FRAGMENT_LENGTH(ALIGN_AND_CLEAN.out.bam)

    fragment_histograms = FRAGMENT_LENGTH.out.histogram
        .map { meta, histogram -> histogram }
        .collect()

    PLOT_FRAGMENT_LENGTHS(fragment_histograms)

    // CPM-normalized coverage tracks (ATAC-46)
    BAM_COVERAGE(ALIGN_AND_CLEAN.out.bam)

    // TSS accessibility and enrichment (ATAC-47)
    coverage_tracks = BAM_COVERAGE.out.bigwig
        .map { meta, bigwig -> bigwig }
        .collect()

    EXTRACT_TSS(
        file(params.gtf, checkIfExists: true),
        coverage_tracks
    )

    TSS_MATRIX(
        EXTRACT_TSS.out.bed,
        coverage_tracks
    )

    TSS_PROFILE(TSS_MATRIX.out.matrix)

    // 4. Peaks + counts
    MACS3_CALLPEAK(ALIGN_AND_CLEAN.out.bam, params.macs_gsize)

    // one QC table across all samples, for the results page
    MACS3_CALLPEAK.out.frip
        .collectFile(name: 'peaks_qc.tsv', keepHeader: true, skip: 1,
                     storeDir: "${params.outdir}/qc")

    // 5. Downstream analysis
    // Version 1.1: configurable minimum sample support
    DOWNSTREAM_ANALYSIS(
        MACS3_CALLPEAK.out.peaks,
        ALIGN_AND_CLEAN.out.bam,
        CHECK_SAMPLESHEET.out.csv,
        file(params.gtf, checkIfExists: true),
        file(params.fasta, checkIfExists: true),
        file(params.motifs, checkIfExists: true),
        min_samples
    )

    // 6. Reporting (MultiQC)
    MULTIQC( FASTQC_RAW.out.zip
        .mix(ALIGN_AND_CLEAN.out.fastp_json)
        .mix(ALIGN_AND_CLEAN.out.bowtie2_log)
        .mix(DOWNSTREAM_ANALYSIS.out.count_summary)
        .mix(TSS_PROFILE.out.raw_profile)
        .collect())

    QC_SUMMARY(
        ALIGN_AND_CLEAN.out.qc.collect(),
        MACS3_CALLPEAK.out.frip.collect(),
        FRAGMENT_LENGTH.out.summary.collect(),
        TSS_PROFILE.out.enrichment
    )
}
