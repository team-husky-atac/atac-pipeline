#!/usr/bin/env nextflow
/*
* ATAC-seq pipeline - MCF-7, E2 vs vehicle at 30 minutes
* team Husky
*/

// Includes: one line per module
include { CHECK_SAMPLESHEET }          from './modules/local/check_samplesheet'
include { FASTQC_RAW }                 from './modules/local/fastqc_raw'
include { BOWTIE2_BUILD }              from './modules/local/bowtie2_build'
include { ALIGN_AND_CLEAN }            from './modules/local/align_and_clean'
include { MACS3_CALLPEAK }             from './modules/local/macs3_callpeak'
include { CONSENSUS_PEAKS }            from './modules/local/consensus_peaks'
include { COUNT_FRAGMENTS }            from './modules/local/count_fragments'
include { ANNOTATE_TSS }               from './modules/local/annotate_tss'
include { DIFFERENTIAL_ACCESSIBILITY } from './modules/local/differential_accessibility'
include { MOTIF_ENRICHMENT }           from './modules/local/motif_enrichment'


// Workflow
workflow {

    // param checks
    if (!params.samplesheet) error "Missing --samplesheet"
    if (!params.gtf) error "Missing --gtf"
    if (!params.motifs) error "Missing --motifs"
    if (!params.fasta) error "Missing --fasta (needed for motif enrichment reference, even when --bt2_index is given)"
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
    if (params.bt2_index) {
        bt2_index = channel.fromPath(params.bt2_index, checkIfExists: true).collect()
    } else {
        if (!params.fasta) error "Give --bt2_index (prebuilt index) or --fasta (to build one)"
        BOWTIE2_BUILD(file(params.fasta, checkIfExists: true), params.bt2_prefix)
        bt2_index = BOWTIE2_BUILD.out.index.collect()
    }
    ALIGN_AND_CLEAN(reads, bt2_index, params.bt2_prefix)

    // 4. Peaks + counts
    MACS3_CALLPEAK(ALIGN_AND_CLEAN.out.bam, params.macs_gsize)

    // one QC table across all samples, for the results page
    MACS3_CALLPEAK.out.frip
        .collectFile(name: 'peaks_qc.tsv', keepHeader: true, skip: 1,
                     storeDir: "${params.outdir}/qc")

    all_peaks = MACS3_CALLPEAK.out.peaks.map { meta, peak -> peak }.collect()
    CONSENSUS_PEAKS(all_peaks, params.min_samples)

    all_bams = ALIGN_AND_CLEAN.out.bam.map { meta, bam, bai -> bam }.collect()
    COUNT_FRAGMENTS(CONSENSUS_PEAKS.out.saf, all_bams)

    // 5. Analysis
    ANNOTATE_TSS(CONSENSUS_PEAKS.out.bed, file(params.gtf, checkIfExists: true))

    DIFFERENTIAL_ACCESSIBILITY(
        COUNT_FRAGMENTS.out.counts,
        file(params.samplesheet, checkIfExists: true),
        ANNOTATE_TSS.out.annotations
    )

    MOTIF_ENRICHMENT(
        DIFFERENTIAL_ACCESSIBILITY.out.differential,
        file(params.fasta, checkIfExists: true),
        file(params.motifs, checkIfExists: true)
    )

    // 6. Reporting (MultiQC) — NOT YET WIRED: multiqc module isn't merged to main
    //    (see ATAC-51-multiqc branch). Add once that lands.
}
