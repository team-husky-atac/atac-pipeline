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


// Workflow
workflow {

    // param checks
    if (!params.samplesheet) error "Missing --samplesheet"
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

    // 5. Analysis

    // 6. Reporting (MultiQC)
    MULTIQC( FASTQC_RAW.out.zip.collect() )
}
