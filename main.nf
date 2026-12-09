#!/usr/bin/env nextflow
/*
* ATAC-seq pipeline - MCF-7, E2 vs vehicle at 30 minutes
* team Husky
*/

// Includes: one line per module
include { CHECK_SAMPLESHEET } from './modules/local/check_samplesheet'
include { FASTQC_RAW } from './modules/local/fastqc_raw'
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

    // 2. QC + trimming
    FASTQC_RAW(reads)

    // 3. Alignment + cleanup

    // 4. Peaks + counts

    // 5. Analysis

    // 6. Reporting (MultiQC)
    MULTIQC( FASTQC_RAW.out.zip.collect() )
}
