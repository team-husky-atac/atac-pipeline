nextflow.enable.dsl=2

include { DIFFERENTIAL_ACCESSIBILITY } from '../modules/local/differential_accessibility'

params.counts = null
params.samplesheet = null
params.annotations = null

workflow {

    if (!params.counts ||
        !params.samplesheet ||
        !params.annotations) {

        error "Missing required ATAC-22 inputs"
    }

    DIFFERENTIAL_ACCESSIBILITY(
        file(params.counts, checkIfExists: true),
        file(params.samplesheet, checkIfExists: true),
        file(params.annotations, checkIfExists: true)
    )

    DIFFERENTIAL_ACCESSIBILITY.out.differential.view {
        "DIFFERENTIAL: ${it}"
    }

    DIFFERENTIAL_ACCESSIBILITY.out.pca_plot.view {
        "PCA: ${it}"
    }
}
