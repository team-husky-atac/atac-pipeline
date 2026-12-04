nextflow.enable.dsl=2

include { ANNOTATE_TSS } from '../modules/local/annotate_tss'

params.bed = null
params.gtf = null

workflow {

    if (!params.bed || !params.gtf) {
        error "Missing --bed or --gtf"
    }

    ANNOTATE_TSS(
        file(params.bed, checkIfExists: true),
        file(params.gtf, checkIfExists: true)
    )

    ANNOTATE_TSS.out.annotations.view {
        "ANNOTATIONS: ${it}"
    }
}
