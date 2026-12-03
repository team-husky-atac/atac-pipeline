nextflow.enable.dsl=2

include { MOTIF_ENRICHMENT } from '../modules/local/motif_enrichment'

params.differential = null
params.reference = null
params.motifs = null

workflow {

    if (!params.differential ||
        !params.reference ||
        !params.motifs) {

        error "Missing required ATAC-23 inputs"
    }

    MOTIF_ENRICHMENT(
        file(params.differential, checkIfExists: true),
        file(params.reference, checkIfExists: true),
        file(params.motifs, checkIfExists: true)
    )

    MOTIF_ENRICHMENT.out.enrichment.view {
        "MOTIF ENRICHMENT: ${it}"
    }

    MOTIF_ENRICHMENT.out.summary.view {
        "SUMMARY: ${it}"
    }
}
