nextflow.enable.dsl=2

include { DOWNSTREAM_ANALYSIS } from '../subworkflows/local/downstream_analysis'

params.fixture = null

workflow {

    if (!params.fixture) {
        error "Missing --fixture"
    }

    def root = params.fixture

    def samples = [
        'veh_r1', 'veh_r2', 'veh_r3',
        'e2_r1', 'e2_r2', 'e2_r3'
    ]

    peaks = Channel.fromList(samples)
        .map { sample ->
            def meta = [
                id: sample,
                condition: sample.startsWith('veh') ?
                    'vehicle' : 'E2',
                replicate: sample[-1].toInteger()
            ]

            tuple(
                meta,
                file(
                    "${root}/peaks/${sample}_peaks.narrowPeak",
                    checkIfExists: true
                )
            )
        }

    filtered_bams = Channel.fromList(samples)
        .map { sample ->
            def meta = [
                id: sample,
                condition: sample.startsWith('veh') ?
                    'vehicle' : 'E2',
                replicate: sample[-1].toInteger()
            ]

            tuple(
                meta,
                file(
                    "${root}/bams/${sample}.filtered.bam",
                    checkIfExists: true
                ),
                file(
                    "${root}/bams/${sample}.filtered.bam.bai",
                    checkIfExists: true
                )
            )
        }

    DOWNSTREAM_ANALYSIS(
        peaks,
        filtered_bams,
        file("${root}/samplesheet.csv", checkIfExists: true),
        file("${root}/annotation.gtf.gz", checkIfExists: true),
        file("${root}/reference.fa.gz", checkIfExists: true),
        file("${root}/motifs.meme", checkIfExists: true),
        2
    )

    DOWNSTREAM_ANALYSIS.out.consensus_bed.view {
        "CONSENSUS: ${it}"
    }

    DOWNSTREAM_ANALYSIS.out.counts.view {
        "COUNTS: ${it}"
    }

    DOWNSTREAM_ANALYSIS.out.annotations.view {
        "ANNOTATIONS: ${it}"
    }

    DOWNSTREAM_ANALYSIS.out.differential.view {
        "DIFFERENTIAL: ${it}"
    }

    DOWNSTREAM_ANALYSIS.out.pca_plot.view {
        "PCA: ${it}"
    }

    DOWNSTREAM_ANALYSIS.out.motif_enrichment.view {
        "MOTIFS: ${it}"
    }

    DOWNSTREAM_ANALYSIS.out.motif_summary.view {
        "SUMMARY: ${it}"
    }
}
