# Downstream Pipeline Integration

## Scope

Integrates ATAC-20, ATAC-21, ATAC-22 and ATAC-23
into a reusable Nextflow DSL2 subworkflow.

## Implementation

- subworkflows/local/downstream_analysis.nf

The subworkflow connects five processes:

1. CONSENSUS_PEAKS
2. COUNT_FRAGMENTS
3. ANNOTATE_TSS
4. DIFFERENTIAL_ACCESSIBILITY
5. MOTIF_ENRICHMENT

Fragment quantification and nearest-TSS annotation
can execute in parallel after consensus peak construction.

## Input interfaces

- Peaks: [meta, narrowPeak]
- Filtered alignments: [meta, bam, bai]
- Validated samplesheet
- Reference GTF
- Reference FASTA
- MEME-format motif database
- Minimum sample support

Peak and BAM channels are collected across samples
before consensus construction and fragment quantification.

Sample identifiers are preserved through file naming
and matched against the samplesheet during differential
accessibility analysis.

## Reproducible testing

Run:

    bash tests/run_downstream_test.sh

Required tools:

- Python 3.12
- Nextflow
- samtools
- featureCounts 2.1.1
- bedtools 2.31.1
- MEME SEA 5.5.9
- PyDESeq2 0.5.4
- pandas, numpy, scikit-learn, matplotlib

The test generates synthetic BAMs, peak files,
reference FASTA, GTF, samplesheet and motif database.

All downstream processes execute using actual outputs
from their upstream processes.

## Validation results

- Six synthetic samples
- 1,000 consensus regions
- 1,990,210 simulated fragments
- All 6,000 fragment counts matched expected values
- Nearest-TSS annotation passed
- 10 low-count regions correctly excluded
- 990 regions tested by PyDESeq2
- 110 opening regions
- 105 closing regions
- 775 non-significant regions
- Opening precision: 90.91%
- Closing precision: 95.24%
- Opening and closing recall: 100%
- PC1 explained variance: 73.92%
- PC2 explained variance: 7.23%
- 110 foreground and 626 background regions
- Top-ranked synthetic motif: TEST_ERE
- Motif E-value: 3.35e-101
- Motif enrichment ratio: 514

All five Nextflow processes completed successfully.

## Design decisions

A reusable subworkflow was selected to reduce
main.nf complexity and allow independent testing
of downstream analysis.

The validation script excludes staged symbolic links
when locating original Nextflow output files.

## Output publishing

All five downstream processes publish their declared outputs
to the configured `params.outdir` using copy mode.

| Directory | Contents | Files |
| --- | --- | ---: |
| consensus/ | Consensus BED and SAF | 2 |
| counts/ | Fragment counts and featureCounts summary | 3 |
| annotation/ | Nearest-TSS annotations | 1 |
| differential/ | Differential results, normalized counts, PCA and peak BEDs | 7 |
| motifs/ | Motif enrichment results, BEDs, FASTAs and summary | 7 |

The synthetic downstream integration test verifies that all
20 declared output files are published successfully.

The Dockerfile now includes the subworkflows directory,
allowing the downstream workflow to be packaged in the
pipeline image.

Local output publishing has been validated. Docker image
execution and AWS S3 output publishing remain to be tested.

## Limitations and pending work

This test uses synthetic alignments and peak calls,
not biological results from the course dataset.

Bowtie2 alignment, MACS3 peak calling and upstream
quality-control processes are outside this test's scope.

The fixture does not simulate the full duplicate-removal
process.

Missing-transcript nearest-TSS reassignment is tested,
but cross-module NA annotation handling requires
additional validation.

Connection to main.nf, course smoke dataset validation,
shared Docker image testing and AWS Batch execution
remain pending.
