# ATAC-46: CPM-normalized coverage tracks

## Purpose

Implement step 6 of the ATAC-seq research group request:
generate CPM-normalized coverage tracks using deepTools bamCoverage.

These tracks are used by ATAC-47 for TSS accessibility
and enrichment analysis.

## Implementation

The BAM_COVERAGE Nextflow process accepts:

- Sample metadata.
- Coordinate-sorted filtered BAM.
- Corresponding BAM index.

The process runs deepTools bamCoverage with:

| Parameter | Value |
|---|---|
| deepTools version | 3.5.6 |
| Normalization | CPM |
| Bin size | 10 bp |
| Output format | BigWig |
| CPUs | 2 |
| Read extension | Disabled |

CPM normalization scales read coverage by the total number
of mapped reads in the filtered BAM.

The 10 bp bin size provides spatial resolution for downstream
TSS accessibility analysis while controlling output size.

Reads are not extended across the full paired-end fragment.
The tracks represent aligned-read coverage rather than
full-fragment coverage or Tn5 insertion-site signal.

These parameters are implementation decisions because the
research group specifies CPM normalization but does not
specify bin size or read extension.

## Outputs

Each sample produces:

    SAMPLE.cpm.bw

Files are published to:

    ${params.outdir}/coverage/

The Nextflow output channel preserves sample metadata:

    tuple(meta, bigwig)

This interface supports downstream TSS accessibility analysis.

## Testing

Run the self-contained regression test:

    bash tests/run_atac46_test.sh

The test requires Nextflow, samtools, deepTools,
and Python with pyBigWig and pysam.

The PYTHON environment variable can select an alternative
Python executable containing the required dependencies.

### Synthetic regression test

Two synthetic paired-end BAMs contain 4 and 8 mapped reads,
respectively, with equivalent relative coverage.

Both produce an expected CPM signal of 250000.

Validated:

- Exact CPM normalization.
- Equivalent coverage across sequencing depths.
- Zero signal in uncovered regions.
- No extension across the gap between paired reads.
- Valid BigWig format and chromosome lengths.
- 2/2 completed Nextflow tasks.
- 2/2 published BigWig files.

## Course smoke dataset validation

Validated on 2026-12-07 using the six filtered BAMs
generated during the ATAC-37 local integration test.

| Sample | BigWig size (bytes) |
|---|---:|
| veh_r1 | 329537 |
| veh_r2 | 301628 |
| veh_r3 | 257426 |
| e2_r1 | 389091 |
| e2_r2 | 340612 |
| e2_r3 | 360245 |

All six BigWig files:

- Matched the BAM reference chromosome names and lengths.
- Contained valid, non-negative coverage values.
- Included the complete 12 Mb smoke reference,
  including zero-coverage intervals.
- Had identical genomic intervals and signal values
  between direct and Nextflow execution.

All 6 Nextflow tasks completed successfully,
and all 6 expected BigWig files were published.

## Limitations

Local validation used macOS ARM64 and deepTools 3.5.6.

Main workflow integration, production Docker validation,
AWS execution, and full-data execution remain pending.

Coverage generation is independent of the consensus
min_samples setting.
