# ATAC-45: Fragment length distribution

## Purpose

Implement step 5 of the ATAC-seq research group request:
count fragment lengths directly from the final filtered alignments
and visualize nucleosomal periodicity.

## Implementation

- Input: filtered paired-end BAM and its index.
- Select primary, properly paired read-1 alignments.
- Exclude unmapped, secondary, supplementary, duplicate,
  and QC-failed records.
- Count each fragment once using the absolute TLEN value.
- Exclude and report zero-length records.
- Stream alignments using samtools view.
- Preserve all positive fragment lengths without percentile truncation.
- Use 1 bp histogram resolution.
- Normalize counts by the total number of valid fragments.

The 100 bp threshold is a descriptive QC metric, not a filtering
criterion or a formal nucleosome classification.

## Nextflow processes

FRAGMENT_LENGTH processes each sample independently.

PLOT_FRAGMENT_LENGTHS combines the per-sample histograms
and generates a comparison plot.

Both processes publish outputs to:

    ${params.outdir}/fragment_lengths/

## Output files

| File | Description |
|---|---|
| SAMPLE.fragment_lengths.tsv | Per-length counts and fractions |
| SAMPLE.fragment_summary.tsv | Per-sample fragment statistics |
| SAMPLE.fragment_length.png | Individual distribution plot |
| fragment_lengths.tsv | Combined histogram table |
| fragment_length_distribution.png | All-sample comparison plot |

The histogram table contains sample_id, fragment_length,
count, and fraction.

The combined table preserves each sample's complete observed
length range and is suitable for database and results-page ingestion.

## Testing

Run the self-contained regression suite:

    bash tests/run_atac45_test.sh

The suite checks paired-end counting, negative TLEN,
zero TLEN, excluded alignment flags, weighted median,
normalization, long-fragment retention, invalid input,
Nextflow integration, and published outputs.

## Course smoke dataset validation

Validated on 2026-12-07 using the six filtered BAMs
generated during the ATAC-37 local integration test.

| Sample | Fragments | Mean bp | Median bp | Below 100 bp (%) | Max bp |
|---|---:|---:|---:|---:|---:|
| veh_r1 | 38964 | 145.71 | 97 | 50.91 | 970 |
| veh_r2 | 36113 | 131.00 | 90 | 54.82 | 936 |
| veh_r3 | 37636 | 77.44 | 60 | 81.06 | 606 |
| e2_r1 | 41687 | 136.54 | 95 | 51.92 | 953 |
| e2_r2 | 40597 | 129.91 | 85 | 57.23 | 978 |
| e2_r3 | 39438 | 168.31 | 120.5 | 43.99 | 1190 |

All fragment totals matched the upstream peak-calling QC table.

- Unit tests: 8/8 passed.
- Course smoke BAM Nextflow tasks: 7/7 completed.
- Published files: 20/20.
- Combined histogram: identical between direct and Nextflow execution.
- Combined histogram rows: 5633 data rows.
- Total fragments: 234435.
- Zero TLEN records: 0.

The veh_r3 sample showed a strong enrichment of short fragments
and lacked a clear nucleosomal ladder, consistent with the
known problem described in the research group request.

All six samples are retained.

## Limitations

Smoke dataset results are technical validation results,
not final biological findings.

The local tests used samtools 1.22 rather than the requested
production version 1.23.

The modules have been tested independently.
Main workflow integration, production Docker validation,
and full-data execution remain pending.

The analysis is independent of the consensus min_samples setting.
