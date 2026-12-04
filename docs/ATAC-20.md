# ATAC-20: Consensus Peaks and Fragment Quantification

## Research request

- Step 8: Construct consensus regions supported by at least two samples.
- Step 9: Count paired-end fragments in each consensus region using featureCounts.

## Implementation

- `bin/consensus_peaks.py`
- `bin/count_fragments.sh`
- `bin/format_peak_counts.py`
- `modules/local/consensus_peaks.nf`
- `modules/local/count_fragments.nf`

## Design decisions

Overlapping peaks are merged into connected regions.
Each distinct sample contributes at most one unit of support.
Regions supported by fewer than two samples are discarded.
Adjacent but non-overlapping intervals are not merged.

This approach uses merged-region support rather than per-base support.

BED coordinates are zero-based and half-open.
SAF coordinates are one-based and inclusive.

Fragment quantification uses Subread featureCounts 2.1.1
with paired-end fragment counting enabled.

## Inputs

- Sample-level MACS3 narrowPeak files
- Filtered paired-end BAM files named `<sample_id>.filtered.bam`

## Outputs

- `consensus_peaks.bed`
- `consensus_peaks.saf`
- `featurecounts.tsv`
- `featurecounts.tsv.summary`
- `peak_counts.tsv`

The count matrix contains one row per consensus region
and one column per sample, plus a region_id column.

Downstream analysis should match samples by ID rather
than relying on column order.

## Testing

Run the Python unit tests:

    python3 -m unittest discover -s tests -p 'test_consensus_peaks.py' -v

Run the synthetic integration test:

    bash tests/run_atac20_test.sh

The integration test requires Python 3, samtools,
featureCounts 2.1.1 and Nextflow.

## Validation status

- Eight Python unit tests passed.
- Synthetic six-sample consensus construction passed.
- All 18 expected paired-end fragment counts matched.
- Both Nextflow processes ran successfully in a standalone workflow.

Full pipeline integration and course smoke dataset
validation are pending.
