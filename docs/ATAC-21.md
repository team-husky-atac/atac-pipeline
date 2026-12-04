# ATAC-21: Nearest TSS and Gene Annotation

## Research request

Step 10: Annotate each consensus peak with the nearest
transcription start site (TSS) using GENCODE annotation.

## Implementation

- `bin/annotate_tss.py`
- `modules/local/annotate_tss.nf`

The implementation uses Python's standard library
and chromosome-specific binary search indexes.

## Inputs

- Consensus peak BED file from ATAC-20
- GENCODE GTF or gzip-compressed GTF file

## Design decisions

- TSS coordinates are extracted from transcript records.
- Positive-strand TSS is the GTF start minus one.
- Negative-strand TSS is the GTF end minus one.
- All genomic coordinates are represented in zero-based coordinates.
- Distance is measured from the nearest base in the peak interval.
- A TSS inside a peak has a distance of zero.
- Distances are unsigned.
- Equal-distance matches use deterministic coordinate and ID ordering.
- One nearest transcript annotation is reported per peak.
- Peaks without a TSS on the same chromosome receive NA annotations.

Nearest-gene annotation does not establish a regulatory relationship.

## Output

`peak_annotations.tsv`

Columns:

- region_id
- chrom
- start
- end
- gene_id
- gene_name
- transcript_id
- strand
- tss_position
- tss_distance

The region_id column is preserved for joining with
the ATAC-20 count matrix and ATAC-22 differential results.

## Testing

Run unit tests:

    python3 -m unittest discover -s tests -p 'test_annotate_tss.py' -v

Run the reproducible integration test:

    bash tests/run_atac21_test.sh

Requires Python 3 and Nextflow.

## Validation status

- All 10 Python unit tests passed.
- Synthetic nearest-TSS annotation passed.
- Plain and compressed GTF inputs produced identical results.
- Standalone Nextflow execution passed.

Full pipeline integration and validation with the
course-provided reference annotation remain pending.
