# ATAC-22: Differential Accessibility and PCA

## Research request

- Step 11: Differential accessibility analysis.
- Step 12: Principal component analysis (PCA).

## Implementation

- `bin/differential_accessibility.py`
- `modules/local/differential_accessibility.nf`

## Dependencies

- Python 3.12
- PyDESeq2 0.5.4
- pandas
- NumPy
- scikit-learn
- matplotlib

## Inputs

- `peak_counts.tsv` from ATAC-20
- `peak_annotations.tsv` from ATAC-21
- `samplesheet.csv`

Samples and regions are matched by their IDs rather
than relying on the input row or column order.

## Statistical analysis

- Retain regions with total raw counts >= 10.
- Use PyDESeq2 default size-factor normalization.
- Use the design formula `~condition`.
- Compare E2 against vehicle.
- Retain all six samples.
- Use Wald tests and adjusted p-values.

Classification:

- Opening: padj < 0.05 and log2FC > log2(1.5).
- Closing: padj < 0.05 and log2FC < -log2(1.5).
- Otherwise: not_significant.
- Missing adjusted p-values are not significant.

## PCA

PCA uses log2(normalized counts + 1) from tested regions.

Two principal components are calculated using
scikit-learn without per-region variance scaling.

Sample IDs, conditions, replicates, coordinates,
and explained variance are retained.

## Outputs

- `differential_accessibility.tsv`
- `normalized_counts.tsv`
- `pca_scores.tsv`
- `pca_variance.tsv`
- `pca.png`
- `opening_peaks.bed`
- `closing_peaks.bed`

The differential results include genomic coordinates,
nearest-gene annotations, baseMean, log2FoldChange,
lfcSE, stat, pvalue, padj, and status.

ATAC-23 can use the differential results to select
opening regions and background regions with padj >= 0.5.

BED files use zero-based, half-open coordinates.
Empty opening or closing BED files are valid outputs.

## Testing

Run unit tests:

    python3 -m unittest discover -s tests -p 'test_differential_accessibility.py' -v

Run the reproducible integration test:

    bash tests/run_atac22_test.sh

The test requires Nextflow and the Python dependencies
listed above.

## Synthetic validation

A fixed-seed negative binomial fixture contains:

- 100 opening regions
- 100 closing regions
- 790 unchanged regions
- 10 low-count regions

The first local validation produced:

- 990 tested regions
- 110 opening calls
- 105 closing calls
- 775 non-significant calls
- Opening precision: 90.91%
- Closing precision: 95.24%
- Recall: 100% for both classes
- PC1 explained variance: 73.92%
- PC2 explained variance: 7.23%

The synthetic integration test requires at least
80% precision and 90% recall for each differential class.

These are engineering test criteria, not scientific
acceptance thresholds for the full dataset.

PyDESeq2 automatically switched to a mean-based
dispersion trend when parametric trend fitting
did not converge on the synthetic fixture.

## Validation status

- All 14 unit tests passed.
- Synthetic differential analysis passed.
- Standalone Nextflow execution passed.
- Python and Nextflow differential and PCA tables matched.

Main workflow integration, course smoke dataset
validation, full-data analysis, and container
dependency verification remain pending.

The local test used Python 3.12.16, PyDESeq2 0.5.4,
and pandas 3.1.2. The shared course environment
should use the required pandas 3.1.0 version.

## PCA transformation rationale

PCA uses log2(normalized counts + 1), rather than
DESeq2's variance-stabilizing transformation (VST).

This transformation reduces the influence of highly
abundant regions while keeping the implementation
simple and directly based on the normalized counts.

Unlike VST, the log2 transformation does not explicitly
model the mean-variance relationship. We document
this trade-off and do not claim the two approaches
are statistically equivalent.
