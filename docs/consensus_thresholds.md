# Configurable Consensus Peak Support

Jira: ATAC-43
Target release: v1.1.0

## Overview

The consensus peak minimum sample support determines how many
distinct samples must support a candidate region for that region
to be retained in the consensus peak set.

Version 1.0 uses a fixed threshold of 2.
Version 1.1 exposes this threshold as a configurable parameter.

## Configuration

The parameter is defined in nextflow.config:

    params.min_samples = 2

| Property | Value |
| --- | --- |
| Parameter | min_samples |
| Type | Positive integer |
| Default | 2 |
| Minimum | 1 |
| Maximum | Number of input samples |
| Strict smoke-test setting | 3 |

For the six-sample course dataset, valid values range from 1 to 6.

Non-positive integers, fractional values, and non-numeric values
are rejected by the main workflow before tasks are submitted.

Values greater than the number of samples are rejected by
consensus_peaks.py during consensus peak construction.

## Usage

Run with the default threshold:

    nextflow run main.nf -profile test

Run with a stricter threshold:

    nextflow run main.nf -profile test \
        --min_samples 3 \
        --outdir results_strict

The default value remains 2 when the parameter is omitted.

## Parameter propagation

The threshold is passed through the following components:

    nextflow.config / CLI
        -> main.nf
        -> DOWNSTREAM_ANALYSIS
        -> CONSENSUS_PEAKS
        -> consensus_peaks.py

## Affected analyses

Changing min_samples affects:

- Consensus peak construction
- Fragment quantification
- Nearest-TSS annotation of consensus regions
- Differential accessibility
- Normalized counts and PCA
- Motif enrichment

The following analyses are independent of the threshold:

- Raw read QC
- Alignment and filtering
- Individual sample peak calling
- Peak QC and FRiP
- Fragment length analysis
- CPM-normalized BigWig coverage
- TSS accessibility and enrichment

## Output metadata

The pipeline publishes:

    consensus/consensus_summary.tsv

Columns:

| Column | Description |
| --- | --- |
| min_samples | Selected minimum sample support |
| n_samples | Number of input samples |
| consensus_peaks | Number of retained consensus regions |

Example for the default smoke test:

    min_samples    n_samples    consensus_peaks
    2              6            461

This file provides explicit run-level metadata for downstream
reporting and platform integration.

## Local validation

Boundary tests using six smoke-test peak files:

| Threshold | Consensus regions | Result |
| ---: | ---: | --- |
| 1 | 620 | PASS |
| 2 | 461 | PASS |
| 3 | 384 | PASS |
| 6 | 212 | PASS |
| 7 | N/A | Correctly rejected |

Inputs 0, -1, 2.5, and abc were also correctly rejected.

Complete default and strict smoke runs each completed
42 of 42 Nextflow tasks with exit code 0.

The default output matches the local ATAC-37 integration
baseline at commit 2fe98f9.

## Backward compatibility

The default threshold preserves the fixed-threshold behavior
of the ATAC-37 integration baseline.

The formal v1.0 release artifact must be validated separately
once it is available.

## Related work

- ATAC-37: Complete workflow integration
- ATAC-44: Automated dual-threshold regression validation
- ATAC-42: Overall v1.1.0 change request

Smoke-test results demonstrate software behavior and are not
intended as biological conclusions.
