# Dual-Threshold Regression Testing

Jira: ATAC-44
Target release: v1.1.0

## Purpose

Verify that configurable consensus peak support changes the
intended downstream analyses while preserving upstream outputs
and default-threshold compatibility.

## Test components

- tests/run_atac44_test.sh
- tests/validate_consensus_thresholds.py
- .github/workflows/atac44-regression.yml

## Running the automated tests

Run from the repository root with the required pipeline tools
available in the active environment:

    bash tests/run_atac44_test.sh /path/to/new/output

To additionally compare against an existing baseline:

    bash tests/run_atac44_test.sh \
        /path/to/new/output \
        /path/to/baseline/results

The output directory must not contain existing default or
strict run directories.

The runner executes two independent smoke tests without
Nextflow resume:

- Default: min_samples omitted, using the configured value of 2.
- Strict: min_samples explicitly set to 3.

## Validation coverage

### Workflow execution

- Both runs contain recorded Nextflow tasks.
- Every task completes successfully.
- Every task has exit code 0.
- Process composition is consistent across both runs.

### Consensus and downstream analysis

- Correct consensus peak support
- Expected sample and region identifiers
- Fragment count matrix consistency
- Fragment reassignment accounting
- Nearest-TSS annotation consistency
- Differential accessibility output consistency
- PCA output validation
- Motif enrichment output validation

### Upstream invariance

The following outputs must remain unchanged between the
default and strict runs:

- Alignment QC
- Individual sample peaks
- Peak QC and FRiP
- Fragment length distributions
- BigWig coverage
- TSS enrichment
- TSS accessibility profiles

### Historical baseline comparison

When a baseline directory is supplied, the validator compares
default-threshold outputs against that baseline.

The comparison covers consensus regions, counts, annotations,
differential accessibility, normalized counts, PCA, and motif
enrichment.

## Local smoke-test results

| Metric | Default (2) | Strict (3) |
| --- | ---: | ---: |
| Completed tasks | 42/42 | 42/42 |
| Consensus regions | 461 | 384 |
| Count matrix dimensions | 461 x 6 | 384 x 6 |
| Tested regions | 461 | 384 |
| Opening regions | 50 | 39 |
| Closing regions | 2 | 2 |
| Motif hits | 62 | 60 |
| Exit code | 0 | 0 |

The stricter threshold removed 77 consensus regions,
a reduction of 16.70 percent.

## Fragment reassignment

Removing consensus regions can resolve ambiguous fragment
assignments in featureCounts.

Therefore, retained-region counts are not required to remain
identical across different thresholds.

The validator checks that changes are consistent with fragment
reassignment and that total processed fragments are conserved.

In the local smoke test:

- 2,304 retained sample-region counts were compared.
- Eight counts changed.
- Sixteen additional fragments were assigned to retained regions.
- All reassignment accounting checks passed.

## Automated CI

The ATAC-44 Regression workflow:

1. Builds the production Docker image.
2. Checks pinned tool versions.
3. Runs both thresholds inside the image.
4. Executes the regression validator.
5. Uploads logs, traces, reports, and consensus summaries.

The workflow uses a native AMD64 Linux runner.

The existing Conda smoke CI remains unchanged.

## Test evidence

The automated runner retains:

    default/run.log
    default/nextflow.log
    default/trace.tsv
    default/report.html
    default/timeline.html
    default/results/
    strict/run.log
    strict/nextflow.log
    strict/trace.tsv
    strict/report.html
    strict/timeline.html
    strict/results/
    regression_validation.log

## Validation status and limitations

- Manual local dual-threshold regression: PASS.
- Automated local regression: PASS.
- Local ATAC-37 baseline regression: PASS.
- Native Linux production-image CI: pending.
- Formal v1.0 release baseline comparison: pending.

The local baseline corresponds to ATAC-37 commit 2fe98f9,
not the formally released v1.0 artifact.

CI currently performs cross-threshold validation without
an external historical baseline.

A separate image regression workflow is used during integration
to avoid conflicting with ATAC-41. CI consolidation should be
coordinated before the final release.

Smoke-test results are software validation evidence rather than
biological conclusions.
