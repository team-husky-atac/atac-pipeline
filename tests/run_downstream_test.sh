#!/usr/bin/env bash

# Reproducible cross-module downstream integration test.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TEST_DIR=$(mktemp -d)

trap 'rm -rf "$TEST_DIR"' EXIT

export PATH="$ROOT/bin:$PATH"

echo "Checking required tools..."

for tool in python3 samtools featureCounts bedtools sea nextflow
do
    command -v "$tool" >/dev/null || {
        echo "Missing required tool: $tool" >&2
        exit 1
    }
done

python3 -c "import pandas, numpy, pydeseq2, sklearn, matplotlib"

echo "Generating synthetic fixture..."

python3 "$ROOT/tests/generate_downstream_fixture.py" \
    "$TEST_DIR"

samtools quickcheck -v "$TEST_DIR"/bams/*.bam

echo "Running downstream workflow..."

cd "$TEST_DIR"

nextflow run "$ROOT/tests/downstream_integration_test.nf" \
    --fixture "$TEST_DIR" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work"

echo "Validating downstream outputs..."

python3 "$ROOT/tests/validate_downstream_results.py" \
    "$TEST_DIR"

echo "Validating published outputs..."

for output in \
    consensus/consensus_peaks.bed \
    consensus/consensus_peaks.saf \
    counts/peak_counts.tsv \
    counts/featurecounts.tsv \
    counts/featurecounts.tsv.summary \
    annotation/peak_annotations.tsv \
    differential/differential_accessibility.tsv \
    differential/normalized_counts.tsv \
    differential/pca_scores.tsv \
    differential/pca_variance.tsv \
    differential/pca.png \
    differential/opening_peaks.bed \
    differential/closing_peaks.bed \
    motifs/foreground.bed \
    motifs/background.bed \
    motifs/foreground.fa \
    motifs/background.fa \
    motifs/sea.tsv \
    motifs/motif_enrichment.tsv \
    motifs/motif_summary.tsv
do
    test -f "$TEST_DIR/results/$output" || {
        echo "Missing published output: $output" >&2
        exit 1
    }
    echo "PASS: $output"
done

echo "PASS: All 20 downstream outputs published successfully."

echo "PASS: Reproducible downstream integration test completed."
