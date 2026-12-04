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
    -work-dir "$TEST_DIR/work"

echo "Validating downstream outputs..."

python3 "$ROOT/tests/validate_downstream_results.py" \
    "$TEST_DIR"

echo "PASS: Reproducible downstream integration test completed."
