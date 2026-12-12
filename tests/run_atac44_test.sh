#!/usr/bin/env bash

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

OUTPUT_ROOT="${1:-$ROOT_DIR/results/atac44-regression}"
BASELINE="${2:-}"

mkdir -p "$OUTPUT_ROOT"
OUTPUT_ROOT="$(cd "$OUTPUT_ROOT" && pwd)"

if [[ -n "$BASELINE" ]]; then
    BASELINE="$(cd "$BASELINE" && pwd)"
fi

run_smoke() {
    local mode="$1"
    shift

    local run_dir="$OUTPUT_ROOT/$mode"

    if [[ -e "$run_dir" ]]; then
        echo "ERROR: Run directory already exists: $run_dir" >&2
        return 1
    fi

    mkdir -p "$run_dir"

    echo "===== Running $mode smoke test ====="

    nextflow \
        -log "$run_dir/nextflow.log" \
        run "$ROOT_DIR/main.nf" \
        -profile test \
        --outdir "$run_dir/results" \
        -work-dir "$run_dir/work" \
        -with-trace "$run_dir/trace.tsv" \
        -with-report "$run_dir/report.html" \
        -with-timeline "$run_dir/timeline.html" \
        -ansi-log false \
        "$@" \
        2>&1 | tee "$run_dir/run.log"

    echo "===== $mode consensus summary ====="

    cat "$run_dir/results/consensus/consensus_summary.tsv"
}

# Keep Nextflow launch metadata in a writable output directory.
mkdir -p "$OUTPUT_ROOT/launch"
cd "$OUTPUT_ROOT/launch"

echo "===== ATAC-44 dual-threshold regression ====="
echo "Output directory: $OUTPUT_ROOT"

# Test the implicit default threshold.
run_smoke default

# Test the explicit strict threshold.
run_smoke strict --min_samples 3

echo "===== Validating task completion ====="

python - "$OUTPUT_ROOT" <<'PY'
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])

for mode in ["default", "strict"]:
    with (root / mode / "trace.tsv").open() as handle:
        tasks = list(csv.DictReader(handle, delimiter="\t"))

    assert tasks, f"{mode}: no tasks recorded"

    from collections import Counter

    process_counts = Counter(
        row["name"].split(" (", 1)[0]
        for row in tasks
    )

    if mode == "default":
        default_process_counts = process_counts
    else:
        assert process_counts == default_process_counts, (
            "Default and strict process counts differ"
        )

    assert all(
        row["status"] == "COMPLETED"
        and row["exit"] == "0"
        for row in tasks
    ), f"{mode}: unsuccessful tasks detected"

    print(f"PASS: {mode}: all {len(tasks)} tasks completed")
PY

validator_args=(
    --default "$OUTPUT_ROOT/default/results"
    --strict "$OUTPUT_ROOT/strict/results"
    --samplesheet "$ROOT_DIR/tests/data/samplesheet.csv"
)

if [[ -n "$BASELINE" ]]; then
    validator_args+=(--baseline "$BASELINE")
else
    echo "NOTE: Historical baseline comparison not requested."
fi

echo "===== Running regression validator ====="

python "$ROOT_DIR/tests/validate_consensus_thresholds.py" \
    "${validator_args[@]}" \
    2>&1 | tee "$OUTPUT_ROOT/regression_validation.log"

echo "PASS: ATAC-44 dual-threshold regression"
