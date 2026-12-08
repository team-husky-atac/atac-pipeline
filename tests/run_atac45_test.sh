#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="$ROOT/bin:$PATH"

for tool in python3 samtools nextflow; do
    command -v "$tool" >/dev/null || {
        echo "Missing required tool: $tool" >&2
        exit 1
    }
done

TEST_DIR=$(mktemp -d)
trap 'rm -rf "$TEST_DIR"' EXIT

mkdir -p "$TEST_DIR/input"

echo "===== ATAC-45 unit tests ====="

python3 -m unittest discover \
    -s tests \
    -p 'test_fragment_length.py' \
    -v

echo "===== Generate synthetic paired-end BAMs ====="

python3 - "$TEST_DIR/input" <<'PY'
import subprocess
import sys
from pathlib import Path

outdir = Path(sys.argv[1])

fixtures = {
    "veh_test": [50, 50, 200, 400, 1500],
    "e2_test": [60, 100, 200, 400],
}

for sample, lengths in fixtures.items():
    sam = outdir / f"{sample}.sam"
    bam = outdir / f"{sample}.filtered.bam"

    lines = [
        "@HD\tVN:1.6\tSO:unsorted",
        "@SQ\tSN:chr1\tLN:20000",
    ]

    for i, length in enumerate(lengths):
        start = 100 + i * 2500
        end = start + length - 20
        seq = "A" * 20
        qual = "I" * 20

        lines.append(
            f"pair{i}\t99\tchr1\t{start}\t60\t20M"
            f"\t=\t{end}\t{length}\t{seq}\t{qual}"
        )

        lines.append(
            f"pair{i}\t147\tchr1\t{end}\t60\t20M"
            f"\t=\t{start}\t{-length}\t{seq}\t{qual}"
        )

    sam.write_text("\n".join(lines) + "\n")

    subprocess.run(
        ["samtools", "sort", "-o", str(bam), str(sam)],
        check=True,
    )

    subprocess.run(
        ["samtools", "index", str(bam)],
        check=True,
    )

    sam.unlink()

    print(f"{sample}: {len(lengths)} fragments")
PY

echo "===== Nextflow integration test ====="

nextflow -log "$TEST_DIR/nextflow.log" \
    run tests/fragment_length_test.nf \
    --bam_dir "$TEST_DIR/input" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work" \
    -with-trace "$TEST_DIR/trace.tsv" \
    -ansi-log false

echo "===== Validate published outputs ====="

python3 - "$TEST_DIR" <<'PY'
import csv
import math
import sys
from collections import Counter
from pathlib import Path

root = Path(sys.argv[1])
outdir = root / "results" / "fragment_lengths"

expected = {
    "veh_test": Counter({50: 2, 200: 1, 400: 1, 1500: 1}),
    "e2_test": Counter({60: 1, 100: 1, 200: 1, 400: 1}),
}

def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

combined = read_tsv(outdir / "fragment_lengths.tsv")

for sample, counts in expected.items():
    histogram = outdir / f"{sample}.fragment_lengths.tsv"
    summary = outdir / f"{sample}.fragment_summary.tsv"
    plot = outdir / f"{sample}.fragment_length.png"

    rows = read_tsv(histogram)

    observed = Counter({
        int(row["fragment_length"]): int(row["count"])
        for row in rows
        if int(row["count"]) > 0
    })

    assert observed == counts, (sample, observed, counts)

    assert len(rows) == max(counts)

    assert math.isclose(
        sum(float(row["fraction"]) for row in rows),
        1.0,
        abs_tol=1e-9,
    )

    sample_rows = [
        row for row in combined
        if row["sample_id"] == sample
    ]

    assert sample_rows == rows

    stats = read_tsv(summary)[0]

    assert int(stats["total_fragments"]) == sum(counts.values())
    assert int(stats["max_length"]) == max(counts)
    assert int(stats["zero_tlen_records"]) == 0

    assert plot.stat().st_size > 0

    print(f"PASS: {sample}")

assert len(combined) == 1900

assert (outdir / "fragment_length_distribution.png").stat().st_size > 0

files = [p for p in outdir.iterdir() if p.is_file()]
assert len(files) == 8, len(files)

trace = read_tsv(root / "trace.tsv")

assert len(trace) == 3

assert all(
    row["status"] == "COMPLETED" and row["exit"] == "0"
    for row in trace
)

print("PASS: 3/3 Nextflow tasks")
print("PASS: 8 published files")
print("PASS: 1500 bp fragment retained")
print("PASS: Combined histogram")
PY

echo "===== ATAC-45 ALL TESTS PASSED ====="
