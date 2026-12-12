#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="$ROOT/bin:$PATH"

PYTHON="${PYTHON:-python3}"

for tool in samtools nextflow bamCoverage "$PYTHON"; do
    command -v "$tool" >/dev/null || {
        echo "Missing required tool: $tool" >&2
        exit 1
    }
done

"$PYTHON" -c "import pyBigWig, pysam"

TEST_DIR=$(mktemp -d)
trap 'rm -rf "$TEST_DIR"' EXIT

mkdir -p "$TEST_DIR/input"

echo "===== Generate synthetic BAMs ====="

"$PYTHON" - "$TEST_DIR/input" <<'PY'
import subprocess
import sys
from pathlib import Path

outdir = Path(sys.argv[1])

for sample, copies in [("sample_a", 1), ("sample_b", 2)]:

    sam = outdir / f"{sample}.sam"
    bam = outdir / f"{sample}.filtered.bam"

    lines = [
        "@HD\tVN:1.6\tSO:unsorted",
        "@SQ\tSN:chr1\tLN:10000",
    ]

    seq = "A" * 20
    qual = "I" * 20

    for i in range(copies):
        for j, start in enumerate([101, 501]):

            name = f"pair_{i}_{j}"
            mate = start + 180

            lines.append(
                f"{name}\t99\tchr1\t{start}\t60\t20M"
                f"\t=\t{mate}\t200\t{seq}\t{qual}"
            )

            lines.append(
                f"{name}\t147\tchr1\t{mate}\t60\t20M"
                f"\t=\t{start}\t-200\t{seq}\t{qual}"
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

    print(f"{sample}: {4 * copies} mapped reads")
PY

echo "===== Nextflow integration test ====="

nextflow -log "$TEST_DIR/nextflow.log" \
    run tests/bam_coverage_test.nf \
    --bam_dir "$TEST_DIR/input" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work" \
    -with-trace "$TEST_DIR/trace.tsv" \
    -ansi-log false

echo "===== Validate CPM normalization ====="

"$PYTHON" - "$TEST_DIR" <<'PY'
import csv
import math
import sys
from pathlib import Path

import pyBigWig
import pysam

root = Path(sys.argv[1])
outdir = root / "results" / "coverage"

tracks = sorted(outdir.glob("*.cpm.bw"))
assert len(tracks) == 2

for sample, expected_reads in [
    ("sample_a", 4),
    ("sample_b", 8),
]:

    bam_path = root / "input" / f"{sample}.filtered.bam"
    bw_path = outdir / f"{sample}.cpm.bw"

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        assert bam.mapped == expected_reads

    with pyBigWig.open(str(bw_path)) as bw:

        assert bw.isBigWig()
        assert bw.chroms() == {"chr1": 10000}

        signal = bw.values("chr1", 100, 110)

        assert all(
            math.isclose(v, 250000, rel_tol=1e-6)
            for v in signal
        ), (sample, signal)

        background = bw.values("chr1", 1000, 1010)

        assert all(v == 0 for v in background)

        # Reads are not extended across the full fragment.
        gap = bw.values("chr1", 150, 160)

        assert all(v == 0 for v in gap)

        print(f"PASS: {sample}")
        print(f"  Mapped reads: {expected_reads}")
        print(f"  Expected CPM: 250000")
        print(f"  Observed CPM: {signal[0]}")
        print("  Zero-coverage regions: PASS")
        print("  No read extension: PASS")

with pyBigWig.open(str(tracks[0])) as a:
    with pyBigWig.open(str(tracks[1])) as b:
        assert a.intervals("chr1") == b.intervals("chr1")

with (root / "trace.tsv").open() as handle:
    trace = list(csv.DictReader(handle, delimiter="\t"))

assert len(trace) == 2

assert all(
    row["status"] == "COMPLETED" and row["exit"] == "0"
    for row in trace
)

print("PASS: Equivalent CPM across sequencing depths")
print("PASS: 2/2 Nextflow tasks")
print("PASS: 2 published BigWig files")
PY

echo "===== ATAC-46 ALL TESTS PASSED ====="
