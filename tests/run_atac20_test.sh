#!/usr/bin/env bash

# Reproducible synthetic integration test for ATAC-20.
# Requires Python 3, samtools, featureCounts 2.1.1 and Nextflow.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TEST_DIR=$(mktemp -d)

trap 'rm -rf "$TEST_DIR"' EXIT

export PATH="$ROOT/bin:$PATH"

mkdir -p "$TEST_DIR/peaks" "$TEST_DIR/bams"

python3 - "$TEST_DIR" <<'PY'
import sys
from pathlib import Path

root = Path(sys.argv[1])

samples = {
    "veh_r1": (2, 7, 1),
    "veh_r2": (3, 6, 1),
    "veh_r3": (4, 5, 1),
    "e2_r1": (5, 4, 1),
    "e2_r2": (6, 3, 1),
    "e2_r3": (7, 2, 1),
}

regions = [
    ("chr1", 100, 300),
    ("chr1", 800, 950),
    ("chr2", 100, 250),
]

for sample, counts in samples.items():

    peak_file = root / "peaks" / f"{sample}.narrowPeak"

    peak_file.write_text(
        "".join(
            f"{chrom}\t{start}\t{end}\n"
            for chrom, start, end in regions
        )
    )

    with (root / f"{sample}.sam").open("w") as handle:

        handle.write("@HD\tVN:1.6\tSO:unsorted\n")
        handle.write("@SQ\tSN:chr1\tLN:2000\n")
        handle.write("@SQ\tSN:chr2\tLN:2000\n")

        for index, ((chrom, start, end), count) in enumerate(
            zip(regions, counts), 1
        ):
            for i in range(count):

                name = f"{sample}_{index}_{i}"
                pos1 = start + 10 + i
                pos2 = pos1 + 60

                read1 = [
                    name, 99, chrom, pos1, 60,
                    "30M", "=", pos2, 90,
                    "A" * 30, "I" * 30
                ]

                read2 = [
                    name, 147, chrom, pos2, 60,
                    "30M", "=", pos1, -90,
                    "A" * 30, "I" * 30
                ]

                handle.write("\t".join(map(str, read1)) + "\n")
                handle.write("\t".join(map(str, read2)) + "\n")
PY

for sample in veh_r1 veh_r2 veh_r3 e2_r1 e2_r2 e2_r3
do
    samtools sort \
        -o "$TEST_DIR/bams/${sample}.filtered.bam" \
        "$TEST_DIR/${sample}.sam"
done

samtools quickcheck -v "$TEST_DIR"/bams/*.bam

python3 -m unittest discover \
    -s "$ROOT/tests" \
    -p 'test_consensus_peaks.py' \
    -v

cd "$TEST_DIR"

nextflow run "$ROOT/tests/atac20_integration_test.nf" \
    --peaks_dir "$TEST_DIR/peaks" \
    --bams_dir "$TEST_DIR/bams" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work"

python3 - "$TEST_DIR" <<'PY'
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])

outputs = list(root.glob("work/**/peak_counts.tsv"))

assert len(outputs) == 1, "Expected one count matrix"

expected = {
    "veh_r1": (2, 7, 1),
    "veh_r2": (3, 6, 1),
    "veh_r3": (4, 5, 1),
    "e2_r1": (5, 4, 1),
    "e2_r2": (6, 3, 1),
    "e2_r3": (7, 2, 1),
}

with outputs[0].open() as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    rows = list(reader)

    assert set(reader.fieldnames) == {"region_id", *expected}

assert len(rows) == 3

for index, row in enumerate(rows):
    assert row["region_id"] == f"peak_{index + 1:06d}"

    for sample, counts in expected.items():
        assert int(row[sample]) == counts[index], (
            f"Count mismatch: {sample}, {row['region_id']}"
        )

print("PASS: All 18 fragment counts match expected values.")
print("PASS: ATAC-20 integration test completed.")
PY
