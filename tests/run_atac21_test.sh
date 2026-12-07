#!/usr/bin/env bash

# Reproducible synthetic integration test for ATAC-21.
# Requires Python 3 and Nextflow.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TEST_DIR=$(mktemp -d)

trap 'rm -rf "$TEST_DIR"' EXIT

export PATH="$ROOT/bin:$PATH"

python3 - "$TEST_DIR" <<'PY'
import gzip
import sys
from pathlib import Path

root = Path(sys.argv[1])

(root / "consensus_peaks.bed").write_text(
    "chr1\t100\t300\tpeak_000001\t6\n"
    "chr1\t800\t950\tpeak_000002\t3\n"
    "chr2\t100\t250\tpeak_000003\t2\n"
    "chr3\t100\t200\tpeak_000004\t2\n"
)

records = [
    ("chr1", 351, 500, "+", "G001", "GENE_A", "T001"),
    ("chr1", 600, 700, "-", "G002", "GENE_B", "T002"),
    ("chr1", 1000, 1100, "+", "G003", "GENE_C", "T003"),
    ("chr2", 151, 400, "+", "G004", "GENE_D", "T004"),
]

with gzip.open(root / "test.gtf.gz", "wt") as handle:

    for chrom, start, end, strand, gene_id, name, tx in records:

        attrs = (
            f'gene_id "{gene_id}"; '
            f'gene_name "{name}"; '
            f'transcript_id "{tx}";'
        )

        fields = [
            chrom, "test", "transcript",
            start, end, ".", strand, ".", attrs
        ]

        handle.write("\t".join(map(str, fields)) + "\n")
PY

python3 -m unittest discover \
    -s "$ROOT/tests" \
    -p 'test_annotate_tss.py' \
    -v

cd "$TEST_DIR"

nextflow run "$ROOT/tests/atac21_integration_test.nf" \
    --bed "$TEST_DIR/consensus_peaks.bed" \
    --gtf "$TEST_DIR/test.gtf.gz" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work"

python3 - "$TEST_DIR" <<'PY'
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])

outputs = list(root.glob("work/**/peak_annotations.tsv"))

assert len(outputs) == 1, "Expected one annotation file"

with outputs[0].open() as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

expected = [
    ("peak_000001", "GENE_A", "350", "51"),
    ("peak_000002", "GENE_C", "999", "50"),
    ("peak_000003", "GENE_D", "150", "0"),
    ("peak_000004", "NA", "NA", "NA"),
]

actual = [
    (
        row["region_id"],
        row["gene_name"],
        row["tss_position"],
        row["tss_distance"],
    )
    for row in rows
]

assert actual == expected, "Annotation results mismatch"

print("PASS: All expected TSS annotations match.")
print("PASS: ATAC-21 integration test completed.")
PY
