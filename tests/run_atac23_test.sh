#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TEST_DIR=$(mktemp -d)

trap 'rm -rf "$TEST_DIR"' EXIT

export PATH="$ROOT/bin:$PATH"

python3 "$ROOT/tests/generate_atac23_fixture.py" \
    "$TEST_DIR"

python3 -m unittest discover \
    -s "$ROOT/tests" \
    -p 'test_motif_enrichment.py' \
    -v

cd "$TEST_DIR"

nextflow run "$ROOT/tests/atac23_integration_test.nf" \
    --differential "$TEST_DIR/differential_accessibility.tsv" \
    --reference "$TEST_DIR/reference.fa.gz" \
    --motifs "$TEST_DIR/motifs.meme" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work"

nextflow run "$ROOT/tests/atac23_integration_test.nf" \
    --differential "$TEST_DIR/insufficient_regions.tsv" \
    --reference "$TEST_DIR/reference.fa.gz" \
    --motifs "$TEST_DIR/motifs.meme" \
    --outdir "$TEST_DIR/skip-results" \
    -work-dir "$TEST_DIR/skip-work"

python3 - "$TEST_DIR" "$ROOT" <<'PY'
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])
repo = Path(sys.argv[2])

sys.path.insert(0, str(repo / "bin"))

from motif_enrichment import read_fasta

expected_files = [
    "foreground.bed",
    "background.bed",
    "foreground.fa",
    "background.fa",
    "sea.tsv",
    "motif_enrichment.tsv",
    "motif_summary.tsv",
]


def find_output(workdir):

    files = list(
        workdir.glob("**/motif_summary.tsv")
    )

    assert len(files) == 1

    outdir = files[0].parent

    for name in expected_files:

        assert (outdir / name).is_file(), \
            f"Missing output: {name}"

    return outdir


def read_tsv(path):

    with open(path) as handle:

        return list(
            csv.DictReader(handle, delimiter="\t")
        )


outdir = find_output(root / "work")

summary = read_tsv(
    outdir / "motif_summary.tsv"
)[0]

assert summary["status"] == "completed"
assert summary["foreground_candidates"] == "110"
assert summary["background_candidates"] == "626"
assert summary["foreground_valid"] == "110"
assert summary["background_valid"] == "626"
assert summary["foreground_excluded"] == "0"
assert summary["background_excluded"] == "0"

target = "AGGTCACAGTGACCT"

for label, expected in [
    ("foreground", 110),
    ("background", 626),
]:

    records = read_fasta(
        outdir / f"{label}.fa"
    )

    bed = [
        line.split("\t")
        for line in
        (outdir / f"{label}.bed").read_text().splitlines()
    ]

    assert len(records) == expected
    assert len(bed) == expected

    assert all(
        len(seq) == 200
        for _, seq in records
    )

    assert all(
        int(row[2]) - int(row[1]) == 200
        for row in bed
    )

    assert [name for name, _ in records] == [
        row[3] for row in bed
    ]

    hits = sum(
        target in seq
        for _, seq in records
    )

    if label == "foreground":
        assert hits == expected
    else:
        assert hits < 10

    print(
        f"{label}: {len(records)} sequences, "
        f"{hits} exact target matches"
    )

motifs = read_tsv(
    outdir / "motif_enrichment.tsv"
)

assert motifs
assert motifs[0]["motif_id"] == "TEST_ERE"
assert float(motifs[0]["evalue"]) < 0.05
assert float(motifs[0]["enrichment_ratio"]) > 1

log_evalues = [
    float(row["log_evalue"])
    for row in motifs
]

assert log_evalues == sorted(log_evalues)

assert int(summary["motif_hits"]) == len(motifs)

print("Top motif:", motifs[0]["motif_id"])
print("Top E-value:", motifs[0]["evalue"])

print("PASS: All seven output files exist.")
print("PASS: Foreground and background selection.")
print("PASS: BED coordinates and FASTA sequence lengths.")
print("PASS: Synthetic target motif recovery.")
print("PASS: LOG_EVALUE sorting.")

skipdir = find_output(root / "skip-work")

skip_summary = read_tsv(
    skipdir / "motif_summary.tsv"
)[0]

assert skip_summary["status"] == "skipped"

assert skip_summary["reason"] == \
    "fewer_than_10_valid_regions"

assert skip_summary["foreground_valid"] == "9"
assert skip_summary["background_valid"] == "10"
assert skip_summary["motif_hits"] == "0"

assert read_tsv(
    skipdir / "motif_enrichment.tsv"
) == []

assert (skipdir / "sea.tsv").read_text() == ""

print("PASS: Insufficient-region Nextflow execution.")
print("PASS: ATAC-23 integration test completed.")
PY
