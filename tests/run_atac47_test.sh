#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

export PATH="$ROOT/bin:$PATH"

PYTHON="${PYTHON:-python3}"

for tool in nextflow computeMatrix plotProfile "$PYTHON"; do
    command -v "$tool" >/dev/null || {
        echo "Missing required tool: $tool" >&2
        exit 1
    }
done

"$PYTHON" -c "import numpy, pyBigWig"

TEST_DIR=$(mktemp -d)
trap 'rm -rf "$TEST_DIR"' EXIT

mkdir -p "$TEST_DIR/input"

echo "===== ATAC-47 unit tests ====="

"$PYTHON" -m unittest discover \
    -s tests \
    -p 'test_tss_accessibility.py' \
    -v

echo "===== Generate synthetic GTF and BigWigs ====="

"$PYTHON" - "$TEST_DIR/input" <<'PY'
import sys
from pathlib import Path

import numpy as np
import pyBigWig

outdir = Path(sys.argv[1])

gtf = outdir / "fixture.gtf"

gtf.write_text(
    'chr1\ttest\ttranscript\t3001\t3500\t.\t+\t.\t'
    'gene_id "g1"; transcript_id "t1";\n'
    'chr1\ttest\ttranscript\t8501\t9000\t.\t-\t.\t'
    'gene_id "g2"; transcript_id "t2";\n'
)

for sample, central, background in [
    ("sample_a", 20.0, 2.0),
    ("sample_b", 10.0, 2.0),
    ("sample_zero", 20.0, 0.0),
]:
    values = np.full(12000, background)

    # Positive-strand TSS anchor: 3000
    values[2950:3050] = central

    # Negative-strand TSS anchor: 9000
    values[8950:9050] = central

    # Transcription-oriented upstream signal:
    # -500 to -400 bp for both TSSs.
    values[2500:2600] = 8.0
    values[9400:9500] = 8.0

    path = outdir / f"{sample}.cpm.bw"

    with pyBigWig.open(str(path), "w") as bw:
        bw.addHeader([("chr1", 12000)])

        bw.addEntries(
            "chr1",
            0,
            values=values.tolist(),
            span=1,
            step=1,
        )

    print(f"Generated: {path.name}")
PY

echo "===== Nextflow integration test ====="

nextflow -log "$TEST_DIR/nextflow.log" \
    run tests/tss_accessibility_test.nf \
    --bigwig_dir "$TEST_DIR/input" \
    --gtf "$TEST_DIR/input/fixture.gtf" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work" \
    -with-trace "$TEST_DIR/trace.tsv" \
    -ansi-log false

echo "===== Validate published results ====="

"$PYTHON" - "$TEST_DIR" <<'PY'
import csv
import math
import sys
from pathlib import Path

root = Path(sys.argv[1])
outdir = root / "results" / "tss"

def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

expected = {
    "sample_a": (20.0, 2.0, 10.0),
    "sample_b": (10.0, 2.0, 5.0),
    "sample_zero": (20.0, 0.0, None),
}

bed = [
    line.split("\t")
    for line in (outdir / "tss.bed").read_text().splitlines()
]

assert len(bed) == 2

assert bed[0][:3] == ["chr1", "3000", "3001"]
assert bed[0][5] == "+"

assert bed[1][:3] == ["chr1", "8999", "9000"]
assert bed[1][5] == "-"

print("PASS: Positive and negative strand TSS coordinates")

enrichment = read_tsv(outdir / "tss_enrichment.tsv")
profiles = read_tsv(outdir / "tss_profile.tsv")

assert len(enrichment) == 3
assert len(profiles) == 1200
assert {r["sample_id"] for r in enrichment} == set(expected)

for row in enrichment:
    sample = row["sample_id"]
    central, background, score = expected[sample]

    assert int(row["n_tss"]) == 2

    assert math.isclose(
        float(row["central_mean_cpm"]), central,
        abs_tol=1e-6,
    )

    assert math.isclose(
        float(row["background_mean_cpm"]), background,
        abs_tol=1e-6,
    )

    if score is None:
        assert row["tss_enrichment"] == "NA"
    else:
        assert math.isclose(
            float(row["tss_enrichment"]), score,
            abs_tol=1e-6,
        )

    sample_profile = {
        int(r["bin_start"]): float(r["mean_cpm"])
        for r in profiles
        if r["sample_id"] == sample
    }

    assert len(sample_profile) == 400

    for start in range(-500, -400, 10):
        assert math.isclose(
            sample_profile[start], 8.0,
            abs_tol=1e-6,
        ), (sample, start, sample_profile[start])

    for start in range(400, 500, 10):
        assert math.isclose(
            sample_profile[start], background,
            abs_tol=1e-6,
        )

    print(f"PASS: {sample}")
    print(f"  Expected enrichment: {score}")
    print(f"  Observed enrichment: {row['tss_enrichment']}")
    print("  Strand-aware upstream signal: PASS")

files = [p for p in outdir.iterdir() if p.is_file()]

assert len(files) == 8
assert all(p.stat().st_size > 0 for p in files)

trace = read_tsv(root / "trace.tsv")

assert len(trace) == 3

assert all(
    row["status"] == "COMPLETED" and row["exit"] == "0"
    for row in trace
)

print("PASS: 3/3 Nextflow tasks")
print("PASS: 8 published files")
print("PASS: 1200 profile bins")
print("PASS: Known enrichment ratios")
print("PASS: Zero-background handling")
print("PASS: Strand-aware signal orientation")
PY

echo "===== ATAC-47 ALL TESTS PASSED ====="
