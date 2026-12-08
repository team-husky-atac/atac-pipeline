#!/usr/bin/env bash

# Reproducible integration test for ATAC-22.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TEST_DIR=$(mktemp -d)

trap 'rm -rf "$TEST_DIR"' EXIT

export PATH="$ROOT/bin:$PATH"

python3 "$ROOT/tests/generate_atac22_fixture.py" \
    "$TEST_DIR"

python3 -m unittest discover \
    -s "$ROOT/tests" \
    -p 'test_differential_accessibility.py' \
    -v

cd "$TEST_DIR"

nextflow run "$ROOT/tests/atac22_integration_test.nf" \
    --counts "$TEST_DIR/peak_counts.tsv" \
    --samplesheet "$TEST_DIR/samplesheet.csv" \
    --annotations "$TEST_DIR/peak_annotations.tsv" \
    --outdir "$TEST_DIR/results" \
    -work-dir "$TEST_DIR/work"

python3 - "$TEST_DIR" <<'PY'
import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(sys.argv[1])

outputs = list(
    root.glob("work/**/differential_accessibility.tsv")
)

assert len(outputs) == 1

outdir = outputs[0].parent

expected_files = [
    "differential_accessibility.tsv",
    "normalized_counts.tsv",
    "pca_scores.tsv",
    "pca_variance.tsv",
    "pca.png",
    "opening_peaks.bed",
    "closing_peaks.bed",
]

for name in expected_files:
    assert (outdir / name).is_file(), f"Missing {name}"

results = pd.read_csv(
    outdir / "differential_accessibility.tsv",
    sep="\t",
).set_index("region_id")

expected_ids = {
    f"peak_{i:06d}"
    for i in range(1, 991)
}

assert len(results) == 990
assert set(results.index) == expected_ids
assert results.index.is_unique

truth = pd.Series({
    f"peak_{i:06d}": (
        "opening" if i <= 100
        else "closing" if i <= 200
        else "not_significant"
    )
    for i in range(1, 991)
})

truth = truth.loc[results.index]

threshold = np.log2(1.5)

expected_status = np.select(
    [
        (results["padj"] < 0.05) &
        (results["log2FoldChange"] > threshold),

        (results["padj"] < 0.05) &
        (results["log2FoldChange"] < -threshold),
    ],
    ["opening", "closing"],
    default="not_significant",
)

assert np.array_equal(
    results["status"].to_numpy(),
    expected_status,
)

for label in ["opening", "closing"]:

    tp = ((truth == label) &
          (results["status"] == label)).sum()

    fp = ((truth != label) &
          (results["status"] == label)).sum()

    fn = ((truth == label) &
          (results["status"] != label)).sum()

    assert tp > 0

    precision = tp / (tp + fp)
    recall = tp / (tp + fn)

    print(
        f"{label}: precision={precision:.2%}, "
        f"recall={recall:.2%}"
    )

    assert precision >= 0.80
    assert recall >= 0.90

    bed_path = outdir / f"{label}_peaks.bed"

    observed_bed = [
        tuple(line.split("\t"))
        for line in bed_path.read_text().splitlines()
    ]

    expected_bed = [
        (str(row.chrom), str(row.start),
         str(row.end), str(region_id))
        for region_id, row in
        results.loc[results["status"] == label].iterrows()
    ]

    assert observed_bed == expected_bed

scores = pd.read_csv(
    outdir / "pca_scores.tsv",
    sep="\t",
)

variance = pd.read_csv(
    outdir / "pca_variance.tsv",
    sep="\t",
)

normalized = pd.read_csv(
    outdir / "normalized_counts.tsv",
    sep="\t",
).set_index("region_id")

samples = [
    "veh_r1", "veh_r2", "veh_r3",
    "e2_r1", "e2_r2", "e2_r3",
]

assert normalized.shape == (990, 6)
assert normalized.index.is_unique
assert set(normalized.index) == expected_ids
assert normalized.columns.tolist() == samples
assert np.isfinite(normalized.to_numpy()).all()
assert (normalized.to_numpy() >= 0).all()

assert scores["sample_id"].tolist() == samples

assert np.isfinite(
    scores[["PC1", "PC2"]].to_numpy()
).all()

assert variance["component"].tolist() == ["PC1", "PC2"]

ratios = variance["explained_variance_ratio"].to_numpy()

assert np.isfinite(ratios).all()
assert (ratios >= 0).all()
assert ratios.sum() <= 1.000001

assert (outdir / "pca.png").stat().st_size > 0

print("PASS: All seven output files exist.")
print("PASS: Low-count filtering.")
print("PASS: Differential classification.")
print("PASS: Synthetic recovery accuracy.")
print("PASS: BED outputs.")
print("PASS: Normalized counts and PCA outputs.")
print("PASS: ATAC-22 integration test completed.")
PY
