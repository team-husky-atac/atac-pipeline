#!/usr/bin/env python3
"""Validate outputs from the downstream integration test."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

root = Path(sys.argv[1])


def output(name):
    files = [
        p for p in (root / "work").glob(f"**/{name}")
        if p.is_file() and not p.is_symlink()
    ]

    assert len(files) == 1, (
        f"Expected one original {name}, found {len(files)}"
    )

    return files[0]


# 1. Consensus regions

bed = pd.read_csv(
    output("consensus_peaks.bed"),
    sep="\t",
    header=None,
)

assert len(bed) == 1000
assert (bed.iloc[:, 4] == 6).all()

print("PASS: 1000 consensus regions.")


# 2. Fragment quantification

expected = pd.read_csv(
    root / "peak_counts.tsv",
    sep="\t",
    index_col="region_id",
)

observed = pd.read_csv(
    output("peak_counts.tsv"),
    sep="\t",
    index_col="region_id",
)

assert observed.index.is_unique
assert observed.columns.is_unique

assert set(expected.index) == set(observed.index)
assert set(expected.columns) == set(observed.columns)

observed = observed.loc[
    expected.index, expected.columns
]

pd.testing.assert_frame_equal(
    expected,
    observed,
    check_dtype=False,
)

print("PASS: All 6000 fragment counts match.")
print("Total fragments:", observed.to_numpy().sum())


# 3. Gene annotation

annotations = pd.read_csv(
    output("peak_annotations.tsv"),
    sep="\t",
).set_index("region_id")

assert len(annotations) == 1000
assert annotations.index.is_unique
assert set(annotations.index) == set(expected.index)

assert annotations.loc[
    "peak_000001", "gene_name"
] == "GENE_1"

assert annotations.loc[
    "peak_000001", "tss_distance"
] == 0

assert annotations.loc[
    "peak_000500", "tss_distance"
] > 0

print("PASS: Nearest-TSS annotation.")


# 4. Differential accessibility

results = pd.read_csv(
    output("differential_accessibility.tsv"),
    sep="\t",
).set_index("region_id")

expected_tested = expected.index[
    expected.sum(axis=1) >= 10
]

assert len(results) == 990
assert results.index.is_unique
assert set(results.index) == set(expected_tested)

print("PASS: Low-count filtering.")

truth = pd.Series(
    "not_significant",
    index=results.index,
)

truth.loc[
    [f"peak_{i:06d}" for i in range(1, 101)]
] = "opening"

truth.loc[
    [f"peak_{i:06d}" for i in range(101, 201)]
] = "closing"

print("\nConfusion matrix:")
print(pd.crosstab(truth, results["status"]))

for label in ["opening", "closing"]:

    tp = (
        (truth == label) &
        (results["status"] == label)
    ).sum()

    fp = (
        (truth != label) &
        (results["status"] == label)
    ).sum()

    fn = (
        (truth == label) &
        (results["status"] != label)
    ).sum()

    precision = tp / (tp + fp)
    recall = tp / (tp + fn)

    assert precision >= 0.80
    assert recall >= 0.90

    print(
        f"{label}: precision={precision:.2%}, "
        f"recall={recall:.2%}"
    )

threshold = np.log2(1.5)

opening = results["status"].eq("opening")
closing = results["status"].eq("closing")

assert (results.loc[opening, "padj"] < 0.05).all()
assert (results.loc[closing, "padj"] < 0.05).all()

assert (
    results.loc[opening, "log2FoldChange"] > threshold
).all()

assert (
    results.loc[closing, "log2FoldChange"] < -threshold
).all()

print("PASS: Differential accessibility.")


# 5. PCA

scores = pd.read_csv(
    output("pca_scores.tsv"),
    sep="\t",
)

variance = pd.read_csv(
    output("pca_variance.tsv"),
    sep="\t",
)

assert len(scores) == 6
assert scores["sample_id"].is_unique
assert set(scores["sample_id"]) == set(expected.columns)

assert np.isfinite(
    scores[["PC1", "PC2"]].to_numpy()
).all()

assert output("pca.png").stat().st_size > 0

print("\nPCA variance:")
print(variance.to_string(index=False))

print("PASS: PCA outputs.")


# 6. Motif enrichment

summary = pd.read_csv(
    output("motif_summary.tsv"),
    sep="\t",
)

motifs = pd.read_csv(
    output("motif_enrichment.tsv"),
    sep="\t",
)

assert summary.loc[0, "status"] == "completed"

assert summary.loc[
    0, "foreground_candidates"
] == opening.sum()

assert summary.loc[
    0, "background_candidates"
] == (results["padj"] >= 0.5).sum()

assert len(motifs) > 0
assert motifs.iloc[0]["motif_id"] == "TEST_ERE"
assert motifs.iloc[0]["evalue"] < 0.05
assert motifs["log_evalue"].is_monotonic_increasing

print("\nMotif summary:")
print(summary.to_string(index=False))

print("\nMotif enrichment:")
print(motifs.to_string(index=False))

print("PASS: Motif enrichment.")

print("\nPASS: All downstream integration checks completed.")
