#!/usr/bin/env python3

"""Generate reproducible synthetic ATAC-seq count data."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def generate(root):

    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)

    rng = np.random.default_rng(6610)

    samples = [
        "veh_r1", "veh_r2", "veh_r3",
        "e2_r1", "e2_r2", "e2_r3",
    ]

    regions = [
        f"peak_{i:06d}"
        for i in range(1, 1001)
    ]

    base_means = rng.uniform(80, 500, size=1000)

    size_factors = np.array([
        0.85, 1.00, 1.15,
        0.90, 1.10, 1.05,
    ])

    means = base_means[:, None] * size_factors[None, :]

    means[:100, 3:] *= 4
    means[100:200, 3:] *= 0.25

    dispersion = 0.05
    shape = 1 / dispersion

    probability = shape / (shape + means)

    values = rng.negative_binomial(shape, probability)

    values[-10:, :] = 1

    counts = pd.DataFrame(
        values,
        index=regions,
        columns=samples,
    )

    counts.index.name = "region_id"

    counts.to_csv(
        root / "peak_counts.tsv",
        sep="\t",
    )

    metadata = pd.DataFrame({
        "sample_id": samples,
        "run": [f"TEST{i}" for i in range(1, 7)],
        "fastq_1": [f"{s}_1.fastq.gz" for s in samples],
        "fastq_2": [f"{s}_2.fastq.gz" for s in samples],
        "condition": ["vehicle"] * 3 + ["E2"] * 3,
        "replicate": [1, 2, 3, 1, 2, 3],
    })

    metadata.to_csv(
        root / "samplesheet.csv",
        index=False,
    )

    starts = np.arange(1000) * 1000 + 100

    annotations = pd.DataFrame({
        "region_id": regions,
        "chrom": ["chr1"] * 1000,
        "start": starts,
        "end": starts + 300,
        "gene_id": [f"G{i:06d}" for i in range(1, 1001)],
        "gene_name": [f"GENE_{i}" for i in range(1, 1001)],
        "transcript_id": [f"T{i:06d}" for i in range(1, 1001)],
        "strand": ["+"] * 1000,
        "tss_position": starts + 100,
        "tss_distance": [0] * 1000,
    })

    annotations.to_csv(
        root / "peak_annotations.tsv",
        sep="\t",
        index=False,
    )

    print(f"Synthetic fixture generated: {root}")


if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("outdir")

    args = parser.parse_args()

    generate(args.outdir)
