#!/usr/bin/env python3

"""Combine per-sample fragment histograms and plot their distributions."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_histogram(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    if not rows:
        raise ValueError(f"Empty histogram: {path}")

    sample_ids = {row["sample_id"] for row in rows}

    if len(sample_ids) != 1:
        raise ValueError(f"Multiple sample IDs in {path}")

    sample_id = sample_ids.pop()
    lengths = [int(row["fragment_length"]) for row in rows]
    fractions = [float(row["fraction"]) for row in rows]

    return sample_id, lengths, fractions, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--histograms", nargs="+", required=True)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    samples = {}

    for path in args.histograms:
        sample, lengths, fractions, rows = read_histogram(path)

        if sample in samples:
            raise ValueError(f"Duplicate sample: {sample}")

        samples[sample] = (lengths, fractions, rows)

    order = sorted(
        samples,
        key=lambda s: (not s.startswith("veh"), s)
    )

    maximum = max(
        max(samples[s][0]) for s in order
    )

    fig, ax = plt.subplots(figsize=(11, 6))

    for sample in order:
        lengths, fractions, _ = samples[sample]

        ax.plot(
            lengths,
            fractions,
            label=sample,
            linewidth=1.2,
            alpha=0.9,
        )

    ax.set_title("ATAC-seq fragment length distributions")
    ax.set_xlabel("Fragment length (bp)")
    ax.set_ylabel("Fraction of fragments")
    ax.set_xlim(0, maximum)
    ax.set_ylim(bottom=0)
    ax.legend()
    ax.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(
        args.outdir / "fragment_length_distribution.png",
        dpi=180,
    )
    plt.close(fig)

    with (
        args.outdir / "fragment_lengths.tsv"
    ).open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sample_id",
                "fragment_length",
                "count",
                "fraction",
            ],
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writeheader()

        for sample in order:
            writer.writerows(samples[sample][2])

    print(f"Samples: {len(samples)}")
    print(f"Maximum fragment length: {maximum} bp")
    print(f"Output directory: {args.outdir}")


if __name__ == "__main__":
    main()
