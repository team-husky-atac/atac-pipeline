#!/usr/bin/env python3

"""Count paired-end fragment lengths from a filtered ATAC-seq BAM."""

import argparse
import csv
import subprocess
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def count_fragment_lengths(bam):
    """Count each primary proper pair once using abs(TLEN) of read 1."""
    counts = Counter()
    zero_tlen = 0

    command = [
        "samtools", "view",
        "-f", "67",
        "-F", "3852",
        str(bam),
    ]

    with subprocess.Popen(
        command,
        stdout=subprocess.PIPE,
        text=True,
    ) as process:
        for line in process.stdout:
            fields = line.split("\t")
            length = abs(int(fields[8]))

            if length == 0:
                zero_tlen += 1
                continue

            counts[length] += 1

        returncode = process.wait()

        if returncode != 0:
            raise subprocess.CalledProcessError(
                returncode, command
            )

    return counts, zero_tlen


def weighted_median(counts):
    """Calculate the median without expanding the histogram."""
    total = sum(counts.values())

    if total == 0:
        return 0.0

    targets = ((total - 1) // 2, total // 2)
    values = []
    cumulative = 0

    for length, count in sorted(counts.items()):
        cumulative += count

        while (
            len(values) < 2
            and cumulative > targets[len(values)]
        ):
            values.append(length)

        if len(values) == 2:
            break

    return sum(values) / 2


def write_outputs(counts, zero_tlen, sample_id, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    total = sum(counts.values())

    if total == 0:
        raise ValueError("No valid fragments found")

    minimum = min(counts)
    maximum = max(counts)

    mean = sum(
        length * count
        for length, count in counts.items()
    ) / total

    median = weighted_median(counts)

    short = sum(
        count for length, count in counts.items()
        if length < 100
    )

    histogram_path = (
        outdir / f"{sample_id}.fragment_lengths.tsv"
    )

    with histogram_path.open("w", newline="") as handle:
        writer = csv.writer(
            handle, delimiter="\t", lineterminator="\n"
        )

        writer.writerow([
            "sample_id",
            "fragment_length",
            "count",
            "fraction",
        ])

        for length in range(1, maximum + 1):
            count = counts.get(length, 0)

            writer.writerow([
                sample_id,
                length,
                count,
                f"{count / total:.12f}",
            ])

    summary_path = (
        outdir / f"{sample_id}.fragment_summary.tsv"
    )

    with summary_path.open("w", newline="") as handle:
        writer = csv.writer(
            handle, delimiter="\t", lineterminator="\n"
        )

        writer.writerow([
            "sample_id",
            "total_fragments",
            "zero_tlen_records",
            "min_length",
            "max_length",
            "mean_length",
            "median_length",
            "fragments_below_100bp",
            "percent_below_100bp",
        ])

        writer.writerow([
            sample_id,
            total,
            zero_tlen,
            minimum,
            maximum,
            f"{mean:.4f}",
            f"{median:.2f}",
            short,
            f"{100 * short / total:.4f}",
        ])

    lengths = list(range(1, maximum + 1))
    fractions = [
        counts.get(length, 0) / total
        for length in lengths
    ]

    fig, ax = plt.subplots(figsize=(9, 5))

    ax.plot(lengths, fractions, linewidth=1.0)

    ax.set_title(
        f"Fragment length distribution: {sample_id}"
    )
    ax.set_xlabel("Fragment length (bp)")
    ax.set_ylabel("Fraction of fragments")
    ax.set_xlim(0, maximum)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.2)

    fig.tight_layout()

    fig.savefig(
        outdir / f"{sample_id}.fragment_length.png",
        dpi=180,
    )

    plt.close(fig)

    print(f"Sample: {sample_id}")
    print(f"Total fragments: {total}")
    print(f"Zero TLEN records: {zero_tlen}")
    print(f"Mean length: {mean:.2f} bp")
    print(f"Median length: {median:.2f} bp")
    print(f"Maximum length: {maximum} bp")
    print(f"Below 100 bp: {100 * short / total:.2f}%")
    print(f"Output directory: {outdir}")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument("--bam", required=True, type=Path)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--outdir", required=True, type=Path)

    args = parser.parse_args()

    counts, zero_tlen = count_fragment_lengths(args.bam)

    write_outputs(
        counts,
        zero_tlen,
        args.sample_id,
        args.outdir,
    )


if __name__ == "__main__":
    main()
