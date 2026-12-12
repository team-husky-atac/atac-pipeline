#!/usr/bin/env python3

"""Extract unique strand-aware TSS regions from GENCODE GTF."""

import argparse
from pathlib import Path

import pyBigWig

from annotate_tss import read_tss


def extract_tss(gtf, chrom_sizes, flank=2000):
    records = read_tss(gtf)

    standard_chroms = {
        f"chr{i}" for i in range(1, 23)
    } | {"chrX", "chrY"}

    chrom_sizes = {
        chrom: size
        for chrom, size in chrom_sizes.items()
        if chrom in standard_chroms
    }

    unique = set()
    excluded_chromosome = 0
    excluded_boundary = 0
    duplicates = 0

    total = sum(map(len, records.values()))

    for chrom, entries in records.items():
        for position, _, _, _, strand in entries:

            if chrom not in chrom_sizes:
                excluded_chromosome += 1
                continue

            # deepTools uses the BED start for positive-strand
            # TSS and BED end for negative-strand TSS.
            anchor = position if strand == "+" else position + 1

            if (
                anchor - flank < 0
                or anchor + flank > chrom_sizes[chrom]
            ):
                excluded_boundary += 1
                continue

            key = (chrom, position, strand)

            if key in unique:
                duplicates += 1
                continue

            unique.add(key)

    if not unique:
        raise ValueError("No eligible TSS regions found")

    stats = {
        "transcript_records": total,
        "excluded_chromosome": excluded_chromosome,
        "excluded_boundary": excluded_boundary,
        "duplicate_tss": duplicates,
        "retained_tss": len(unique),
    }

    return sorted(unique), stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--gtf", required=True)
    parser.add_argument("--bigwig", nargs="+", required=True)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--flank", type=int, default=2000)

    args = parser.parse_args()

    if args.flank <= 0:
        parser.error("--flank must be positive")

    chrom_sizes = None

    for path in args.bigwig:
        with pyBigWig.open(path) as bw:
            if not bw.isBigWig():
                raise ValueError(f"Not a BigWig file: {path}")

            current = bw.chroms()

        if chrom_sizes is None:
            chrom_sizes = current
        elif current != chrom_sizes:
            raise ValueError(
                f"Inconsistent chromosome sizes: {path}"
            )

    regions, stats = extract_tss(
        args.gtf, chrom_sizes, args.flank
    )

    args.outdir.mkdir(parents=True, exist_ok=True)

    with (args.outdir / "tss.bed").open("w") as handle:
        for i, (chrom, position, strand) in enumerate(regions, 1):
            handle.write(
                f"{chrom}\t{position}\t{position + 1}"
                f"\ttss_{i:06d}\t0\t{strand}\n"
            )

    with (args.outdir / "tss_regions_summary.tsv").open("w") as handle:
        handle.write("metric\tvalue\n")

        for key, value in stats.items():
            handle.write(f"{key}\t{value}\n")

    for key, value in stats.items():
        print(f"{key}: {value}")


if __name__ == "__main__":
    main()
