#!/usr/bin/env python3

"""Build consensus ATAC-seq peaks from sample-level peak files."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def read_peaks(sample_files):
    """Read BED-compatible peak coordinates from each sample."""
    peaks = defaultdict(list)

    for sample_id, filename in sample_files.items():
        with open(filename) as handle:
            for line_number, line in enumerate(handle, 1):
                line = line.strip()

                if not line or line.startswith(("#", "track", "browser")):
                    continue

                fields = line.split()

                if len(fields) < 3:
                    raise ValueError(
                        f"{filename}:{line_number}: invalid BED record"
                    )

                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])

                if start < 0 or end <= start:
                    raise ValueError(
                        f"{filename}:{line_number}: invalid coordinates"
                    )

                peaks[chrom].append((start, end, sample_id))

    return peaks


def build_consensus(peaks, min_samples=2):
    """Merge overlapping peaks and retain multi-sample regions."""
    consensus = []

    for chrom in sorted(peaks):
        intervals = sorted(peaks[chrom])

        if not intervals:
            continue

        current_start, current_end, sample = intervals[0]
        supporting_samples = {sample}

        for start, end, sample in intervals[1:]:

            if start < current_end:
                current_end = max(current_end, end)
                supporting_samples.add(sample)

            else:
                if len(supporting_samples) >= min_samples:
                    consensus.append(
                        (
                            chrom,
                            current_start,
                            current_end,
                            len(supporting_samples),
                        )
                    )

                current_start = start
                current_end = end
                supporting_samples = {sample}

        if len(supporting_samples) >= min_samples:
            consensus.append(
                (
                    chrom,
                    current_start,
                    current_end,
                    len(supporting_samples),
                )
            )

    return consensus


def write_outputs(consensus, bed_path, saf_path):
    """Write BED and featureCounts SAF annotations."""

    Path(bed_path).parent.mkdir(parents=True, exist_ok=True)
    Path(saf_path).parent.mkdir(parents=True, exist_ok=True)

    with open(bed_path, "w") as bed, open(saf_path, "w") as saf:

        saf_writer = csv.writer(
            saf, delimiter="\t", lineterminator="\n"
        )

        saf_writer.writerow(
            ["GeneID", "Chr", "Start", "End", "Strand"]
        )

        for index, region in enumerate(consensus, 1):
            chrom, start, end, support = region
            region_id = f"peak_{index:06d}"

            bed.write(
                f"{chrom}\t{start}\t{end}\t"
                f"{region_id}\t{support}\n"
            )

            # BED: 0-based, half-open
            # SAF: 1-based, inclusive
            saf_writer.writerow(
                [region_id, chrom, start + 1, end, "."]
            )


def main():
    parser = argparse.ArgumentParser(
        description="Construct consensus ATAC-seq peaks."
    )

    parser.add_argument(
        "--peak",
        action="append",
        required=True,
        metavar="SAMPLE=FILE",
        help="Sample ID and its narrowPeak file; repeat per sample.",
    )

    parser.add_argument(
        "--min-samples",
        type=int,
        default=2,
        help="Minimum number of supporting samples (default: 2).",
    )

    parser.add_argument("--bed", required=True)
    parser.add_argument("--saf", required=True)

    args = parser.parse_args()

    sample_files = {}

    for item in args.peak:
        sample_id, separator, filename = item.partition("=")

        if not separator or not sample_id or not filename:
            parser.error("--peak must use SAMPLE=FILE format")

        if sample_id in sample_files:
            parser.error(f"Duplicate sample ID: {sample_id}")

        sample_files[sample_id] = filename

    if not 1 <= args.min_samples <= len(sample_files):
        parser.error("Invalid minimum number of supporting samples")

    peaks = read_peaks(sample_files)

    consensus = build_consensus(
        peaks, min_samples=args.min_samples
    )

    write_outputs(consensus, args.bed, args.saf)

    print(f"Samples: {len(sample_files)}")
    print(f"Input peaks: {sum(map(len, peaks.values()))}")
    print(f"Minimum sample support: {args.min_samples}")
    print(f"Consensus peaks: {len(consensus)}")
    print(f"BED output: {args.bed}")
    print(f"SAF output: {args.saf}")


if __name__ == "__main__":
    main()
