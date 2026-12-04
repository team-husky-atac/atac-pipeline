#!/usr/bin/env python3

"""ATAC-21: annotate consensus peaks with their nearest transcript TSS."""

import argparse
import csv
import gzip
import re

from bisect import bisect_left
from collections import defaultdict
from pathlib import Path


def open_text(path):
    """Open plain-text or gzip-compressed annotation files."""

    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")

    return open(path)


def parse_attributes(text):
    """Parse GTF attributes into a dictionary."""

    return dict(re.findall(r'(\S+)\s+"([^"]*)"', text))


def read_tss(gtf_path):
    """Extract transcript-level TSS in zero-based coordinates."""

    records = defaultdict(list)

    with open_text(gtf_path) as handle:

        for line_number, line in enumerate(handle, 1):

            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                raise ValueError(
                    f"Invalid GTF record at line {line_number}"
                )

            chrom, _, feature, start, end, _, strand, _, attrs = fields

            if feature != "transcript":
                continue

            start = int(start)
            end = int(end)

            if start < 1 or end < start:
                raise ValueError(
                    f"Invalid GTF coordinates at line {line_number}"
                )

            if strand == "+":
                position = start - 1
            elif strand == "-":
                position = end - 1
            else:
                continue

            attributes = parse_attributes(attrs)

            gene_id = attributes.get("gene_id")
            transcript_id = attributes.get("transcript_id")

            if not gene_id or not transcript_id:
                raise ValueError(
                    f"Missing gene or transcript ID at line {line_number}"
                )

            gene_name = attributes.get("gene_name", gene_id)

            records[chrom].append(
                (
                    position,
                    gene_id,
                    gene_name,
                    transcript_id,
                    strand,
                )
            )

    if not records:
        raise ValueError("No transcript TSS records found in GTF")

    return records


def build_index(records):
    """Build sorted chromosome-specific TSS indexes."""

    index = {}

    for chrom, entries in records.items():

        # Keep one deterministic annotation per TSS coordinate.
        unique = {}

        for entry in sorted(entries):
            unique.setdefault(entry[0], entry)

        ordered = list(unique.values())
        positions = [entry[0] for entry in ordered]

        index[chrom] = (positions, ordered)

    return index


def interval_distance(start, end, position):
    """Distance from a BED interval to a zero-based TSS."""

    if position < start:
        return start - position

    if position >= end:
        return position - end + 1

    return 0


def nearest_tss(index, chrom, start, end):
    """Find the nearest TSS using binary search."""

    if chrom not in index:
        return None

    positions, entries = index[chrom]

    i = bisect_left(positions, start)

    candidates = []

    if i < len(entries):
        candidates.append(entries[i])

    if i > 0:
        candidates.append(entries[i - 1])

    best = min(
        candidates,
        key=lambda entry: (
            interval_distance(start, end, entry[0]),
            entry,
        ),
    )

    distance = interval_distance(start, end, best[0])

    return (*best, distance)


def annotate_peaks(bed_path, gtf_path, output_path):
    """Annotate every consensus peak with its nearest TSS."""

    records = read_tss(gtf_path)
    index = build_index(records)

    Path(output_path).parent.mkdir(
        parents=True, exist_ok=True
    )

    total = 0
    annotated = 0
    seen = set()

    with open(bed_path) as source, open(output_path, "w") as target:

        writer = csv.writer(
            target,
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writerow([
            "region_id",
            "chrom",
            "start",
            "end",
            "gene_id",
            "gene_name",
            "transcript_id",
            "strand",
            "tss_position",
            "tss_distance",
        ])

        for line_number, line in enumerate(source, 1):

            if not line.strip() or line.startswith(
                ("#", "track", "browser")
            ):
                continue

            fields = line.split()

            if len(fields) < 4:
                raise ValueError(
                    f"Invalid BED record at line {line_number}"
                )

            chrom, start, end, region_id = fields[:4]

            start = int(start)
            end = int(end)

            if start < 0 or end <= start:
                raise ValueError(
                    f"Invalid BED coordinates at line {line_number}"
                )

            if region_id in seen:
                raise ValueError(
                    f"Duplicate region ID: {region_id}"
                )

            seen.add(region_id)
            total += 1

            result = nearest_tss(
                index, chrom, start, end
            )

            if result is None:

                writer.writerow([
                    region_id, chrom, start, end,
                    "NA", "NA", "NA", "NA", "NA", "NA",
                ])

                continue

            position, gene_id, gene_name, transcript_id, strand, distance = result

            writer.writerow([
                region_id,
                chrom,
                start,
                end,
                gene_id,
                gene_name,
                transcript_id,
                strand,
                position,
                distance,
            ])

            annotated += 1

    print(f"Transcript TSS records: {sum(map(len, records.values()))}")
    print(f"Consensus peaks: {total}")
    print(f"Annotated peaks: {annotated}")
    print(f"Unannotated peaks: {total - annotated}")
    print(f"Output: {output_path}")


def main():

    parser = argparse.ArgumentParser(
        description="Annotate consensus peaks with nearest TSS."
    )

    parser.add_argument("--bed", required=True)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--output", required=True)

    args = parser.parse_args()

    annotate_peaks(
        args.bed,
        args.gtf,
        args.output,
    )


if __name__ == "__main__":
    main()
