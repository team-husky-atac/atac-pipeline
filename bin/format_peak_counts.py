#!/usr/bin/env python3

"""Convert featureCounts output to a region-by-sample count matrix."""

import argparse
import csv
from pathlib import Path


def format_counts(input_path, output_path):
    """Remove annotation columns and normalize sample identifiers."""

    with open(input_path) as source:
        reader = csv.reader(
            (line for line in source if not line.startswith("#")),
            delimiter="\t",
        )

        header = next(reader, None)

        expected = [
            "Geneid", "Chr", "Start", "End", "Strand", "Length"
        ]

        if not header or header[:6] != expected or len(header) < 7:
            raise ValueError("Unexpected featureCounts header")

        sample_ids = []

        for filename in header[6:]:
            name = Path(filename).name

            if name.endswith(".filtered.bam"):
                sample_id = name[:-len(".filtered.bam")]
            elif name.endswith(".bam"):
                sample_id = name[:-len(".bam")]
            else:
                raise ValueError(f"Unexpected BAM filename: {name}")

            if not sample_id:
                raise ValueError("Empty sample ID")

            sample_ids.append(sample_id)

        if len(sample_ids) != len(set(sample_ids)):
            raise ValueError("Duplicate sample IDs")

        rows = []
        seen = set()

        for row in reader:
            if not row:
                continue

            if len(row) != len(header):
                raise ValueError("Incorrect number of columns")

            region_id = row[0]

            if not region_id or region_id in seen:
                raise ValueError(f"Invalid or duplicate region ID: {region_id}")

            seen.add(region_id)

            counts = [int(value) for value in row[6:]]

            if any(value < 0 for value in counts):
                raise ValueError("Negative fragment count")

            rows.append([region_id, *counts])

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as target:
        writer = csv.writer(
            target, delimiter="\t", lineterminator="\n"
        )

        writer.writerow(["region_id", *sample_ids])
        writer.writerows(rows)

    print(f"Samples: {len(sample_ids)}")
    print(f"Regions: {len(rows)}")
    print(f"Count matrix: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Format featureCounts fragment counts."
    )

    parser.add_argument("input")
    parser.add_argument("output")

    args = parser.parse_args()

    format_counts(args.input, args.output)


if __name__ == "__main__":
    main()
