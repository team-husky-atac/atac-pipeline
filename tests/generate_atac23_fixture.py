#!/usr/bin/env python3
"""Generate reproducible synthetic inputs for ATAC-23."""

import argparse
import csv
import gzip
import random
from pathlib import Path

TARGET = "AGGTCACAGTGACCT"
CONTROL = "GCGTATCCGATAGCG"


def generate(root):

    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)

    rng = random.Random(6610)

    sequence = list(
        rng.choices("ACGT", k=1001000)
    )

    rows = []

    for i in range(990):

        region_id = f"peak_{i + 1:06d}"
        start = i * 1000 + 100
        end = start + 300

        if i < 110:

            padj = 0.001
            lfc = 2.0
            status = "opening"

            midpoint = (start + end) // 2
            left = midpoint - len(TARGET) // 2

            sequence[left:left + len(TARGET)] = list(TARGET)

        elif i < 736:

            padj = 0.8
            lfc = 0.1
            status = "not_significant"

        elif i < 841:

            padj = 0.001
            lfc = -2.0
            status = "closing"

        else:

            padj = 0.2
            lfc = 0.1
            status = "not_significant"

        rows.append({
            "region_id": region_id,
            "chrom": "chr1",
            "start": start,
            "end": end,
            "padj": padj,
            "log2FoldChange": lfc,
            "status": status,
        })

    columns = [
        "region_id", "chrom", "start", "end",
        "padj", "log2FoldChange", "status",
    ]

    with open(
        root / "differential_accessibility.tsv",
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(rows)

    with gzip.open(
        root / "reference.fa.gz", "wt"
    ) as handle:

        handle.write(">chr1\n")

        for i in range(0, len(sequence), 80):

            handle.write(
                "".join(sequence[i:i + 80]) + "\n"
            )

    with open(root / "motifs.meme", "w") as handle:

        handle.write(
            "MEME version 4\n\n"
            "ALPHABET= ACGT\n\n"
            "strands: + -\n\n"
            "Background letter frequencies\n"
            "A 0.25 C 0.25 G 0.25 T 0.25\n\n"
        )

        for motif_id, name, motif in [
            ("TEST_ERE", "Synthetic_ERE", TARGET),
            ("TEST_CONTROL", "Synthetic_Control", CONTROL),
        ]:

            handle.write(f"MOTIF {motif_id} {name}\n")

            handle.write(
                "letter-probability matrix: "
                f"alength= 4 w= {len(motif)} "
                "nsites= 100 E= 0\n"
            )

            for base in motif:

                probabilities = [
                    "0.97" if letter == base else "0.01"
                    for letter in "ACGT"
                ]

                handle.write(
                    " ".join(probabilities) + "\n"
                )

            handle.write("\n")

    # A separate fixture for the insufficient-region case.
    with open(
        root / "insufficient_regions.tsv",
        "w",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
        )

        writer.writeheader()

        writer.writerows(
            rows[:9] + rows[110:120]
        )

    print(f"Synthetic fixture generated: {root}")


if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("outdir")

    args = parser.parse_args()

    generate(args.outdir)
