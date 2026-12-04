#!/usr/bin/env python3
"""Generate connected synthetic inputs for downstream integration."""

import argparse
import gzip
import random
import subprocess
from pathlib import Path

import pandas as pd

from generate_atac22_fixture import generate as generate_da
from generate_atac23_fixture import generate as generate_motifs


def generate(root):

    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)

    generate_da(root)

    motif_dir = root / "motif_fixture"
    generate_motifs(motif_dir)

    counts = pd.read_csv(
        root / "peak_counts.tsv",
        sep="\t",
        index_col="region_id",
    )

    annotations = pd.read_csv(
        root / "peak_annotations.tsv",
        sep="\t",
    )

    peaks_dir = root / "peaks"
    bams_dir = root / "bams"

    peaks_dir.mkdir(exist_ok=True)
    bams_dir.mkdir(exist_ok=True)

    rng = random.Random(6610)

    reference_length = 1001000
    target = "AGGTCACAGTGACCT"

    sequence = list(
        rng.choices("ACGT", k=reference_length)
    )

    for row in annotations.iloc[:100].itertuples():

        midpoint = (row.start + row.end) // 2
        left = midpoint - len(target) // 2

        sequence[left:left + len(target)] = list(target)

    reference = "".join(sequence)

    with gzip.open(root / "reference.fa.gz", "wt") as handle:

        handle.write(">chr1\n")

        for i in range(0, len(reference), 80):
            handle.write(reference[i:i + 80] + "\n")

    (root / "motifs.meme").write_text(
        (motif_dir / "motifs.meme").read_text()
    )

    with gzip.open(root / "annotation.gtf.gz", "wt") as handle:

        for row in annotations.itertuples():

            # Leave one chromosome region without its own
            # transcript for nearest-TSS testing.
            if row.region_id == "peak_000500":
                continue

            attributes = (
                f'gene_id "{row.gene_id}"; '
                f'transcript_id "{row.transcript_id}"; '
                f'gene_name "{row.gene_name}";'
            )

            fields = [
                row.chrom,
                "synthetic",
                "transcript",
                row.tss_position + 1,
                row.end,
                ".",
                "+",
                ".",
                attributes,
            ]

            handle.write(
                "\t".join(map(str, fields)) + "\n"
            )

    complement = str.maketrans("ACGT", "TGCA")

    for sample in counts.columns:

        peak_file = peaks_dir / f"{sample}_peaks.narrowPeak"

        with peak_file.open("w") as handle:

            for row in annotations.itertuples():

                fields = [
                    row.chrom,
                    row.start,
                    row.end,
                    row.region_id,
                    100,
                    ".",
                    10,
                    5,
                    3,
                    150,
                ]

                handle.write(
                    "\t".join(map(str, fields)) + "\n"
                )

        sam = root / f"{sample}.sam"
        bam = bams_dir / f"{sample}.filtered.bam"

        with sam.open("w") as handle:

            handle.write("@HD\tVN:1.6\tSO:unsorted\n")

            handle.write(
                f"@SQ\tSN:chr1\tLN:{reference_length}\n"
            )

            for row in annotations.itertuples():

                count = int(
                    counts.loc[row.region_id, sample]
                )

                for i in range(count):

                    name = f"{sample}_{row.region_id}_{i}"

                    pos1 = row.start + 10 + i % 100
                    pos2 = pos1 + 60

                    seq1 = reference[pos1 - 1:pos1 + 29]
                    seq2 = reference[pos2 - 1:pos2 + 29]

                    seq2 = seq2.translate(complement)[::-1]

                    read1 = [
                        name, 99, "chr1", pos1, 60,
                        "30M", "=", pos2, 90,
                        seq1, "I" * 30,
                    ]

                    read2 = [
                        name, 147, "chr1", pos2, 60,
                        "30M", "=", pos1, -90,
                        seq2, "I" * 30,
                    ]

                    handle.write(
                        "\t".join(map(str, read1)) + "\n"
                    )

                    handle.write(
                        "\t".join(map(str, read2)) + "\n"
                    )

        subprocess.run(
            ["samtools", "sort", "-@", "2",
             "-o", str(bam), str(sam)],
            check=True,
        )

        subprocess.run(
            ["samtools", "index", str(bam)],
            check=True,
        )

        sam.unlink()

        print(
            f"{sample}: {counts[sample].sum()} fragments"
        )

    print("Expected regions:", len(counts))
    print("Expected total fragments:", counts.to_numpy().sum())
    print("Downstream fixture generated:", root)


if __name__ == "__main__":

    parser = argparse.ArgumentParser()
    parser.add_argument("outdir")

    args = parser.parse_args()

    generate(args.outdir)
