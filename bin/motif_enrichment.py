#!/usr/bin/env python3
"""ATAC-23: motif enrichment of opening ATAC-seq regions."""

import argparse
import csv
import gzip
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

WINDOW = 200
MIN_REGIONS = 10
LFC_CUTOFF = math.log2(1.5)

MOTIF_COLUMNS = [
    "rank", "motif_id", "motif_name",
    "consensus", "foreground_hits", "foreground_percent",
    "background_hits", "background_percent",
    "enrichment_ratio", "score_threshold",
    "log_evalue", "evalue", "pvalue", "qvalue"
]

SUMMARY_COLUMNS = [
    "status", "reason",
    "foreground_candidates", "background_candidates",
    "foreground_valid", "background_valid",
    "foreground_excluded", "background_excluded",
    "motif_hits"
]


def numeric(value):
    """Convert a numeric field; missing values become NaN."""
    if value is None or value.strip() in {"", "NA", "NaN"}:
        return math.nan
    return float(value)


def classify(row):
    """Return foreground, background, or neither."""
    padj = numeric(row["padj"])
    lfc = numeric(row["log2FoldChange"])

    if math.isfinite(padj) and math.isfinite(lfc):
        if padj < 0.05 and lfc > LFC_CUTOFF:
            return "foreground"

    if math.isfinite(padj) and padj >= 0.5:
        return "background"

    return None


def read_regions(path):
    """Validate ATAC-22 differential results."""
    required = {
        "region_id", "chrom", "start", "end",
        "padj", "log2FoldChange"
    }

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if reader.fieldnames is None:
            raise ValueError("Empty differential results")

        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError("Duplicate columns in results")

        if not required.issubset(reader.fieldnames):
            raise ValueError("Missing required differential columns")

        rows = list(reader)

    if not rows:
        raise ValueError("No differential regions")

    seen = set()
    foreground = []
    background = []

    for row in rows:
        region_id = row["region_id"]

        if not region_id or region_id in seen:
            raise ValueError("Missing or duplicate region ID")

        seen.add(region_id)

        label = classify(row)

        if label is None:
            continue

        chrom = row["chrom"]

        if not chrom:
            raise ValueError("Missing chromosome")

        start = int(row["start"])
        end = int(row["end"])

        if start < 0 or end <= start:
            raise ValueError(f"Invalid BED coordinates: {region_id}")

        region = (chrom, start, end, region_id)

        if label == "foreground":
            foreground.append(region)
        else:
            background.append(region)

    return foreground, background


def prepare_reference(source, destination):
    """Write uncompressed FASTA and record chromosome lengths."""
    source = Path(source)
    opener = gzip.open if source.suffix == ".gz" else open

    lengths = {}
    chrom = None

    with opener(source, "rt") as inp, open(destination, "w") as out:
        for line in inp:
            out.write(line)

            if line.startswith(">"):
                chrom = line[1:].split()[0]

                if not chrom or chrom in lengths:
                    raise ValueError("Invalid or duplicate FASTA name")

                lengths[chrom] = 0
            else:
                if chrom is None:
                    raise ValueError("FASTA sequence before header")

                lengths[chrom] += len(line.strip())

    if not lengths:
        raise ValueError("Empty reference FASTA")

    return lengths


def center_windows(regions, lengths):
    """Create exactly 200-bp zero-based BED windows."""
    valid = []
    excluded = 0

    for chrom, start, end, region_id in regions:
        midpoint = (start + end) // 2
        left = midpoint - WINDOW // 2
        right = left + WINDOW

        if chrom not in lengths or left < 0:
            excluded += 1
            continue

        if right > lengths[chrom]:
            excluded += 1
            continue

        valid.append((chrom, left, right, region_id))

    return valid, excluded


def write_bed(regions, path):
    with open(path, "w") as handle:
        for region in regions:
            handle.write("\t".join(map(str, region)) + "\n")


def read_fasta(path):
    """Read extracted FASTA records for validation."""
    records = []
    name = None
    sequence = []

    with open(path) as handle:
        for line in handle:
            line = line.strip()

            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(sequence)))

                name = line[1:].split()[0]
                sequence = []
            elif line:
                sequence.append(line)

    if name is not None:
        records.append((name, "".join(sequence)))

    return records


def extract_fasta(reference, bed, output, regions):
    if not regions:
        output.write_text("")
        return

    subprocess.run(
        [
            "bedtools", "getfasta",
            "-fi", str(reference),
            "-bed", str(bed),
            "-fo", str(output),
            "-nameOnly"
        ],
        check=True,
    )

    records = read_fasta(output)

    if len(records) != len(regions):
        raise ValueError("bedtools returned an unexpected number of sequences")

    for (name, sequence), region in zip(records, regions):
        if name != region[3]:
            raise ValueError("FASTA sequence IDs do not match BED IDs")

        if len(sequence) != WINDOW:
            raise ValueError("Extracted sequence is not 200 bp")


def parse_sea(raw):
    """Parse SEA TSV and sort by numerical LOG_EVALUE."""
    data = [
        line for line in raw.splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]

    if not data:
        raise ValueError("SEA returned no TSV header")

    reader = csv.DictReader(data, delimiter="\t")

    required = {
        "ID", "ALT_ID", "LOG_EVALUE",
        "EVALUE", "PVALUE", "QVALUE",
        "CONSENSUS", "TP", "TP%", "FP", "FP%",
        "ENR_RATIO", "SCORE_THR"
    }

    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Unexpected SEA TSV columns")

    rows = list(reader)

    rows.sort(
        key=lambda row: (
            float(row["LOG_EVALUE"]),
            row["ID"],
        )
    )

    result = []

    for rank, row in enumerate(rows, start=1):
        result.append({
            "rank": rank,
            "motif_id": row["ID"],
            "motif_name": row["ALT_ID"],
            "consensus": row["CONSENSUS"],
            "foreground_hits": row["TP"],
            "foreground_percent": row["TP%"],
            "background_hits": row["FP"],
            "background_percent": row["FP%"],
            "enrichment_ratio": row["ENR_RATIO"],
            "score_threshold": row["SCORE_THR"],
            "log_evalue": row["LOG_EVALUE"],
            "evalue": row["EVALUE"],
            "pvalue": row["PVALUE"],
            "qvalue": row["QVALUE"],
        })

    return result


def write_tsv(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(rows)


def analyze(results_path, reference_path, motifs_path, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    foreground, background = read_regions(results_path)

    fg_bed = outdir / "foreground.bed"
    bg_bed = outdir / "background.bed"
    fg_fa = outdir / "foreground.fa"
    bg_fa = outdir / "background.fa"
    sea_file = outdir / "sea.tsv"
    motif_file = outdir / "motif_enrichment.tsv"
    summary_file = outdir / "motif_summary.tsv"

    sea_file.write_text("")

    with tempfile.TemporaryDirectory(
        prefix="atac23_ref_", dir=outdir
    ) as temp:

        temp_reference = Path(temp) / "reference.fa"
        lengths = prepare_reference(
            reference_path, temp_reference
        )

        fg_valid, fg_excluded = center_windows(
            foreground, lengths
        )

        bg_valid, bg_excluded = center_windows(
            background, lengths
        )

        write_bed(fg_valid, fg_bed)
        write_bed(bg_valid, bg_bed)

        if (len(fg_valid) < MIN_REGIONS or
                len(bg_valid) < MIN_REGIONS):

            fg_fa.write_text("")
            bg_fa.write_text("")

            status = "skipped"
            reason = "fewer_than_10_valid_regions"
            motifs = []

        else:
            extract_fasta(
                temp_reference, fg_bed, fg_fa, fg_valid
            )

            extract_fasta(
                temp_reference, bg_bed, bg_fa, bg_valid
            )

            completed = subprocess.run(
                [
                    "sea",
                    "--p", str(fg_fa),
                    "--n", str(bg_fa),
                    "--m", str(motifs_path),
                    "--seed", "6610",
                    "--text",
                ],
                check=False,
                stdout=subprocess.PIPE,
                text=True,
            )

            completed.check_returncode()
            sea_file.write_text(completed.stdout)

            motifs = parse_sea(completed.stdout)

            status = "completed"
            reason = ""

    write_tsv(motif_file, MOTIF_COLUMNS, motifs)

    write_tsv(
        summary_file,
        SUMMARY_COLUMNS,
        [{
            "status": status,
            "reason": reason,
            "foreground_candidates": len(foreground),
            "background_candidates": len(background),
            "foreground_valid": len(fg_valid),
            "background_valid": len(bg_valid),
            "foreground_excluded": fg_excluded,
            "background_excluded": bg_excluded,
            "motif_hits": len(motifs),
        }]
    )

    print("Foreground candidates:", len(foreground))
    print("Background candidates:", len(background))
    print("Foreground valid:", len(fg_valid))
    print("Background valid:", len(bg_valid))
    print("Motif hits:", len(motifs))
    print("Status:", status)
    print("Output:", outdir)


def main():
    parser = argparse.ArgumentParser(
        description="ATAC-seq motif enrichment using MEME SEA"
    )

    parser.add_argument("--results", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--motifs", required=True)
    parser.add_argument("--outdir", required=True)

    args = parser.parse_args()

    analyze(
        args.results,
        args.reference,
        args.motifs,
        args.outdir,
    )


if __name__ == "__main__":
    main()
