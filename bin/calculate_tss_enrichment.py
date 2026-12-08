#!/usr/bin/env python3

"""Calculate TSS accessibility profiles and enrichment from deepTools."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np


def read_matrix(path):
    with gzip.open(path, "rt") as handle:
        header = handle.readline()

        if not header.startswith("@"):
            raise ValueError("Missing deepTools matrix metadata")

        metadata = json.loads(header[1:])

        matrix = np.loadtxt(
            handle,
            delimiter="\t",
            usecols=range(
                6, 6 + metadata["sample_boundaries"][-1]
            ),
            ndmin=2,
        )

    if matrix.shape[0] == 0:
        raise ValueError("Empty TSS matrix")

    if not np.isfinite(matrix).all():
        raise ValueError("Non-finite values in TSS matrix")

    if np.any(matrix < 0):
        raise ValueError("Negative coverage values")

    return metadata, matrix


def calculate_enrichment(profile, upstream, downstream,
                         bin_size, center=50, background=100):

    if min(upstream, downstream, bin_size,
           center, background) <= 0:
        raise ValueError("Window parameters must be positive")

    if any(
        x % bin_size != 0
        for x in [upstream, downstream, center, background]
    ):
        raise ValueError("Window sizes must align with bins")

    if center + background > min(upstream, downstream):
        raise ValueError("Center and background overlap")

    if len(profile) != (upstream + downstream) // bin_size:
        raise ValueError("Unexpected profile length")

    tss_bin = upstream // bin_size
    center_bins = center // bin_size
    background_bins = background // bin_size

    central_signal = float(np.mean(
        profile[
            tss_bin - center_bins:
            tss_bin + center_bins
        ]
    ))

    background_signal = float(np.mean(
        np.concatenate([
            profile[:background_bins],
            profile[-background_bins:],
        ])
    ))

    enrichment = (
        central_signal / background_signal
        if background_signal > 0
        else None
    )

    return central_signal, background_signal, enrichment


def write_results(metadata, matrix, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    samples = metadata["sample_labels"]
    boundaries = metadata["sample_boundaries"]

    if len(set(samples)) != len(samples):
        raise ValueError("Duplicate sample labels")

    if len(boundaries) != len(samples) + 1:
        raise ValueError("Invalid sample boundaries")

    if boundaries[0] != 0 or boundaries[-1] != matrix.shape[1]:
        raise ValueError("Matrix dimensions do not match metadata")

    if len(metadata["group_labels"]) != 1:
        raise ValueError("Expected one TSS region group")

    def sample_value(key, index):
        value = metadata[key]
        return int(value[index] if isinstance(value, list) else value)

    with (
        outdir / "tss_profile.tsv"
    ).open("w", newline="") as profile_handle, (
        outdir / "tss_enrichment.tsv"
    ).open("w", newline="") as enrichment_handle:

        profile_writer = csv.writer(
            profile_handle, delimiter="\t", lineterminator="\n"
        )

        enrichment_writer = csv.writer(
            enrichment_handle, delimiter="\t", lineterminator="\n"
        )

        profile_writer.writerow([
            "sample_id",
            "bin_start",
            "bin_end",
            "distance_bp",
            "mean_cpm",
        ])

        enrichment_writer.writerow([
            "sample_id",
            "n_tss",
            "central_mean_cpm",
            "background_mean_cpm",
            "tss_enrichment",
        ])

        for i, sample in enumerate(samples):

            upstream = sample_value("upstream", i)
            downstream = sample_value("downstream", i)
            bin_size = sample_value("bin size", i)

            start, end = boundaries[i:i + 2]

            if end <= start:
                raise ValueError("Invalid sample bin range")

            profile = matrix[:, start:end].mean(axis=0)

            central, background, score = calculate_enrichment(
                profile, upstream, downstream, bin_size
            )

            for j, signal in enumerate(profile):
                left = -upstream + j * bin_size
                right = left + bin_size

                profile_writer.writerow([
                    sample,
                    left,
                    right,
                    (left + right) / 2,
                    f"{signal:.8f}",
                ])

            enrichment_writer.writerow([
                sample,
                matrix.shape[0],
                f"{central:.8f}",
                f"{background:.8f}",
                f"{score:.6f}" if score is not None else "NA",
            ])

            print(
                f"{sample}: "
                f"center={central:.4f}, "
                f"background={background:.4f}, "
                f"enrichment="
                f"{score:.4f}" if score is not None
                else f"{sample}: enrichment=NA (zero background)"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--matrix", required=True)
    parser.add_argument("--outdir", required=True, type=Path)

    args = parser.parse_args()

    metadata, matrix = read_matrix(args.matrix)

    write_results(metadata, matrix, args.outdir)


if __name__ == "__main__":
    main()
