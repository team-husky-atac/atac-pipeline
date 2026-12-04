#!/usr/bin/env python3

"""Differential accessibility analysis and PCA for ATAC-seq."""

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


MIN_TOTAL_COUNT = 10
ALPHA = 0.05
FOLD_CHANGE = 1.5
LFC_THRESHOLD = np.log2(FOLD_CHANGE)


def read_table(path, sep, key):

    with open(path, newline="") as handle:
        header = next(csv.reader(handle, delimiter=sep))

    if len(header) != len(set(header)):
        raise ValueError(f"Duplicate columns in {path}")

    df = pd.read_csv(path, sep=sep, dtype={key: str})

    if key not in df.columns:
        raise ValueError(f"Missing {key} in {path}")

    if df.empty:
        raise ValueError(f"Empty table: {path}")

    if df[key].isna().any() or df[key].str.strip().eq("").any():
        raise ValueError(f"Missing {key} in {path}")

    if df[key].duplicated().any():
        raise ValueError(f"Duplicate {key} in {path}")

    return df.set_index(key)


def load_inputs(counts_path, samplesheet_path, annotations_path):

    counts = read_table(counts_path, "\t", "region_id")
    metadata = read_table(samplesheet_path, ",", "sample_id")
    annotations = read_table(annotations_path, "\t", "region_id")

    required_metadata = {"condition", "replicate"}

    if not required_metadata.issubset(metadata.columns):
        raise ValueError("Missing condition or replicate in samplesheet")

    if metadata[["condition", "replicate"]].isna().any().any():
        raise ValueError("Missing sample metadata")

    if set(metadata["condition"]) != {"vehicle", "E2"}:
        raise ValueError("Expected both vehicle and E2 conditions")

    if (metadata["condition"].value_counts() < 2).any():
        raise ValueError("At least two samples per condition are required")

    if set(counts.columns) != set(metadata.index):
        raise ValueError("Count matrix and samplesheet sample IDs differ")

    if set(counts.index) != set(annotations.index):
        raise ValueError("Count matrix and annotation region IDs differ")

    required_annotations = {
        "chrom", "start", "end",
        "gene_id", "gene_name", "transcript_id",
        "strand", "tss_position", "tss_distance",
    }

    if not required_annotations.issubset(annotations.columns):
        raise ValueError("Missing required annotation columns")

    counts = counts.apply(pd.to_numeric, errors="raise")

    values = counts.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError("Counts must be finite")

    if (values < 0).any():
        raise ValueError("Counts cannot be negative")

    if (values != np.floor(values)).any():
        raise ValueError("Counts must be integers")

    counts = counts.astype("int64")

    # Align sample order with the samplesheet.
    counts = counts.loc[:, metadata.index]

    # Align annotation order with the count matrix.
    annotations = annotations.loc[counts.index]

    return counts, metadata, annotations


def filter_counts(counts):

    return counts.loc[counts.sum(axis=1) >= MIN_TOTAL_COUNT]


def classify_regions(results):

    padj = results["padj"]
    lfc = results["log2FoldChange"]

    opening = (padj < ALPHA) & (lfc > LFC_THRESHOLD)
    closing = (padj < ALPHA) & (lfc < -LFC_THRESHOLD)

    return pd.Series(
        np.select(
            [opening.fillna(False), closing.fillna(False)],
            ["opening", "closing"],
            default="not_significant",
        ),
        index=results.index,
        name="status",
    )


def run_deseq2(counts, metadata, threads):

    # PyDESeq2 expects samples as rows and regions as columns.
    dds = DeseqDataSet(
        counts=counts.T,
        metadata=metadata[["condition"]].copy(),
        design="~condition",
        n_cpus=threads,
    )

    dds.deseq2()

    stats = DeseqStats(
        dds,
        contrast=["condition", "E2", "vehicle"],
        alpha=ALPHA,
        n_cpus=threads,
    )

    stats.summary()

    results = stats.results_df.copy()
    results.index.name = "region_id"

    normalized = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs_names,
        columns=dds.var_names,
    ).T

    normalized.index.name = "region_id"

    return results, normalized


def run_pca(normalized, metadata, outdir):

    # Log transformation reduces the influence of very high counts.
    transformed = np.log2(normalized.T + 1)

    if min(transformed.shape) < 2:
        raise ValueError("PCA requires at least two samples and regions")

    if not (transformed.var(axis=0) > 0).any():
        raise ValueError("PCA requires variation between samples")

    model = PCA(n_components=2, svd_solver="full")
    coordinates = model.fit_transform(transformed)

    scores = metadata.loc[
        transformed.index, ["condition", "replicate"]
    ].copy()

    scores["PC1"] = coordinates[:, 0]
    scores["PC2"] = coordinates[:, 1]
    scores.index.name = "sample_id"

    scores.to_csv(
        outdir / "pca_scores.tsv",
        sep="\t",
        na_rep="NA",
    )

    variance = pd.DataFrame({
        "component": ["PC1", "PC2"],
        "explained_variance_ratio": model.explained_variance_ratio_,
        "explained_variance_percent":
            model.explained_variance_ratio_ * 100,
    })

    variance.to_csv(
        outdir / "pca_variance.tsv",
        sep="\t",
        index=False,
    )

    fig, ax = plt.subplots(figsize=(8, 6))

    for condition, group in scores.groupby("condition"):

        ax.scatter(
            group["PC1"],
            group["PC2"],
            label=condition,
            s=70,
        )

        for sample_id, row in group.iterrows():

            ax.annotate(
                sample_id,
                (row["PC1"], row["PC2"]),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=9,
            )

    ax.set_xlabel(
        f"PC1 ({model.explained_variance_ratio_[0] * 100:.1f}%)"
    )

    ax.set_ylabel(
        f"PC2 ({model.explained_variance_ratio_[1] * 100:.1f}%)"
    )

    ax.set_title("ATAC-seq sample PCA")
    ax.legend()

    fig.tight_layout()
    fig.savefig(outdir / "pca.png", dpi=200)
    plt.close(fig)


def write_peak_bed(results, status, output):

    selected = results.loc[results["status"] == status]

    selected = selected.reset_index()

    selected = selected[
        ["chrom", "start", "end", "region_id"]
    ]

    selected.to_csv(
        output,
        sep="\t",
        header=False,
        index=False,
    )


def analyze(counts_path, samplesheet_path, annotations_path,
            outdir, threads):

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    counts, metadata, annotations = load_inputs(
        counts_path,
        samplesheet_path,
        annotations_path,
    )

    filtered = filter_counts(counts)

    if len(filtered) < 2:
        raise ValueError("Too few regions remain after count filtering")

    if (filtered.sum(axis=0) == 0).any():
        raise ValueError("A sample has zero counts after filtering")

    print(f"Input regions: {len(counts)}")
    print(f"Tested regions: {len(filtered)}")
    print(f"Filtered regions: {len(counts) - len(filtered)}")
    print(f"Samples: {len(metadata)}")

    results, normalized = run_deseq2(
        filtered,
        metadata,
        threads,
    )

    results["status"] = classify_regions(results)

    results = annotations.loc[results.index].join(
        results,
        how="left",
    )

    results.index.name = "region_id"

    results.to_csv(
        outdir / "differential_accessibility.tsv",
        sep="\t",
        na_rep="NA",
    )

    normalized.to_csv(
        outdir / "normalized_counts.tsv",
        sep="\t",
        na_rep="NA",
    )

    write_peak_bed(
        results,
        "opening",
        outdir / "opening_peaks.bed",
    )

    write_peak_bed(
        results,
        "closing",
        outdir / "closing_peaks.bed",
    )

    run_pca(normalized, metadata, outdir)

    print(f"Opening regions: {(results['status'] == 'opening').sum()}")
    print(f"Closing regions: {(results['status'] == 'closing').sum()}")
    print(
        "Not significant:",
        (results["status"] == "not_significant").sum(),
    )
    print(f"Results directory: {outdir}")


def main():

    parser = argparse.ArgumentParser(
        description="ATAC-seq differential accessibility and PCA"
    )

    parser.add_argument("--counts", required=True)
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--annotations", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--threads", type=int, default=2)

    args = parser.parse_args()

    if args.threads < 1:
        parser.error("--threads must be positive")

    analyze(
        args.counts,
        args.samplesheet,
        args.annotations,
        args.outdir,
        args.threads,
    )


if __name__ == "__main__":
    main()
