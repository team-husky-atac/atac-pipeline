#!/usr/bin/env python3
"""ATAC-44: Validate consensus threshold regression results."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def read_tsv(root, name, **kwargs):
    path = root / name
    require(path.is_file(), f"Missing file: {path}")
    return pd.read_csv(path, sep="\t", **kwargs)


def read_consensus(root):
    bed = read_tsv(
        root,
        "consensus/consensus_peaks.bed",
        header=None,
        names=["chrom", "start", "end", "region_id", "support"],
    )

    require(bed["region_id"].is_unique, "Duplicate region IDs")
    require(
        not bed.duplicated(["chrom", "start", "end"]).any(),
        "Duplicate consensus coordinates",
    )
    require((bed["start"] < bed["end"]).all(), "Invalid coordinates")

    return bed


def indexed_table(root, name, keys):
    df = read_tsv(root, name).set_index(keys)
    require(df.index.is_unique, f"Duplicate keys: {name}")
    return df.sort_index().sort_index(axis=1)


def compare_tables(left, right, name, keys):
    a = indexed_table(left, name, keys)
    b = indexed_table(right, name, keys)

    pd.testing.assert_frame_equal(
        a, b,
        check_dtype=False,
        check_exact=False,
        rtol=1e-6,
        atol=1e-8,
    )

    print(f"PASS: Unchanged {name}")


def coordinate_indexed(root, name, bed):
    df = indexed_table(root, name, "region_id")

    coords = bed.set_index("region_id")[
        ["chrom", "start", "end"]
    ]

    require(
        set(df.index).issubset(coords.index),
        f"Unknown region IDs: {name}",
    )

    df = df.drop(
        columns=["chrom", "start", "end"],
        errors="ignore",
    )

    return (
        df.join(coords)
        .set_index(["chrom", "start", "end"])
        .sort_index()
        .sort_index(axis=1)
    )


def validate_run(root, threshold, samples):
    bed = read_consensus(root)
    summary = read_tsv(root, "consensus/consensus_summary.tsv")

    require(len(summary) == 1, "Invalid consensus summary")

    row = summary.iloc[0]

    require(row["min_samples"] == threshold, "Wrong threshold")
    require(row["n_samples"] == len(samples), "Wrong sample count")
    require(row["consensus_peaks"] == len(bed), "Wrong peak count")
    require(len(bed) > 0, "No consensus regions")
    require(bed["support"].between(threshold, len(samples)).all(),
            "Invalid sample support")

    print(f"PASS: Threshold {threshold}: {len(bed)} regions")

    ids = set(bed["region_id"])

    # Fragment counts
    counts = indexed_table(root, "counts/peak_counts.tsv", "region_id")

    require(set(counts.index) == ids, "Count region mismatch")
    require(set(counts.columns) == samples, "Count sample mismatch")

    values = counts.to_numpy()

    require(np.isfinite(values).all(), "Non-finite fragment counts")
    require((values >= 0).all(), "Negative fragment counts")
    require((values == np.floor(values)).all(), "Non-integer counts")

    print(f"PASS: Fragment counts: {counts.shape}")

    # Nearest-TSS annotation
    annotation = indexed_table(
        root, "annotation/peak_annotations.tsv", "region_id"
    )

    require(set(annotation.index) == ids, "Annotation region mismatch")

    expected_coords = bed.set_index("region_id")[
        ["chrom", "start", "end"]
    ].sort_index()

    pd.testing.assert_frame_equal(
        annotation[["chrom", "start", "end"]],
        expected_coords,
        check_dtype=False,
    )

    print("PASS: Nearest-TSS annotation")

    # Differential accessibility
    da = indexed_table(
        root,
        "differential/differential_accessibility.tsv",
        "region_id",
    )

    tested = set(counts.index[counts.sum(axis=1) >= 10])

    require(set(da.index) == tested, "Low-count filtering mismatch")

    pd.testing.assert_frame_equal(
        da[["chrom", "start", "end"]],
        expected_coords.loc[da.index],
        check_dtype=False,
    )

    cutoff = np.log2(1.5)

    opening = (
        da["padj"].notna()
        & (da["padj"] < 0.05)
        & (da["log2FoldChange"] > cutoff)
    )

    closing = (
        da["padj"].notna()
        & (da["padj"] < 0.05)
        & (da["log2FoldChange"] < -cutoff)
    )

    require(
        (da["status"].eq("opening") == opening).all(),
        "Incorrect opening classification",
    )

    require(
        (da["status"].eq("closing") == closing).all(),
        "Incorrect closing classification",
    )

    normalized = indexed_table(
        root, "differential/normalized_counts.tsv", "region_id"
    )

    require(set(normalized.index) == tested,
            "Normalized count region mismatch")
    require(set(normalized.columns) == samples,
            "Normalized count sample mismatch")
    require(np.isfinite(normalized.to_numpy()).all(),
            "Non-finite normalized counts")

    print(
        f"PASS: Differential accessibility: "
        f"{len(da)} tested, {opening.sum()} opening, "
        f"{closing.sum()} closing"
    )

    # PCA
    pca = indexed_table(
        root, "differential/pca_scores.tsv", "sample_id"
    )

    require(set(pca.index) == samples, "PCA sample mismatch")
    require(np.isfinite(pca[["PC1", "PC2"]].to_numpy()).all(),
            "Invalid PCA coordinates")

    variance = indexed_table(
        root, "differential/pca_variance.tsv", "component"
    )

    ratios = variance["explained_variance_ratio"]

    require({"PC1", "PC2"}.issubset(variance.index),
            "Missing PCA components")
    require(ratios.between(0, 1).all(), "Invalid PCA variance")
    require(ratios.sum() <= 1.000001, "Invalid total PCA variance")

    print("PASS: PCA outputs")

    # Motif enrichment
    motif_summary = read_tsv(root, "motifs/motif_summary.tsv")
    motifs = read_tsv(root, "motifs/motif_enrichment.tsv")

    require(len(motif_summary) == 1, "Invalid motif summary")

    motif = motif_summary.iloc[0]

    require(
        motif["foreground_candidates"] == opening.sum(),
        "Motif foreground mismatch",
    )

    require(
        motif["background_candidates"] == (da["padj"] >= 0.5).sum(),
        "Motif background mismatch",
    )

    require(motif["status"] == "completed",
            "Smoke motif analysis did not complete")

    require(motif["foreground_valid"] >= 10,
            "Insufficient foreground sequences")
    require(motif["background_valid"] >= 10,
            "Insufficient background sequences")
    require(motif["motif_hits"] == len(motifs),
            "Motif hit count mismatch")
    require(motifs["log_evalue"].is_monotonic_increasing,
            "Incorrect motif ranking")

    print(f"PASS: Motif enrichment: {len(motifs)} hits")

    return bed


def compare_bigwig(left, right, samples):
    for sample in sorted(samples):
        name = f"coverage/{sample}.cpm.bw"

        with pyBigWig.open(str(left / name)) as a:
            with pyBigWig.open(str(right / name)) as b:

                require(a.chroms() == b.chroms(),
                        f"BigWig chromosome mismatch: {sample}")

                for chrom in a.chroms():
                    x = a.intervals(chrom) or ()
                    y = b.intervals(chrom) or ()

                    require(len(x) == len(y),
                            f"BigWig interval mismatch: {sample}")

                    if x:
                        np.testing.assert_array_equal(
                            np.asarray(x)[:, :2],
                            np.asarray(y)[:, :2],
                        )

                        np.testing.assert_allclose(
                            np.asarray(x)[:, 2],
                            np.asarray(y)[:, 2],
                            rtol=1e-6,
                            atol=1e-8,
                        )

        print(f"PASS: Unchanged BigWig: {sample}")


def compare_upstream(left, right, samples):
    compare_tables(left, right, "qc/peaks_qc.tsv", "sample_id")

    for sample in sorted(samples):
        compare_tables(
            left, right,
            f"align/{sample}.qc.tsv",
            "sample_id",
        )

        for suffix in ["fragment_lengths.tsv", "fragment_summary.tsv"]:
            name = f"fragment_lengths/{sample}.{suffix}"

            a = read_tsv(left, name)
            b = read_tsv(right, name)

            pd.testing.assert_frame_equal(
                a, b,
                check_dtype=False,
                check_exact=False,
                rtol=1e-6,
                atol=1e-8,
            )

        name = f"peaks/{sample}_peaks.narrowPeak"

        a = read_tsv(left, name, header=None)
        b = read_tsv(right, name, header=None)

        pd.testing.assert_frame_equal(
            a.sort_values([0, 1, 2]).reset_index(drop=True),
            b.sort_values([0, 1, 2]).reset_index(drop=True),
            check_dtype=False,
        )

        print(f"PASS: Unchanged fragment lengths and peaks: {sample}")

    compare_bigwig(left, right, samples)

    compare_tables(
        left, right,
        "tss/tss_enrichment.tsv",
        "sample_id",
    )

    compare_tables(
        left, right,
        "tss/tss_profile.tsv",
        ["sample_id", "bin_start", "bin_end"],
    )


def validate_count_accounting(root):
    counts = indexed_table(
        root, "counts/peak_counts.tsv", "region_id"
    )

    raw = read_tsv(
        root,
        "counts/featurecounts.tsv",
        comment="#",
    ).set_index("Geneid")

    raw = raw.drop(
        columns=["Chr", "Start", "End", "Strand", "Length"]
    )

    raw.columns = [
        Path(c).name.removesuffix(".filtered.bam")
        for c in raw.columns
    ]

    raw.index.name = "region_id"

    pd.testing.assert_frame_equal(
        raw.sort_index().sort_index(axis=1),
        counts,
        check_dtype=False,
        check_exact=True,
    )

    stats = indexed_table(
        root,
        "counts/featurecounts.tsv.summary",
        "Status",
    )

    stats.columns = [
        Path(c).name.removesuffix(".filtered.bam")
        for c in stats.columns
    ]

    stats = stats.sort_index(axis=1)

    require(
        stats.columns.is_unique,
        "Duplicate assignment summary sample IDs",
    )

    require(
        set(stats.columns) == set(counts.columns),
        "Assignment summary sample mismatch",
    )

    pd.testing.assert_series_equal(
        counts.sum(axis=0),
        stats.loc["Assigned"],
        check_names=False,
        check_dtype=False,
        check_exact=True,
    )

    require(
        (stats.to_numpy() >= 0).all(),
        "Negative assignment counts",
    )

    print(
        f"PASS: {root.name}: "
        f"{raw.size} raw counts match formatted counts"
    )

    print("PASS: Assigned fragments match count matrix")

    return stats


def compare_thresholds(default, strict, bed2, bed3):
    keys = ["chrom", "start", "end", "support"]

    expected = (
        bed2.loc[bed2["support"] >= 3, keys]
        .sort_values(keys)
        .reset_index(drop=True)
    )

    observed = (
        bed3[keys]
        .sort_values(keys)
        .reset_index(drop=True)
    )

    require(
        len(bed3) < len(bed2),
        "Strict threshold did not reduce region count",
    )

    pd.testing.assert_frame_equal(
        expected, observed,
        check_dtype=False,
    )

    print("PASS: Strict regions exactly match support >= 3")

    # Validate raw counts and assignment summaries.
    stats2 = validate_count_accounting(default)
    stats3 = validate_count_accounting(strict)

    require(
        stats2.index.equals(stats3.index),
        "Assignment status mismatch",
    )

    pd.testing.assert_series_equal(
        stats2.sum(axis=0),
        stats3.sum(axis=0),
        check_dtype=False,
        check_exact=True,
    )

    print("PASS: Total processed fragments are conserved")

    # Match retained regions by genomic coordinates, not peak IDs.
    a = coordinate_indexed(
        default, "counts/peak_counts.tsv", bed2
    )

    b = coordinate_indexed(
        strict, "counts/peak_counts.tsv", bed3
    )

    retained = a.loc[b.index]

    delta = b - retained

    require(
        (delta.to_numpy() >= 0).all(),
        "Retained region counts unexpectedly decreased",
    )

    gained = delta.sum(axis=0)

    ambiguity_reduction = (
        stats2.loc["Unassigned_Ambiguity"]
        - stats3.loc["Unassigned_Ambiguity"]
    )

    require(
        (ambiguity_reduction >= 0).all(),
        "Ambiguity increased after removing regions",
    )

    require(
        (gained <= ambiguity_reduction).all(),
        "Count gains exceed ambiguity reduction",
    )

    nofeatures_increase = (
        stats3.loc["Unassigned_NoFeatures"]
        - stats2.loc["Unassigned_NoFeatures"]
    )

    require(
        (nofeatures_increase >= 0).all(),
        "NoFeatures assignments unexpectedly decreased",
    )

    other_statuses = stats2.index.difference([
        "Assigned",
        "Unassigned_NoFeatures",
        "Unassigned_Ambiguity",
    ])

    pd.testing.assert_frame_equal(
        stats2.loc[other_statuses],
        stats3.loc[other_statuses],
        check_dtype=False,
        check_exact=True,
    )

    removed = a.loc[~a.index.isin(b.index)].sum(axis=0)

    pd.testing.assert_series_equal(
        stats3.loc["Assigned"] - stats2.loc["Assigned"],
        gained - removed,
        check_names=False,
        check_dtype=False,
        check_exact=True,
    )

    print("PASS: Fragment reassignment accounting")

    accounting = pd.DataFrame({
        "changed_counts": (delta != 0).sum(axis=0),
        "retained_count_gain": gained,
        "removed_region_counts": removed,
        "ambiguity_reduction": ambiguity_reduction,
        "nofeatures_increase": nofeatures_increase,
    })

    print(accounting.to_string())

    print(
        f"Compared {delta.size} retained counts; "
        f"{(delta != 0).to_numpy().sum()} changed"
    )

    # Annotation should remain identical for retained coordinates.
    name = "annotation/peak_annotations.tsv"

    a = coordinate_indexed(default, name, bed2)
    b = coordinate_indexed(strict, name, bed3)

    pd.testing.assert_frame_equal(
        a.loc[b.index],
        b,
        check_dtype=False,
    )

    print("PASS: Retained regions preserve gene annotation")


def compare_baseline(baseline, default, bed2):
    old = read_consensus(baseline)

    keys = ["chrom", "start", "end", "support"]

    pd.testing.assert_frame_equal(
        old[keys].sort_values(keys).reset_index(drop=True),
        bed2[keys].sort_values(keys).reset_index(drop=True),
        check_dtype=False,
    )

    print("PASS: Default consensus matches baseline")

    for name in [
        "counts/peak_counts.tsv",
        "annotation/peak_annotations.tsv",
        "differential/differential_accessibility.tsv",
        "differential/normalized_counts.tsv",
    ]:
        a = coordinate_indexed(baseline, name, old)
        b = coordinate_indexed(default, name, bed2)

        pd.testing.assert_frame_equal(
            a, b,
            check_dtype=False,
            check_exact=False,
            rtol=1e-6,
            atol=1e-8,
        )

        print(f"PASS: Baseline regression: {name}")

    # PCA signs may flip without changing the analysis.
    a = indexed_table(
        baseline, "differential/pca_scores.tsv", "sample_id"
    )

    b = indexed_table(
        default, "differential/pca_scores.tsv", "sample_id"
    )

    require(a.index.equals(b.index), "Baseline PCA sample mismatch")

    for pc in ["PC1", "PC2"]:
        x = a[pc].to_numpy()
        y = b[pc].to_numpy()

        if np.dot(x, y) < 0:
            y = -y

        np.testing.assert_allclose(x, y, rtol=1e-6, atol=1e-8)

    compare_tables(
        baseline, default,
        "differential/pca_variance.tsv",
        "component",
    )

    print("PASS: Baseline PCA regression")

    for name in [
        "motifs/motif_summary.tsv",
        "motifs/motif_enrichment.tsv",
    ]:
        a = read_tsv(baseline, name)
        b = read_tsv(default, name)

        pd.testing.assert_frame_equal(
            a, b,
            check_dtype=False,
            check_exact=False,
            rtol=1e-6,
            atol=1e-8,
        )

    print("PASS: Baseline motif regression")


def main():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--default", type=Path, required=True)
    parser.add_argument("--strict", type=Path, required=True)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument(
        "--samplesheet",
        type=Path,
        default=Path("tests/data/samplesheet.csv"),
    )

    args = parser.parse_args()

    sheet = pd.read_csv(args.samplesheet)
    samples = set(sheet["sample_id"])

    require(len(samples) == 6, "Expected six course smoke samples")

    print("\n===== Default threshold =====")
    bed2 = validate_run(args.default, 2, samples)

    print("\n===== Strict threshold =====")
    bed3 = validate_run(args.strict, 3, samples)

    print("\n===== Cross-threshold validation =====")
    compare_thresholds(args.default, args.strict, bed2, bed3)

    print("\n===== Upstream and TSS invariance =====")
    compare_upstream(args.default, args.strict, samples)

    if args.baseline:
        print("\n===== Baseline regression =====")
        compare_baseline(args.baseline, args.default, bed2)
    else:
        print("\nSKIP: Baseline regression (no baseline supplied)")

    reduction = len(bed2) - len(bed3)

    print("\n===== Summary =====")
    print(f"Default regions: {len(bed2)}")
    print(f"Strict regions: {len(bed3)}")
    print(f"Regions removed: {reduction}")
    print(f"Reduction: {reduction / len(bed2):.2%}")
    print("PASS: All requested ATAC-44 checks completed")


if __name__ == "__main__":
    main()
