#!/usr/bin/env python3

"""Unit tests for ATAC-22."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from differential_accessibility import (
    read_table,
    filter_counts,
    classify_regions,
    run_pca,
    write_peak_bed,
    LFC_THRESHOLD,
)


class TestDifferentialAccessibility(unittest.TestCase):

    def setUp(self):

        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_low_count_filter(self):

        counts = pd.DataFrame(
            [[1, 2], [5, 5], [10, 20]],
            index=["low", "boundary", "high"],
        )

        result = filter_counts(counts)

        self.assertEqual(
            list(result.index),
            ["boundary", "high"],
        )

    def test_opening(self):

        df = pd.DataFrame({
            "padj": [0.01],
            "log2FoldChange": [1.0],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "opening",
        )

    def test_closing(self):

        df = pd.DataFrame({
            "padj": [0.01],
            "log2FoldChange": [-1.0],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "closing",
        )

    def test_nonsignificant_padj(self):

        df = pd.DataFrame({
            "padj": [0.10],
            "log2FoldChange": [2.0],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "not_significant",
        )

    def test_small_fold_change(self):

        df = pd.DataFrame({
            "padj": [0.001],
            "log2FoldChange": [0.1],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "not_significant",
        )

    def test_missing_padj(self):

        df = pd.DataFrame({
            "padj": [np.nan],
            "log2FoldChange": [2.0],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "not_significant",
        )

    def test_missing_lfc(self):

        df = pd.DataFrame({
            "padj": [0.001],
            "log2FoldChange": [np.nan],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "not_significant",
        )

    def test_strict_padj_boundary(self):

        df = pd.DataFrame({
            "padj": [0.05],
            "log2FoldChange": [2.0],
        })

        self.assertEqual(
            classify_regions(df).iloc[0],
            "not_significant",
        )

    def test_strict_fold_change_boundary(self):

        df = pd.DataFrame({
            "padj": [0.001, 0.001],
            "log2FoldChange": [
                LFC_THRESHOLD,
                -LFC_THRESHOLD,
            ],
        })

        self.assertEqual(
            classify_regions(df).tolist(),
            ["not_significant", "not_significant"],
        )

    def test_duplicate_region_ids(self):

        path = self.root / "counts.tsv"

        path.write_text(
            "region_id\tsample1\n"
            "peak1\t10\n"
            "peak1\t20\n"
        )

        with self.assertRaises(ValueError):
            read_table(path, "\t", "region_id")

    def test_duplicate_columns(self):

        path = self.root / "counts.tsv"

        path.write_text(
            "region_id\tsample1\tsample1\n"
            "peak1\t10\t20\n"
        )

        with self.assertRaises(ValueError):
            read_table(path, "\t", "region_id")

    def test_bed_output(self):

        results = pd.DataFrame({
            "chrom": ["chr1", "chr2"],
            "start": [100, 200],
            "end": [300, 400],
            "status": ["opening", "closing"],
        }, index=["peak1", "peak2"])

        results.index.name = "region_id"

        path = self.root / "opening.bed"

        write_peak_bed(results, "opening", path)

        self.assertEqual(
            path.read_text(),
            "chr1\t100\t300\tpeak1\n",
        )

    def test_empty_bed_output(self):

        results = pd.DataFrame({
            "chrom": ["chr1"],
            "start": [100],
            "end": [300],
            "status": ["not_significant"],
        }, index=["peak1"])

        results.index.name = "region_id"

        path = self.root / "opening.bed"

        write_peak_bed(results, "opening", path)

        self.assertEqual(path.read_text(), "")

    def test_pca_output(self):

        samples = ["v1", "v2", "e1", "e2"]

        normalized = pd.DataFrame(
            [
                [10, 12, 80, 90],
                [90, 85, 10, 12],
                [30, 45, 35, 40],
            ],
            columns=samples,
        )

        metadata = pd.DataFrame({
            "condition": [
                "vehicle", "vehicle", "E2", "E2"
            ],
            "replicate": [1, 2, 1, 2],
        }, index=samples)

        run_pca(normalized, metadata, self.root)

        scores = pd.read_csv(
            self.root / "pca_scores.tsv",
            sep="\t",
        )

        variance = pd.read_csv(
            self.root / "pca_variance.tsv",
            sep="\t",
        )

        self.assertEqual(len(scores), 4)

        self.assertEqual(
            scores["sample_id"].tolist(),
            samples,
        )

        self.assertEqual(len(variance), 2)

        self.assertTrue(
            np.isfinite(scores[["PC1", "PC2"]]).all().all()
        )

        self.assertTrue(
            (self.root / "pca.png").is_file()
        )


if __name__ == "__main__":
    unittest.main()
