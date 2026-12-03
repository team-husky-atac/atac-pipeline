#!/usr/bin/env python3
"""Unit tests for ATAC-23."""

import csv
import gzip
import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from motif_enrichment import (
    classify,
    center_windows,
    read_regions,
    prepare_reference,
    parse_sea,
    analyze,
    LFC_CUTOFF,
)


class TestMotifEnrichment(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_opening(self):
        self.assertEqual(
            classify({
                "padj": "0.01",
                "log2FoldChange": "1.0",
            }),
            "foreground",
        )

    def test_closing_excluded(self):
        self.assertIsNone(
            classify({
                "padj": "0.01",
                "log2FoldChange": "-2.0",
            })
        )

    def test_background(self):
        self.assertEqual(
            classify({
                "padj": "0.8",
                "log2FoldChange": "0.1",
            }),
            "background",
        )

    def test_background_boundary(self):
        self.assertEqual(
            classify({
                "padj": "0.5",
                "log2FoldChange": "0.1",
            }),
            "background",
        )

    def test_strict_padj_boundary(self):
        self.assertIsNone(
            classify({
                "padj": "0.05",
                "log2FoldChange": "2.0",
            })
        )

    def test_strict_lfc_boundary(self):
        self.assertIsNone(
            classify({
                "padj": "0.01",
                "log2FoldChange": str(LFC_CUTOFF),
            })
        )

    def test_missing_padj(self):
        self.assertIsNone(
            classify({
                "padj": "NA",
                "log2FoldChange": "2.0",
            })
        )

    def test_center_window(self):
        valid, excluded = center_windows(
            [("chr1", 1000, 1600, "peak1")],
            {"chr1": 10000},
        )

        self.assertEqual(
            valid,
            [("chr1", 1200, 1400, "peak1")],
        )

        self.assertEqual(excluded, 0)

    def test_short_peak(self):
        valid, excluded = center_windows(
            [("chr1", 1000, 1050, "peak1")],
            {"chr1": 10000},
        )

        self.assertEqual(
            valid,
            [("chr1", 925, 1125, "peak1")],
        )

    def test_odd_length_peak(self):
        valid, excluded = center_windows(
            [("chr1", 1000, 1301, "peak1")],
            {"chr1": 10000},
        )

        self.assertEqual(
            valid,
            [("chr1", 1050, 1250, "peak1")],
        )

    def test_left_boundary(self):
        valid, excluded = center_windows(
            [("chr1", 0, 100, "peak1")],
            {"chr1": 10000},
        )

        self.assertEqual(valid, [])
        self.assertEqual(excluded, 1)

    def test_right_boundary(self):
        valid, excluded = center_windows(
            [("chr1", 9900, 10000, "peak1")],
            {"chr1": 10000},
        )

        self.assertEqual(valid, [])
        self.assertEqual(excluded, 1)

    def test_missing_chromosome(self):
        valid, excluded = center_windows(
            [("chr2", 1000, 1300, "peak1")],
            {"chr1": 10000},
        )

        self.assertEqual(valid, [])
        self.assertEqual(excluded, 1)

    def test_gzip_reference(self):
        source = self.root / "ref.fa.gz"
        destination = self.root / "ref.fa"

        with gzip.open(source, "wt") as handle:
            handle.write(
                ">chr1 description\n"
                "ACGT\n"
                "ACGT\n"
                ">chr2\n"
                "AAAA\n"
            )

        lengths = prepare_reference(
            source, destination
        )

        self.assertEqual(
            lengths,
            {"chr1": 8, "chr2": 4},
        )

        self.assertTrue(destination.is_file())

    def test_duplicate_region_ids(self):
        path = self.root / "results.tsv"

        path.write_text(
            "region_id\tchrom\tstart\tend\t"
            "padj\tlog2FoldChange\n"
            "peak1\tchr1\t100\t400\t0.01\t2\n"
            "peak1\tchr1\t500\t800\t0.9\t0\n"
        )

        with self.assertRaises(ValueError):
            read_regions(path)

    def test_log_evalue_underflow_sorting(self):
        raw = (
            "ID\tALT_ID\tLOG_EVALUE\tEVALUE\t"
            "PVALUE\tQVALUE\tCONSENSUS\tTP\tTP%\t"
            "FP\tFP%\tENR_RATIO\tSCORE_THR\n"
            "M1\tMotif1\t-800\t0\t0\t0\tACGT\t"
            "10\t100\t0\t0\t20\t5\n"
            "M2\tMotif2\t-1000\t0\t0\t0\tTGCA\t"
            "10\t100\t0\t0\t20\t5\n"
            "# SEA test output\n"
        )

        result = parse_sea(raw)

        self.assertEqual(
            [row["motif_id"] for row in result],
            ["M2", "M1"],
        )

        self.assertEqual(
            [row["rank"] for row in result],
            [1, 2],
        )

    def test_no_reported_motifs(self):
        raw = (
            "ID\tALT_ID\tLOG_EVALUE\tEVALUE\t"
            "PVALUE\tQVALUE\tCONSENSUS\tTP\tTP%\t"
            "FP\tFP%\tENR_RATIO\tSCORE_THR\n"
        )

        self.assertEqual(parse_sea(raw), [])

    def test_skip_insufficient_regions(self):
        results = self.root / "results.tsv"
        reference = self.root / "ref.fa"
        motifs = self.root / "motifs.meme"
        outdir = self.root / "output"

        results.write_text(
            "region_id\tchrom\tstart\tend\t"
            "padj\tlog2FoldChange\n"
            "peak1\tchr1\t100\t400\t0.01\t2\n"
            "peak2\tchr1\t500\t800\t0.9\t0\n"
        )

        reference.write_text(
            ">chr1\n" + "ACGT" * 250 + "\n"
        )

        motifs.write_text("")

        analyze(results, reference, motifs, outdir)

        with open(outdir / "motif_summary.tsv") as handle:
            summary = next(
                csv.DictReader(handle, delimiter="\t")
            )

        self.assertEqual(summary["status"], "skipped")

        self.assertEqual(
            summary["reason"],
            "fewer_than_10_valid_regions",
        )

        self.assertEqual(summary["motif_hits"], "0")

        self.assertEqual(
            len(list(outdir.iterdir())),
            7,
        )

        self.assertEqual(
            (outdir / "sea.tsv").read_text(),
            "",
        )


if __name__ == "__main__":
    unittest.main()
