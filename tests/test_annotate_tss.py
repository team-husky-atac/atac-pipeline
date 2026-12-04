#!/usr/bin/env python3

"""Unit tests for ATAC-21 nearest TSS annotation."""

import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from annotate_tss import (
    read_tss,
    build_index,
    interval_distance,
    nearest_tss,
    annotate_peaks,
)


class TestAnnotateTSS(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

        self.root = Path(self.tmp.name)
        self.gtf = self.root / "test.gtf"

        self.gtf.write_text(
            'chr1\ttest\ttranscript\t351\t500\t.\t+\t.\t'
            'gene_id "G001"; gene_name "GENE_A"; transcript_id "T001";\n'
            'chr1\ttest\ttranscript\t600\t700\t.\t-\t.\t'
            'gene_id "G002"; gene_name "GENE_B"; transcript_id "T002";\n'
            'chr1\ttest\ttranscript\t1000\t1100\t.\t+\t.\t'
            'gene_id "G003"; gene_name "GENE_C"; transcript_id "T003";\n'
            'chr2\ttest\ttranscript\t151\t400\t.\t+\t.\t'
            'gene_id "G004"; gene_name "GENE_D"; transcript_id "T004";\n'
        )

        self.records = read_tss(self.gtf)
        self.index = build_index(self.records)

    def test_positive_strand(self):
        self.assertEqual(self.records["chr1"][0][0], 350)

    def test_negative_strand(self):
        self.assertEqual(self.records["chr1"][1][0], 699)

        result = nearest_tss(self.index, "chr1", 650, 750)

        self.assertEqual(result[2], "GENE_B")
        self.assertEqual(result[4], "-")
        self.assertEqual(result[5], 0)

    def test_tss_inside_peak(self):
        result = nearest_tss(self.index, "chr2", 100, 250)

        self.assertEqual(result[2], "GENE_D")
        self.assertEqual(result[5], 0)

    def test_nearest_tss(self):
        result = nearest_tss(self.index, "chr1", 800, 950)

        self.assertEqual(result[2], "GENE_C")
        self.assertEqual(result[5], 50)

    def test_interval_boundaries(self):
        self.assertEqual(interval_distance(100, 200, 99), 1)
        self.assertEqual(interval_distance(100, 200, 100), 0)
        self.assertEqual(interval_distance(100, 200, 199), 0)
        self.assertEqual(interval_distance(100, 200, 200), 1)

    def test_missing_chromosome(self):
        self.assertIsNone(
            nearest_tss(self.index, "chr3", 100, 200)
        )

    def test_equal_distance(self):
        index = build_index({
            "chr1": [
                (90, "G1", "A", "T1", "+"),
                (119, "G2", "B", "T2", "-"),
            ]
        })

        result = nearest_tss(index, "chr1", 100, 110)

        self.assertEqual(result[0], 90)
        self.assertEqual(result[5], 10)

    def test_duplicate_tss_coordinate(self):
        index = build_index({
            "chr1": [
                (100, "G2", "B", "T2", "+"),
                (100, "G1", "A", "T1", "+"),
            ]
        })

        result = nearest_tss(index, "chr1", 90, 110)

        self.assertEqual(result[1], "G1")

    def test_gzip_input(self):
        compressed = self.root / "test.gtf.gz"

        with gzip.open(compressed, "wt") as handle:
            handle.write(self.gtf.read_text())

        self.assertEqual(
            read_tss(compressed),
            self.records,
        )

    def test_complete_annotation(self):
        bed = self.root / "peaks.bed"
        output = self.root / "annotations.tsv"

        bed.write_text(
            "chr1\t100\t300\tpeak_000001\t6\n"
            "chr1\t800\t950\tpeak_000002\t3\n"
            "chr2\t100\t250\tpeak_000003\t2\n"
            "chr3\t100\t200\tpeak_000004\t2\n"
        )

        annotate_peaks(bed, self.gtf, output)

        with output.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))

        self.assertEqual(len(rows), 4)

        self.assertEqual(
            [row["gene_name"] for row in rows],
            ["GENE_A", "GENE_C", "GENE_D", "NA"],
        )

        self.assertEqual(
            [row["tss_distance"] for row in rows],
            ["51", "50", "0", "NA"],
        )


if __name__ == "__main__":
    unittest.main()
