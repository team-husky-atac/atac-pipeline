"""Unit tests for ATAC-47 TSS accessibility analysis."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "bin")
)

from extract_tss import extract_tss
from calculate_tss_enrichment import calculate_enrichment


class TSSAccessibilityTests(unittest.TestCase):

    def test_tss_extraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            gtf = Path(tmp) / "test.gtf"

            records = [
                ("chr1", 3001, 3500, "+"),
                ("chr1", 3001, 3600, "+"),
                ("chr1", 4501, 5000, "-"),
                ("chr1", 100, 500, "+"),
                ("chr1", 9500, 9900, "-"),
                ("chrM", 3001, 3500, "+"),
                ("chr2", 3001, 3500, "+"),
            ]

            with gtf.open("w") as handle:
                for i, (chrom, start, end, strand) in enumerate(records):
                    handle.write(
                        f'{chrom}\ttest\ttranscript\t'
                        f'{start}\t{end}\t.\t{strand}\t.\t'
                        f'gene_id "g{i}"; transcript_id "t{i}";\n'
                    )

            regions, stats = extract_tss(
                gtf,
                {"chr1": 10000, "chrM": 10000},
                flank=2000,
            )

            self.assertEqual(
                regions,
                [
                    ("chr1", 3000, "+"),
                    ("chr1", 4999, "-"),
                ],
            )

            self.assertEqual(stats["transcript_records"], 7)
            self.assertEqual(stats["duplicate_tss"], 1)
            self.assertEqual(stats["excluded_boundary"], 2)
            self.assertEqual(stats["excluded_chromosome"], 2)
            self.assertEqual(stats["retained_tss"], 2)

    def test_known_enrichment(self):
        profile = np.full(400, 2.0)
        profile[195:205] = 20.0

        center, background, score = calculate_enrichment(
            profile, 2000, 2000, 10
        )

        self.assertEqual(center, 20.0)
        self.assertEqual(background, 2.0)
        self.assertEqual(score, 10.0)

    def test_uniform_signal(self):
        profile = np.full(400, 5.0)

        _, _, score = calculate_enrichment(
            profile, 2000, 2000, 10
        )

        self.assertEqual(score, 1.0)

    def test_zero_background(self):
        profile = np.zeros(400)
        profile[195:205] = 10.0

        center, background, score = calculate_enrichment(
            profile, 2000, 2000, 10
        )

        self.assertEqual(center, 10.0)
        self.assertEqual(background, 0.0)
        self.assertIsNone(score)

    def test_zero_center(self):
        profile = np.full(400, 2.0)
        profile[195:205] = 0.0

        _, _, score = calculate_enrichment(
            profile, 2000, 2000, 10
        )

        self.assertEqual(score, 0.0)

    def test_invalid_profile_length(self):
        with self.assertRaises(ValueError):
            calculate_enrichment(
                np.ones(399), 2000, 2000, 10
            )

    def test_invalid_bin_size(self):
        with self.assertRaises(ValueError):
            calculate_enrichment(
                np.ones(400), 2000, 2000, 0
            )

    def test_misaligned_window(self):
        with self.assertRaises(ValueError):
            calculate_enrichment(
                np.ones(400), 2000, 2000, 10,
                center=55,
            )

    def test_overlapping_windows(self):
        with self.assertRaises(ValueError):
            calculate_enrichment(
                np.ones(400), 2000, 2000, 10,
                center=1950, background=100,
            )


if __name__ == "__main__":
    unittest.main()
