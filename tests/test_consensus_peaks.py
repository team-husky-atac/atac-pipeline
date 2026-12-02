#!/usr/bin/env python3

"""Unit tests for ATAC-20 consensus peak construction."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from consensus_peaks import build_consensus, read_peaks


class TestConsensusPeaks(unittest.TestCase):

    def test_multiple_samples(self):
        peaks = {
            "chr1": [
                (100, 200, "sample1"),
                (150, 250, "sample2"),
                (180, 300, "sample3"),
            ]
        }

        self.assertEqual(
            build_consensus(peaks),
            [("chr1", 100, 300, 3)],
        )

    def test_same_sample_not_counted_twice(self):
        peaks = {
            "chr1": [
                (100, 200, "sample1"),
                (150, 250, "sample1"),
            ]
        }

        self.assertEqual(build_consensus(peaks), [])

    def test_touching_intervals(self):
        peaks = {
            "chr1": [
                (100, 200, "sample1"),
                (200, 300, "sample2"),
            ]
        }

        self.assertEqual(build_consensus(peaks), [])

    def test_separate_chromosomes(self):
        peaks = {
            "chr1": [(100, 200, "sample1")],
            "chr2": [(100, 200, "sample2")],
        }

        self.assertEqual(build_consensus(peaks), [])

    def test_minimum_sample_support(self):
        peaks = {
            "chr1": [
                (100, 200, "sample1"),
                (150, 250, "sample2"),
            ]
        }

        self.assertEqual(
            build_consensus(peaks, min_samples=3),
            [],
        )

    def test_empty_input(self):
        self.assertEqual(build_consensus({}), [])

    def test_invalid_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "invalid.bed"
            path.write_text("chr1\t200\t100\n")

            with self.assertRaises(ValueError):
                read_peaks({"sample1": path})

    def test_cli_and_coordinate_conversion(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)

            sample1 = directory / "sample1.bed"
            sample2 = directory / "sample2.bed"
            bed = directory / "consensus.bed"
            saf = directory / "consensus.saf"

            sample1.write_text("chr1\t100\t200\n")
            sample2.write_text("chr1\t150\t250\n")

            subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "bin/consensus_peaks.py"),
                    "--peak", f"sample1={sample1}",
                    "--peak", f"sample2={sample2}",
                    "--bed", str(bed),
                    "--saf", str(saf),
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            self.assertEqual(
                bed.read_text(),
                "chr1\t100\t250\tpeak_000001\t2\n",
            )

            self.assertEqual(
                saf.read_text(),
                "GeneID\tChr\tStart\tEnd\tStrand\n"
                "peak_000001\tchr1\t101\t250\t.\n",
            )


if __name__ == "__main__":
    unittest.main()
