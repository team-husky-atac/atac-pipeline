"""Unit tests for ATAC-45 fragment length analysis."""

import csv
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "bin")
)

from fragment_length import (
    count_fragment_lengths,
    weighted_median,
    write_outputs,
)


class FragmentLengthTests(unittest.TestCase):

    def test_median_odd(self):
        self.assertEqual(
            weighted_median(Counter({50: 2, 200: 1})),
            50,
        )

    def test_median_even(self):
        self.assertEqual(
            weighted_median(Counter({50: 1, 200: 1})),
            125,
        )

    def test_median_empty(self):
        self.assertEqual(weighted_median(Counter()), 0)

    def test_median_single_length(self):
        self.assertEqual(
            weighted_median(Counter({100: 10})),
            100,
        )

    def test_count_bam_fragments(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            sam = tmp / "fixture.sam"
            bam = tmp / "fixture.bam"

            lines = [
                "@HD\tVN:1.6\tSO:unsorted",
                "@SQ\tSN:chr1\tLN:10000",
            ]

            def add_pair(name, start, length, reverse=False,
                         extra_flag=0):
                end = start + length - 20
                seq = "A" * 20
                qual = "I" * 20

                records = [
                    (99, start, end, length),
                    (147, end, start, -length),
                ]

                if reverse:
                    records = [
                        (83, end, start, -length),
                        (163, start, end, length),
                    ]

                for flag, pos, mate, tlen in records:
                    lines.append(
                        f"{name}\t{flag | extra_flag}\tchr1"
                        f"\t{pos}\t60\t20M\t=\t{mate}"
                        f"\t{tlen}\t{seq}\t{qual}"
                    )

            add_pair("short", 100, 50)
            add_pair("mono", 500, 200, reverse=True)
            add_pair("long", 1000, 1500)
            add_pair("duplicate", 3000, 100, extra_flag=1024)
            add_pair("secondary", 4000, 100, extra_flag=256)
            add_pair("supplementary", 5000, 100, extra_flag=2048)

            lines.append(
                "zero\t99\tchr1\t6000\t60\t20M\t="
                "\t6050\t0\t" + "A" * 20 + "\t" + "I" * 20
            )

            sam.write_text("\n".join(lines) + "\n")

            subprocess.run(
                ["samtools", "view", "-b", "-o",
                 str(bam), str(sam)],
                check=True,
            )

            counts, zero = count_fragment_lengths(bam)

            self.assertEqual(
                counts,
                Counter({50: 1, 200: 1, 1500: 1}),
            )
            self.assertEqual(zero, 1)
            self.assertEqual(sum(counts.values()), 3)

    def test_output_files_and_values(self):
        counts = Counter({50: 2, 200: 1, 1500: 1})

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)

            write_outputs(counts, 0, "test", tmp)

            histogram = tmp / "test.fragment_lengths.tsv"
            summary = tmp / "test.fragment_summary.tsv"
            plot = tmp / "test.fragment_length.png"

            self.assertTrue(histogram.is_file())
            self.assertTrue(summary.is_file())
            self.assertGreater(plot.stat().st_size, 0)

            with histogram.open() as handle:
                rows = list(csv.DictReader(
                    handle, delimiter="\t"
                ))

            self.assertEqual(len(rows), 1500)
            self.assertEqual(
                sum(int(row["count"]) for row in rows), 4
            )
            self.assertAlmostEqual(
                sum(float(row["fraction"]) for row in rows),
                1.0,
            )
            self.assertEqual(rows[-1]["count"], "1")

            with summary.open() as handle:
                row = next(csv.DictReader(
                    handle, delimiter="\t"
                ))

            self.assertEqual(row["total_fragments"], "4")
            self.assertEqual(row["max_length"], "1500")
            self.assertEqual(float(row["mean_length"]), 450)
            self.assertEqual(float(row["median_length"]), 125)
            self.assertEqual(
                float(row["percent_below_100bp"]), 50
            )

    def test_empty_histogram_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                write_outputs(Counter(), 0, "empty", tmp)

    def test_missing_bam_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(subprocess.CalledProcessError):
                count_fragment_lengths(
                    Path(tmp) / "missing.bam"
                )


if __name__ == "__main__":
    unittest.main()
