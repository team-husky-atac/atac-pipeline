#!/usr/bin/env python3

"""
Structural tests for the ATAC-48 platform schema (platform/db/schema.sql).

Builds the schema in an in-memory SQLite database with foreign keys on, then
checks that the constraints accept what the real pipeline outputs contain and
reject what they should. Also checks that every SQL statement in
platform/app/db.py still compiles against the schema, and runs get_run()
against a temporary file-backed database.

Standard library only, no network and no S3: the row values below are taken
from the ATAC-53 full run and the revision 10 smoke run, but they are written
here as literals so the test runs anywhere.

The fuller load of the real output files lives with the ATAC-60 loader.
"""

import importlib.util
import re
import sqlite3
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = ROOT / "platform" / "db" / "schema.sql"
SEED = ROOT / "platform" / "db" / "seed_example.sql"

# One run, six samples and one region, so the per-case rows below have
# something valid to hang off.
FIXTURE = """
INSERT INTO samples (run_id, sample_id, condition, replicate) VALUES
  (1,'veh_r1','vehicle',1),(1,'veh_r2','vehicle',2),(1,'veh_r3','vehicle',3),
  (1,'e2_r1','E2',1),(1,'e2_r2','E2',2),(1,'e2_r3','E2',3);
INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples)
  VALUES (1,'peak_000001','chr1',1000,1500,6);
"""


def connect(fixture=True):
    """A fresh in-memory database with the schema, the seed and the fixture."""
    conn = sqlite3.connect(":memory:")
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    conn.executescript(SCHEMA.read_text())
    conn.executescript(SEED.read_text())
    if fixture:
        conn.executescript(FIXTURE)
    return conn


class TestSchemaLoads(unittest.TestCase):
    """The file parses, foreign keys are on and the tables are the expected set."""

    def setUp(self):
        self.conn = connect()

    def tearDown(self):
        self.conn.close()

    def test_foreign_keys_are_on(self):
        self.assertEqual(self.conn.execute("PRAGMA foreign_keys").fetchone()[0], 1)

    def test_expected_tables_exist(self):
        names = {
            r[0]
            for r in self.conn.execute(
                "SELECT name FROM sqlite_master WHERE type = 'table' "
                "AND name NOT LIKE 'sqlite_%'"
            )
        }
        self.assertEqual(
            names,
            {
                # PR #30's five, unchanged.
                "pipelines", "versions", "version_settings", "runs", "run_settings",
                # Reworked by ATAC-48.
                "samples", "results",
                # The typed tables that replace run_metrics.
                "atac_sample_qc", "atac_fragment_lengths", "atac_regions",
                "atac_region_counts", "atac_differential", "atac_pca",
                "atac_pca_variance", "atac_tss_profile", "atac_motifs",
                # The other pipeline.
                "variants",
            },
        )

    def test_run_metrics_is_gone(self):
        row = self.conn.execute(
            "SELECT name FROM sqlite_master WHERE name = 'run_metrics'"
        ).fetchone()
        self.assertIsNone(row)

    def test_integrity_check(self):
        rows = self.conn.execute("PRAGMA integrity_check").fetchall()
        self.assertEqual([tuple(r) for r in rows], [("ok",)])

    def test_foreign_key_check(self):
        rows = self.conn.execute("PRAGMA foreign_key_check").fetchall()
        self.assertEqual([tuple(r) for r in rows], [])


class TestConstraintsReject(unittest.TestCase):
    """Rows the loader must never be able to write."""

    # (name, SQL). Each must raise IntegrityError.
    CASES = [
        ("samples_unknown_run",
         "INSERT INTO samples (run_id, sample_id) VALUES (99,'x')"),
        ("samples_duplicate_key",
         "INSERT INTO samples (run_id, sample_id) VALUES (1,'veh_r1')"),
        # The repair this PR makes: #30 let a result point at a sample that
        # belonged to a different run.
        ("results_sample_from_another_run",
         "INSERT INTO results (run_id, sample_id, result_type, s3_path) "
         "VALUES (1,'nosuch','narrowPeak','s3://bucket/x.bed')"),
        ("results_duplicate_path_in_run",
         "INSERT INTO results (run_id, sample_id, result_type, s3_path) "
         "VALUES (1,'veh_r1','narrowPeak','s3://bucket/dup.bed');"
         "INSERT INTO results (run_id, sample_id, result_type, s3_path) "
         "VALUES (1,'veh_r2','narrowPeak','s3://bucket/dup.bed')"),
        ("results_negative_size",
         "INSERT INTO results (run_id, result_type, s3_path, size_bytes) "
         "VALUES (1,'bigwig','s3://bucket/neg.bw',-1)"),
        ("qc_frip_above_one",
         "INSERT INTO atac_sample_qc (run_id, sample_id, frip) VALUES (1,'veh_r1',1.5)"),
        ("qc_alignment_rate_above_hundred",
         "INSERT INTO atac_sample_qc (run_id, sample_id, alignment_rate_pct) "
         "VALUES (1,'veh_r1',101)"),
        ("qc_negative_n_peaks",
         "INSERT INTO atac_sample_qc (run_id, sample_id, n_peaks) VALUES (1,'veh_r1',-5)"),
        ("qc_unknown_sample",
         "INSERT INTO atac_sample_qc (run_id, sample_id, frip) VALUES (1,'ghost',0.5)"),
        ("qc_median_length_zero",
         "INSERT INTO atac_sample_qc (run_id, sample_id, median_fragment_length) "
         "VALUES (1,'veh_r1',0)"),
        ("fraglen_length_zero",
         'INSERT INTO atac_fragment_lengths (run_id, sample_id, fragment_length, "count", fraction) '
         "VALUES (1,'veh_r1',0,10,0.1)"),
        ("fraglen_fraction_above_one",
         'INSERT INTO atac_fragment_lengths (run_id, sample_id, fragment_length, "count", fraction) '
         "VALUES (1,'veh_r1',150,10,1.4)"),
        ("regions_end_not_past_start",
         'INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples) '
         "VALUES (1,'peak_bad','chr1',2000,2000,6)"),
        ("regions_bad_strand",
         'INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples, strand) '
         "VALUES (1,'peak_bad2','chr1',3000,3500,6,'?')"),
        ("regions_negative_tss_distance",
         'INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples, tss_distance) '
         "VALUES (1,'peak_bad3','chr1',4000,4500,6,-10)"),
        ("regions_duplicate_interval",
         'INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples) '
         "VALUES (1,'peak_other','chr1',1000,1500,6)"),
        ("counts_unknown_region",
         "INSERT INTO atac_region_counts (run_id, region_id, sample_id, n_fragments) "
         "VALUES (1,'peak_999999','veh_r1',5)"),
        # DESeq2 drops untestable regions rather than writing a blank padj.
        ("differential_null_padj",
         "INSERT INTO atac_differential (run_id, region_id, base_mean, log2fc, pvalue, padj, status) "
         "VALUES (1,'peak_000001',10,1.2,0.01,NULL,'opening')"),
        ("differential_bad_status",
         "INSERT INTO atac_differential (run_id, region_id, base_mean, log2fc, pvalue, padj, status) "
         "VALUES (1,'peak_000001',10,1.2,0.01,0.02,'maybe')"),
        ("differential_pvalue_above_one",
         "INSERT INTO atac_differential (run_id, region_id, base_mean, log2fc, pvalue, padj, status) "
         "VALUES (1,'peak_000001',10,1.2,1.5,0.02,'opening')"),
        ("pca_variance_ratio_above_one",
         "INSERT INTO atac_pca_variance (run_id, component, explained_variance_ratio) "
         "VALUES (1,'PC1',1.2)"),
        # distance_bp is redundant with the bin edges; the CHECK keeps it honest.
        ("tss_distance_not_bin_midpoint",
         "INSERT INTO atac_tss_profile (run_id, sample_id, bin_start, bin_end, distance_bp, mean_cpm) "
         "VALUES (1,'veh_r1',-2000,-1990,-1000.0,12.0)"),
        ("tss_negative_mean_cpm",
         "INSERT INTO atac_tss_profile (run_id, sample_id, bin_start, bin_end, distance_bp, mean_cpm) "
         "VALUES (1,'veh_r1',-2000,-1990,-1995.0,-1.0)"),
        ("motifs_rank_below_one",
         'INSERT INTO atac_motifs (run_id, motif_id, "rank", log_evalue) '
         "VALUES (1,'MA0258.2',0,-1209.7)"),
        ("motifs_duplicate_rank",
         'INSERT INTO atac_motifs (run_id, motif_id, "rank", log_evalue) VALUES (1,\'MA0001.1\',1,-5);'
         'INSERT INTO atac_motifs (run_id, motif_id, "rank", log_evalue) VALUES (1,\'MA0002.1\',1,-4)'),
        ("variants_pos_zero",
         "INSERT INTO variants (run_id, chrom, pos, ref, alt) VALUES (1,'chr1',0,'A','T')"),
        ("variants_bad_type",
         "INSERT INTO variants (run_id, chrom, pos, ref, alt, var_type) "
         "VALUES (1,'chr1',100,'A','T','SNP')"),
    ]

    def test_rejected(self):
        for name, sql in self.CASES:
            with self.subTest(case=name):
                conn = connect()
                try:
                    with self.assertRaises(sqlite3.IntegrityError):
                        conn.executescript(sql)
                finally:
                    conn.close()


class TestConstraintsAccept(unittest.TestCase):
    """Rows the real output files actually contain, which must not be rejected."""

    CASES = [
        # A run-level file has no sample. A composite foreign key with a NULL
        # column counts as satisfied, which is what makes this work.
        ("results_run_level_file_null_sample",
         "INSERT INTO results (run_id, sample_id, result_type, s3_path) "
         "VALUES (1,NULL,'multiqc','s3://bucket/multiqc_report.html')"),
        # frip is a fraction while the _pct columns are 0 to 100. The mixed
        # scale is what the files contain, so both must pass at once.
        ("qc_frip_fraction_beside_pct_columns",
         "INSERT INTO atac_sample_qc (run_id, sample_id, frip, alignment_rate_pct, "
         "duplicate_pct, chrm_pct, n_peaks, total_fragments) "
         "VALUES (1,'veh_r1',0.4089,98.7,12.4,1.9,46879,12345678)"),
        # An even fragment count gives a half value: e2_r3 is 120.50.
        ("qc_median_length_half_value",
         "INSERT INTO atac_sample_qc (run_id, sample_id, median_fragment_length, "
         "mean_fragment_length, percent_below_100bp) VALUES (1,'veh_r1',120.50,145.2,31.4)"),
        # The ladder is dense, so most of its rows have count 0.
        ("fraglen_zero_count_rung",
         'INSERT INTO atac_fragment_lengths (run_id, sample_id, fragment_length, "count", fraction) '
         "VALUES (1,'veh_r1',1190,0,0.0)"),
        ("regions_tss_distance_zero",
         'INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples, '
         "strand, tss_distance) VALUES (1,'peak_000002','chr2',5000,5500,6,'-',0)"),
        # The left half of the window is negative.
        ("tss_negative_bin_with_matching_midpoint",
         "INSERT INTO atac_tss_profile (run_id, sample_id, bin_start, bin_end, distance_bp, mean_cpm) "
         "VALUES (1,'veh_r1',-2000,-1990,-1995.0,7.58)"),
        # LOG_EVALUE in sea.tsv is not always negative: observed up to +2.3.
        ("motifs_positive_log_evalue",
         'INSERT INTO atac_motifs (run_id, motif_id, motif_name, "rank", log_evalue) '
         "VALUES (1,'MA0258.2','ESR2',1,2.3)"),
        ("differential_padj_at_one",
         "INSERT INTO atac_differential (run_id, region_id, base_mean, log2fc, pvalue, padj, status) "
         "VALUES (1,'peak_000001',0,0.0,1.0,1.0,'not_significant')"),
    ]

    def test_accepted(self):
        for name, sql in self.CASES:
            with self.subTest(case=name):
                conn = connect()
                try:
                    conn.executescript(sql)
                except sqlite3.Error as exc:
                    self.fail("%s was rejected: %s" % (name, exc))
                finally:
                    conn.close()


class TestDbModuleQueries(unittest.TestCase):
    """Every statement in platform/app/db.py must still compile."""

    def test_all_statements_compile(self):
        source = (ROOT / "platform" / "app" / "db.py").read_text()
        statements = re.findall(
            r'conn\.execute\(\s*("""(?:.|\n)*?"""|"(?:[^"\\]|\\.)*")', source
        )
        self.assertGreater(len(statements), 0, "no SQL found in db.py")

        conn = connect()
        try:
            for raw in statements:
                stmt = raw.strip('"').strip()
                if stmt.upper().startswith("PRAGMA"):
                    continue
                with self.subTest(sql=" ".join(stmt.split())[:60]):
                    # EXPLAIN compiles without running, but Python's sqlite3
                    # still wants one binding per placeholder.
                    conn.execute("EXPLAIN " + stmt, (None,) * stmt.count("?"))
        finally:
            conn.close()


class TestGetRun(unittest.TestCase):
    """
    get_run() has to keep working now that run_metrics is gone: it unpivots
    atac_sample_qc back into the sample_id / metric_name / metric_value shape,
    so pages/results.py needs no edit.
    """

    QC = """
INSERT INTO atac_sample_qc (run_id, sample_id, n_peaks, frip, total_fragments,
                            alignment_rate_pct, duplicate_pct, chrm_pct) VALUES
  (1,'veh_r1',42103,0.4089,11200000,98.1,11.2,1.4),
  (1,'veh_r2',41877,0.4231,10900000,98.3,10.8,1.5),
  (1,'veh_r3',40912,0.4402,10400000,97.9,11.9,1.6),
  (1,'e2_r1', 46879,0.5248,12800000,98.5,12.1,1.3),
  (1,'e2_r2', 45211,0.5102,12300000,98.4,12.6,1.2),
  (1,'e2_r3', 44980,0.4977,12100000,98.2,13.0,1.1);
INSERT INTO results (run_id, sample_id, result_type, s3_path) VALUES
  (1,'veh_r1','narrowPeak','s3://bucket/veh_r1_peaks.narrowPeak'),
  (1,NULL,'multiqc','s3://bucket/multiqc_report.html');
"""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.db_path = Path(self.tmp.name) / "atac_platform.db"

        conn = sqlite3.connect(self.db_path)
        conn.execute("PRAGMA foreign_keys = ON")
        conn.executescript(SCHEMA.read_text())
        conn.executescript(SEED.read_text())
        conn.executescript(FIXTURE)
        conn.executescript(self.QC)
        conn.commit()
        conn.close()

        spec = importlib.util.spec_from_file_location(
            "atac_platform_db", ROOT / "platform" / "app" / "db.py"
        )
        self.db = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.db)
        self.db.DB_PATH = str(self.db_path)

    def tearDown(self):
        self.tmp.cleanup()

    def test_run_row(self):
        run = self.db.get_run(1)["run"]
        self.assertEqual(run["run_id"], 1)
        self.assertEqual(run["pipeline_name"], "atac-seq")
        self.assertEqual(run["status"], "SUCCEEDED")

    def test_metric_shape_is_unchanged(self):
        metrics = self.db.get_run(1)["metrics"]
        # Six samples times six metrics.
        self.assertEqual(len(metrics), 36)
        # The three column names pages/results.py reads.
        self.assertEqual(set(metrics[0].keys()),
                         {"sample_id", "metric_name", "metric_value"})
        self.assertEqual(
            sorted({m["metric_name"] for m in metrics}),
            ["alignment_rate_pct", "chrm_pct", "duplicate_pct",
             "frip", "n_peaks", "total_fragments"],
        )

    def test_metric_values_round_trip(self):
        metrics = self.db.get_run(1)["metrics"]
        value = next(m["metric_value"] for m in metrics
                     if m["sample_id"] == "e2_r1" and m["metric_name"] == "frip")
        self.assertAlmostEqual(value, 0.5248)

    def test_null_metrics_are_left_out(self):
        conn = sqlite3.connect(self.db_path)
        conn.execute("UPDATE atac_sample_qc SET chrm_pct = NULL WHERE sample_id = 'veh_r1'")
        conn.commit()
        conn.close()
        self.assertEqual(len(self.db.get_run(1)["metrics"]), 35)

    def test_settings_and_results(self):
        run = self.db.get_run(1)
        self.assertEqual(len(run["settings"]), 3)
        self.assertEqual(len(run["results"]), 2)

    def test_other_readers_still_work(self):
        self.assertEqual(len(self.db.list_pipelines()), 2)
        self.assertEqual(len(self.db.list_runs()), 1)
        self.assertEqual(len(self.db.list_versions(1)), 1)
        self.assertEqual(len(self.db.get_version_settings(1)), 3)
        self.assertEqual(len(self.db.list_active_batch_jobs()), 0)


if __name__ == "__main__":
    unittest.main()
