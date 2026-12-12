#!/usr/bin/env python3
"""
ATAC-60: tests for platform/db/load_run.py.

Builds a tiny results folder in a temp directory, two samples and three
regions, and loads it into a database made from platform/db/schema.sql. No S3
and no AWS credentials, so CI can run this.

    python -m unittest tests.test_load_run      (or: pytest tests/test_load_run.py)
"""

import sqlite3
import sys
import tempfile
import unittest
from contextlib import closing, contextmanager
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "platform" / "db"))

import load_run  # noqa: E402

SCHEMA = REPO / "platform" / "db" / "schema.sql"

# The fixture job every argv_for load asks about. Epoch milliseconds, the way
# Batch reports them: started 2026-12-11 21:43:17 UTC, stopped 21:48:41 UTC.
FAKE_JOB = {
    "jobId": "test-job-0001",
    "status": "SUCCEEDED",
    "createdAt": 1797025000000,
    "startedAt": 1797025397000,
    "stoppedAt": 1797025721000,
    # Spelled the way Batch returns them, workdir included, so the loader has
    # something to skip.
    "parameters": {
        "min_samples": "3",
        "macs_gsize": "12000000",
        "bt2_prefix": "region",
        "workdir": "/tmp/work",
    },
}


def fake_describe_batch_job(job_id, profile=None):
    """Stands in for describe-jobs so no test needs AWS."""
    if job_id != FAKE_JOB["jobId"]:
        raise load_run.LoaderError(f"AWS Batch has no job {job_id}")
    return dict(FAKE_JOB)


def setUpModule():
    global _real_describe
    _real_describe = load_run.describe_batch_job
    load_run.describe_batch_job = fake_describe_batch_job


def tearDownModule():
    load_run.describe_batch_job = _real_describe


@contextmanager
def replaced_describe(func):
    """Swap in another stand-in for the length of one with block."""
    previous = load_run.describe_batch_job
    load_run.describe_batch_job = func
    try:
        yield
    finally:
        load_run.describe_batch_job = previous


SAMPLES = ["veh_r1", "e2_r1"]
REGIONS = ["peak_000001", "peak_000002", "peak_000003"]

FIXTURE = {
    "samplesheet/samplesheet.csv": (
        "sample_id,run,fastq_1,fastq_2,condition,replicate\n"
        "veh_r1,SRR1,fastq/veh_r1_1.fastq.gz,fastq/veh_r1_2.fastq.gz,vehicle,1\n"
        "e2_r1,SRR2,fastq/e2_r1_1.fastq.gz,fastq/e2_r1_2.fastq.gz,E2,1\n"
    ),
    "align/veh_r1.qc.tsv": (
        "sample_id\ttotal_reads\tmapped_reads\talignment_rate_pct\tduplicate_reads\t"
        "duplicate_pct\tchrM_reads\tchrM_pct\treads_kept\tfragment_pairs_kept\n"
        "veh_r1\t1000\t990\t99.0000\t10\t1.0000\t5\t0.5000\t975\t487\n"
    ),
    "align/e2_r1.qc.tsv": (
        "sample_id\ttotal_reads\tmapped_reads\talignment_rate_pct\tduplicate_reads\t"
        "duplicate_pct\tchrM_reads\tchrM_pct\treads_kept\tfragment_pairs_kept\n"
        "e2_r1\t1200\t1180\t98.3333\t20\t1.6667\t8\t0.6667\t1152\t576\n"
    ),
    "qc/peaks_qc.tsv": (
        "sample_id\tn_peaks\ttotal_fragments\tfragments_in_peaks\tfrip\n"
        "veh_r1\t3\t487\t250\t0.5133\n"
        "e2_r1\t3\t576\t300\t0.5208\n"
    ),
    "tss/tss_enrichment.tsv": (
        "sample_id\tn_tss\tcentral_mean_cpm\tbackground_mean_cpm\ttss_enrichment\n"
        "veh_r1\t907\t120.5\t10.0\t12.050000\n"
        "e2_r1\t907\t110.0\t10.0\t11.000000\n"
    ),
    # Two bins a side, and the midpoint written as a decimal like the real file.
    "tss/tss_profile.tsv": (
        "sample_id\tbin_start\tbin_end\tdistance_bp\tmean_cpm\n"
        "veh_r1\t-20\t-10\t-15.0\t8.5\n"
        "veh_r1\t-10\t0\t-5.0\t100.25\n"
        "veh_r1\t0\t10\t5.0\t95.0\n"
        "e2_r1\t-20\t-10\t-15.0\t9.0\n"
        "e2_r1\t-10\t0\t-5.0\t90.0\n"
        "e2_r1\t0\t10\t5.0\t88.5\n"
    ),
    # A dense ladder, zero rungs included, as the real file writes it.
    "fragment_lengths/fragment_lengths.tsv": (
        "sample_id\tfragment_length\tcount\tfraction\n"
        "veh_r1\t1\t0\t0.000000000000\n"
        "veh_r1\t2\t200\t0.500000000000\n"
        "veh_r1\t3\t200\t0.500000000000\n"
        "e2_r1\t1\t0\t0.000000000000\n"
        "e2_r1\t2\t300\t1.000000000000\n"
    ),
    "fragment_lengths/veh_r1.fragment_summary.tsv": (
        "sample_id\ttotal_fragments\tzero_tlen_records\tmin_length\tmax_length\t"
        "mean_length\tmedian_length\tfragments_below_100bp\tpercent_below_100bp\n"
        "veh_r1\t487\t0\t26\t970\t145.7050\t97.00\t248\t50.9111\n"
    ),
    # A half value median, which is why the column is REAL.
    "fragment_lengths/e2_r1.fragment_summary.tsv": (
        "sample_id\ttotal_fragments\tzero_tlen_records\tmin_length\tmax_length\t"
        "mean_length\tmedian_length\tfragments_below_100bp\tpercent_below_100bp\n"
        "e2_r1\t576\t0\t25\t953\t168.3055\t120.50\t253\t43.9855\n"
    ),
    "consensus/consensus_peaks.bed": (
        "chr1\t5000\t5427\tpeak_000001\t2\n"
        "chr1\t13157\t13597\tpeak_000002\t1\n"
        "chr2\t32783\t33305\tpeak_000003\t2\n"
    ),
    "annotation/peak_annotations.tsv": (
        "region_id\tchrom\tstart\tend\tgene_id\tgene_name\ttranscript_id\tstrand\t"
        "tss_position\ttss_distance\n"
        "peak_000001\tchr1\t5000\t5427\tENSG1.1\tGREB1\tENST1.1\t-\t8099\t2673\n"
        "peak_000002\tchr1\t13157\t13597\tENSG2.1\tTFF1\tENST2.1\t+\t13200\t0\n"
        "peak_000003\tchr2\t32783\t33305\tENSG3.1\tXBP1\tENST3.1\t+\t40000\t6695\n"
    ),
    "counts/peak_counts.tsv": (
        "region_id\tveh_r1\te2_r1\n"
        "peak_000001\t10\t27\n"
        "peak_000002\t15\t8\n"
        "peak_000003\t0\t44\n"
    ),
    # peak_000002 has no padj, so the loader must skip it rather than fail.
    "differential/differential_accessibility.tsv": (
        "region_id\tchrom\tstart\tend\tgene_id\tgene_name\ttranscript_id\tstrand\t"
        "tss_position\ttss_distance\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\t"
        "padj\tstatus\n"
        "peak_000001\tchr1\t5000\t5427\tENSG1.1\tGREB1\tENST1.1\t-\t8099\t2673\t"
        "21.78\t1.2977\t0.4287\t3.0272\t0.002469\t0.024739\topening\n"
        "peak_000002\tchr1\t13157\t13597\tENSG2.1\tTFF1\tENST2.1\t+\t13200\t0\t"
        "3.10\t0.1\t0.9\t0.11\t0.91\tNA\tnot_significant\n"
        "peak_000003\tchr2\t32783\t33305\tENSG3.1\tXBP1\tENST3.1\t+\t40000\t6695\t"
        "55.40\t-1.8800\t0.5100\t-3.6863\t0.000228\t0.004560\tclosing\n"
    ),
    "differential/pca_scores.tsv": (
        "sample_id\tcondition\treplicate\tPC1\tPC2\n"
        "veh_r1\tvehicle\t1\t-8.8271\t4.7694\n"
        "e2_r1\tE2\t1\t9.1034\t-3.2210\n"
    ),
    "differential/pca_variance.tsv": (
        "component\texplained_variance_ratio\texplained_variance_percent\n"
        "PC1\t0.6516699645779926\t65.16699645779926\n"
        "PC2\t0.13563702559380525\t13.563702559380525\n"
    ),
    # The trailing blank line and three # lines are what the loader must skip.
    "motifs/sea.tsv": (
        "RANK\tDB\tID\tALT_ID\tCONSENSUS\tTP\tTP%\tFP\tFP%\tENR_RATIO\tSCORE_THR\t"
        "PVALUE\tLOG_PVALUE\tEVALUE\tLOG_EVALUE\tQVALUE\tLOG_QVALUE\n"
        "1\tmotifs.meme\tMA0258.2\tESR2\tAGGTCASVNTGMCCY\t25\t55.56\t14\t4.23\t12.5\t"
        "9.9\t3.13e-17\t-38.00\t3.19e-14\t-31.08\t2.81e-14\t-31.20\n"
        "2\tmotifs.meme\tMA1132.2\tJUN::JUNB\tATGACKCA\t44\t97.78\t282\t85.20\t1.15\t"
        "2.9\t9.39e-3\t-4.67\t9.57e0\t2.26\t1.36e-1\t-1.99\n"
        "\n"
        "# SEA (Simple Enrichment Analysis): Version 5.5.9\n"
        "# The format of this file is described at https://meme-suite.org/\n"
        "# sea --p foreground.fa --n background.fa --m motifs.meme --text\n"
    ),
    # Files the loader does not parse, so they belong in the results index.
    "coverage/veh_r1.cpm.bw": "not really a bigwig",
    "coverage/e2_r1.cpm.bw": "not really a bigwig either",
    "multiqc/multiqc_report.html": "<html></html>",
    "peaks/veh_r1_frip.tsv": "sample_id\tfrip\nveh_r1\t0.5133\n",
}


# The gathered alternative to the four QC files above. The pipeline does not
# write this yet, so the columns are the schema's own names, with the two
# spellings the per sample files already use accepted as well (chrM_reads
# here, and mean_length / median_length). Same numbers as the four files, so
# either path has to give the same rows.
QC_SUMMARY_FILE = {
    "qc/qc_summary.tsv": (
        "sample_id\ttotal_reads\tmapped_reads\talignment_rate_pct\tduplicate_reads\t"
        "duplicate_pct\tchrM_reads\tchrM_pct\treads_kept\tfragment_pairs_kept\t"
        "n_peaks\ttotal_fragments\tfragments_in_peaks\tfrip\tn_tss\ttss_enrichment\t"
        "mean_length\tmedian_length\tpercent_below_100bp\tnotes\n"
        "veh_r1\t1000\t990\t99.0000\t10\t1.0000\t5\t0.5000\t975\t487\t"
        "3\t487\t250\t0.5133\t907\t12.050000\t145.7050\t97.00\t50.9111\tignore me\n"
        "e2_r1\t1200\t1180\t98.3333\t20\t1.6667\t8\t0.6667\t1152\t576\t"
        "3\t576\t300\t0.5208\t907\t11.000000\t168.3055\t120.50\t43.9855\tignore me\n"
    ),
}


def write_fixture(root, drop=None, add=None):
    files = dict(FIXTURE)
    if add:
        files.update(add)
    for rel, text in files.items():
        if drop and rel == drop:
            continue
        path = Path(root) / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return root


def make_db(path):
    conn = sqlite3.connect(path)
    conn.execute("PRAGMA foreign_keys = ON")
    conn.executescript(SCHEMA.read_text(encoding="utf-8"))
    conn.commit()
    conn.close()
    return path


def open_db(path):
    conn = sqlite3.connect(path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    return conn


def argv_for(db, results, extra=()):
    return [
        "--db", str(db),
        "--results", str(results),
        "--run-id", "1",
        "--create-run",
        "--version", "1.1.2",
        "--batch-job-id", "test-job-0001",
        "--status", "SUCCEEDED",
        "--job-definition", "atac-pipeline:10",
    ] + list(extra)


class LoaderTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = write_fixture(Path(self.tmp.name) / "results")
        self.db = make_db(Path(self.tmp.name) / "test.db")
        self.addCleanup(self.tmp.cleanup)

    def run_loader(self, extra=()):
        args = load_run.build_parser().parse_args(argv_for(self.db, self.root, extra))
        return load_run.load(args)

    def count(self, conn, table):
        return conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]


class TestLoad(LoaderTestCase):
    def test_row_counts(self):
        counts, data = self.run_loader()
        self.assertEqual(counts["samples"], 2)
        self.assertEqual(counts["atac_sample_qc"], 2)
        self.assertEqual(counts["atac_fragment_lengths"], 5)
        self.assertEqual(counts["atac_tss_profile"], 6)
        self.assertEqual(counts["atac_regions"], 3)
        self.assertEqual(counts["atac_region_counts"], 6)
        self.assertEqual(counts["atac_differential"], 2)   # one row has no padj
        self.assertEqual(counts["atac_pca"], 2)
        self.assertEqual(counts["atac_pca_variance"], 2)
        self.assertEqual(counts["atac_motifs"], 2)
        self.assertEqual(counts["results"], 4)
        self.assertEqual(data["differential_skipped"], 1)

    def test_create_run_makes_pipeline_version_and_run(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "pipelines"), 1)
            pipeline = conn.execute("SELECT name FROM pipelines").fetchone()[0]
            self.assertEqual(pipeline, "atac-seq")
            version = conn.execute("SELECT * FROM versions").fetchone()
            # --version 1.1.2 went in, the project's leading v came back out.
            self.assertEqual(version["tag"], "v1.1.2")
            self.assertEqual(version["job_definition_arn"], "atac-pipeline:10")
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
            self.assertEqual(run["batch_job_id"], "test-job-0001")
            self.assertEqual(run["status"], "SUCCEEDED")
            self.assertTrue(run["s3_input_path"].endswith("samplesheet/samplesheet.csv"))
            self.assertTrue(run["s3_output_path"].endswith("results"))

    def test_no_account_id_in_the_placeholder_image(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            image = conn.execute("SELECT image_uri FROM versions").fetchone()[0]
        self.assertNotRegex(image, r"\d{12}")

    def test_sample_qc_merges_all_four_sources(self):
        _counts, data = self.run_loader()
        # No qc/qc_summary.tsv in this fixture, so the merge path ran.
        self.assertNotEqual(data["qc_source"], "qc/qc_summary.tsv")
        with closing(open_db(self.db)) as conn:
            row = conn.execute(
                "SELECT * FROM atac_sample_qc WHERE sample_id = 'veh_r1'"
            ).fetchone()
        self.assertEqual(row["total_reads"], 1000)        # align/*.qc.tsv
        self.assertEqual(row["chrm_reads"], 5)            # chrM in the file, chrm here
        self.assertEqual(row["n_peaks"], 3)               # qc/peaks_qc.tsv
        self.assertAlmostEqual(row["frip"], 0.5133)
        self.assertEqual(row["n_tss"], 907)               # tss/tss_enrichment.tsv
        self.assertAlmostEqual(row["tss_enrichment"], 12.05)
        self.assertAlmostEqual(row["mean_fragment_length"], 145.7050)   # the summary
        self.assertAlmostEqual(row["median_fragment_length"], 97.00)
        self.assertAlmostEqual(row["percent_below_100bp"], 50.9111)

    def test_half_value_median_survives(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            median = conn.execute(
                "SELECT median_fragment_length FROM atac_sample_qc WHERE sample_id = 'e2_r1'"
            ).fetchone()[0]
        self.assertAlmostEqual(median, 120.5)

    def test_regions_merge_bed_and_annotation(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            row = conn.execute(
                "SELECT * FROM atac_regions WHERE region_id = 'peak_000001'"
            ).fetchone()
        self.assertEqual((row["chrom"], row["start"], row["end"]), ("chr1", 5000, 5427))
        self.assertEqual(row["n_samples"], 2)
        self.assertEqual(row["gene_name"], "GREB1")
        self.assertEqual(row["strand"], "-")
        self.assertEqual(row["tss_distance"], 2673)

    def test_counts_go_wide_to_long(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            rows = conn.execute(
                "SELECT sample_id, n_fragments FROM atac_region_counts"
                " WHERE region_id = 'peak_000001' ORDER BY sample_id"
            ).fetchall()
        self.assertEqual([(r[0], r[1]) for r in rows], [("e2_r1", 27), ("veh_r1", 10)])

    def test_zero_count_fragment_rung_is_kept(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            row = conn.execute(
                "SELECT * FROM atac_fragment_lengths"
                " WHERE sample_id = 'veh_r1' AND fragment_length = 1"
            ).fetchone()
        self.assertEqual(row["count"], 0)
        self.assertEqual(row["fraction"], 0.0)

    def test_tss_profile_keeps_the_decimal_midpoint(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            row = conn.execute(
                "SELECT * FROM atac_tss_profile"
                " WHERE sample_id = 'veh_r1' AND bin_start = -10"
            ).fetchone()
        self.assertEqual(row["bin_end"], 0)
        self.assertAlmostEqual(row["distance_bp"], -5.0)
        self.assertAlmostEqual(row["mean_cpm"], 100.25)

    def test_motifs_skip_the_blank_and_hash_lines(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            rows = conn.execute("SELECT * FROM atac_motifs ORDER BY \"rank\"").fetchall()
        self.assertEqual([r["motif_id"] for r in rows], ["MA0258.2", "MA1132.2"])
        self.assertEqual(rows[0]["motif_name"], "ESR2")
        self.assertAlmostEqual(rows[0]["log_evalue"], -31.08)
        # LOG_EVALUE is not always negative, so the second row must load too.
        self.assertAlmostEqual(rows[1]["log_evalue"], 2.26)

    def test_differential_skips_the_row_with_no_padj(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            ids = [r[0] for r in conn.execute(
                "SELECT region_id FROM atac_differential ORDER BY region_id"
            )]
        self.assertEqual(ids, ["peak_000001", "peak_000003"])

    def test_results_index_gets_the_unparsed_files(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            rows = conn.execute(
                "SELECT sample_id, result_type, s3_path FROM results ORDER BY s3_path"
            ).fetchall()
            sizes = [r[0] for r in conn.execute("SELECT size_bytes FROM results")]
        self.assertEqual(
            sorted(r["result_type"] for r in rows), ["bigwig", "bigwig", "html", "tsv"]
        )
        by_type = {r["result_type"]: r for r in rows}
        self.assertIsNone(by_type["html"]["sample_id"])        # a run level file
        bigwigs = [r for r in rows if r["result_type"] == "bigwig"]
        self.assertEqual(sorted(r["sample_id"] for r in bigwigs), ["e2_r1", "veh_r1"])
        self.assertTrue(all(s > 0 for s in sizes))

    def test_parsed_files_are_not_in_the_results_index(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            paths = [r[0] for r in conn.execute("SELECT s3_path FROM results")]
        self.assertFalse(any("peak_counts.tsv" in p for p in paths))
        self.assertFalse(any("samplesheet.csv" in p for p in paths))

    def test_foreign_key_check_is_clean(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            self.assertEqual(conn.execute("PRAGMA foreign_key_check").fetchall(), [])


class TestQcSummaryPath(unittest.TestCase):
    """atac_sample_qc from qc/qc_summary.tsv instead of the four files."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = write_fixture(
            Path(self.tmp.name) / "results", add=QC_SUMMARY_FILE
        )
        self.db = make_db(Path(self.tmp.name) / "test.db")

    def load(self):
        args = load_run.build_parser().parse_args(argv_for(self.db, self.root))
        return load_run.load(args)

    def test_the_summary_is_used_when_it_is_there(self):
        _counts, data = self.load()
        self.assertEqual(data["qc_source"], "qc/qc_summary.tsv")

    def test_it_fills_every_qc_column(self):
        self.load()
        with closing(open_db(self.db)) as conn:
            row = conn.execute(
                "SELECT * FROM atac_sample_qc WHERE sample_id = 'veh_r1'"
            ).fetchone()
        self.assertEqual(row["total_reads"], 1000)
        self.assertEqual(row["chrm_reads"], 5)          # chrM in the file
        self.assertEqual(row["n_peaks"], 3)
        self.assertEqual(row["n_tss"], 907)
        self.assertAlmostEqual(row["tss_enrichment"], 12.05)
        self.assertAlmostEqual(row["mean_fragment_length"], 145.7050)   # mean_length
        self.assertAlmostEqual(row["median_fragment_length"], 97.00)
        self.assertAlmostEqual(row["percent_below_100bp"], 50.9111)

    def test_both_paths_give_the_same_rows(self):
        self.load()
        columns = [c for c in load_run.QC_COLUMNS]
        with closing(open_db(self.db)) as conn:
            from_summary = conn.execute(
                f"SELECT sample_id, {', '.join(columns)} FROM atac_sample_qc"
                " ORDER BY sample_id"
            ).fetchall()

        # The same fixture without the summary file takes the four-file path.
        other = tempfile.TemporaryDirectory()
        self.addCleanup(other.cleanup)
        root = write_fixture(Path(other.name) / "results")
        db = make_db(Path(other.name) / "test.db")
        args = load_run.build_parser().parse_args(argv_for(db, root))
        _counts, data = load_run.load(args)
        self.assertNotEqual(data["qc_source"], "qc/qc_summary.tsv")
        with closing(open_db(db)) as conn:
            from_merge = conn.execute(
                f"SELECT sample_id, {', '.join(columns)} FROM atac_sample_qc"
                " ORDER BY sample_id"
            ).fetchall()

        self.assertEqual([tuple(r) for r in from_summary], [tuple(r) for r in from_merge])

    def test_the_four_files_are_indexed_instead_of_parsed(self):
        self.load()
        with closing(open_db(self.db)) as conn:
            paths = [r[0] for r in conn.execute("SELECT s3_path FROM results")]
        # Not read for QC any more, so they belong in the file index.
        self.assertTrue(any(p.endswith("align/veh_r1.qc.tsv") for p in paths))
        self.assertTrue(any(p.endswith("qc/peaks_qc.tsv") for p in paths))
        self.assertTrue(any(p.endswith("tss/tss_enrichment.tsv") for p in paths))
        # The summary itself was read, so it is not in the index.
        self.assertFalse(any(p.endswith("qc/qc_summary.tsv") for p in paths))

    def test_the_four_files_are_not_required_when_the_summary_is_there(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = write_fixture(
            Path(tmp.name) / "results", drop="qc/peaks_qc.tsv", add=QC_SUMMARY_FILE
        )
        db = make_db(Path(tmp.name) / "test.db")
        args = load_run.build_parser().parse_args(argv_for(db, root))
        counts, _data = load_run.load(args)
        self.assertEqual(counts["atac_sample_qc"], 2)

    def test_a_summary_missing_a_sample_stops_the_load(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        short = {
            "qc/qc_summary.tsv": "\n".join(
                QC_SUMMARY_FILE["qc/qc_summary.tsv"].splitlines()[:2]
            ) + "\n"
        }
        root = write_fixture(Path(tmp.name) / "results", add=short)
        db = make_db(Path(tmp.name) / "test.db")
        args = load_run.build_parser().parse_args(argv_for(db, root))
        with self.assertRaises(load_run.LoaderError) as caught:
            load_run.load(args)
        self.assertIn("e2_r1", str(caught.exception))
        with closing(open_db(db)) as conn:
            self.assertEqual(
                conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0], 0
            )

    def test_a_summary_naming_an_unknown_sample_stops_the_load(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        bad = {
            "qc/qc_summary.tsv": QC_SUMMARY_FILE["qc/qc_summary.tsv"].replace(
                "e2_r1\t1200", "ghost_r9\t1200"
            )
        }
        root = write_fixture(Path(tmp.name) / "results", add=bad)
        db = make_db(Path(tmp.name) / "test.db")
        args = load_run.build_parser().parse_args(argv_for(db, root))
        with self.assertRaises(load_run.LoaderError) as caught:
            load_run.load(args)
        self.assertIn("ghost_r9", str(caught.exception))


class TestRepeatLoad(LoaderTestCase):
    def test_loading_twice_replaces_rather_than_doubles(self):
        first, _ = self.run_loader()
        second, _ = self.run_loader()
        self.assertEqual(first, second)
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "atac_fragment_lengths"), 5)
            self.assertEqual(self.count(conn, "results"), 4)
            self.assertEqual(self.count(conn, "runs"), 1)
            self.assertEqual(self.count(conn, "versions"), 1)
            self.assertEqual(conn.execute("PRAGMA foreign_key_check").fetchall(), [])

    def test_the_two_spellings_of_the_tag_do_not_make_two_versions(self):
        self.run_loader()                       # --version 1.1.2
        with_v = [a if a != "1.1.2" else "v1.1.2"
                  for a in argv_for(self.db, self.root)]
        self.assertIn("v1.1.2", with_v)
        load_run.load(load_run.build_parser().parse_args(with_v))
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "versions"), 1)
            self.assertEqual(
                conn.execute("SELECT tag FROM versions").fetchone()[0], "v1.1.2"
            )

    def test_second_load_picks_up_changed_numbers(self):
        self.run_loader()
        path = self.root / "qc" / "peaks_qc.tsv"
        path.write_text(
            path.read_text().replace("\t3\t487\t250\t0.5133", "\t9\t487\t250\t0.5133"),
            encoding="utf-8",
        )
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            n_peaks = conn.execute(
                "SELECT n_peaks FROM atac_sample_qc WHERE sample_id = 'veh_r1'"
            ).fetchone()[0]
        self.assertEqual(n_peaks, 9)


class TestMissingFiles(LoaderTestCase):
    def assert_stops_and_changes_nothing(self, dropped):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = write_fixture(Path(tmp.name) / "results", drop=dropped)
        db = make_db(Path(tmp.name) / "test.db")
        args = load_run.build_parser().parse_args(argv_for(db, root))
        with self.assertRaises(load_run.LoaderError) as caught:
            load_run.load(args)
        self.assertIn(dropped, str(caught.exception))
        with closing(open_db(db)) as conn:
            for table in ("samples", "atac_sample_qc", "atac_regions", "results", "runs"):
                self.assertEqual(self.count(conn, table), 0, f"{table} was written")

    def test_missing_run_level_file(self):
        self.assert_stops_and_changes_nothing("counts/peak_counts.tsv")

    def test_missing_samplesheet(self):
        self.assert_stops_and_changes_nothing("samplesheet/samplesheet.csv")

    def test_missing_per_sample_file(self):
        self.assert_stops_and_changes_nothing("align/e2_r1.qc.tsv")

    def test_missing_fragment_summary(self):
        self.assert_stops_and_changes_nothing(
            "fragment_lengths/e2_r1.fragment_summary.tsv"
        )

    def test_unknown_run_without_create_run_changes_nothing(self):
        args = load_run.build_parser().parse_args([
            "--db", str(self.db), "--results", str(self.root), "--run-id", "7",
        ])
        with self.assertRaises(load_run.LoaderError) as caught:
            load_run.load(args)
        self.assertIn("--create-run", str(caught.exception))
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "samples"), 0)


class TestBatchJobTimes(LoaderTestCase):
    """--batch-job-id fills the three run times from describe-jobs."""

    def run_row(self):
        with closing(open_db(self.db)) as conn:
            return conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()

    def test_the_two_times_are_stored(self):
        self.run_loader()
        run = self.run_row()
        self.assertEqual(run["started_at"], "2026-12-11 21:43:17")
        self.assertEqual(run["finished_at"], "2026-12-11 21:48:41")

    def test_submitted_at_comes_from_created_at(self):
        """ATAC-76: the time the job was submitted, not the time of the load.

        createdAt is when the job was put on the queue, which is earlier than
        startedAt, when a host picked it up.
        """
        self.run_loader()
        run = self.run_row()
        self.assertEqual(run["submitted_at"], "2026-12-11 21:36:40")
        self.assertNotEqual(run["submitted_at"], run["started_at"])
        self.assertLess(run["submitted_at"], run["started_at"])

    def test_submitted_at_is_not_the_load_time(self):
        """The row is not stamped with now, however long after the run it loads."""
        today = datetime.now(timezone.utc).strftime("%Y-%m-%d")
        self.run_loader()
        self.assertNotEqual(self.run_row()["submitted_at"][:10], today)

    def test_a_job_without_created_at_leaves_submitted_at_alone(self):
        no_created = {k: v for k, v in FAKE_JOB.items() if k != "createdAt"}
        with replaced_describe(lambda job_id, profile=None: no_created):
            self.run_loader()
        run = self.run_row()
        # submitted_at is NOT NULL, so the row keeps the default it was made
        # with rather than losing the only value it has.
        self.assertIsNotNone(run["submitted_at"])
        self.assertEqual(run["started_at"], "2026-12-11 21:43:17")

    def test_a_repeat_load_keeps_the_job_time(self):
        self.run_loader()
        first = self.run_row()["submitted_at"]
        self.run_loader()
        self.assertEqual(self.run_row()["submitted_at"], first)

    def test_a_running_job_has_no_finished_at(self):
        running = {k: v for k, v in FAKE_JOB.items() if k != "stoppedAt"}
        with replaced_describe(lambda job_id, profile=None: running):
            self.run_loader()
        run = self.run_row()
        self.assertEqual(run["started_at"], "2026-12-11 21:43:17")
        self.assertIsNone(run["finished_at"])

    def test_a_queued_job_has_neither(self):
        queued = {"jobId": FAKE_JOB["jobId"], "status": "RUNNABLE"}
        with replaced_describe(lambda job_id, profile=None: queued):
            self.run_loader()
        run = self.run_row()
        self.assertIsNone(run["started_at"])
        self.assertIsNone(run["finished_at"])

    def test_without_the_flag_both_stay_null(self):
        argv = [
            "--db", str(self.db), "--results", str(self.root), "--run-id", "1",
            "--create-run", "--version", "1.1.2",
        ]
        load_run.load(load_run.build_parser().parse_args(argv))
        run = self.run_row()
        self.assertIsNone(run["started_at"])
        self.assertIsNone(run["finished_at"])
        # Nothing to ask, so submitted_at stays the schema default, which is
        # the time of the load.
        self.assertEqual(
            run["submitted_at"][:10], datetime.now(timezone.utc).strftime("%Y-%m-%d")
        )

    def test_an_unknown_job_stops_the_load_before_anything_is_written(self):
        argv = [
            "--db", str(self.db), "--results", str(self.root), "--run-id", "1",
            "--create-run", "--version", "1.1.2",
            "--batch-job-id", "no-such-job",
        ]
        args = load_run.build_parser().parse_args(argv)
        with self.assertRaises(load_run.LoaderError) as caught:
            load_run.load(args)
        self.assertIn("no-such-job", str(caught.exception))
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "samples"), 0)
            self.assertEqual(self.count(conn, "runs"), 0)

    def test_the_parameters_become_run_settings(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            rows = conn.execute(
                "SELECT name, value FROM run_settings WHERE run_id = 1 ORDER BY name"
            ).fetchall()
        self.assertEqual(
            [(r["name"], r["value"]) for r in rows],
            [("bt2_prefix", "region"), ("macs_gsize", "12000000"), ("min_samples", "3")],
        )

    def test_workdir_is_skipped(self):
        self.run_loader()
        with closing(open_db(self.db)) as conn:
            names = [r[0] for r in conn.execute("SELECT name FROM run_settings")]
        self.assertIn("min_samples", names)
        self.assertNotIn("workdir", names)

    def test_a_repeat_load_replaces_the_settings(self):
        self.run_loader()
        changed = dict(FAKE_JOB, parameters={"min_samples": "4", "workdir": "/tmp/work"})
        with replaced_describe(lambda job_id, profile=None: changed):
            self.run_loader()
        with closing(open_db(self.db)) as conn:
            rows = conn.execute(
                "SELECT name, value FROM run_settings WHERE run_id = 1 ORDER BY name"
            ).fetchall()
        # One row, the new value, and the settings the job no longer has are gone.
        self.assertEqual([(r["name"], r["value"]) for r in rows], [("min_samples", "4")])

    def test_a_job_with_no_parameters_writes_no_settings(self):
        bare = {k: v for k, v in FAKE_JOB.items() if k != "parameters"}
        with replaced_describe(lambda job_id, profile=None: bare):
            self.run_loader()
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "run_settings"), 0)

    def test_without_the_flag_no_settings_are_written(self):
        argv = [
            "--db", str(self.db), "--results", str(self.root), "--run-id", "1",
            "--create-run", "--version", "1.1.2",
        ]
        load_run.load(load_run.build_parser().parse_args(argv))
        with closing(open_db(self.db)) as conn:
            self.assertEqual(self.count(conn, "run_settings"), 0)

    def test_settings_are_counted_in_the_summary(self):
        counts, _data = self.run_loader()
        self.assertEqual(counts["run_settings"], 3)

    def test_epoch_ms_to_text(self):
        self.assertEqual(load_run.epoch_ms_to_text(1797025397000), "2026-12-11 21:43:17")
        self.assertIsNone(load_run.epoch_ms_to_text(None))

    def test_the_times_are_refreshed_on_a_repeat_load(self):
        self.run_loader()
        later = dict(FAKE_JOB, startedAt=1797025397000, stoppedAt=1797026000000)
        with replaced_describe(lambda job_id, profile=None: later):
            self.run_loader()
        self.assertEqual(self.run_row()["finished_at"], "2026-12-11 21:53:20")


class TestHelpers(unittest.TestCase):
    def test_sample_of_prefers_the_longest_match(self):
        ids = ["veh_r1", "veh_r1_extra"]
        self.assertEqual(load_run.sample_of("coverage/veh_r1.cpm.bw", ids), "veh_r1")
        self.assertEqual(
            load_run.sample_of("coverage/veh_r1_extra.cpm.bw", ids), "veh_r1_extra"
        )
        self.assertIsNone(load_run.sample_of("multiqc/multiqc_report.html", ids))

    def test_result_type_of(self):
        self.assertEqual(load_run.result_type_of("coverage/veh_r1.cpm.bw"), "bigwig")
        self.assertEqual(load_run.result_type_of("filtered/veh_r1.filtered.bam"), "bam")
        self.assertEqual(load_run.result_type_of("filtered/veh_r1.filtered.bam.bai"), "bam_index")
        self.assertEqual(load_run.result_type_of("peaks/veh_r1.narrowPeak"), "narrowPeak")
        self.assertEqual(load_run.result_type_of("trim/veh_r1.fastp.json"), "fastp_report")

    def test_normalise_tag_matches_the_project_spelling(self):
        self.assertEqual(load_run.normalise_tag("1.1.2"), "v1.1.2")
        self.assertEqual(load_run.normalise_tag("v1.1.2"), "v1.1.2")
        self.assertEqual(load_run.normalise_tag(" 1.1.2 "), "v1.1.2")

    def test_num_treats_the_file_spellings_of_blank_as_none(self):
        for blank in ("", " ", "NA", "NaN", "None"):
            self.assertIsNone(load_run.num(blank))
        self.assertEqual(load_run.num("12", int), 12)
        self.assertAlmostEqual(load_run.num("1.5"), 1.5)


if __name__ == "__main__":
    unittest.main(verbosity=2)
