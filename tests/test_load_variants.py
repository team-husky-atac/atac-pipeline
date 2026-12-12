#!/usr/bin/env python3
"""
ATAC-64: tests for platform/db/load_variants.py.

Builds a tiny variant-call results folder in a temp directory, a hand written
VCF of nine records and a manifest for two samples, and loads it into a
database made from platform/db/schema.sql. No S3 and no AWS credentials, so
CI can run this.

    python -m unittest tests.test_load_variants   (or: pytest tests/test_load_variants.py)
"""

import gzip
import json
import sqlite3
import sys
import tempfile
import unittest
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "platform" / "db"))

import load_run  # noqa: E402
import load_variants  # noqa: E402

SCHEMA = REPO / "platform" / "db" / "schema.sql"

# The fixture job every argv_for load asks about, when it asks at all.
# Epoch milliseconds, the way Batch reports them: started 2026-12-12
# 18:20:40 UTC, stopped 18:24:37 UTC.
FAKE_JOB = {
    "jobId": "test-vc-job-0001",
    "status": "SUCCEEDED",
    "createdAt": 1797099552000,
    "startedAt": 1797099640000,
    "stoppedAt": 1797099877000,
    # Spelled the way Batch returns them, workdir included, so the loader has
    # something to skip.
    "parameters": {
        "ref_name": "smoke.fa",
        "region": "smoke_1mb",
        "threads": "2",
        "samplesheet": "s3://bucket/variant-call/smoke/samplesheet.csv",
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


SAMPLES = ["smoke_01", "smoke_02"]

# Nine records on one contig, covering what the loader has to tell apart.
#
#   100  a plain SNV that passed
#   200  an insertion
#   300  a deletion that a filter caught
#   400  multiallelic: a SNV and an insertion at one position
#   500  QUAL '.', which is not a quality of zero
#   600  FILTER '.', which is not the same as PASS
#   700  the * that marks a spanning deletion, so OTHER
#   800  a symbolic allele, so OTHER
#   900  no ALT at all, a reference call, which is not a variant
VCF_BODY = "\n".join(
    [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=SOR3,Description="SOR > 3.0">',
        "##contig=<ID=smoke_1mb,length=1000001>",
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsmoke_01\tsmoke_02",
        "smoke_1mb\t100\t.\tA\tG\t50.5\tPASS\tDP=30\tGT\t0/1\t0/0",
        "smoke_1mb\t200\t.\tA\tAT\t60.0\tPASS\tDP=31\tGT\t0/1\t0/0",
        "smoke_1mb\t300\t.\tAT\tA\t70.0\tSOR3\tDP=32\tGT\t0/1\t1/1",
        "smoke_1mb\t400\t.\tC\tT,CTT\t80.0\tPASS\tDP=33\tGT\t1/2\t0/0",
        "smoke_1mb\t500\t.\tG\tA\t.\tPASS\tDP=34\tGT\t0/1\t0/0",
        "smoke_1mb\t600\t.\tG\tC\t90.0\t.\tDP=35\tGT\t0/1\t0/0",
        "smoke_1mb\t700\t.\tG\t*\t95.0\tPASS\tDP=36\tGT\t0/1\t0/0",
        "smoke_1mb\t800\t.\tG\t<NON_REF>\t99.0\tPASS\tDP=37\tGT\t0/1\t0/0",
        "smoke_1mb\t900\t.\tG\t.\t20.0\tPASS\tDP=38\tGT\t0/0\t0/0",
    ]
) + "\n"

MANIFEST = {
    "pipeline": {
        "name": "variant-call",
        "version": "1.1.1",
        "implementation": "aws-batch",
        "run_id": "2026-12-12T18:20:40Z-test",
        "started_at": "2026-12-12T18:20:40Z",
        "finished_at": "2026-12-12T18:24:37Z",
        "exit_status": "success",
    },
    "platform": {"kind": "aws-batch", "batch_job_id": FAKE_JOB["jobId"]},
    "reference": {"genome": "smoke.fa"},
    "samples": [
        {"sample_id": "smoke_01", "library_type": "paired", "condition": "unaffected"},
        {"sample_id": "smoke_02", "library_type": "paired", "condition": "affected"},
    ],
    "outputs": [
        {
            "stage": "analyze",
            "type": "vcf",
            "path": "cohort.filtered.vcf.gz",
            "checksum": "sha256:" + "a" * 64,
        },
        {
            "stage": "analyze",
            "type": "vcf_index",
            "path": "cohort.filtered.vcf.gz.tbi",
            "checksum": "sha256:" + "b" * 64,
        },
        {
            "stage": "qc_report",
            "type": "multiqc",
            "path": "multiqc_report.html",
            "checksum": "sha256:" + "c" * 64,
        },
    ],
    "metrics": [],
    "tools": {"gatk": "4.6.2.0"},
}


def write_fixture(root, vcf_body=VCF_BODY, manifest=None, gzipped=True):
    """A results folder on disk, the way a finished run publishes one."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(json.dumps(MANIFEST)) if manifest is None else manifest

    vcf_name = None
    for output in manifest.get("outputs") or []:
        if output.get("type") == "vcf":
            vcf_name = output["path"]
    if vcf_name is not None:
        if gzipped:
            (root / vcf_name).write_bytes(gzip.compress(vcf_body.encode("utf-8")))
        else:
            (root / vcf_name).write_text(vcf_body, encoding="utf-8")

    (root / "cohort.filtered.vcf.gz.tbi").write_bytes(b"\x00tbi placeholder")
    (root / "multiqc_report.html").write_text("<html>smoke</html>", encoding="utf-8")
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return root


def make_db(path):
    conn = sqlite3.connect(path)
    conn.execute("PRAGMA foreign_keys = ON")
    conn.executescript(SCHEMA.read_text(encoding="utf-8"))
    conn.commit()
    conn.close()
    return path


@contextmanager
def open_db(path):
    conn = sqlite3.connect(path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    try:
        yield conn
    finally:
        conn.close()


def argv_for(db, results, extra=()):
    return [
        "--db", str(db),
        "--results", str(results),
        "--run-id", "1",
        "--create-run",
        "--version", "1.1.1",
        "--job-definition", "variant-call:5",
        "--status", "SUCCEEDED",
        "--input-path", "s3://bucket/variant-call/smoke/samplesheet.csv",
    ] + list(extra)


class LoaderTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = write_fixture(Path(self.tmp.name) / "results")
        self.db = make_db(Path(self.tmp.name) / "test.db")
        self.addCleanup(self.tmp.cleanup)

    def run_loader(self, extra=(), results=None):
        argv = argv_for(self.db, results or self.root, extra)
        args = load_variants.build_parser().parse_args(argv)
        return load_variants.load(args)

    def count(self, conn, table):
        return conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]

    def variants(self, conn):
        return conn.execute(
            "SELECT chrom, pos, ref, alt, qual, filter, var_type FROM variants"
            " ORDER BY pos, alt"
        ).fetchall()


class TestLoad(LoaderTestCase):
    def test_row_counts(self):
        counts, data = self.run_loader()
        self.assertEqual(counts["samples"], 2)
        self.assertEqual(counts["results"], 4)
        self.assertEqual(counts["variants"], 9)
        self.assertEqual(data["records"], 9)

    def test_rows_land_in_the_database(self):
        self.run_loader()
        with open_db(self.db) as conn:
            self.assertEqual(self.count(conn, "samples"), 2)
            self.assertEqual(self.count(conn, "results"), 4)
            self.assertEqual(self.count(conn, "variants"), 9)
            self.assertEqual(self.count(conn, "runs"), 1)

    def test_one_row_per_alt_allele(self):
        self.run_loader()
        with open_db(self.db) as conn:
            at400 = conn.execute(
                "SELECT alt, var_type FROM variants WHERE pos = 400 ORDER BY alt"
            ).fetchall()
        self.assertEqual([r["alt"] for r in at400], ["CTT", "T"])
        self.assertEqual([r["var_type"] for r in at400], ["INDEL", "SNV"])

    def test_var_type_split(self):
        self.run_loader()
        with open_db(self.db) as conn:
            counts = dict(
                conn.execute(
                    "SELECT var_type, COUNT(*) FROM variants GROUP BY var_type"
                ).fetchall()
            )
        self.assertEqual(counts, {"SNV": 4, "INDEL": 3, "OTHER": 2})

    def test_symbolic_and_star_alleles_are_other(self):
        self.run_loader()
        with open_db(self.db) as conn:
            rows = conn.execute(
                "SELECT pos, alt, var_type FROM variants WHERE pos IN (700, 800)"
                " ORDER BY pos"
            ).fetchall()
        self.assertEqual([r["alt"] for r in rows], ["*", "<NON_REF>"])
        self.assertEqual([r["var_type"] for r in rows], ["OTHER", "OTHER"])

    def test_missing_qual_is_null_not_zero(self):
        self.run_loader()
        with open_db(self.db) as conn:
            row = conn.execute("SELECT qual FROM variants WHERE pos = 500").fetchone()
            passed = conn.execute("SELECT qual FROM variants WHERE pos = 100").fetchone()
        self.assertIsNone(row["qual"])
        self.assertAlmostEqual(passed["qual"], 50.5)

    def test_unfiltered_is_null_and_pass_is_kept(self):
        self.run_loader()
        with open_db(self.db) as conn:
            rows = {
                r["pos"]: r["filter"]
                for r in conn.execute("SELECT pos, filter FROM variants").fetchall()
            }
        self.assertIsNone(rows[600])
        self.assertEqual(rows[100], "PASS")
        self.assertEqual(rows[300], "SOR3")

    def test_reference_call_is_not_a_variant(self):
        self.run_loader()
        with open_db(self.db) as conn:
            self.assertEqual(self.count(conn, "variants"), 9)
            self.assertIsNone(
                conn.execute("SELECT 1 FROM variants WHERE pos = 900").fetchone()
            )

    def test_samples_come_from_the_manifest(self):
        self.run_loader()
        with open_db(self.db) as conn:
            rows = conn.execute(
                "SELECT sample_id, condition, replicate FROM samples ORDER BY sample_id"
            ).fetchall()
        self.assertEqual([r["sample_id"] for r in rows], SAMPLES)
        self.assertEqual([r["condition"] for r in rows], ["unaffected", "affected"])
        self.assertEqual([r["replicate"] for r in rows], [None, None])

    def test_result_types_come_from_the_manifest(self):
        self.run_loader()
        with open_db(self.db) as conn:
            rows = {
                Path(r["s3_path"]).name: r["result_type"]
                for r in conn.execute("SELECT s3_path, result_type FROM results").fetchall()
            }
        self.assertEqual(rows["cohort.filtered.vcf.gz"], "vcf")
        self.assertEqual(rows["cohort.filtered.vcf.gz.tbi"], "vcf_index")
        self.assertEqual(rows["multiqc_report.html"], "multiqc")
        # Not named by the manifest, so typed by its extension instead.
        self.assertEqual(rows["manifest.json"], "json")

    def test_md5_is_left_null(self):
        """The manifest carries a sha256, which does not belong in a column
        called md5."""
        self.run_loader()
        with open_db(self.db) as conn:
            md5s = [r["md5"] for r in conn.execute("SELECT md5 FROM results").fetchall()]
        self.assertEqual(md5s, [None] * 4)

    def test_sizes_are_recorded(self):
        self.run_loader()
        with open_db(self.db) as conn:
            row = conn.execute(
                "SELECT size_bytes FROM results WHERE s3_path LIKE '%multiqc_report.html'"
            ).fetchone()
        self.assertEqual(row["size_bytes"], len("<html>smoke</html>"))

    def test_run_row(self):
        self.run_loader()
        with open_db(self.db) as conn:
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
            version = conn.execute(
                "SELECT * FROM versions WHERE version_id = ?", (run["version_id"],)
            ).fetchone()
            pipeline = conn.execute(
                "SELECT name FROM pipelines WHERE pipeline_id = ?",
                (version["pipeline_id"],),
            ).fetchone()
        self.assertEqual(pipeline["name"], "variant-call")
        self.assertEqual(version["tag"], "v1.1.1")
        self.assertEqual(version["job_definition_arn"], "variant-call:5")
        self.assertEqual(run["status"], "SUCCEEDED")
        self.assertEqual(
            run["s3_input_path"], "s3://bucket/variant-call/smoke/samplesheet.csv"
        )
        # LocalSource resolves the folder, which on macOS means /private/var.
        self.assertEqual(run["s3_output_path"], str(self.root.resolve()))

    def test_version_image_uri_has_no_account_id(self):
        self.run_loader()
        with open_db(self.db) as conn:
            image = conn.execute("SELECT image_uri FROM versions").fetchone()["image_uri"]
        self.assertIn("<ECR_ACCOUNT>", image)
        self.assertIn("variant-call", image)

    def test_times_come_from_the_manifest_without_a_job(self):
        self.run_loader()
        with open_db(self.db) as conn:
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
        self.assertEqual(run["started_at"], "2026-12-12 18:20:40")
        self.assertEqual(run["finished_at"], "2026-12-12 18:24:37")
        with open_db(self.db) as conn:
            self.assertEqual(self.count(conn, "run_settings"), 0)

    def test_submitted_at_comes_from_created_at(self):
        """ATAC-76: the time the job was submitted, not the time of the load."""
        self.run_loader(extra=["--batch-job-id", FAKE_JOB["jobId"]])
        with open_db(self.db) as conn:
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
        # The job's createdAt to the second, which no clock at load time
        # would land on. It is earlier than startedAt, when a host picked
        # the job up.
        self.assertEqual(run["submitted_at"], "2026-12-12 18:19:12")
        self.assertLess(run["submitted_at"], run["started_at"])

    def test_submitted_at_is_the_load_time_without_a_job(self):
        """The manifest says when the pipeline ran, not when it was submitted,
        so with no job to ask the row keeps the default it was made with."""
        self.run_loader()
        with open_db(self.db) as conn:
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
        self.assertEqual(
            run["submitted_at"][:10], datetime.now(timezone.utc).strftime("%Y-%m-%d")
        )

    def test_a_job_without_created_at_leaves_submitted_at_alone(self):
        no_created = {k: v for k, v in FAKE_JOB.items() if k != "createdAt"}
        with replaced_describe(lambda job_id, profile=None: no_created):
            self.run_loader(extra=["--batch-job-id", FAKE_JOB["jobId"]])
        with open_db(self.db) as conn:
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
        self.assertIsNotNone(run["submitted_at"])
        self.assertEqual(run["started_at"], "2026-12-12 18:20:40")

    def test_a_repeat_load_keeps_the_job_time(self):
        self.run_loader(extra=["--batch-job-id", FAKE_JOB["jobId"]])
        with open_db(self.db) as conn:
            first = conn.execute("SELECT submitted_at FROM runs WHERE run_id = 1").fetchone()[0]
        self.run_loader(extra=["--batch-job-id", FAKE_JOB["jobId"]])
        with open_db(self.db) as conn:
            again = conn.execute("SELECT submitted_at FROM runs WHERE run_id = 1").fetchone()[0]
        self.assertEqual(again, first)

    def test_times_and_settings_come_from_batch_when_a_job_is_given(self):
        counts, _ = self.run_loader(extra=["--batch-job-id", FAKE_JOB["jobId"]])
        self.assertEqual(counts["run_settings"], 4)
        with open_db(self.db) as conn:
            run = conn.execute("SELECT * FROM runs WHERE run_id = 1").fetchone()
            names = [
                r["name"]
                for r in conn.execute(
                    "SELECT name FROM run_settings WHERE run_id = 1 ORDER BY name"
                ).fetchall()
            ]
        self.assertEqual(run["started_at"], "2026-12-12 18:20:40")
        self.assertEqual(run["finished_at"], "2026-12-12 18:24:37")
        # workdir is plumbing, not a setting someone chose.
        self.assertEqual(names, ["ref_name", "region", "samplesheet", "threads"])

    def test_input_path_defaults_to_the_job_samplesheet(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        db = make_db(Path(tmp.name) / "other.db")
        argv = [
            "--db", str(db),
            "--results", str(self.root),
            "--run-id", "1",
            "--create-run",
            "--version", "1.1.1",
            "--batch-job-id", FAKE_JOB["jobId"],
        ]
        args = load_variants.build_parser().parse_args(argv)
        load_variants.load(args)
        with open_db(db) as conn:
            run = conn.execute("SELECT s3_input_path FROM runs WHERE run_id = 1").fetchone()
        self.assertEqual(
            run["s3_input_path"], "s3://bucket/variant-call/smoke/samplesheet.csv"
        )

    def test_plain_vcf_loads_too(self):
        manifest = json.loads(json.dumps(MANIFEST))
        manifest["outputs"][0]["path"] = "cohort.filtered.vcf"
        root = write_fixture(
            Path(self.tmp.name) / "plain", manifest=manifest, gzipped=False
        )
        counts, _ = self.run_loader(results=root)
        self.assertEqual(counts["variants"], 9)

    def test_foreign_key_check_is_clean(self):
        self.run_loader()
        with open_db(self.db) as conn:
            self.assertEqual(conn.execute("PRAGMA foreign_key_check").fetchall(), [])


class TestReload(LoaderTestCase):
    def test_loading_twice_changes_nothing(self):
        first, _ = self.run_loader()
        with open_db(self.db) as conn:
            before = self.variants(conn)
        second, _ = self.run_loader()
        with open_db(self.db) as conn:
            after = self.variants(conn)
            runs = self.count(conn, "runs")
            self.assertEqual(self.count(conn, "results"), 4)
            self.assertEqual(self.count(conn, "samples"), 2)
        self.assertEqual(first, second)
        self.assertEqual([tuple(r) for r in before], [tuple(r) for r in after])
        self.assertEqual(runs, 1)

    def test_reload_follows_the_results(self):
        """A second load of changed results replaces the rows, it does not add."""
        self.run_loader()
        shorter = "\n".join(VCF_BODY.splitlines()[:7]) + "\n"
        write_fixture(self.root, vcf_body=shorter)
        counts, _ = self.run_loader()
        self.assertEqual(counts["variants"], 1)
        with open_db(self.db) as conn:
            self.assertEqual(self.count(conn, "variants"), 1)


class TestRefusals(LoaderTestCase):
    def assert_nothing_written(self):
        with open_db(self.db) as conn:
            self.assertEqual(self.count(conn, "runs"), 0)
            self.assertEqual(self.count(conn, "samples"), 0)
            self.assertEqual(self.count(conn, "results"), 0)
            self.assertEqual(self.count(conn, "variants"), 0)

    def test_missing_manifest(self):
        (self.root / "manifest.json").unlink()
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("manifest.json", str(caught.exception))
        self.assert_nothing_written()

    def test_missing_vcf(self):
        (self.root / "cohort.filtered.vcf.gz").unlink()
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("cohort.filtered.vcf.gz", str(caught.exception))
        self.assert_nothing_written()

    def test_manifest_without_a_vcf_output(self):
        manifest = json.loads(json.dumps(MANIFEST))
        manifest["outputs"] = [o for o in manifest["outputs"] if o["type"] != "vcf"]
        root = write_fixture(Path(self.tmp.name) / "novcf", manifest=manifest)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader(results=root)
        self.assertIn("no output of type vcf", str(caught.exception))
        self.assert_nothing_written()

    def test_manifest_that_is_not_json(self):
        (self.root / "manifest.json").write_text("{not json", encoding="utf-8")
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("not valid JSON", str(caught.exception))
        self.assert_nothing_written()

    def test_manifest_without_samples(self):
        manifest = json.loads(json.dumps(MANIFEST))
        manifest["samples"] = []
        root = write_fixture(Path(self.tmp.name) / "nosamples", manifest=manifest)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader(results=root)
        self.assertIn("no samples", str(caught.exception))
        self.assert_nothing_written()

    def test_vcf_sample_the_manifest_does_not_list(self):
        body = VCF_BODY.replace("\tsmoke_02\n", "\tsmoke_99\n", 1)
        write_fixture(self.root, vcf_body=body)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("smoke_99", str(caught.exception))
        self.assert_nothing_written()

    def test_two_records_for_the_same_allele(self):
        body = VCF_BODY + "smoke_1mb\t100\t.\tA\tG\t50.5\tPASS\tDP=30\tGT\t0/1\t0/0\n"
        write_fixture(self.root, vcf_body=body)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("already in the file", str(caught.exception))
        self.assert_nothing_written()

    def test_no_chrom_header(self):
        body = "\n".join(
            line for line in VCF_BODY.splitlines() if not line.startswith("#CHROM")
        ) + "\n"
        write_fixture(self.root, vcf_body=body)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("#CHROM", str(caught.exception))
        self.assert_nothing_written()

    def test_position_that_the_schema_would_refuse(self):
        body = VCF_BODY + "smoke_1mb\t0\t.\tA\tG\t50.5\tPASS\tDP=30\tGT\t0/1\t0/0\n"
        write_fixture(self.root, vcf_body=body)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("not above zero", str(caught.exception))
        self.assert_nothing_written()

    def test_position_that_is_not_a_number(self):
        body = VCF_BODY + "smoke_1mb\tnine\t.\tA\tG\t50.5\tPASS\tDP=30\tGT\t0/1\t0/0\n"
        write_fixture(self.root, vcf_body=body)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("is not a number", str(caught.exception))
        self.assert_nothing_written()

    def test_record_with_too_few_columns(self):
        body = VCF_BODY + "smoke_1mb\t950\t.\tA\tG\n"
        write_fixture(self.root, vcf_body=body)
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader()
        self.assertIn("at least 8 columns", str(caught.exception))
        self.assert_nothing_written()

    def test_no_input_path_and_no_job(self):
        argv = [
            "--db", str(self.db),
            "--results", str(self.root),
            "--run-id", "1",
            "--create-run",
            "--version", "1.1.1",
        ]
        args = load_variants.build_parser().parse_args(argv)
        with self.assertRaises(load_run.LoaderError) as caught:
            load_variants.load(args)
        self.assertIn("--input-path", str(caught.exception))
        self.assert_nothing_written()

    def test_run_that_does_not_exist_and_was_not_asked_for(self):
        argv = [
            "--db", str(self.db),
            "--results", str(self.root),
            "--run-id", "7",
        ]
        args = load_variants.build_parser().parse_args(argv)
        with self.assertRaises(load_run.LoaderError) as caught:
            load_variants.load(args)
        self.assertIn("--create-run", str(caught.exception))
        self.assert_nothing_written()

    def test_a_batch_job_that_is_not_there_stops_the_load(self):
        def missing(job_id, profile=None):
            raise load_run.LoaderError(f"AWS Batch has no job {job_id}")

        with replaced_describe(missing):
            with self.assertRaises(load_run.LoaderError):
                self.run_loader(extra=["--batch-job-id", "no-such-job"])
        self.assert_nothing_written()

    def test_results_folder_that_is_not_there(self):
        with self.assertRaises(load_run.LoaderError) as caught:
            self.run_loader(results=Path(self.tmp.name) / "nowhere")
        self.assertIn("not found", str(caught.exception))


class TestVarType(unittest.TestCase):
    def test_types(self):
        self.assertEqual(load_variants.var_type_of("A", "G"), "SNV")
        self.assertEqual(load_variants.var_type_of("A", "AT"), "INDEL")
        self.assertEqual(load_variants.var_type_of("AT", "A"), "INDEL")
        self.assertEqual(load_variants.var_type_of("A", "*"), "OTHER")
        self.assertEqual(load_variants.var_type_of("A", "<NON_REF>"), "OTHER")
        self.assertEqual(load_variants.var_type_of("N", "A"), "SNV")
        self.assertEqual(load_variants.var_type_of("", "A"), "OTHER")

    def test_every_type_the_schema_allows(self):
        allowed = {"SNV", "INDEL", "OTHER"}
        for ref, alt in [("A", "G"), ("A", "AT"), ("AT", "A"), ("A", "*"), ("A", "]x]")]:
            self.assertIn(load_variants.var_type_of(ref, alt), allowed)


if __name__ == "__main__":
    unittest.main()
