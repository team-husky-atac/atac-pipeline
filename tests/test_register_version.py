#!/usr/bin/env python3
"""
ATAC-61: tests for platform/db/register_version.py.

Everything here runs against a database built from platform/db/schema.sql in a
temp directory, and the job definition comes from a JSON fixture rather than
AWS, so there are no credentials and no network. The fixture holds the real
parameters and images of atac-pipeline:10 and atac-pipeline:9, with a made up
account number, so the difference between the two revisions is a real one.

    python -m unittest tests.test_register_version   (or: pytest tests/test_register_version.py)
"""

import json
import sqlite3
import sys
import tempfile
import unittest
from contextlib import closing
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "platform" / "db"))

import register_version  # noqa: E402

SCHEMA = REPO / "platform" / "db" / "schema.sql"

# The parameters of atac-pipeline:10, copied from describe-job-definitions.
# No account id here: parameters hold bucket paths only.
REV10_PARAMETERS = {
    "min_samples": "2",
    "samplesheet": "s3://atac-platform-husky/smoke/samplesheet.csv",
    "workdir": "/tmp/work",
    "motifs": "s3://atac-platform-husky/smoke/ref/motifs.meme",
    "gtf": "s3://atac-platform-husky/smoke/ref/region.gtf.gz",
    "bt2_index": "none",
    "macs_gsize": "12000000",
    "bt2_prefix": "region",
    "fasta": "s3://atac-platform-husky/smoke/ref/region.fa.gz",
    "outdir": "s3://atac-platform-husky/runs/default/results",
}

# Revision 9 is the same minus bt2_index, which is the whole point of reading
# the settings off the revision rather than keeping a list by hand.
REV9_PARAMETERS = {k: v for k, v in REV10_PARAMETERS.items() if k != "bt2_index"}

# The real images of those two revisions, digest pinned the way Batch holds
# them, with the account number already replaced here so the repo never carries
# one. What the script does is make that same replacement itself.
ACCOUNT = "123456789012"
REV10_DIGEST = "sha256:72f6fd71eb502c095abda3fac351b3fb5fbb8496a60424cc3aa84e937c6a711a"
REV9_DIGEST = "sha256:3f30570cac7c6b2a83fafef998f728900a02343bdf45db273a97d236538f747d"
REGISTRY = ".dkr.ecr.us-east-2.amazonaws.com/atac-pipeline@"
REV10_IMAGE = ACCOUNT + REGISTRY + REV10_DIGEST
REV9_IMAGE = ACCOUNT + REGISTRY + REV9_DIGEST
REV10_IMAGE_MASKED = "<ECR_ACCOUNT>" + REGISTRY + REV10_DIGEST
REV9_IMAGE_MASKED = "<ECR_ACCOUNT>" + REGISTRY + REV9_DIGEST


def definition_for(name, revision, parameters, image):
    """One job definition, trimmed to the fields the script reads."""
    return {
        "jobDefinitionName": name,
        "revision": revision,
        "status": "ACTIVE",
        "parameters": parameters,
        "containerProperties": {"image": image},
    }


def response_for(name, revision, parameters, image=REV10_IMAGE):
    """What a whole describe-job-definitions response looks like."""
    return {"jobDefinitions": [definition_for(name, revision, parameters, image)]}


# What register() is handed once the response has been read.
REV10 = {"parameters": REV10_PARAMETERS, "image": REV10_IMAGE}
REV9 = {"parameters": REV9_PARAMETERS, "image": REV9_IMAGE}


class Args:
    """Stands in for the parsed command line, so register() can be called."""

    def __init__(self, db, **kwargs):
        self.db = str(db)
        self.pipeline = "atac-seq"
        self.version = "v1.1.2"
        self.job_definition = "atac-pipeline:10"
        self.profile = None
        self.parameters_file = None
        self.image_uri = None
        self.released_at = None
        self.description = None
        for key, value in kwargs.items():
            setattr(self, key, value)


class RegisterVersionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.db = self.root / "platform.db"
        with closing(sqlite3.connect(self.db)) as conn:
            conn.executescript(SCHEMA.read_text())
            conn.commit()

    def rows(self, sql, params=()):
        with closing(sqlite3.connect(self.db)) as conn:
            conn.row_factory = sqlite3.Row
            conn.execute("PRAGMA foreign_keys = ON")
            return [dict(r) for r in conn.execute(sql, params)]

    def settings(self, version_id=1):
        return {
            r["name"]: r["default_value"]
            for r in self.rows(
                "SELECT name, default_value FROM version_settings WHERE version_id = ?",
                (version_id,),
            )
        }

    def write_fixture(self, data, name="params.json"):
        path = self.root / name
        path.write_text(json.dumps(data))
        return str(path)

    # -- the plain path ----------------------------------------------------

    def test_registers_pipeline_version_and_settings(self):
        result = register_version.register(Args(self.db), REV10)

        pipelines = self.rows("SELECT * FROM pipelines")
        self.assertEqual(len(pipelines), 1)
        self.assertEqual(pipelines[0]["name"], "atac-seq")
        self.assertIn("ATAC-seq", pipelines[0]["description"])

        versions = self.rows("SELECT * FROM versions")
        self.assertEqual(len(versions), 1)
        self.assertEqual(versions[0]["tag"], "v1.1.2")
        self.assertEqual(versions[0]["job_definition_arn"], "atac-pipeline:10")
        self.assertTrue(versions[0]["released_at"])
        self.assertTrue(result["new_version"])

    def test_settings_are_the_job_definition_parameters_minus_workdir(self):
        register_version.register(Args(self.db), REV10)
        settings = self.settings()

        self.assertNotIn("workdir", settings)
        self.assertEqual(set(settings), set(REV10_PARAMETERS) - {"workdir"})
        self.assertEqual(len(settings), 9)
        for name, value in settings.items():
            self.assertEqual(value, REV10_PARAMETERS[name])

    def test_settings_come_back_in_form_order(self):
        settings = register_version.settings_from_parameters(REV10_PARAMETERS)
        self.assertEqual(
            [name for name, _ in settings],
            ["min_samples", "fasta", "gtf", "motifs", "bt2_index",
             "bt2_prefix", "macs_gsize", "samplesheet", "outdir"],
        )

    def test_a_parameter_we_have_not_seen_is_registered_too(self):
        parameters = dict(REV10_PARAMETERS, blacklist="s3://bucket/blacklist.bed")
        settings = register_version.settings_from_parameters(parameters)
        names = [name for name, _ in settings]
        self.assertIn("blacklist", names)
        # After the ones we know about, not in the middle of them.
        self.assertEqual(names[-1], "blacklist")

    # -- the image, and keeping the account id out of the database ---------

    def test_image_uri_is_the_job_definitions_own_image_with_no_account_id(self):
        register_version.register(Args(self.db), REV10)
        image_uri = self.rows("SELECT image_uri FROM versions")[0]["image_uri"]

        self.assertEqual(image_uri, REV10_IMAGE_MASKED)
        self.assertNotIn(ACCOUNT, image_uri)
        self.assertTrue(image_uri.startswith("<ECR_ACCOUNT>."))
        # The rest of the image is the job definition's, byte for byte, so the
        # row says which image actually ran rather than guessing from the tag.
        self.assertIn(REV10_DIGEST, image_uri)
        self.assertEqual(image_uri.partition("/")[2], REV10_IMAGE.partition("/")[2])

    def test_two_versions_record_the_images_of_their_own_revisions(self):
        register_version.register(Args(self.db), REV10)
        register_version.register(
            Args(self.db, version="v1.1.1", job_definition="atac-pipeline:9"), REV9
        )
        images = {
            r["tag"]: r["image_uri"] for r in self.rows("SELECT tag, image_uri FROM versions")
        }
        self.assertEqual(images["v1.1.2"], REV10_IMAGE_MASKED)
        self.assertEqual(images["v1.1.1"], REV9_IMAGE_MASKED)
        self.assertNotEqual(images["v1.1.2"], images["v1.1.1"])

    def test_pointing_a_version_at_another_revision_updates_the_image(self):
        register_version.register(Args(self.db), REV10)
        register_version.register(
            Args(self.db, job_definition="atac-pipeline:9"), REV9
        )
        self.assertEqual(
            self.rows("SELECT image_uri FROM versions")[0]["image_uri"],
            REV9_IMAGE_MASKED,
        )

    def test_mask_account_leaves_everything_but_the_account_number(self):
        self.assertEqual(register_version.mask_account(REV10_IMAGE), REV10_IMAGE_MASKED)
        # A digest that happens to hold twelve digits in a row is not touched.
        digits = "sha256:a" + "1" * 12 + "b" * 51
        image = ACCOUNT + ".dkr.ecr.us-east-2.amazonaws.com/atac-pipeline@" + digits
        self.assertEqual(
            register_version.mask_account(image),
            "<ECR_ACCOUNT>.dkr.ecr.us-east-2.amazonaws.com/atac-pipeline@" + digits,
        )

    def test_image_uri_can_be_overridden(self):
        register_version.register(
            Args(self.db, image_uri="ghcr.io/team-husky/atac-pipeline:v1.1.2"), REV10
        )
        self.assertEqual(
            self.rows("SELECT image_uri FROM versions")[0]["image_uri"],
            "ghcr.io/team-husky/atac-pipeline:v1.1.2",
        )

    def test_a_job_definition_with_no_image_is_refused(self):
        with self.assertRaises(register_version.RegisterError) as caught:
            register_version.register(
                Args(self.db), {"parameters": REV10_PARAMETERS, "image": None}
            )
        self.assertIn("--image-uri", str(caught.exception))
        self.assertEqual(self.rows("SELECT * FROM versions"), [])

    def test_a_full_arn_is_stored_as_name_and_revision(self):
        arn = (
            "arn:aws:batch:us-east-2:000000000000:job-definition/atac-pipeline:10"
        )
        register_version.register(
            Args(self.db, job_definition=arn), REV10
        )
        stored = self.rows("SELECT job_definition_arn FROM versions")[0]
        self.assertEqual(stored["job_definition_arn"], "atac-pipeline:10")
        self.assertNotIn("000000000000", stored["job_definition_arn"])

    # -- tags --------------------------------------------------------------

    def test_a_tag_without_v_lands_on_the_same_row(self):
        register_version.register(Args(self.db, version="1.1.2"), REV10)
        register_version.register(Args(self.db, version="v1.1.2"), REV10)
        versions = self.rows("SELECT tag FROM versions")
        self.assertEqual([v["tag"] for v in versions], ["v1.1.2"])

    # -- running it twice --------------------------------------------------

    def test_running_it_twice_updates_rather_than_duplicates(self):
        register_version.register(Args(self.db), REV10)
        first = self.rows("SELECT * FROM versions")[0]
        first_settings = self.rows("SELECT * FROM version_settings")

        result = register_version.register(Args(self.db), REV10)

        self.assertFalse(result["new_version"])
        self.assertEqual(len(self.rows("SELECT * FROM pipelines")), 1)
        versions = self.rows("SELECT * FROM versions")
        self.assertEqual(len(versions), 1)
        self.assertEqual(versions[0]["version_id"], first["version_id"])
        # A version is released once: the date does not move on a re-run.
        self.assertEqual(versions[0]["released_at"], first["released_at"])
        self.assertEqual(len(self.rows("SELECT * FROM version_settings")),
                         len(first_settings))
        self.assertEqual(result["counts"]["unchanged"], 9)
        self.assertEqual(result["counts"]["inserted"], 0)

    def test_a_changed_default_is_updated_in_place(self):
        register_version.register(Args(self.db), REV10)
        setting_id = self.rows(
            "SELECT setting_id FROM version_settings WHERE name = 'min_samples'"
        )[0]["setting_id"]

        changed = dict(REV10, parameters=dict(REV10_PARAMETERS, min_samples="3"))
        result = register_version.register(Args(self.db), changed)

        self.assertEqual(self.settings()["min_samples"], "3")
        self.assertEqual(result["counts"]["updated"], 1)
        self.assertEqual(
            self.rows(
                "SELECT setting_id FROM version_settings WHERE name = 'min_samples'"
            )[0]["setting_id"],
            setting_id,
        )

    def test_pointing_a_version_at_another_revision_drops_a_stale_setting(self):
        register_version.register(Args(self.db), REV10)
        self.assertIn("bt2_index", self.settings())

        result = register_version.register(
            Args(self.db, job_definition="atac-pipeline:9"), REV9
        )

        self.assertNotIn("bt2_index", self.settings())
        self.assertEqual(result["counts"]["removed"], 1)
        self.assertEqual(
            self.rows("SELECT job_definition_arn FROM versions")[0][
                "job_definition_arn"
            ],
            "atac-pipeline:9",
        )

    def test_allowed_values_set_by_hand_survive_a_re_run(self):
        register_version.register(Args(self.db), REV10)
        with closing(sqlite3.connect(self.db)) as conn:
            conn.execute("PRAGMA foreign_keys = ON")
            conn.execute(
                "UPDATE version_settings SET allowed_values = '2,3,4,5,6'"
                " WHERE name = 'min_samples'"
            )
            conn.commit()

        register_version.register(
            Args(self.db),
            dict(REV10, parameters=dict(REV10_PARAMETERS, min_samples="3")),
        )

        row = self.rows(
            "SELECT default_value, allowed_values FROM version_settings"
            " WHERE name = 'min_samples'"
        )[0]
        self.assertEqual(row["allowed_values"], "2,3,4,5,6")
        self.assertEqual(row["default_value"], "3")

    # -- two versions and two pipelines side by side -----------------------

    def test_two_versions_of_one_pipeline_keep_their_own_settings(self):
        register_version.register(Args(self.db), REV10)
        register_version.register(
            Args(self.db, version="v1.1.1", job_definition="atac-pipeline:9"),
            REV9,
        )

        self.assertEqual(len(self.rows("SELECT * FROM pipelines")), 1)
        versions = {v["tag"]: v["version_id"] for v in self.rows("SELECT * FROM versions")}
        self.assertEqual(set(versions), {"v1.1.2", "v1.1.1"})
        self.assertIn("bt2_index", self.settings(versions["v1.1.2"]))
        self.assertNotIn("bt2_index", self.settings(versions["v1.1.1"]))

    def test_a_second_pipeline_gets_its_own_row(self):
        register_version.register(Args(self.db), REV10)
        register_version.register(
            Args(self.db, pipeline="variant-call", version="v0.1.0",
                 job_definition="variant-call:1"),
            {
                "parameters": {"samplesheet": "s3://bucket/sheet.csv",
                               "outdir": "s3://bucket/out"},
                "image": ACCOUNT + ".dkr.ecr.us-east-2.amazonaws.com/variant-call:v0.1.0",
            },
        )

        names = sorted(p["name"] for p in self.rows("SELECT name FROM pipelines"))
        self.assertEqual(names, ["atac-seq", "variant-call"])
        pipelines = {p["name"]: p["pipeline_id"] for p in self.rows("SELECT * FROM pipelines")}
        tags = self.rows(
            "SELECT tag FROM versions WHERE pipeline_id = ?",
            (pipelines["variant-call"],),
        )
        self.assertEqual([t["tag"] for t in tags], ["v0.1.0"])

    def test_description_is_only_used_when_the_pipeline_row_is_made(self):
        register_version.register(
            Args(self.db, description="first wording"), REV10
        )
        register_version.register(
            Args(self.db, description="second wording"), REV10
        )
        self.assertEqual(
            self.rows("SELECT description FROM pipelines")[0]["description"],
            "first wording",
        )

    # -- reading the job definition ----------------------------------------

    def test_parameters_file_takes_a_plain_map(self):
        path = self.write_fixture(REV10_PARAMETERS)
        details = register_version.job_definition_from_file(path, "atac-pipeline:10")
        self.assertEqual(details["parameters"], REV10_PARAMETERS)
        # A plain map carries no container properties, so --image-uri is needed.
        self.assertIsNone(details["image"])

    def test_parameters_file_takes_a_whole_describe_response(self):
        path = self.write_fixture(response_for("atac-pipeline", 10, REV10_PARAMETERS))
        details = register_version.job_definition_from_file(path, "atac-pipeline:10")
        self.assertEqual(details["parameters"], REV10_PARAMETERS)
        self.assertEqual(details["image"], REV10_IMAGE)

    def test_parameters_file_takes_one_job_definition_object(self):
        path = self.write_fixture(
            definition_for("atac-pipeline", 10, REV10_PARAMETERS, REV10_IMAGE)
        )
        details = register_version.job_definition_from_file(path, "atac-pipeline:10")
        self.assertEqual(details["parameters"], REV10_PARAMETERS)
        self.assertEqual(details["image"], REV10_IMAGE)

    def test_the_right_revision_is_picked_out_of_a_multi_definition_response(self):
        data = {
            "jobDefinitions": [
                definition_for("atac-pipeline", 9, REV9_PARAMETERS, REV9_IMAGE),
                definition_for("atac-pipeline", 10, REV10_PARAMETERS, REV10_IMAGE),
            ]
        }
        path = self.write_fixture(data)
        details = register_version.job_definition_from_file(path, "atac-pipeline:10")
        self.assertIn("bt2_index", details["parameters"])
        self.assertEqual(details["image"], REV10_IMAGE)

    def test_parameter_values_are_read_as_text(self):
        path = self.write_fixture({"min_samples": 2, "outdir": "s3://bucket/out"})
        details = register_version.job_definition_from_file(path)
        self.assertEqual(details["parameters"]["min_samples"], "2")

    # -- the things that should stop it ------------------------------------

    def test_a_job_definition_with_no_revision_is_refused(self):
        with self.assertRaises(register_version.RegisterError) as caught:
            register_version.parse_job_definition("atac-pipeline")
        self.assertIn("revision", str(caught.exception))

    def test_a_job_definition_with_a_non_numeric_revision_is_refused(self):
        with self.assertRaises(register_version.RegisterError):
            register_version.parse_job_definition("atac-pipeline:latest")

    def test_an_empty_response_is_refused(self):
        path = self.write_fixture({"jobDefinitions": []})
        with self.assertRaises(register_version.RegisterError) as caught:
            register_version.job_definition_from_file(path, "atac-pipeline:11")
        self.assertIn("atac-pipeline:11", str(caught.exception))

    def test_a_job_definition_with_no_parameters_is_refused(self):
        path = self.write_fixture(response_for("atac-pipeline", 1, {}))
        with self.assertRaises(register_version.RegisterError):
            register_version.job_definition_from_file(path, "atac-pipeline:1")

    def test_parameters_that_are_all_skipped_are_refused(self):
        with self.assertRaises(register_version.RegisterError):
            register_version.settings_from_parameters({"workdir": "/tmp/work"})

    def test_a_missing_database_is_refused(self):
        args = Args(self.root / "not-there.db")
        with self.assertRaises(register_version.LoaderError) as caught:
            register_version.register(args, REV10)
        self.assertIn("database not found", str(caught.exception))

    def test_nothing_is_written_when_the_registration_fails(self):
        register_version.register(Args(self.db), REV10)
        before = self.rows("SELECT * FROM version_settings")
        with self.assertRaises(register_version.RegisterError):
            register_version.register(
                Args(self.db, version="v1.1.3", job_definition="atac-pipeline"),
                REV10,
            )
        self.assertEqual(self.rows("SELECT * FROM version_settings"), before)
        self.assertEqual(len(self.rows("SELECT * FROM versions")), 1)

    # -- the command line --------------------------------------------------

    def test_main_runs_end_to_end_from_a_fixture(self):
        path = self.write_fixture(response_for("atac-pipeline", 10, REV10_PARAMETERS))
        code = register_version.main([
            "--db", str(self.db),
            "--pipeline", "atac-seq",
            "--version", "v1.1.2",
            "--job-definition", "atac-pipeline:10",
            "--parameters-file", path,
        ])
        self.assertEqual(code, 0)
        self.assertEqual(len(self.settings()), 9)
        self.assertEqual(
            self.rows("SELECT image_uri FROM versions")[0]["image_uri"],
            REV10_IMAGE_MASKED,
        )

    def test_main_needs_an_image_uri_when_the_fixture_is_a_plain_map(self):
        path = self.write_fixture(REV10_PARAMETERS)
        code = register_version.main([
            "--db", str(self.db),
            "--version", "v1.1.2",
            "--job-definition", "atac-pipeline:10",
            "--parameters-file", path,
        ])
        self.assertEqual(code, 1)
        self.assertEqual(self.rows("SELECT * FROM versions"), [])

    def test_main_reports_a_failure_rather_than_raising(self):
        path = self.write_fixture({"jobDefinitions": []})
        code = register_version.main([
            "--db", str(self.db),
            "--version", "v1.1.2",
            "--job-definition", "atac-pipeline:10",
            "--parameters-file", path,
        ])
        self.assertEqual(code, 1)

    def test_released_at_can_be_given(self):
        register_version.register(
            Args(self.db, released_at="2026-12-11 09:00:00"), REV10
        )
        self.assertEqual(
            self.rows("SELECT released_at FROM versions")[0]["released_at"],
            "2026-12-11 09:00:00",
        )

    # -- what the form reads -----------------------------------------------

    def test_the_form_query_returns_the_registered_settings(self):
        register_version.register(Args(self.db), REV10)
        rows = self.rows(
            """SELECT p.name AS pipeline, v.tag, s.name, s.default_value
               FROM pipelines p
               JOIN versions v ON v.pipeline_id = p.pipeline_id
               JOIN version_settings s ON s.version_id = v.version_id
               WHERE p.name = 'atac-seq' AND v.tag = 'v1.1.2'"""
        )
        self.assertEqual(len(rows), 9)
        self.assertEqual({r["pipeline"] for r in rows}, {"atac-seq"})


if __name__ == "__main__":
    unittest.main()
