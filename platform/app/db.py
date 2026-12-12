"""
Thin data-access layer for the New run form (ATAC-56) and the results page.
Talks to the local SQLite platform DB (db/atac_platform.db, schema in db/schema.sql).
"""

import sqlite3
import os

# ATAC_DB=<file> --> use another database (e.g. one built and loaded with the ATAC-60 loader); default unchanged
DB_PATH = os.environ.get("ATAC_DB") or os.path.join(os.path.dirname(__file__), "..", "db", "atac_platform.db")


def get_conn():
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    return conn


def list_pipelines():
    with get_conn() as conn:
        return conn.execute("SELECT pipeline_id, name, description FROM pipelines").fetchall()


def list_versions(pipeline_id):
    with get_conn() as conn:
        return conn.execute(
            "SELECT version_id, tag FROM versions WHERE pipeline_id = ? ORDER BY released_at",
            (pipeline_id,),
        ).fetchall()


def get_version_settings(version_id):
    """Returns the configurable settings for a version, e.g. min_samples."""
    with get_conn() as conn:
        return conn.execute(
            """SELECT setting_id, name, default_value, allowed_values
               FROM version_settings WHERE version_id = ?""",
            (version_id,),
        ).fetchall()


def create_run(version_id, submitted_by, s3_input_path, s3_output_path, setting_overrides=None):
    """
    Inserts a new run row (status SUBMITTED) plus any run_setting overrides
    (e.g. min_samples=3 instead of the version default). Returns run_id.
    Does NOT submit to AWS Batch -- that's wired in separately (ATAC-56 step 2).
    """
    setting_overrides = setting_overrides or {}
    with get_conn() as conn:
        cur = conn.execute(
            """INSERT INTO runs (version_id, submitted_by, s3_input_path, s3_output_path, status)
               VALUES (?, ?, ?, ?, 'SUBMITTED')""",
            (version_id, submitted_by, s3_input_path, s3_output_path),
        )
        run_id = cur.lastrowid
        for name, value in setting_overrides.items():
            conn.execute(
                "INSERT INTO run_settings (run_id, name, value) VALUES (?, ?, ?)",
                (run_id, name, str(value)),
            )
        conn.commit()
        return run_id


def set_run_batch_job(run_id, batch_job_id, status="RUNNING"):
    with get_conn() as conn:
        conn.execute(
            "UPDATE runs SET batch_job_id = ?, status = ? WHERE run_id = ?",
            (batch_job_id, status, run_id),
        )
        conn.commit()


def list_recent_s3_input_paths(limit=20):
    """Distinct S3 input paths used by previous runs, most recent first."""
    with get_conn() as conn:
        rows = conn.execute(
            """SELECT s3_input_path FROM runs
               WHERE s3_input_path IS NOT NULL AND s3_input_path != ''
               GROUP BY s3_input_path
               ORDER BY MAX(submitted_at) DESC
               LIMIT ?""",
            (limit,),
        ).fetchall()
        return [r["s3_input_path"] for r in rows]


def list_recent_s3_output_paths(limit=20):
    """Distinct S3 output paths used by previous runs, most recent first."""
    with get_conn() as conn:
        rows = conn.execute(
            """SELECT s3_output_path FROM runs
               WHERE s3_output_path IS NOT NULL AND s3_output_path != ''
               GROUP BY s3_output_path
               ORDER BY MAX(submitted_at) DESC
               LIMIT ?""",
            (limit,),
        ).fetchall()
        return [r["s3_output_path"] for r in rows]


def list_runs():
    with get_conn() as conn:
        return conn.execute(
            """SELECT r.run_id, v.tag, r.submitted_by, r.status, r.submitted_at, r.batch_job_id
               FROM runs r JOIN versions v ON r.version_id = v.version_id
               ORDER BY r.submitted_at DESC"""
        ).fetchall()


def get_run(run_id):
    with get_conn() as conn:
        run = conn.execute(
            """SELECT r.*, v.tag, v.job_definition_arn, p.name AS pipeline_name
               FROM runs r
               JOIN versions v ON r.version_id = v.version_id
               JOIN pipelines p ON v.pipeline_id = p.pipeline_id
               WHERE r.run_id = ?""",
            (run_id,),
        ).fetchone()
        settings = conn.execute(
            "SELECT name, value FROM run_settings WHERE run_id = ?", (run_id,)
        ).fetchall()
        # run_metrics is gone: ATAC-48 replaced it with typed atac_* tables.
        # This unpivots the five headline QC numbers back into the same
        # sample_id / metric_name / metric_value shape, so results.py needs
        # no edit. Metrics that are NULL for a sample are left out.
        metrics = conn.execute(
            """SELECT sample_id, metric_name, metric_value FROM (
                   SELECT sample_id, 'n_peaks' AS metric_name, n_peaks AS metric_value
                       FROM atac_sample_qc WHERE run_id = ?
                   UNION ALL SELECT sample_id, 'frip',               frip
                       FROM atac_sample_qc WHERE run_id = ?
                   UNION ALL SELECT sample_id, 'total_fragments',    total_fragments
                       FROM atac_sample_qc WHERE run_id = ?
                   UNION ALL SELECT sample_id, 'alignment_rate_pct', alignment_rate_pct
                       FROM atac_sample_qc WHERE run_id = ?
                   UNION ALL SELECT sample_id, 'duplicate_pct',      duplicate_pct
                       FROM atac_sample_qc WHERE run_id = ?
                   UNION ALL SELECT sample_id, 'chrm_pct',           chrm_pct
                       FROM atac_sample_qc WHERE run_id = ?
               ) WHERE metric_value IS NOT NULL ORDER BY sample_id, metric_name""",
            (run_id,) * 6,
        ).fetchall()
        results = conn.execute(
            "SELECT result_type, s3_path FROM results WHERE run_id = ?", (run_id,)
        ).fetchall()
        return {
            "run": run,
            "settings": settings,
            "metrics": metrics,
            "results": results,
        }


def list_active_batch_jobs():
    """Runs that have a Batch job but aren't in a terminal state yet, for status polling."""
    with get_conn() as conn:
        return conn.execute(
            """SELECT run_id, batch_job_id FROM runs
               WHERE batch_job_id IS NOT NULL AND batch_job_id != ''
               AND status NOT IN ('SUCCEEDED', 'FAILED')"""
        ).fetchall()


def update_run_status(run_id, status):
    # run reaches SUCCEEDED or FAILED --> stamp finished_at once (ATAC-58); the loader can later
    # replace it with Batch's own stop time
    with get_conn() as conn:
        conn.execute(
            """UPDATE runs SET status = ?,
                   finished_at = CASE WHEN ? IN ('SUCCEEDED', 'FAILED') AND finished_at IS NULL
                                      THEN datetime('now') ELSE finished_at END
               WHERE run_id = ?""",
            (status, status, run_id),
        )
        conn.commit()
