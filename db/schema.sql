-- Platform schema: pipelines, versions, runs, samples, results
-- Supports both the ATAC-seq and variant-call pipelines.

CREATE TABLE pipelines (
    pipeline_id   INTEGER PRIMARY KEY AUTOINCREMENT,
    name          TEXT NOT NULL UNIQUE,      -- 'atac-seq', 'variant-call'
    description   TEXT
);

CREATE TABLE versions (
    version_id    INTEGER PRIMARY KEY AUTOINCREMENT,
    pipeline_id   INTEGER NOT NULL REFERENCES pipelines(pipeline_id),
    tag           TEXT NOT NULL,             -- 'v1.0.0', 'v1.1.0'
    image_uri     TEXT NOT NULL,             -- ECR image URI for this tag
    job_definition_arn TEXT,                 -- Batch job definition for this version
    released_at   TEXT NOT NULL DEFAULT (datetime('now')),
    UNIQUE (pipeline_id, tag)
);

-- A version can expose zero or more run-time settings (e.g. v1.1.0's min_samples).
-- v1.0.0 simply has no rows here, so the New run form shows nothing extra for it.
CREATE TABLE version_settings (
    setting_id     INTEGER PRIMARY KEY AUTOINCREMENT,
    version_id     INTEGER NOT NULL REFERENCES versions(version_id),
    name           TEXT NOT NULL,            -- 'min_samples'
    default_value  TEXT NOT NULL,            -- '2'
    allowed_values  TEXT,                    -- e.g. '2,3,4,5,6' (comma list) or NULL for free entry
    UNIQUE (version_id, name)
);

CREATE TABLE runs (
    run_id        INTEGER PRIMARY KEY AUTOINCREMENT,
    version_id    INTEGER NOT NULL REFERENCES versions(version_id),
    submitted_by  TEXT NOT NULL,
    s3_input_path TEXT NOT NULL,             -- S3 prefix holding the samplesheet + fastqs
    s3_output_path TEXT NOT NULL,            -- S3 prefix the results are written to
    batch_job_id  TEXT,                      -- AWS Batch job ID, once submitted
    status        TEXT NOT NULL DEFAULT 'SUBMITTED',  -- SUBMITTED, RUNNING, SUCCEEDED, FAILED
    submitted_at  TEXT NOT NULL DEFAULT (datetime('now')),
    finished_at   TEXT
);

-- The actual setting values used for one run (e.g. this run's min_samples=3),
-- so the results page and run history can show what was actually used.
CREATE TABLE run_settings (
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    name          TEXT NOT NULL,
    value         TEXT NOT NULL,
    PRIMARY KEY (run_id, name)
);

CREATE TABLE samples (
    sample_id     INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    sample_name   TEXT NOT NULL,             -- 'veh_r1', 'e2_r1', ...
    condition     TEXT,                      -- 'vehicle', 'E2' (ATAC-seq only; NULL for variant-call)
    replicate     TEXT
);

-- One row per named output file a run produces, at either run level
-- (sample_id NULL) or sample level (e.g. each sample's FastQC report).
CREATE TABLE results (
    result_id     INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id     INTEGER REFERENCES samples(sample_id),
    result_type   TEXT NOT NULL,             -- 'fastqc_html', 'alignment_qc', 'peaks_narrowpeak',
                                              -- 'consensus_peaks', 'frip', 'pca_plot', 'motif_report', ...
    s3_path       TEXT NOT NULL
);

-- Scalar numbers the results/history pages show directly, without opening a
-- file (e.g. regions kept after the min_samples filter, FRiP, alignment rate).
CREATE TABLE run_metrics (
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id     INTEGER REFERENCES samples(sample_id),  -- NULL for a run-level metric
    metric_name   TEXT NOT NULL,            -- 'regions_kept', 'frip', 'alignment_rate_pct', ...
    metric_value  REAL NOT NULL,
    PRIMARY KEY (run_id, sample_id, metric_name)
);

CREATE INDEX idx_versions_pipeline ON versions(pipeline_id);
CREATE INDEX idx_runs_version ON runs(version_id);
CREATE INDEX idx_samples_run ON samples(run_id);
CREATE INDEX idx_results_run ON results(run_id);
CREATE INDEX idx_metrics_run ON run_metrics(run_id);
