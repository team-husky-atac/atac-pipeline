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
    image_uri     TEXT NOT NULL,
    job_definition_arn TEXT,
    released_at   TEXT NOT NULL DEFAULT (datetime('now')),
    UNIQUE (pipeline_id, tag)
);

CREATE TABLE version_settings (
    setting_id     INTEGER PRIMARY KEY AUTOINCREMENT,
    version_id     INTEGER NOT NULL REFERENCES versions(version_id),
    name           TEXT NOT NULL,
    default_value  TEXT NOT NULL,
    allowed_values  TEXT,
    UNIQUE (version_id, name)
);

CREATE TABLE runs (
    run_id        INTEGER PRIMARY KEY AUTOINCREMENT,
    version_id    INTEGER NOT NULL REFERENCES versions(version_id),
    submitted_by  TEXT NOT NULL,
    s3_input_path TEXT NOT NULL,
    s3_output_path TEXT NOT NULL,
    batch_job_id  TEXT,
    status        TEXT NOT NULL DEFAULT 'SUBMITTED',
    submitted_at  TEXT NOT NULL DEFAULT (datetime('now')),
    finished_at   TEXT
);

CREATE TABLE run_settings (
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    name          TEXT NOT NULL,
    value         TEXT NOT NULL,
    PRIMARY KEY (run_id, name)
);

CREATE TABLE samples (
    sample_id     INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    sample_name   TEXT NOT NULL,
    condition     TEXT,
    replicate     TEXT
);

CREATE TABLE results (
    result_id     INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id     INTEGER REFERENCES samples(sample_id),
    result_type   TEXT NOT NULL,
    s3_path       TEXT NOT NULL
);

CREATE TABLE run_metrics (
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id     INTEGER REFERENCES samples(sample_id),
    metric_name   TEXT NOT NULL,
    metric_value  REAL NOT NULL,
    PRIMARY KEY (run_id, sample_id, metric_name)
);

CREATE INDEX idx_versions_pipeline ON versions(pipeline_id);
CREATE INDEX idx_runs_version ON runs(version_id);
CREATE INDEX idx_samples_run ON samples(run_id);
CREATE INDEX idx_results_run ON results(run_id);
CREATE INDEX idx_metrics_run ON run_metrics(run_id);
