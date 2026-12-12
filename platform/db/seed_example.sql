-- Platform-side fixture for schema_draft.sql: one ATAC pipeline, one released
-- version, one finished run. The atac_* tables are filled by the test from the
-- real ATAC-53 full-run outputs rather than from literals here.
-- No AWS account IDs: the repo must not contain them.

BEGIN;

INSERT INTO pipelines (pipeline_id, name, description) VALUES
  (1, 'atac-seq', 'Bulk ATAC-seq: which regions open or close 30 min after estradiol in MCF-7'),
  (2, 'variant-call', 'Germline variant calling, joint genotyping across a cohort');

-- Tags carry a leading v, and the image uri keeps the account id out of the
-- repo. The example is the released version, v1.1.2, against the job
-- definition revision it actually runs on.
INSERT INTO versions (version_id, pipeline_id, tag, image_uri, job_definition_arn, released_at) VALUES
  (1, 1, 'v1.1.2', '<ECR_ACCOUNT>.dkr.ecr.us-east-2.amazonaws.com/atac-pipeline:v1.1.2', 'atac-pipeline:10', '2026-12-09 15:00:00');

INSERT INTO version_settings (setting_id, version_id, name, default_value, allowed_values) VALUES
  (1, 1, 'macs_gsize',  'hs',              NULL),
  (2, 1, 'bt2_prefix',  'GRCh38_noalt_as', NULL),
  (3, 1, 'min_samples', '2',               '2,3,4,5,6');

INSERT INTO runs (run_id, version_id, submitted_by, s3_input_path, s3_output_path,
                  batch_job_id, status, submitted_at, finished_at) VALUES
  (1, 1, 'dhaivat',
   's3://atac-platform-husky/input/atac53-full-dataset/',
   's3://atac-platform-husky/results/atac53-full-dataset/',
   NULL, 'SUCCEEDED', '2026-12-09 15:00:00', '2026-12-09 15:37:07');

INSERT INTO run_settings (run_id, name, value) VALUES
  (1, 'macs_gsize',  'hs'),
  (1, 'bt2_prefix',  'GRCh38_noalt_as'),
  (1, 'min_samples', '2');

COMMIT;
