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

-- ===========================================================================
-- Everything above this line is PR #30's schema.sql lines 1 to 46, unchanged:
-- pipelines, versions, version_settings, runs, run_settings.
--
-- Everything below replaces #30's samples, results and run_metrics. The
-- atac_* columns are taken from the real ATAC-53 full-run outputs under
-- s3://atac-platform-husky/results/atac53-full-dataset/, profiled 10 Dec 2026.
-- The loader that fills them is ATAC-60.
--
-- The app must run "PRAGMA foreign_keys = ON;" on every connection; SQLite
-- does not keep that setting in the file. db.py already does this.
-- ===========================================================================

-- ---------------------------------------------------------------------------
-- 6. Samples, now one row per sample per run
-- ---------------------------------------------------------------------------

-- sample_id is the name the pipeline uses ('veh_r1'), unique inside the run.
-- Every output file keys on that name, so the loader can match without a lookup.
CREATE TABLE samples (
    run_id      INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id   TEXT    NOT NULL,
    condition   TEXT,                             -- 'vehicle', 'E2'
    replicate   INTEGER,
    PRIMARY KEY (run_id, sample_id)
);

-- ---------------------------------------------------------------------------
-- 7. Output file index (kept from #30, foreign keys repaired)
-- ---------------------------------------------------------------------------

-- #30 declared sample_id INTEGER REFERENCES samples(sample_id). With samples
-- keyed per run that column no longer identifies a sample, and nothing stopped
-- a row pointing at a sample from another run. Both keys are composite now. A
-- run-level file leaves sample_id NULL, which SQLite accepts because a
-- composite foreign key with any NULL column counts as satisfied.
CREATE TABLE results (
    result_id    INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id       INTEGER NOT NULL,
    sample_id    TEXT,                            -- NULL for run-level files
    result_type  TEXT    NOT NULL,                -- 'narrowPeak', 'bigwig', ...
    s3_path      TEXT    NOT NULL,
    md5          TEXT,
    size_bytes   INTEGER CHECK (size_bytes >= 0),
    FOREIGN KEY (run_id) REFERENCES runs(run_id),
    FOREIGN KEY (run_id, sample_id) REFERENCES samples(run_id, sample_id),
    UNIQUE (run_id, s3_path)
);

-- ---------------------------------------------------------------------------
-- 8. ATAC-seq results (request section 5), replacing run_metrics
-- ---------------------------------------------------------------------------

-- Q1: is each library good?
-- Columns 2 to 10 come from align/<sample>.qc.tsv, one file per sample.
-- Columns 11 to 14 come from the single qc/peaks_qc.tsv.
-- Note the mixed scales, which is what the files actually contain: the _pct
-- columns are 0 to 100, but frip is a fraction 0 to 1 (observed 0.4089 to
-- 0.5248 on the full run). The CHECKs below follow the files, not a convention.
CREATE TABLE atac_sample_qc (
    run_id               INTEGER NOT NULL,
    sample_id            TEXT    NOT NULL,
    total_reads          INTEGER CHECK (total_reads >= 0),
    mapped_reads         INTEGER CHECK (mapped_reads >= 0),
    alignment_rate_pct   REAL    CHECK (alignment_rate_pct BETWEEN 0 AND 100),
    duplicate_reads      INTEGER CHECK (duplicate_reads >= 0),
    duplicate_pct        REAL    CHECK (duplicate_pct BETWEEN 0 AND 100),
    chrm_reads           INTEGER CHECK (chrm_reads >= 0),
    chrm_pct             REAL    CHECK (chrm_pct BETWEEN 0 AND 100),
    reads_kept           INTEGER CHECK (reads_kept >= 0),
    fragment_pairs_kept  INTEGER CHECK (fragment_pairs_kept >= 0),
    n_peaks              INTEGER CHECK (n_peaks >= 0),
    total_fragments      INTEGER CHECK (total_fragments >= 0),
    fragments_in_peaks   INTEGER CHECK (fragments_in_peaks >= 0),
    frip                 REAL    CHECK (frip BETWEEN 0 AND 1),
    PRIMARY KEY (run_id, sample_id),
    FOREIGN KEY (run_id, sample_id) REFERENCES samples(run_id, sample_id)
);

-- Q2: the fragment-length ladder.
-- The pipeline does not write this file yet, so the table stays empty for now.
CREATE TABLE atac_fragment_lengths (
    run_id      INTEGER NOT NULL,
    sample_id   TEXT    NOT NULL,
    length_bp   INTEGER NOT NULL CHECK (length_bp > 0),
    n_fragments INTEGER NOT NULL CHECK (n_fragments >= 0),
    PRIMARY KEY (run_id, sample_id, length_bp),
    FOREIGN KEY (run_id, sample_id) REFERENCES samples(run_id, sample_id)
);

-- Consensus regions, from consensus/consensus_peaks.bed (chrom, start, end,
-- region_id, n_samples), with the nearest gene from annotation/
-- peak_annotations.tsv merged in (Q6). region_id is the pipeline's own text id
-- 'peak_000001', unique inside a run, so it is the key rather than a surrogate.
-- The gene columns are nullable so the bed can load before the annotation.
-- tss_distance in the real file is an unsigned distance, minimum 0.
CREATE TABLE atac_regions (
    run_id        INTEGER NOT NULL REFERENCES runs(run_id),
    region_id     TEXT    NOT NULL,               -- 'peak_000001'
    chrom         TEXT    NOT NULL,
    "start"       INTEGER NOT NULL CHECK ("start" >= 0),   -- 0-based, as in BED
    "end"         INTEGER NOT NULL CHECK ("end" > "start"),
    n_samples     INTEGER NOT NULL CHECK (n_samples >= 1), -- bed column 5
    gene_id       TEXT,
    gene_name     TEXT,
    transcript_id TEXT,
    strand        TEXT    CHECK (strand IN ('+', '-')),
    tss_position  INTEGER CHECK (tss_position >= 0),
    tss_distance  INTEGER CHECK (tss_distance >= 0),
    PRIMARY KEY (run_id, region_id),
    UNIQUE (run_id, chrom, "start", "end")
);

-- counts/peak_counts.tsv is wide, one column per sample. Stored long so that
-- adding a sample does not change the shape of the table.
CREATE TABLE atac_region_counts (
    run_id       INTEGER NOT NULL,
    region_id    TEXT    NOT NULL,
    sample_id    TEXT    NOT NULL,
    n_fragments  INTEGER NOT NULL CHECK (n_fragments >= 0),
    PRIMARY KEY (run_id, region_id, sample_id),
    FOREIGN KEY (run_id, region_id) REFERENCES atac_regions(run_id, region_id),
    FOREIGN KEY (run_id, sample_id) REFERENCES samples(run_id, sample_id)
);

-- Q3: which regions open or close, from
-- differential/differential_accessibility.tsv. That file repeats the region and
-- gene columns; they are not stored again here, they live in atac_regions.
-- DESeq2 drops regions it cannot test rather than writing an empty padj, so on
-- the full run this table has 46877 rows against 46879 regions, and padj is
-- never blank. Hence padj NOT NULL.
CREATE TABLE atac_differential (
    run_id      INTEGER NOT NULL,
    region_id   TEXT    NOT NULL,
    base_mean   REAL    NOT NULL CHECK (base_mean >= 0),
    log2fc      REAL    NOT NULL,
    lfc_se      REAL    CHECK (lfc_se >= 0),
    stat        REAL,
    pvalue      REAL    NOT NULL CHECK (pvalue BETWEEN 0 AND 1),
    padj        REAL    NOT NULL CHECK (padj BETWEEN 0 AND 1),
    status      TEXT    NOT NULL
                CHECK (status IN ('opening', 'closing', 'not_significant')),
    PRIMARY KEY (run_id, region_id),
    FOREIGN KEY (run_id, region_id) REFERENCES atac_regions(run_id, region_id)
);

-- Q4: do the samples separate by condition? From differential/pca_scores.tsv.
-- That file also carries condition and replicate; those are not repeated here
-- because samples already holds them.
CREATE TABLE atac_pca (
    run_id     INTEGER NOT NULL,
    sample_id  TEXT    NOT NULL,
    pc1        REAL NOT NULL,
    pc2        REAL NOT NULL,
    PRIMARY KEY (run_id, sample_id),
    FOREIGN KEY (run_id, sample_id) REFERENCES samples(run_id, sample_id)
);

-- From differential/pca_variance.tsv. component is the file's own label 'PC1'.
-- The file also has explained_variance_percent, which is the ratio times 100,
-- so only the ratio is stored.
CREATE TABLE atac_pca_variance (
    run_id                    INTEGER NOT NULL REFERENCES runs(run_id),
    component                 TEXT    NOT NULL,   -- 'PC1', 'PC2'
    explained_variance_ratio  REAL    NOT NULL
                              CHECK (explained_variance_ratio BETWEEN 0 AND 1),
    PRIMARY KEY (run_id, component)
);

-- Q5: accessibility around the TSSs.
-- The pipeline does not write this file yet, so the table stays empty for now.
CREATE TABLE atac_tss_profile (
    run_id       INTEGER NOT NULL,
    sample_id    TEXT    NOT NULL,
    offset_bp    INTEGER NOT NULL,                -- position relative to the TSS
    mean_signal  REAL    NOT NULL,
    PRIMARY KEY (run_id, sample_id, offset_bp),
    FOREIGN KEY (run_id, sample_id) REFERENCES samples(run_id, sample_id)
);

-- Q7: which motif the opening regions share, from motifs/sea.tsv.
-- The loader must skip that file's trailing blank line and three '#' lines.
-- tp_pct and fp_pct are 0 to 100 in the file. log_evalue is not always
-- negative (observed -1209.7 to 2.3), so it carries no CHECK.
CREATE TABLE atac_motifs (
    run_id       INTEGER NOT NULL REFERENCES runs(run_id),
    motif_id     TEXT    NOT NULL,                -- sea.tsv ID, e.g. 'MA0258.2'
    motif_name   TEXT,                            -- sea.tsv ALT_ID, e.g. 'ESR2'
    consensus    TEXT,
    "rank"       INTEGER NOT NULL CHECK ("rank" >= 1),
    tp           INTEGER CHECK (tp >= 0),         -- opened regions with the motif
    tp_pct       REAL    CHECK (tp_pct BETWEEN 0 AND 100),
    fp           INTEGER CHECK (fp >= 0),         -- background regions with it
    fp_pct       REAL    CHECK (fp_pct BETWEEN 0 AND 100),
    enr_ratio    REAL    CHECK (enr_ratio >= 0),
    log_evalue   REAL    NOT NULL,                -- sort by this
    PRIMARY KEY (run_id, motif_id),
    UNIQUE (run_id, "rank")
);

-- ---------------------------------------------------------------------------
-- 9. Variant-call results (the other pipeline pipelines/versions supports)
-- ---------------------------------------------------------------------------

CREATE TABLE variants (
    variant_id  INTEGER PRIMARY KEY AUTOINCREMENT,
    run_id      INTEGER NOT NULL REFERENCES runs(run_id),
    chrom       TEXT    NOT NULL,
    pos         INTEGER NOT NULL CHECK (pos > 0),
    ref         TEXT    NOT NULL,
    alt         TEXT    NOT NULL,
    qual        REAL,
    filter      TEXT,                             -- 'PASS' or the filter name
    var_type    TEXT CHECK (var_type IN ('SNV', 'INDEL', 'OTHER')),
    UNIQUE (run_id, chrom, pos, ref, alt)
);

-- ---------------------------------------------------------------------------
-- 10. Indexes
-- ---------------------------------------------------------------------------

-- #30's idx_versions_pipeline and idx_runs_version, unchanged.
CREATE INDEX idx_versions_pipeline ON versions(pipeline_id);
CREATE INDEX idx_runs_version      ON runs(version_id);

-- #30's idx_samples_run and idx_metrics_run are gone: samples is now keyed on
-- (run_id, sample_id) so its primary key already serves run_id lookups, and
-- run_metrics no longer exists.
CREATE INDEX idx_results_run       ON results(run_id);
CREATE INDEX idx_regions_gene      ON atac_regions(run_id, gene_name);
CREATE INDEX idx_diff_status       ON atac_differential(run_id, status);
CREATE INDEX idx_counts_sample     ON atac_region_counts(run_id, sample_id);
CREATE INDEX idx_variants_run      ON variants(run_id);
