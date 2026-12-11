-- results_tables.sql: tables behind ATAC results page (ATAC-49)
-- adds to db/schema.sql (ATAC-48); run after it --> needs runs and samples
-- request section 5 lists "the tables behind the page"; one table each below
-- per-sample QC numbers (reads in, chrM, duplicates, FRiP, ...) live in run_metrics; no table here

-- one row per tested region: position, nearest gene, DE result
CREATE TABLE region_results (
    run_id          INTEGER NOT NULL REFERENCES runs(run_id),
    region_id       TEXT NOT NULL,           -- 'peak_000001', as consensus_peaks.py names it
    chrom           TEXT NOT NULL,
    start           INTEGER NOT NULL,
    end             INTEGER NOT NULL,
    support         INTEGER,                 -- how many samples called region
    nearest_gene    TEXT,
    tss_distance    INTEGER,                 -- bp from region to nearest gene's TSS
    base_mean       REAL,
    log2_fold_change REAL,
    pvalue          REAL,
    padj            REAL,                    -- NULL when DESeq2 gives none; never compare NULL as 0
    status          TEXT NOT NULL,           -- 'opening', 'closing', 'not_significant'
    PRIMARY KEY (run_id, region_id)
);

-- fragment-length histogram per sample: one row per length
CREATE TABLE fragment_lengths (
    run_id     INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id  INTEGER NOT NULL REFERENCES samples(sample_id),
    length     INTEGER NOT NULL,
    count      INTEGER NOT NULL,
    PRIMARY KEY (run_id, sample_id, length)
);

-- each sample's PCA position; % variance per axis goes in run_metrics (pc1_variance_pct, pc2_variance_pct)
CREATE TABLE pca_scores (
    run_id     INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id  INTEGER NOT NULL REFERENCES samples(sample_id),
    pc1        REAL NOT NULL,
    pc2        REAL NOT NULL,
    PRIMARY KEY (run_id, sample_id)
);

-- accessibility around TSSs per sample: signal at each offset from TSS
CREATE TABLE tss_profile (
    run_id     INTEGER NOT NULL REFERENCES runs(run_id),
    sample_id  INTEGER NOT NULL REFERENCES samples(sample_id),
    position   INTEGER NOT NULL,             -- bp from TSS (bin distance_bp); smoke: -2000 .. +2000, 10 bp bins
    signal     REAL NOT NULL,
    PRIMARY KEY (run_id, sample_id, position)
);

-- SEA's motif table, ranked by log E-value (SEA prints tiny E-values as 0 --> sort by log)
CREATE TABLE motif_results (
    run_id              INTEGER NOT NULL REFERENCES runs(run_id),
    motif_rank          INTEGER NOT NULL,
    motif_id            TEXT NOT NULL,
    motif_name          TEXT,
    consensus           TEXT,
    foreground_percent  REAL,
    background_percent  REAL,
    log_evalue          REAL,
    evalue              REAL,
    PRIMARY KEY (run_id, motif_id)
);

CREATE INDEX idx_region_results_run ON region_results(run_id);
CREATE INDEX idx_fragment_lengths_run ON fragment_lengths(run_id);
CREATE INDEX idx_tss_profile_run ON tss_profile(run_id);
