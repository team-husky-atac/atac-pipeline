# load_results.py: one run's pipeline output folder --> platform db, so results page shows real numbers (ATAC-49)
# file names + columns follow pipeline output manifest (ATAC-37); paths are relative to run's outdir
#
# load into run that is already in db (made by new run form):
#   python3 dashboard/load_results.py <db file> <results folder> --run 3
# no run yet (e.g. smoke output run by hand) --> make one first:
#   python3 dashboard/load_results.py <db file> <results folder> --version v1.1.0 --submitted-by joshua \
#       --input s3://atac-platform-husky/smoke/ --setting min_samples=2
#
# results folder = local copy of s3://atac-platform-husky/runs/<run_id>/results/
# loading same run again replaces its rows; other runs untouched
import argparse
import glob
import os
import sqlite3
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMA = os.path.join(HERE, "..", "db", "schema.sql")
RESULTS_TABLES = os.path.join(HERE, "..", "db", "results_tables.sql")

# per-sample QC numbers kept in run_metrics; read by pipeline's file names, stored by atac_sample_qc names (RENAME)
ALIGN_METRICS = ["total_reads", "mapped_reads", "alignment_rate_pct", "duplicate_reads", "duplicate_pct",
                 "chrM_reads", "chrM_pct", "reads_kept", "fragment_pairs_kept"]
PEAK_METRICS = ["n_peaks", "total_fragments", "fragments_in_peaks", "frip"]
FRAGMENT_METRICS = ["mean_length", "median_length", "percent_below_100bp"]
# file name --> name in atac_sample_qc (ATAC-48 schema, ATAC-52 qc_summary.tsv); same names everywhere --> page moves to #34 tables unchanged
RENAME = {"chrM_reads": "chrm_reads", "chrM_pct": "chrm_pct",
          "mean_length": "mean_fragment_length", "median_length": "median_fragment_length"}

# result files worth linking from run page; relative path --> result_type
RESULT_FILES = {
    "multiqc/multiqc_report.html": "multiqc_report",
    "differential/differential_accessibility.tsv": "differential_table",
    "differential/opening_peaks.bed": "opening_regions_bed",
    "differential/closing_peaks.bed": "closing_regions_bed",
    "consensus/consensus_peaks.bed": "consensus_regions_bed",
    "differential/pca.png": "pca_plot",
    "fragment_lengths/fragment_length_distribution.png": "fragment_length_plot",
    "tss/tss_accessibility.png": "tss_plot",
    "motifs/motif_enrichment.tsv": "motif_table",
}


def read_tsv(folder, rel, required=True):
    # tsv --> dataframe; empty cells + NA stay missing (manifest: missing is not zero)
    path = os.path.join(folder, rel)
    if not os.path.exists(path):
        if required:
            sys.exit(f"missing {rel} in {folder}; is this run's results folder?")
        print(f"  (no {rel}; skipped)")
        return None
    sep = "," if rel.endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep)


def num(x):
    # value --> float, or None when missing; None rows get skipped, never stored as 0
    return None if pd.isna(x) else float(x)


def has_table(con, name):
    return con.execute("SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = ?", (name,)).fetchone() is not None


def ensure_tables(con):
    # empty db --> platform tables first; results page's tables after (they point at runs + samples)
    if not has_table(con, "runs"):
        with open(SCHEMA) as f:
            con.executescript(f.read())
        print("  made platform tables from db/schema.sql")
    if not has_table(con, "region_results"):
        with open(RESULTS_TABLES) as f:
            con.executescript(f.read())
        print("  made results tables from db/results_tables.sql")


def seed_versions(con):
    # brand-new db has no pipelines --> add atac-seq v1.0.0 + v1.1.0 (min_samples), same as new run form's db
    # db that already has pipelines (e.g. new run form's) is left alone
    if con.execute("SELECT COUNT(*) FROM pipelines").fetchone()[0]:
        return
    ecr = "<account>.dkr.ecr.us-east-2.amazonaws.com"   # no real account id in repo
    pid = con.execute("INSERT INTO pipelines (name, description) "
                      "VALUES ('atac-seq', 'ATAC-seq: estradiol vs vehicle, MCF-7, 30 min')").lastrowid
    con.execute("INSERT INTO versions (pipeline_id, tag, image_uri) VALUES (?, 'v1.0.0', ?)",
                (pid, f"{ecr}/atac-pipeline:1.0.0"))
    v11 = con.execute("INSERT INTO versions (pipeline_id, tag, image_uri) VALUES (?, 'v1.1.0', ?)",
                      (pid, f"{ecr}/atac-pipeline:1.1.0")).lastrowid
    con.execute("INSERT INTO version_settings (version_id, name, default_value, allowed_values) "
                "VALUES (?, 'min_samples', '2', '2,3,4,5,6')", (v11,))
    print("  new db: added atac-seq v1.0.0 and v1.1.0 (min_samples)")


def make_run(con, args, folder):
    # new run row for output loaded by hand; version has to exist (seed_versions adds them to a brand-new db)
    seed_versions(con)
    version = con.execute(
        "SELECT v.version_id FROM versions AS v JOIN pipelines AS p ON p.pipeline_id = v.pipeline_id "
        "WHERE p.name = 'atac-seq' AND v.tag = ?", (args.version,)).fetchone()
    if version is None:
        sys.exit(f"no atac-seq version {args.version} in db; add it first (or load into db that has it)")
    output = args.output or os.path.abspath(folder)
    cur = con.execute(
        "INSERT INTO runs (version_id, submitted_by, s3_input_path, s3_output_path, status, finished_at) "
        "VALUES (?, ?, ?, ?, 'SUCCEEDED', datetime('now'))",
        (version[0], args.submitted_by, args.input, output))
    run_id = cur.lastrowid
    for setting in args.setting:
        name, _, value = setting.partition("=")
        con.execute("INSERT INTO run_settings (run_id, name, value) VALUES (?, ?, ?)", (run_id, name, value))
    print(f"  made run {run_id} ({args.version}, submitted by {args.submitted_by})")
    return run_id


def clear_run(con, run_id):
    # reload --> drop this run's old rows first; tables pointing at samples go before samples
    for table in ["fragment_lengths", "pca_scores", "tss_profile", "run_metrics", "results",
                  "region_results", "motif_results", "samples"]:
        con.execute(f"DELETE FROM {table} WHERE run_id = ?", (run_id,))


def load_samples(con, run_id, folder):
    # samples from run's samplesheet; fallback pca_scores (also has condition + replicate)
    sheet = read_tsv(folder, "samplesheet/samplesheet.csv", required=False)
    if sheet is None:
        sheet = read_tsv(folder, "differential/pca_scores.tsv")
    ids = {}
    for row in sheet.drop_duplicates("sample_id").itertuples():
        cur = con.execute(
            "INSERT INTO samples (run_id, sample_name, condition, replicate) VALUES (?, ?, ?, ?)",
            (run_id, row.sample_id, row.condition, None if pd.isna(row.replicate) else str(row.replicate)))
        ids[row.sample_id] = cur.lastrowid
    return ids


def sample_metrics(con, run_id, folder, ids):
    # per-sample QC: alignment, peaks, fragment sizes, TSS enrichment --> run_metrics rows; join by sample_id
    tables = []
    for path in sorted(glob.glob(os.path.join(folder, "align", "*.qc.tsv"))):
        tables.append((pd.read_csv(path, sep="\t"), ALIGN_METRICS))
    if not tables:
        print("  (no align/*.qc.tsv; skipped)")
    peaks = read_tsv(folder, "qc/peaks_qc.tsv", required=False)
    if peaks is not None:
        tables.append((peaks, PEAK_METRICS))
    for path in sorted(glob.glob(os.path.join(folder, "fragment_lengths", "*.fragment_summary.tsv"))):
        tables.append((pd.read_csv(path, sep="\t"), FRAGMENT_METRICS))
    tss = read_tsv(folder, "tss/tss_enrichment.tsv", required=False)
    if tss is not None:
        tables.append((tss, ["tss_enrichment"]))
    rows = []
    for df, metrics in tables:
        for rec in df.to_dict("records"):
            sid = ids.get(rec["sample_id"])
            if sid is None:
                print(f"  warning: sample {rec['sample_id']} not in samplesheet; its QC skipped")
                continue
            for m in metrics:
                if m in rec and num(rec[m]) is not None:
                    rows.append((run_id, sid, RENAME.get(m, m), num(rec[m])))
    con.executemany("INSERT INTO run_metrics (run_id, sample_id, metric_name, metric_value) VALUES (?, ?, ?, ?)", rows)
    return len(rows)


def regions(con, run_id, folder):
    # DA table --> region_results; support (samples calling region) comes from consensus BED's 5th column
    da = read_tsv(folder, "differential/differential_accessibility.tsv")
    support = {}
    bed = os.path.join(folder, "consensus", "consensus_peaks.bed")
    if os.path.exists(bed):
        cons = pd.read_csv(bed, sep="\t", header=None)
        if cons.shape[1] >= 5:
            support = dict(zip(cons[3], cons[4]))
    rows = [(run_id, r["region_id"], r["chrom"], int(r["start"]), int(r["end"]),
             None if pd.isna(support.get(r["region_id"])) else int(support[r["region_id"]]),
             None if pd.isna(r["gene_name"]) else r["gene_name"],
             None if pd.isna(r["tss_distance"]) else int(r["tss_distance"]),
             num(r["baseMean"]), num(r["log2FoldChange"]), num(r["pvalue"]), num(r["padj"]), r["status"])
            for r in da.to_dict("records")]
    con.executemany(
        "INSERT INTO region_results (run_id, region_id, chrom, start, end, support, nearest_gene, tss_distance, "
        "base_mean, log2_fold_change, pvalue, padj, status) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", rows)
    return da


def run_metrics(con, run_id, folder, da):
    # run-level numbers (sample_id NULL): regions kept + PCA axis %
    rows = []
    summary = read_tsv(folder, "consensus/consensus_summary.tsv", required=False)   # v1.1.0 only
    kept = summary["consensus_peaks"].iloc[0] if summary is not None else len(da)
    rows.append((run_id, None, "regions_kept", float(kept)))
    if summary is not None:
        print(f"  consensus_summary: min_samples = {summary['min_samples'].iloc[0]}")
    variance = read_tsv(folder, "differential/pca_variance.tsv", required=False)
    if variance is not None:
        for rec in variance.to_dict("records"):
            name = str(rec["component"]).lower()   # PC1 --> pc1_variance_pct
            if name in ("pc1", "pc2") and num(rec["explained_variance_percent"]) is not None:
                rows.append((run_id, None, f"{name}_variance_pct", num(rec["explained_variance_percent"])))
    con.executemany("INSERT INTO run_metrics (run_id, sample_id, metric_name, metric_value) VALUES (?, ?, ?, ?)", rows)


def per_sample_table(con, run_id, folder, ids, rel, table, cols, value_cols):
    # long per-sample table (fragment lengths, PCA, TSS profile) --> its db table; rows with a missing value skipped
    df = read_tsv(folder, rel, required=False)
    if df is None:
        return 0
    rows = []
    for rec in df.to_dict("records"):
        sid = ids.get(rec["sample_id"])
        values = [rec[c] for c in value_cols]
        if sid is None or any(pd.isna(v) for v in values):
            continue
        rows.append((run_id, sid, *values))
    marks = ", ".join("?" * (2 + len(cols)))
    con.executemany(f"INSERT INTO {table} (run_id, sample_id, {', '.join(cols)}) VALUES ({marks})", rows)
    return len(rows)


def motifs(con, run_id, folder):
    # SEA table --> motif_results; summary says when analysis was skipped or found nothing
    summary = read_tsv(folder, "motifs/motif_summary.tsv", required=False)
    if summary is not None and str(summary["status"].iloc[0]).lower() not in ("ok", "success", "completed", "complete"):
        print(f"  motif summary: status {summary['status'].iloc[0]}, reason {summary['reason'].iloc[0]}")
    df = read_tsv(folder, "motifs/motif_enrichment.tsv", required=False)
    if df is None or df.empty:
        return 0
    df = df.sort_values("rank").drop_duplicates("motif_id")   # one row per motif; best rank wins
    rows = [(run_id, int(r["rank"]), r["motif_id"], r["motif_name"], r["consensus"],
             num(r["foreground_percent"]), num(r["background_percent"]), num(r["log_evalue"]), num(r["evalue"]))
            for r in df.to_dict("records")]
    con.executemany(
        "INSERT INTO motif_results (run_id, motif_rank, motif_id, motif_name, consensus, foreground_percent, "
        "background_percent, log_evalue, evalue) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", rows)
    return len(rows)


def result_files(con, run_id, folder):
    # links to finished files: run's output prefix + relative path; only files that exist
    prefix = con.execute("SELECT s3_output_path FROM runs WHERE run_id = ?", (run_id,)).fetchone()[0].rstrip("/")
    rows = [(run_id, kind, f"{prefix}/{rel}") for rel, kind in RESULT_FILES.items()
            if os.path.exists(os.path.join(folder, rel))]
    con.executemany("INSERT INTO results (run_id, result_type, s3_path) VALUES (?, ?, ?)", rows)
    return len(rows)


def main():
    p = argparse.ArgumentParser(description="load one run's pipeline output into the platform db")
    p.add_argument("db")
    p.add_argument("folder", help="run's results folder (local copy of its S3 output prefix)")
    p.add_argument("--run", type=int, help="run_id already in db")
    p.add_argument("--version", help="for a new run: version tag, e.g. v1.1.0")
    p.add_argument("--submitted-by", default="manual-load")
    p.add_argument("--input", default="", help="for a new run: input path (samplesheet + fastqs)")
    p.add_argument("--output", help="for a new run: output prefix to link files from; default = folder")
    p.add_argument("--setting", action="append", default=[], help="for a new run: name=value, e.g. min_samples=3")
    args = p.parse_args()
    if not os.path.isdir(args.folder):
        sys.exit(f"no folder {args.folder}")
    if (args.run is None) == (args.version is None):
        sys.exit("give --run <run_id> (run already in db) or --version <tag> (make new run)")

    con = sqlite3.connect(args.db)
    con.execute("PRAGMA foreign_keys = ON")
    try:
        ensure_tables(con)
        if args.run is not None:
            if con.execute("SELECT 1 FROM runs WHERE run_id = ?", (args.run,)).fetchone() is None:
                sys.exit(f"no run {args.run} in {args.db}")
            run_id = args.run
            clear_run(con, run_id)
        else:
            run_id = make_run(con, args, args.folder)
        ids = load_samples(con, run_id, args.folder)
        n_qc = sample_metrics(con, run_id, args.folder, ids)
        da = regions(con, run_id, args.folder)
        run_metrics(con, run_id, args.folder, da)
        n_frag = per_sample_table(con, run_id, args.folder, ids, "fragment_lengths/fragment_lengths.tsv",
                                  "fragment_lengths", ["length", "count"], ["fragment_length", "count"])
        n_pca = per_sample_table(con, run_id, args.folder, ids, "differential/pca_scores.tsv",
                                 "pca_scores", ["pc1", "pc2"], ["PC1", "PC2"])
        n_tss = per_sample_table(con, run_id, args.folder, ids, "tss/tss_profile.tsv",
                                 "tss_profile", ["position", "signal"], ["distance_bp", "mean_cpm"])
        n_motif = motifs(con, run_id, args.folder)
        n_files = result_files(con, run_id, args.folder)
        bad = con.execute("PRAGMA foreign_key_check").fetchall()
        if bad:
            sys.exit(f"foreign key problems, nothing saved: {bad[:5]}")
        con.commit()
    except Exception:
        con.rollback()   # half a load is worse than none
        raise
    finally:
        con.close()

    counts = da["status"].value_counts()
    print(f"loaded run {run_id}: {len(ids)} samples, {n_qc} QC numbers, {len(da)} regions "
          f"({counts.get('opening', 0)} opening, {counts.get('closing', 0)} closing), "
          f"{n_frag} fragment-length rows, {n_pca} PCA points, {n_tss} TSS rows, {n_motif} motifs, {n_files} file links")
    print(f"open: python3 dashboard/app.py {args.db}  -->  http://127.0.0.1:8050/results?run={run_id}")


if __name__ == "__main__":
    main()
