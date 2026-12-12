#!/usr/bin/env python3
"""
ATAC-60: load one finished pipeline run into the platform database.

Reads the published results of a run, either straight from S3 or from a local
folder, and fills the atac_* tables in platform/db/schema.sql. Nothing is
written to disk on the way through: S3 objects are read into memory and parsed
there, and the local folder is read in place.

Usage:
  python load_run.py --db <path> --results <s3://.../results or local folder>
                     --run-id N [--profile atac]
                     [--create-run --version 1.1.2 --batch-job-id <id>
                      --status SUCCEEDED --job-definition atac-pipeline:10]

Given --batch-job-id the loader also calls describe-jobs for that job. Its
createdAt, startedAt and stoppedAt become the run's submitted_at, started_at
and finished_at, so a run loaded long after it ran still carries the times it
really had, and its Batch parameters become the run_settings rows, so the
results page can show the values the run actually used. workdir is skipped,
being plumbing rather than a setting. That call needs boto3 and working
credentials, and it happens before anything is written, so a run that cannot
be looked up stops the load.

Loading the same run again replaces that run's rows in a single transaction,
so repeating a load is safe. If an expected file is missing the loader stops
before it writes anything and names the file. Every connection runs
PRAGMA foreign_keys = ON, and the load ends with a foreign_key_check.

atac_sample_qc has two paths. If qc/qc_summary.tsv is published the loader
reads it and leaves the four separate QC files alone; otherwise it merges
align/<sample>.qc.tsv, qc/peaks_qc.tsv, tss/tss_enrichment.tsv and
fragment_lengths/<sample>.fragment_summary.tsv as before. Whichever files are
not read end up in the results index instead.
"""

import argparse
import csv
import io
import os
import sqlite3
import sys
from collections import namedtuple
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlparse

# Files the loader needs whatever the samplesheet says, and whichever way the
# per sample QC is put together.
REQUIRED_FILES = [
    "samplesheet/samplesheet.csv",
    "tss/tss_profile.tsv",
    "fragment_lengths/fragment_lengths.tsv",
    "consensus/consensus_peaks.bed",
    "annotation/peak_annotations.tsv",
    "counts/peak_counts.tsv",
    "differential/differential_accessibility.tsv",
    "differential/pca_scores.tsv",
    "differential/pca_variance.tsv",
    "motifs/sea.tsv",
]

# One row per sample with the QC already gathered up. When the pipeline writes
# it, atac_sample_qc comes from here and the four files below are not read.
QC_SUMMARY = "qc/qc_summary.tsv"

# The fallback: the same numbers spread over four places. Two run level files
# here, plus align/<sample>.qc.tsv and
# fragment_lengths/<sample>.fragment_summary.tsv per sample.
QC_MERGE_FILES = [
    "qc/peaks_qc.tsv",
    "tss/tss_enrichment.tsv",
]

# atac_sample_qc column -> the spellings a file may use for it. The alternates
# are the names the per sample files already use, since a combined summary is
# most likely to carry them over.
QC_COLUMNS = {
    "total_reads": ("total_reads",),
    "mapped_reads": ("mapped_reads",),
    "alignment_rate_pct": ("alignment_rate_pct",),
    "duplicate_reads": ("duplicate_reads",),
    "duplicate_pct": ("duplicate_pct",),
    "chrm_reads": ("chrm_reads", "chrM_reads"),
    "chrm_pct": ("chrm_pct", "chrM_pct"),
    "reads_kept": ("reads_kept",),
    "fragment_pairs_kept": ("fragment_pairs_kept",),
    "n_peaks": ("n_peaks",),
    "total_fragments": ("total_fragments",),
    "fragments_in_peaks": ("fragments_in_peaks",),
    "frip": ("frip",),
    "n_tss": ("n_tss",),
    "tss_enrichment": ("tss_enrichment",),
    "mean_fragment_length": ("mean_fragment_length", "mean_length"),
    "median_fragment_length": ("median_fragment_length", "median_length"),
    "percent_below_100bp": ("percent_below_100bp",),
}

# The ones the schema stores as INTEGER. Everything else in QC_COLUMNS is REAL.
QC_INTEGER_COLUMNS = {
    "total_reads", "mapped_reads", "duplicate_reads", "chrm_reads", "reads_kept",
    "fragment_pairs_kept", "n_peaks", "total_fragments", "fragments_in_peaks", "n_tss",
}

# Child tables first, so the deletes do not trip a foreign key.
DELETE_ORDER = [
    "atac_region_counts",
    "atac_differential",
    "atac_regions",
    "atac_fragment_lengths",
    "atac_tss_profile",
    "atac_pca",
    "atac_pca_variance",
    "atac_motifs",
    "atac_sample_qc",
    "results",
    "samples",
]

# Extensions that have a better name than the extension itself.
RESULT_TYPES = {
    ".bw": "bigwig",
    ".bam": "bam",
    ".bai": "bam_index",
    ".narrowPeak": "narrowPeak",
    ".bed": "bed",
    ".saf": "saf",
    ".fa": "fasta",
    ".gz": "gzip",
    ".txt": "text",
    ".summary": "summary",
}

MISSING = ("", "NA", "NaN", "nan", "None", "null", ".")

# What goes in pipelines.description when a pipeline row has to be made. The
# wording matches seed_example.sql so the two agree.
PIPELINE_DESCRIPTIONS = {
    "atac-seq": "ATAC-seq chromatin accessibility pipeline (MCF-7, estradiol vs vehicle)",
    "variant-call": "Germline variant calling, joint genotyping across a cohort",
}


class LoaderError(Exception):
    """Anything that should stop the load with a readable message."""


# ---------------------------------------------------------------------------
# Reading the results, from S3 or from a local folder, through one interface
# ---------------------------------------------------------------------------


class ResultsSource:
    """A folder of results. Subclasses differ only in where the bytes come from."""

    def listing(self):
        """Maps a path relative to the results root to its size in bytes."""
        raise NotImplementedError

    def read_text(self, rel):
        raise NotImplementedError

    def read_bytes(self, rel):
        """The raw bytes of a published file, for anything not UTF-8 text."""
        raise NotImplementedError

    def uri(self, rel):
        raise NotImplementedError

    def has(self, rel):
        return rel in self.listing()


class LocalSource(ResultsSource):
    def __init__(self, root):
        self.root = Path(root).expanduser().resolve()
        if not self.root.is_dir():
            raise LoaderError(f"results folder not found: {self.root}")
        self._listing = None

    def listing(self):
        if self._listing is None:
            found = {}
            for path in sorted(self.root.rglob("*")):
                if path.is_file():
                    found[path.relative_to(self.root).as_posix()] = path.stat().st_size
            self._listing = found
        return self._listing

    def read_text(self, rel):
        return (self.root / rel).read_text(encoding="utf-8")

    def read_bytes(self, rel):
        return (self.root / rel).read_bytes()

    def uri(self, rel):
        return str(self.root / rel)


class S3Source(ResultsSource):
    def __init__(self, url, profile=None):
        try:
            import boto3  # imported here so a local load needs no boto3
        except ImportError as exc:
            raise LoaderError(
                "reading from S3 needs boto3: pip install boto3, "
                "or point --results at a local folder"
            ) from exc
        parsed = urlparse(url)
        self.bucket = parsed.netloc
        self.prefix = parsed.path.lstrip("/").rstrip("/") + "/"
        session = boto3.session.Session(profile_name=profile) if profile else boto3.session.Session()
        self.client = session.client("s3")
        self._listing = None

    def listing(self):
        if self._listing is None:
            found = {}
            paginator = self.client.get_paginator("list_objects_v2")
            for page in paginator.paginate(Bucket=self.bucket, Prefix=self.prefix):
                for obj in page.get("Contents", []):
                    rel = obj["Key"][len(self.prefix):]
                    # A key that ends in / is the console's folder marker.
                    if rel and not rel.endswith("/"):
                        found[rel] = obj["Size"]
            if not found:
                raise LoaderError(f"no objects under s3://{self.bucket}/{self.prefix}")
            self._listing = found
        return self._listing

    def read_text(self, rel):
        return self.read_bytes(rel).decode("utf-8")

    def read_bytes(self, rel):
        body = self.client.get_object(Bucket=self.bucket, Key=self.prefix + rel)["Body"]
        return body.read()

    def uri(self, rel):
        return f"s3://{self.bucket}/{self.prefix}{rel}"


def open_source(path, profile=None):
    if str(path).startswith("s3://"):
        return S3Source(path, profile)
    return LocalSource(path)


# ---------------------------------------------------------------------------
# Batch job times and settings
# ---------------------------------------------------------------------------

# Batch parameters that are plumbing rather than a setting someone chose, so
# they do not belong in run_settings next to min_samples and the rest.
SETTINGS_SKIPPED = {"workdir"}


def epoch_ms_to_text(value):
    """Batch reports times as epoch milliseconds, the schema stores UTC text."""
    if value is None:
        return None
    moment = datetime.fromtimestamp(value / 1000, tz=timezone.utc)
    return moment.strftime("%Y-%m-%d %H:%M:%S")


def describe_batch_job(job_id, profile=None):
    """One describe-jobs call, kept apart so the tests can stand in for it."""
    try:
        import boto3  # imported here so a load without --batch-job-id needs no boto3
    except ImportError as exc:
        raise LoaderError(
            "reading Batch job times needs boto3: pip install boto3, "
            "or leave --batch-job-id off"
        ) from exc
    session = boto3.session.Session(profile_name=profile) if profile else boto3.session.Session()
    jobs = session.client("batch").describe_jobs(jobs=[job_id]).get("jobs", [])
    if not jobs:
        raise LoaderError(f"AWS Batch has no job {job_id}")
    return jobs[0]


BatchFacts = namedtuple(
    "BatchFacts", ["submitted_at", "started_at", "finished_at", "settings"]
)


def batch_job_facts(job_id, profile=None):
    """What the run rows take from the job's own record, in one call.

    submitted_at, started_at and finished_at come from createdAt, startedAt
    and stoppedAt. A job still on the queue has no startedAt and one still
    running has no stoppedAt, so either may come back None rather than being
    an error. createdAt is set as soon as the job is submitted, so it is
    normally there, but it is treated the same way.

    settings are the job's Batch parameters, the values this run actually ran
    with, minus the ones in SETTINGS_SKIPPED.
    """
    job = describe_batch_job(job_id, profile)
    parameters = job.get("parameters") or {}
    settings = {
        name: value
        for name, value in parameters.items()
        if name not in SETTINGS_SKIPPED
    }
    return BatchFacts(
        epoch_ms_to_text(job.get("createdAt")),
        epoch_ms_to_text(job.get("startedAt")),
        epoch_ms_to_text(job.get("stoppedAt")),
        settings,
    )


# ---------------------------------------------------------------------------
# Small parsing helpers
# ---------------------------------------------------------------------------


def rows(source, rel, delimiter="\t"):
    """Parses a delimited file with a header row into dicts."""
    text = source.read_text(rel)
    return list(csv.DictReader(io.StringIO(text), delimiter=delimiter))


def num(value, cast=float):
    """Casts a field, turning the file's various spellings of blank into None."""
    if value is None or str(value).strip() in MISSING:
        return None
    return cast(str(value).strip())


def req(value, cast, rel, column, key):
    """Like num, but the schema says this column cannot be null."""
    out = num(value, cast)
    if out is None:
        raise LoaderError(f"{rel}: {column} is blank for {key}, but the schema needs a value")
    return out


def normalise_tag(tag):
    """Version tags carry a leading v on this project: v1.1.0, not 1.1.0.

    The committed platform database and seed_example.sql both spell them that
    way, so --version 1.1.2 and --version v1.1.2 land on the same row rather
    than making two.
    """
    tag = tag.strip()
    return tag if tag.startswith("v") else "v" + tag


def result_type_of(rel):
    name = os.path.basename(rel)
    if name.endswith(".cpm.bw"):
        return "bigwig"
    if name.endswith(".fastp.json") or name.endswith(".fastp.html"):
        return "fastp_report"
    ext = os.path.splitext(name)[1]
    return RESULT_TYPES.get(ext, ext.lstrip(".").lower() or "file")


def sample_of(rel, sample_ids):
    """The sample a published file belongs to, or None for a run level file."""
    name = os.path.basename(rel)
    # Longest first so veh_r1 is not matched by a shorter id that prefixes it.
    for sample_id in sorted(sample_ids, key=len, reverse=True):
        if name.startswith(sample_id + ".") or name.startswith(sample_id + "_"):
            return sample_id
    return None


# ---------------------------------------------------------------------------
# Parsing the run, all of it, before anything is written
# ---------------------------------------------------------------------------


def check_files(source, needed):
    missing = [rel for rel in needed if not source.has(rel)]
    if missing:
        raise LoaderError(
            "these expected files are missing, nothing was written:\n  "
            + "\n  ".join(missing)
        )


def parse_qc_summary(source, sample_ids):
    """atac_sample_qc from the single qc/qc_summary.tsv.

    One row per sample. A column is taken when its name matches the schema
    column or one of the spellings in QC_COLUMNS; anything else in the file is
    ignored, and a column that is not there is left NULL.
    """
    table = rows(source, QC_SUMMARY)
    if not table:
        raise LoaderError(f"{QC_SUMMARY} has no rows")
    if "sample_id" not in (table[0] or {}):
        raise LoaderError(f"{QC_SUMMARY} has no sample_id column")

    qc = {}
    for r in table:
        sample_id = (r.get("sample_id") or "").strip()
        if sample_id not in sample_ids:
            raise LoaderError(
                f"{QC_SUMMARY} names {sample_id!r}, which is not in the samplesheet"
            )
        values = {}
        for column, spellings in QC_COLUMNS.items():
            for spelling in spellings:
                if spelling in r:
                    cast = int if column in QC_INTEGER_COLUMNS else float
                    values[column] = num(r[spelling], cast)
                    break
        qc[sample_id] = values

    missing = [s for s in sample_ids if s not in qc]
    if missing:
        raise LoaderError(
            f"{QC_SUMMARY} has no row for {', '.join(missing)}, "
            "which the samplesheet lists"
        )
    return qc


def parse_qc_merged(source, sample_ids):
    """atac_sample_qc gathered from the four files that hold it separately."""
    qc = {s: {} for s in sample_ids}
    for sample_id in sample_ids:
        r = rows(source, f"align/{sample_id}.qc.tsv")[0]
        qc[sample_id].update(
            total_reads=num(r.get("total_reads"), int),
            mapped_reads=num(r.get("mapped_reads"), int),
            alignment_rate_pct=num(r.get("alignment_rate_pct")),
            duplicate_reads=num(r.get("duplicate_reads"), int),
            duplicate_pct=num(r.get("duplicate_pct")),
            # The file spells these chrM, the schema spells them chrm.
            chrm_reads=num(r.get("chrM_reads"), int),
            chrm_pct=num(r.get("chrM_pct")),
            reads_kept=num(r.get("reads_kept"), int),
            fragment_pairs_kept=num(r.get("fragment_pairs_kept"), int),
        )
        f = rows(source, f"fragment_lengths/{sample_id}.fragment_summary.tsv")[0]
        qc[sample_id].update(
            mean_fragment_length=num(f.get("mean_length")),
            # Half values are real: an even fragment count gives one.
            median_fragment_length=num(f.get("median_length")),
            percent_below_100bp=num(f.get("percent_below_100bp")),
        )

    for r in rows(source, "qc/peaks_qc.tsv"):
        sample_id = r["sample_id"]
        if sample_id not in qc:
            raise LoaderError(f"qc/peaks_qc.tsv names {sample_id}, which is not in the samplesheet")
        qc[sample_id].update(
            n_peaks=num(r.get("n_peaks"), int),
            total_fragments=num(r.get("total_fragments"), int),
            fragments_in_peaks=num(r.get("fragments_in_peaks"), int),
            frip=num(r.get("frip")),
        )

    for r in rows(source, "tss/tss_enrichment.tsv"):
        sample_id = r["sample_id"]
        if sample_id not in qc:
            raise LoaderError(
                f"tss/tss_enrichment.tsv names {sample_id}, which is not in the samplesheet"
            )
        qc[sample_id].update(
            n_tss=num(r.get("n_tss"), int),
            tss_enrichment=num(r.get("tss_enrichment")),
        )
    return qc


def parse_run(source):
    """Reads every file this loader understands and returns the rows to insert."""
    check_files(source, REQUIRED_FILES)

    sheet = rows(source, "samplesheet/samplesheet.csv", delimiter=",")
    if not sheet:
        raise LoaderError("samplesheet/samplesheet.csv has no rows")
    samples = [
        (r["sample_id"], r.get("condition") or None, num(r.get("replicate"), int))
        for r in sheet
    ]
    sample_ids = [s[0] for s in samples]

    data = {"samples": samples, "sample_ids": sample_ids}

    # --- atac_sample_qc: the gathered file if it is there, else the four ---
    if source.has(QC_SUMMARY):
        qc_files = [QC_SUMMARY]
        data["sample_qc"] = parse_qc_summary(source, sample_ids)
        data["qc_source"] = QC_SUMMARY
    else:
        qc_files = list(QC_MERGE_FILES)
        qc_files += [f"align/{s}.qc.tsv" for s in sample_ids]
        qc_files += [f"fragment_lengths/{s}.fragment_summary.tsv" for s in sample_ids]
        check_files(source, qc_files)
        data["sample_qc"] = parse_qc_merged(source, sample_ids)
        data["qc_source"] = f"{len(qc_files)} separate files"

    # --- atac_fragment_lengths --------------------------------------------
    rel = "fragment_lengths/fragment_lengths.tsv"
    data["fragment_lengths"] = [
        (
            r["sample_id"],
            req(r.get("fragment_length"), int, rel, "fragment_length", r["sample_id"]),
            req(r.get("count"), int, rel, "count", r["sample_id"]),
            req(r.get("fraction"), float, rel, "fraction", r["sample_id"]),
        )
        for r in rows(source, rel)
    ]

    # --- atac_tss_profile --------------------------------------------------
    rel = "tss/tss_profile.tsv"
    data["tss_profile"] = [
        (
            r["sample_id"],
            req(r.get("bin_start"), int, rel, "bin_start", r["sample_id"]),
            req(r.get("bin_end"), int, rel, "bin_end", r["sample_id"]),
            req(r.get("distance_bp"), float, rel, "distance_bp", r["sample_id"]),
            req(r.get("mean_cpm"), float, rel, "mean_cpm", r["sample_id"]),
        )
        for r in rows(source, rel)
    ]

    # --- atac_regions: the bed, with the annotation merged in --------------
    regions = {}
    order = []
    rel = "consensus/consensus_peaks.bed"
    for line in source.read_text(rel).splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        field = line.split("\t")
        if len(field) < 5:
            raise LoaderError(f"{rel}: expected 5 columns, found {len(field)} in: {line[:60]}")
        region_id = field[3]
        regions[region_id] = {
            "chrom": field[0],
            "start": int(field[1]),
            "end": int(field[2]),
            "n_samples": int(field[4]),
            "gene_id": None,
            "gene_name": None,
            "transcript_id": None,
            "strand": None,
            "tss_position": None,
            "tss_distance": None,
        }
        order.append(region_id)

    rel = "annotation/peak_annotations.tsv"
    for r in rows(source, rel):
        region_id = r["region_id"]
        if region_id not in regions:
            raise LoaderError(f"{rel}: {region_id} is not in consensus/consensus_peaks.bed")
        strand = (r.get("strand") or "").strip()
        regions[region_id].update(
            gene_id=(r.get("gene_id") or "").strip() or None,
            gene_name=(r.get("gene_name") or "").strip() or None,
            transcript_id=(r.get("transcript_id") or "").strip() or None,
            strand=strand if strand in ("+", "-") else None,
            tss_position=num(r.get("tss_position"), int),
            tss_distance=num(r.get("tss_distance"), int),
        )
    data["regions"] = [(rid, regions[rid]) for rid in order]

    # --- atac_region_counts, wide to long ----------------------------------
    rel = "counts/peak_counts.tsv"
    counts = []
    count_rows = rows(source, rel)
    for r in count_rows:
        region_id = r["region_id"]
        if region_id not in regions:
            raise LoaderError(f"{rel}: {region_id} is not in consensus/consensus_peaks.bed")
        for column, value in r.items():
            if column == "region_id":
                continue
            if column not in sample_ids:
                raise LoaderError(f"{rel}: column {column} is not a sample in the samplesheet")
            counts.append((region_id, column, req(value, int, rel, column, region_id)))
    data["region_counts"] = counts

    # --- atac_differential --------------------------------------------------
    rel = "differential/differential_accessibility.tsv"
    differential = []
    skipped = 0
    for r in rows(source, rel):
        region_id = r["region_id"]
        if region_id not in regions:
            raise LoaderError(f"{rel}: {region_id} is not in consensus/consensus_peaks.bed")
        # DESeq2 drops regions it cannot test rather than writing a blank padj,
        # but if a blank does turn up the schema will not take the row.
        if any(num(r.get(c)) is None for c in ("baseMean", "log2FoldChange", "pvalue", "padj")):
            skipped += 1
            continue
        differential.append(
            (
                region_id,
                req(r.get("baseMean"), float, rel, "baseMean", region_id),
                req(r.get("log2FoldChange"), float, rel, "log2FoldChange", region_id),
                num(r.get("lfcSE")),
                num(r.get("stat")),
                req(r.get("pvalue"), float, rel, "pvalue", region_id),
                req(r.get("padj"), float, rel, "padj", region_id),
                (r.get("status") or "").strip(),
            )
        )
    data["differential"] = differential
    data["differential_skipped"] = skipped

    # --- atac_pca and atac_pca_variance -------------------------------------
    rel = "differential/pca_scores.tsv"
    # condition and replicate are in this file too, but samples already has them.
    data["pca"] = [
        (
            r["sample_id"],
            req(r.get("PC1"), float, rel, "PC1", r["sample_id"]),
            req(r.get("PC2"), float, rel, "PC2", r["sample_id"]),
        )
        for r in rows(source, rel)
    ]

    rel = "differential/pca_variance.tsv"
    # explained_variance_percent is the ratio times 100, so only the ratio is kept.
    data["pca_variance"] = [
        (
            r["component"],
            req(r.get("explained_variance_ratio"), float, rel, "explained_variance_ratio",
                r["component"]),
        )
        for r in rows(source, rel)
    ]

    # --- atac_motifs ---------------------------------------------------------
    rel = "motifs/sea.tsv"
    lines = source.read_text(rel).splitlines()
    # SEA ends the file with a blank line and three # comment lines.
    kept = [ln for ln in lines if ln.strip() and not ln.startswith("#")]
    reader = csv.DictReader(io.StringIO("\n".join(kept)), delimiter="\t")
    motifs = []
    for r in reader:
        motif_id = (r.get("ID") or "").strip()
        motifs.append(
            (
                motif_id,
                (r.get("ALT_ID") or "").strip() or None,
                (r.get("CONSENSUS") or "").strip() or None,
                req(r.get("RANK"), int, rel, "RANK", motif_id),
                num(r.get("TP"), int),
                num(r.get("TP%")),
                num(r.get("FP"), int),
                num(r.get("FP%")),
                num(r.get("ENR_RATIO")),
                req(r.get("LOG_EVALUE"), float, rel, "LOG_EVALUE", motif_id),
            )
        )
    data["motifs"] = motifs

    # --- results: every other published file ---------------------------------
    consumed = set(REQUIRED_FILES) | set(qc_files)
    listing = source.listing()
    data["results"] = [
        (rel, sample_of(rel, sample_ids), result_type_of(rel), source.uri(rel), size)
        for rel, size in sorted(listing.items())
        if rel not in consumed
    ]
    data["consumed_count"] = len(consumed)
    return data


# ---------------------------------------------------------------------------
# Writing, all inside one transaction
# ---------------------------------------------------------------------------


def connect(db_path):
    if not os.path.exists(db_path):
        raise LoaderError(f"database not found: {db_path}")
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    if conn.execute("PRAGMA foreign_keys").fetchone()[0] != 1:
        raise LoaderError("could not turn foreign keys on")
    # Explicit transaction control: the whole load is one BEGIN.
    conn.isolation_level = None
    return conn


def image_uri_for(tag):
    """The container image a new version row records.

    A placeholder rather than the real ECR uri, because the account id must not
    land in the repo.
    """
    return f"<ECR_ACCOUNT>.dkr.ecr.us-east-2.amazonaws.com/atac-pipeline:{tag}"


def ensure_pipeline(conn, name, description=None):
    """The pipeline_id for a pipeline name, inserting the row if it is missing."""
    row = conn.execute(
        "SELECT pipeline_id FROM pipelines WHERE name = ?", (name,)
    ).fetchone()
    if row is not None:
        return row["pipeline_id"]
    cur = conn.execute(
        "INSERT INTO pipelines (name, description) VALUES (?, ?)",
        (name, description if description is not None else PIPELINE_DESCRIPTIONS.get(name)),
    )
    return cur.lastrowid


def ensure_version(conn, pipeline_id, tag, job_definition=None, image_uri=None,
                   released_at=None, update=False):
    """The version_id for a tag under a pipeline, inserting the row if missing.

    update=True also refreshes the image and job definition of a row that is
    already there, which is what registering a version again should do.
    released_at is left alone on an update: a version is released once.
    """
    row = conn.execute(
        "SELECT version_id FROM versions WHERE pipeline_id = ? AND tag = ?",
        (pipeline_id, tag),
    ).fetchone()
    image_uri = image_uri or image_uri_for(tag)
    if row is None:
        if released_at is None:
            cur = conn.execute(
                """INSERT INTO versions (pipeline_id, tag, image_uri, job_definition_arn)
                   VALUES (?, ?, ?, ?)""",
                (pipeline_id, tag, image_uri, job_definition),
            )
        else:
            cur = conn.execute(
                """INSERT INTO versions (pipeline_id, tag, image_uri,
                                         job_definition_arn, released_at)
                   VALUES (?, ?, ?, ?, ?)""",
                (pipeline_id, tag, image_uri, job_definition, released_at),
            )
        return cur.lastrowid

    version_id = row["version_id"]
    if update:
        conn.execute(
            "UPDATE versions SET image_uri = ?, job_definition_arn = ? WHERE version_id = ?",
            (image_uri, job_definition, version_id),
        )
    return version_id


def ensure_run(conn, args, source, input_path=None):
    """Creates the pipeline, version and run rows a --create-run load needs.

    input_path is runs.s3_input_path. It defaults to the samplesheet an
    ATAC-seq run publishes next to its results, which is where this loader
    has always taken it from. Another pipeline whose results do not carry
    the samplesheet passes its own.
    """
    pipeline_id = ensure_pipeline(conn, args.pipeline)
    version_id = ensure_version(
        conn, pipeline_id, normalise_tag(args.version),
        job_definition=args.job_definition, image_uri=args.image_uri,
    )

    samplesheet = input_path or source.uri("samplesheet/samplesheet.csv")
    outdir = source.uri("").rstrip("/")
    existing = conn.execute("SELECT run_id FROM runs WHERE run_id = ?", (args.run_id,)).fetchone()
    if existing is None:
        conn.execute(
            """INSERT INTO runs (run_id, version_id, submitted_by, s3_input_path,
                                 s3_output_path, batch_job_id, status)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (args.run_id, version_id, args.submitted_by, samplesheet, outdir,
             args.batch_job_id, args.status),
        )
    else:
        # A repeat load updates the run in place rather than replacing it,
        # so nothing that points at it has to be torn down.
        conn.execute(
            """UPDATE runs SET version_id = ?, submitted_by = ?, s3_input_path = ?,
                               s3_output_path = ?, batch_job_id = ?, status = ?
               WHERE run_id = ?""",
            (version_id, args.submitted_by, samplesheet, outdir,
             args.batch_job_id, args.status, args.run_id),
        )


def write_run(conn, run_id, data):
    counts = {}

    for table in DELETE_ORDER:
        conn.execute(f"DELETE FROM {table} WHERE run_id = ?", (run_id,))

    conn.executemany(
        "INSERT INTO samples (run_id, sample_id, condition, replicate) VALUES (?,?,?,?)",
        [(run_id, s, c, r) for s, c, r in data["samples"]],
    )
    counts["samples"] = len(data["samples"])

    qc_columns = [
        "total_reads", "mapped_reads", "alignment_rate_pct", "duplicate_reads",
        "duplicate_pct", "chrm_reads", "chrm_pct", "reads_kept", "fragment_pairs_kept",
        "n_peaks", "total_fragments", "fragments_in_peaks", "frip",
        "n_tss", "tss_enrichment", "mean_fragment_length", "median_fragment_length",
        "percent_below_100bp",
    ]
    conn.executemany(
        f"""INSERT INTO atac_sample_qc (run_id, sample_id, {", ".join(qc_columns)})
            VALUES ({", ".join("?" * (len(qc_columns) + 2))})""",
        [
            tuple([run_id, s] + [data["sample_qc"][s].get(c) for c in qc_columns])
            for s in data["sample_ids"]
        ],
    )
    counts["atac_sample_qc"] = len(data["sample_ids"])

    conn.executemany(
        'INSERT INTO atac_fragment_lengths (run_id, sample_id, fragment_length, "count",'
        " fraction) VALUES (?,?,?,?,?)",
        [(run_id,) + row for row in data["fragment_lengths"]],
    )
    counts["atac_fragment_lengths"] = len(data["fragment_lengths"])

    conn.executemany(
        "INSERT INTO atac_tss_profile (run_id, sample_id, bin_start, bin_end, distance_bp,"
        " mean_cpm) VALUES (?,?,?,?,?,?)",
        [(run_id,) + row for row in data["tss_profile"]],
    )
    counts["atac_tss_profile"] = len(data["tss_profile"])

    conn.executemany(
        """INSERT INTO atac_regions (run_id, region_id, chrom, "start", "end", n_samples,
                                     gene_id, gene_name, transcript_id, strand,
                                     tss_position, tss_distance)
           VALUES (?,?,?,?,?,?,?,?,?,?,?,?)""",
        [
            (run_id, rid, r["chrom"], r["start"], r["end"], r["n_samples"], r["gene_id"],
             r["gene_name"], r["transcript_id"], r["strand"], r["tss_position"],
             r["tss_distance"])
            for rid, r in data["regions"]
        ],
    )
    counts["atac_regions"] = len(data["regions"])

    conn.executemany(
        "INSERT INTO atac_region_counts (run_id, region_id, sample_id, n_fragments)"
        " VALUES (?,?,?,?)",
        [(run_id,) + row for row in data["region_counts"]],
    )
    counts["atac_region_counts"] = len(data["region_counts"])

    conn.executemany(
        """INSERT INTO atac_differential (run_id, region_id, base_mean, log2fc, lfc_se,
                                          stat, pvalue, padj, status)
           VALUES (?,?,?,?,?,?,?,?,?)""",
        [(run_id,) + row for row in data["differential"]],
    )
    counts["atac_differential"] = len(data["differential"])

    conn.executemany(
        "INSERT INTO atac_pca (run_id, sample_id, pc1, pc2) VALUES (?,?,?,?)",
        [(run_id,) + row for row in data["pca"]],
    )
    counts["atac_pca"] = len(data["pca"])

    conn.executemany(
        "INSERT INTO atac_pca_variance (run_id, component, explained_variance_ratio)"
        " VALUES (?,?,?)",
        [(run_id,) + row for row in data["pca_variance"]],
    )
    counts["atac_pca_variance"] = len(data["pca_variance"])

    conn.executemany(
        """INSERT INTO atac_motifs (run_id, motif_id, motif_name, consensus, "rank",
                                    tp, tp_pct, fp, fp_pct, enr_ratio, log_evalue)
           VALUES (?,?,?,?,?,?,?,?,?,?,?)""",
        [(run_id,) + row for row in data["motifs"]],
    )
    counts["atac_motifs"] = len(data["motifs"])

    conn.executemany(
        """INSERT INTO results (run_id, sample_id, result_type, s3_path, size_bytes)
           VALUES (?,?,?,?,?)""",
        [
            (run_id, sample_id, result_type, uri, size)
            for _rel, sample_id, result_type, uri, size in data["results"]
        ],
    )
    counts["results"] = len(data["results"])
    return counts


def load(args):
    source = open_source(args.results, args.profile)
    data = parse_run(source)
    # Asked for before the transaction opens, so a slow or failing AWS call
    # does not sit inside BEGIN and nothing is written if it fails.
    facts = batch_job_facts(args.batch_job_id, args.profile) if args.batch_job_id else None

    conn = connect(args.db)
    try:
        conn.execute("BEGIN")
        if args.create_run:
            ensure_run(conn, args, source)
        run = conn.execute("SELECT run_id FROM runs WHERE run_id = ?", (args.run_id,)).fetchone()
        if run is None:
            raise LoaderError(
                f"run {args.run_id} is not in the database. "
                "Pass --create-run with --version to make it."
            )
        counts = write_run(conn, args.run_id, data)
        if facts is not None:
            settings = facts.settings
            conn.execute(
                "UPDATE runs SET started_at = ?, finished_at = ? WHERE run_id = ?",
                (facts.started_at, facts.finished_at, args.run_id),
            )
            # The job's own createdAt, so a run loaded weeks later is not
            # stamped with the time of the load. A job with no createdAt
            # leaves whatever submitted_at is already on the row.
            if facts.submitted_at is not None:
                conn.execute(
                    "UPDATE runs SET submitted_at = ? WHERE run_id = ?",
                    (facts.submitted_at, args.run_id),
                )
            # Cleared first, so a repeat load replaces this run's settings
            # rather than doubling them or leaving one the job no longer has.
            conn.execute("DELETE FROM run_settings WHERE run_id = ?", (args.run_id,))
            conn.executemany(
                "INSERT INTO run_settings (run_id, name, value) VALUES (?, ?, ?)",
                [(args.run_id, name, value) for name, value in sorted(settings.items())],
            )
            counts["run_settings"] = len(settings)
        problems = conn.execute("PRAGMA foreign_key_check").fetchall()
        if problems:
            raise LoaderError(f"foreign_key_check found {len(problems)} bad rows, rolled back")
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()
    return counts, data


def build_parser():
    parser = argparse.ArgumentParser(
        description="Load one finished ATAC-seq run into the platform database."
    )
    parser.add_argument("--db", required=True, help="path to the SQLite database")
    parser.add_argument(
        "--results", required=True,
        help="s3://bucket/prefix/results or a local results folder",
    )
    parser.add_argument("--run-id", required=True, type=int, help="runs.run_id to load into")
    parser.add_argument("--profile", help="AWS profile, for an s3:// results path")
    parser.add_argument(
        "--create-run", action="store_true",
        help="make the pipeline, version and run rows if they are not there yet",
    )
    parser.add_argument(
        "--version",
        help="version tag, needed with --create-run. A leading v is added if missing,"
             " so 1.1.2 and v1.1.2 both mean v1.1.2",
    )
    parser.add_argument(
        "--pipeline", default="atac-seq", help="pipeline name (default: atac-seq)"
    )
    parser.add_argument(
        "--batch-job-id",
        help="the AWS Batch job id for this run. The job's createdAt, startedAt"
             " and stoppedAt become the run's submitted_at, started_at and"
             " finished_at, and its parameters become the run_settings rows",
    )
    parser.add_argument("--status", default="SUCCEEDED", help="run status (default: SUCCEEDED)")
    parser.add_argument("--job-definition", help="Batch job definition, e.g. atac-pipeline:10")
    parser.add_argument(
        "--image-uri",
        help="container image for a new version row (default: a non secret placeholder)",
    )
    parser.add_argument(
        "--submitted-by", default="loader", help="runs.submitted_by (default: loader)"
    )
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.create_run and not args.version:
        build_parser().error("--create-run needs --version")
    try:
        counts, data = load(args)
    except LoaderError as exc:
        print(f"load failed: {exc}", file=sys.stderr)
        return 1

    print(f"Loaded run {args.run_id} from {args.results}")
    width = max(len(t) for t in counts)
    for table, n in counts.items():
        print(f"  {table.ljust(width)}  {n:>7,}")
    print(f"  {'TOTAL'.ljust(width)}  {sum(counts.values()):>7,}")
    print(f"  sample QC read from {data['qc_source']}")
    if data["differential_skipped"]:
        print(
            f"  skipped {data['differential_skipped']} differential rows with no padj"
        )
    print("foreign_key_check: clean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
