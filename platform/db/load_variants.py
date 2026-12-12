#!/usr/bin/env python3
"""
ATAC-64: load one finished variant-call run into the platform database.

Reads the published results of a variant-call run, either straight from S3 or
from a local folder, and fills runs, samples, results and variants in
platform/db/schema.sql. It needs two files: manifest.json, and the filtered
cohort VCF that the manifest names under outputs. Nothing is written to disk
on the way through, and the VCF is unzipped in memory with the standard
library, so there is no bcftools or pysam to install.

Usage:
  python load_variants.py --db <path> --results <s3://.../results or folder>
                          --run-id N [--profile atac]
                          [--create-run --version 1.1.1
                           --job-definition variant-call:5
                           --batch-job-id <id> --status SUCCEEDED
                           --input-path s3://.../samplesheet.csv]

Everything is read and checked before the first write, the write is one
transaction, and loading the same run again replaces that run's samples,
results and variants rather than doubling them. Every connection runs
PRAGMA foreign_keys = ON and the load ends with a foreign_key_check, so a
load that would leave a dangling row is rolled back instead.

The reading, the database helpers and the Batch lookup all come from
load_run.py, which sits next to this file, so the two loaders behave the same
way and there is one copy of each.

One row goes into variants per ALT allele, not per VCF record. A record with
ALT "G,GC" is a SNV and an insertion sharing a position, and they are counted,
filtered and typed separately. That also keeps the table's
UNIQUE (run_id, chrom, pos, ref, alt) from depending on the order GATK happened
to list the alleles in.

variants holds the site, not the genotypes: per sample GT, AD, DP, GQ and PL,
and the INFO fields, have nowhere to go in this schema and are not loaded.
"""

import argparse
import gzip
import io
import json
import sys

from load_run import (
    LoaderError,
    batch_job_facts,
    check_files,
    connect,
    ensure_run,
    normalise_tag,
    open_source,
    result_type_of,
)

MANIFEST = "manifest.json"

# Cleared in this order before a reload, so nothing is deleted while a row
# still points at it: results reference samples, both reference the run.
DELETE_ORDER = ["variants", "results", "samples"]

# What a plain nucleotide allele is made of. Anything else, such as a
# symbolic <NON_REF> or the * that marks a spanning deletion, is OTHER.
BASES = set("ACGTNacgtn")


def image_uri_for(tag):
    """The container image a new variant-call version row records.

    A placeholder rather than the real ECR uri, because the account id must
    not land in the repo. load_run.image_uri_for does the same for atac-seq.
    """
    return f"<ECR_ACCOUNT>.dkr.ecr.us-east-2.amazonaws.com/variant-call:{tag}"


def iso_to_text(value):
    """The manifest writes '2026-12-12T18:20:40Z', the schema stores UTC text."""
    if not value:
        return None
    return str(value).replace("T", " ").replace("Z", "").strip()


def var_type_of(ref, alt):
    """SNV, INDEL or OTHER, the three the schema's CHECK allows."""
    if not ref or not alt:
        return "OTHER"
    if set(ref) - BASES or set(alt) - BASES:
        return "OTHER"
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    return "INDEL"


# ---------------------------------------------------------------------------
# Parsing, all of it, before anything is written
# ---------------------------------------------------------------------------


def parse_manifest(source):
    """The manifest as a dict, with the parts this loader needs checked."""
    text = source.read_text(MANIFEST)
    try:
        manifest = json.loads(text)
    except ValueError as exc:
        raise LoaderError(f"{MANIFEST} is not valid JSON: {exc}") from exc
    if not isinstance(manifest, dict):
        raise LoaderError(f"{MANIFEST} should hold an object, not a list")

    samples = manifest.get("samples")
    if not isinstance(samples, list) or not samples:
        raise LoaderError(f"{MANIFEST} has no samples")
    for entry in samples:
        if not isinstance(entry, dict) or not entry.get("sample_id"):
            raise LoaderError(f"{MANIFEST} has a sample with no sample_id")
    return manifest


def vcf_path_of(manifest):
    """The VCF the manifest names, as a path under the results root."""
    for output in manifest.get("outputs") or []:
        if isinstance(output, dict) and output.get("type") == "vcf":
            path = output.get("path")
            if not path:
                raise LoaderError(f"{MANIFEST} lists a vcf output with no path")
            return path
    raise LoaderError(f"{MANIFEST} lists no output of type vcf")


def open_vcf_text(source, rel):
    """The VCF as lines of text, unzipped in memory if it is gzipped.

    gzip handles the block gzip that GATK and bcftools write, since a bgzipped
    file is a run of ordinary gzip members.
    """
    if rel.endswith(".gz"):
        raw = source.read_bytes(rel)
        try:
            handle = gzip.GzipFile(fileobj=io.BytesIO(raw))
            return io.TextIOWrapper(handle, encoding="utf-8")
        except OSError as exc:
            raise LoaderError(f"{rel} is not readable as gzip: {exc}") from exc
    return io.StringIO(source.read_text(rel))


def parse_vcf(source, rel):
    """One row per ALT allele, plus the sample columns the VCF declares."""
    samples = []
    seen_header = False
    rows = []
    seen = {}
    records = 0

    try:
        stream = open_vcf_text(source, rel)
        with stream:
            for lineno, line in enumerate(stream, start=1):
                line = line.rstrip("\r\n")
                if not line:
                    continue
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    samples = line.split("\t")[9:]
                    seen_header = True
                    continue
                if line.startswith("#"):
                    continue
                if not seen_header:
                    raise LoaderError(
                        f"{rel} line {lineno}: a record before the #CHROM header"
                    )
                rows.extend(parse_record(rel, lineno, line, seen))
                records += 1
    except EOFError as exc:
        raise LoaderError(f"{rel} ends in the middle of the gzip stream: {exc}") from exc
    except gzip.BadGzipFile as exc:
        raise LoaderError(f"{rel} is not readable as gzip: {exc}") from exc

    if not seen_header:
        raise LoaderError(f"{rel} has no #CHROM header line")
    return {"samples": samples, "variants": rows, "records": records}


def parse_record(rel, lineno, line, seen):
    """The variants rows one VCF record turns into, one per ALT allele."""
    f = line.split("\t")
    if len(f) < 8:
        raise LoaderError(
            f"{rel} line {lineno}: a record needs at least 8 columns, found {len(f)}"
        )
    chrom, pos_text, _id, ref, alt_text, qual_text, filter_text = f[:7]

    if not chrom:
        raise LoaderError(f"{rel} line {lineno}: no CHROM")
    try:
        pos = int(pos_text)
    except ValueError as exc:
        raise LoaderError(f"{rel} line {lineno}: POS {pos_text!r} is not a number") from exc
    if pos <= 0:
        raise LoaderError(f"{rel} line {lineno}: POS {pos} is not above zero")
    if not ref:
        raise LoaderError(f"{rel} line {lineno}: no REF")
    if not alt_text or alt_text == ".":
        # A record with no ALT is a reference call, not a variant.
        return []

    qual = None
    if qual_text and qual_text != ".":
        try:
            qual = float(qual_text)
        except ValueError as exc:
            raise LoaderError(
                f"{rel} line {lineno}: QUAL {qual_text!r} is not a number"
            ) from exc

    # '.' means the record was never filtered, which is not the same as PASS.
    filter_value = None if filter_text in ("", ".") else filter_text

    rows = []
    for alt in alt_text.split(","):
        if not alt:
            raise LoaderError(f"{rel} line {lineno}: an empty ALT allele")
        key = (chrom, pos, ref, alt)
        if key in seen:
            raise LoaderError(
                f"{rel} line {lineno}: {chrom}:{pos} {ref}>{alt} is already in the file"
                f" at line {seen[key]}, so the two rows would collide"
            )
        seen[key] = lineno
        rows.append((chrom, pos, ref, alt, qual, filter_value, var_type_of(ref, alt)))
    return rows


def parse_results(source):
    """Everything this loader will write, read and checked up front."""
    check_files(source, [MANIFEST])
    manifest = parse_manifest(source)

    vcf_rel = vcf_path_of(manifest)
    check_files(source, [vcf_rel])
    vcf = parse_vcf(source, vcf_rel)

    samples = [
        (entry["sample_id"], entry.get("condition") or None, None)
        for entry in manifest["samples"]
    ]
    sample_ids = [s[0] for s in samples]
    unknown = [s for s in vcf["samples"] if s not in sample_ids]
    if unknown:
        raise LoaderError(
            f"{vcf_rel} has sample columns the manifest does not list: "
            + ", ".join(unknown)
        )

    # The manifest names the type of the files it published; anything else
    # under the prefix is still indexed, typed by its extension.
    declared = {
        output["path"]: output.get("type")
        for output in manifest.get("outputs") or []
        if isinstance(output, dict) and output.get("path")
    }
    listing = source.listing()
    results = [
        # md5 stays NULL: the manifest carries a sha256, and a sha256 filed
        # under a column named md5 is worse than no checksum at all.
        (None, declared.get(rel) or result_type_of(rel), source.uri(rel), size)
        for rel, size in sorted(listing.items())
    ]

    pipeline = manifest.get("pipeline") or {}
    return {
        "manifest": manifest,
        "vcf_rel": vcf_rel,
        "samples": samples,
        "sample_ids": sample_ids,
        "vcf_samples": vcf["samples"],
        "variants": vcf["variants"],
        "records": vcf["records"],
        "results": results,
        "started_at": iso_to_text(pipeline.get("started_at")),
        "finished_at": iso_to_text(pipeline.get("finished_at")),
        "manifest_version": pipeline.get("version"),
    }


# ---------------------------------------------------------------------------
# Writing, all inside one transaction
# ---------------------------------------------------------------------------


def write_run(conn, run_id, data):
    counts = {}

    for table in DELETE_ORDER:
        conn.execute(f"DELETE FROM {table} WHERE run_id = ?", (run_id,))

    conn.executemany(
        "INSERT INTO samples (run_id, sample_id, condition, replicate) VALUES (?,?,?,?)",
        [(run_id, s, c, r) for s, c, r in data["samples"]],
    )
    counts["samples"] = len(data["samples"])

    conn.executemany(
        """INSERT INTO results (run_id, sample_id, result_type, s3_path, size_bytes)
           VALUES (?,?,?,?,?)""",
        [(run_id,) + row for row in data["results"]],
    )
    counts["results"] = len(data["results"])

    conn.executemany(
        """INSERT INTO variants (run_id, chrom, pos, ref, alt, qual, filter, var_type)
           VALUES (?,?,?,?,?,?,?,?)""",
        [(run_id,) + row for row in data["variants"]],
    )
    counts["variants"] = len(data["variants"])
    return counts


def resolve_input_path(args, settings):
    """runs.s3_input_path for a new run row.

    A variant-call run does not publish its samplesheet next to its results,
    so it comes from --input-path, or from the job's own samplesheet
    parameter when there is a job to ask.
    """
    if args.input_path:
        return args.input_path
    if settings and settings.get("samplesheet"):
        return settings["samplesheet"]
    raise LoaderError(
        "nothing to record as the run's input path. Pass --input-path, or "
        "--batch-job-id so the samplesheet can be read from the job"
    )


def load(args):
    source = open_source(args.results, args.profile)
    data = parse_results(source)
    # Asked for before the transaction opens, so a slow or failing AWS call
    # does not sit inside BEGIN and nothing is written if it fails.
    facts = batch_job_facts(args.batch_job_id, args.profile) if args.batch_job_id else None
    settings = facts.settings if facts is not None else None

    input_path = resolve_input_path(args, settings) if args.create_run else None
    if args.create_run and not args.image_uri:
        args.image_uri = image_uri_for(normalise_tag(args.version))

    conn = connect(args.db)
    try:
        conn.execute("BEGIN")
        if args.create_run:
            ensure_run(conn, args, source, input_path=input_path)
        run = conn.execute(
            "SELECT run_id FROM runs WHERE run_id = ?", (args.run_id,)
        ).fetchone()
        if run is None:
            raise LoaderError(
                f"run {args.run_id} is not in the database. "
                "Pass --create-run with --version to make it."
            )
        counts = write_run(conn, args.run_id, data)

        if facts is not None:
            submitted_at = facts.submitted_at
            started_at, finished_at, settings = (
                facts.started_at, facts.finished_at, facts.settings
            )
        else:
            # No job to ask, so fall back to the times the manifest records.
            # It says when the pipeline ran, not when the job was submitted,
            # so submitted_at keeps whatever is already on the row.
            submitted_at = None
            started_at, finished_at, settings = data["started_at"], data["finished_at"], {}
        conn.execute(
            "UPDATE runs SET started_at = ?, finished_at = ? WHERE run_id = ?",
            (started_at, finished_at, args.run_id),
        )
        # The job's own createdAt, so a run loaded weeks later is not stamped
        # with the time of the load.
        if submitted_at is not None:
            conn.execute(
                "UPDATE runs SET submitted_at = ? WHERE run_id = ?",
                (submitted_at, args.run_id),
            )
        if settings:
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
        description="Load one finished variant-call run into the platform database."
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
             " so 1.1.1 and v1.1.1 both mean v1.1.1",
    )
    parser.add_argument(
        "--pipeline", default="variant-call", help="pipeline name (default: variant-call)"
    )
    parser.add_argument(
        "--batch-job-id",
        help="the AWS Batch job id for this run. The job's createdAt, startedAt"
             " and stoppedAt become the run's submitted_at, started_at and"
             " finished_at, and its parameters become the run_settings rows."
             " Without it the started and finished times come from the manifest,"
             " submitted_at is left alone and there are no run_settings",
    )
    parser.add_argument("--status", default="SUCCEEDED", help="run status (default: SUCCEEDED)")
    parser.add_argument(
        "--job-definition", help="Batch job definition, e.g. variant-call:5"
    )
    parser.add_argument(
        "--input-path",
        help="runs.s3_input_path, normally the samplesheet. Defaults to the"
             " samplesheet parameter of the Batch job given with --batch-job-id",
    )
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

    types = {}
    for row in data["variants"]:
        types[row[6]] = types.get(row[6], 0) + 1
    shape = ", ".join(f"{n:,} {name}" for name, n in sorted(types.items()))
    print(f"  {data['records']:,} VCF records from {data['vcf_rel']}")
    print(f"  variant rows: {shape}" if shape else "  no variant rows")
    if data["manifest_version"]:
        print(f"  manifest calls the pipeline version {data['manifest_version']}")
    print("foreign_key_check: clean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
