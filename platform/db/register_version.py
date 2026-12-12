#!/usr/bin/env python3
"""
ATAC-61: register a pipeline and one of its released versions in the platform
database, so the New run form has something to list.

Nothing about the version is kept by hand here. Both the settings the form
offers and the image the version ran are read from the Batch job definition the
version points at, with describe-job-definitions, so the form offers exactly
the parameters that revision accepts and the defaults it would use. Revision 10
takes bt2_index, for instance, and revision 9 does not.

Usage:
  python register_version.py --db <path> --pipeline atac-seq --version v1.1.2
                             --job-definition atac-pipeline:10 [--profile atac]

  python register_version.py --db <path> --pipeline atac-seq --version v1.1.2
                             --job-definition atac-pipeline:10
                             --parameters-file params.json

--parameters-file reads the job definition from a file instead of calling AWS,
which is how the tests run with no credentials. It takes a whole
describe-job-definitions response, or one job definition object, or a plain
{"name": "value"} map of parameters, which carries no image and so needs
--image-uri alongside it.

Running it again updates rather than duplicates: the version row keeps its
version_id and released_at and has its image and job definition refreshed, and
version_settings is brought in line with the job definition, so a setting the
revision no longer accepts goes away. allowed_values is left alone, because a
job definition does not say anything about it and someone may have filled it in
by hand.

No account id is written. versions.image_uri is the job definition's own image,
digest pinned as Batch holds it, with the 12 digit account number in the
registry host replaced by <ECR_ACCOUNT> and nothing else touched, so the row
says which image actually ran. The job definition is stored as name:revision,
not as the full ARN, for the same reason.
"""

import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from load_run import (  # noqa: E402
    LoaderError,
    connect,
    ensure_pipeline,
    ensure_version,
    normalise_tag,
)

# Job definition parameters that are not run settings. workdir is the
# container's scratch path, not something anyone should pick on the form.
SKIP_PARAMETERS = {"workdir"}

# The order the form should show them in: the pipeline's own inputs first, then
# the reference files, then the knobs, then the two paths. A parameter that is
# not on this list is still registered, after these, so a later revision that
# adds one needs no edit here.
SETTING_ORDER = [
    "min_samples",
    "fasta",
    "gtf",
    "motifs",
    "bt2_index",
    "bt2_prefix",
    "macs_gsize",
    "samplesheet",
    "outdir",
]


class RegisterError(LoaderError):
    """Anything that should stop the registration with a readable message."""


# An ECR registry host is <account>.dkr.ecr.<region>.amazonaws.com, and the
# account number is the only part of an image uri that must not be committed.
ACCOUNT_IN_REGISTRY = re.compile(r"^\d{12}(?=\.dkr\.ecr\.)")
TWELVE_DIGITS = re.compile(r"(?<!\d)\d{12}(?!\d)")


def mask_account(image):
    """The job definition's own image with the account number taken out.

    Only the registry host is touched, so the repository name and the sha256
    digest come through byte for byte and the row still names the exact image
    that ran. The check afterwards looks at the host alone: a digest is 64 hex
    characters and can easily hold twelve digits in a row by chance, while the
    account number only ever appears in the host.
    """
    image = image.strip()
    if not image:
        raise RegisterError("the job definition has no container image")
    registry, slash, rest = image.partition("/")
    registry = ACCOUNT_IN_REGISTRY.sub("<ECR_ACCOUNT>", registry)
    if TWELVE_DIGITS.search(registry):
        raise RegisterError(
            f"could not take the account number out of {image!r}: "
            "pass --image-uri with an image that has none"
        )
    return registry + slash + rest


def parse_job_definition(value):
    """Splits name:revision, which is how the job definition is stored.

    The full ARN is accepted too and cut down to name:revision, so pasting one
    out of the console works and no account id reaches the database.
    """
    text = value.strip()
    if text.startswith("arn:"):
        text = text.rsplit("/", 1)[-1]
    if ":" not in text:
        raise RegisterError(
            f"job definition {value!r} has no revision: "
            "give it as name:revision, for example atac-pipeline:10"
        )
    name, _, revision = text.rpartition(":")
    if not name or not revision.isdigit():
        raise RegisterError(
            f"job definition {value!r} is not name:revision, for example atac-pipeline:10"
        )
    return f"{name}:{revision}"


def job_definition_from_aws(job_definition, profile=None):
    """One job definition revision, from AWS Batch."""
    try:
        import boto3  # imported here so --parameters-file needs no boto3
    except ImportError as exc:
        raise RegisterError(
            "reading a job definition from AWS needs boto3: pip install boto3, "
            "or pass --parameters-file"
        ) from exc
    session = boto3.session.Session(profile_name=profile) if profile else boto3.session.Session()
    client = session.client("batch")
    response = client.describe_job_definitions(jobDefinitions=[job_definition])
    return details_of(response, job_definition)


def job_definition_from_file(path, job_definition=None):
    """The same, read from a JSON file, so tests need no AWS."""
    try:
        with open(path, encoding="utf-8") as handle:
            data = json.load(handle)
    except OSError as exc:
        raise RegisterError(f"could not read {path}: {exc}") from exc
    except ValueError as exc:
        raise RegisterError(f"{path} is not valid JSON: {exc}") from exc
    return details_of(data, job_definition, where=path)


def details_of(data, job_definition=None, where="describe-job-definitions"):
    """The parameters and the image, out of any shape the input can take.

    image is None for a plain parameters map, which carries no container
    properties. Then --image-uri has to say what the image was.
    """
    if not isinstance(data, dict):
        raise RegisterError(f"{where}: expected an object, found {type(data).__name__}")

    if "jobDefinitions" in data:
        found = data["jobDefinitions"]
        if not found:
            raise RegisterError(
                f"{where}: no job definition matched"
                + (f" {job_definition}" if job_definition else "")
                + ". Check the name and revision, and that it is still active."
            )
        if len(found) > 1 and job_definition:
            wanted = [
                d for d in found
                if f"{d.get('jobDefinitionName')}:{d.get('revision')}" == job_definition
            ]
            found = wanted or found
        definition = found[0]
    elif "parameters" in data or "containerProperties" in data:
        definition = data
    else:
        definition = {"parameters": data}

    parameters = definition.get("parameters", {})
    if not isinstance(parameters, dict):
        raise RegisterError(f"{where}: parameters is not an object")
    if not parameters:
        raise RegisterError(
            f"{where}: that job definition has no parameters, so there is nothing "
            "for the form to offer"
        )

    image = definition.get("containerProperties", {}).get("image") or None
    return {
        "parameters": {str(k): str(v) for k, v in parameters.items()},
        "image": image,
    }


def settings_from_parameters(parameters):
    """Job definition parameters as (name, default) pairs, in form order."""
    usable = {k: v for k, v in parameters.items() if k not in SKIP_PARAMETERS}
    if not usable:
        raise RegisterError(
            "every parameter on that job definition is one we skip "
            f"({', '.join(sorted(SKIP_PARAMETERS))}), so there is nothing to register"
        )
    known = [(n, usable[n]) for n in SETTING_ORDER if n in usable]
    extra = sorted((n, v) for n, v in usable.items() if n not in SETTING_ORDER)
    return known + extra


def write_settings(conn, version_id, settings):
    """Brings version_settings in line with the job definition.

    Updates the default of a setting already there, inserts the ones that are
    new, and removes the ones the job definition no longer has. allowed_values
    is left as it is: AWS does not know about it.
    """
    before = {
        row["name"]: row["default_value"]
        for row in conn.execute(
            "SELECT name, default_value FROM version_settings WHERE version_id = ?",
            (version_id,),
        )
    }
    names = [name for name, _ in settings]
    counts = {"inserted": 0, "updated": 0, "unchanged": 0, "removed": 0}

    for name, default in settings:
        if name not in before:
            conn.execute(
                """INSERT INTO version_settings (version_id, name, default_value)
                   VALUES (?, ?, ?)""",
                (version_id, name, default),
            )
            counts["inserted"] += 1
        elif before[name] != default:
            conn.execute(
                """UPDATE version_settings SET default_value = ?
                   WHERE version_id = ? AND name = ?""",
                (default, version_id, name),
            )
            counts["updated"] += 1
        else:
            counts["unchanged"] += 1

    stale = [name for name in before if name not in names]
    for name in stale:
        conn.execute(
            "DELETE FROM version_settings WHERE version_id = ? AND name = ?",
            (version_id, name),
        )
        counts["removed"] += 1

    return counts


def register(args, details):
    """The whole registration, in one transaction."""
    job_definition = parse_job_definition(args.job_definition)
    tag = normalise_tag(args.version)
    settings = settings_from_parameters(details["parameters"])

    if args.image_uri:
        image_uri = args.image_uri
    elif details.get("image"):
        image_uri = mask_account(details["image"])
    else:
        raise RegisterError(
            "that job definition carries no container image, so there is nothing "
            "to record as versions.image_uri: pass --image-uri"
        )

    conn = connect(args.db)
    try:
        conn.execute("BEGIN")
        pipeline_id = ensure_pipeline(conn, args.pipeline, args.description)
        existing = conn.execute(
            "SELECT version_id FROM versions WHERE pipeline_id = ? AND tag = ?",
            (pipeline_id, tag),
        ).fetchone()
        version_id = ensure_version(
            conn, pipeline_id, tag,
            job_definition=job_definition,
            image_uri=image_uri,
            released_at=args.released_at,
            update=True,
        )
        counts = write_settings(conn, version_id, settings)
        problems = conn.execute("PRAGMA foreign_key_check").fetchall()
        if problems:
            raise RegisterError(
                f"foreign_key_check found {len(problems)} bad rows, rolled back"
            )
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()

    return {
        "pipeline_id": pipeline_id,
        "version_id": version_id,
        "tag": tag,
        "job_definition": job_definition,
        "image_uri": image_uri,
        "new_version": existing is None,
        "settings": settings,
        "counts": counts,
    }


def build_parser():
    parser = argparse.ArgumentParser(
        description="Register a pipeline and one released version in the platform database."
    )
    parser.add_argument("--db", required=True, help="path to the SQLite database")
    parser.add_argument(
        "--pipeline", default="atac-seq", help="pipeline name (default: atac-seq)"
    )
    parser.add_argument(
        "--version", required=True,
        help="version tag. A leading v is added if missing, so 1.1.2 and v1.1.2"
             " both mean v1.1.2",
    )
    parser.add_argument(
        "--job-definition", required=True,
        help="Batch job definition as name:revision, for example atac-pipeline:10",
    )
    parser.add_argument("--profile", help="AWS profile to read the job definition with")
    parser.add_argument(
        "--parameters-file",
        help="read the job definition from this JSON file instead of calling AWS",
    )
    parser.add_argument(
        "--image-uri",
        help="override versions.image_uri. By default it is the job definition's"
             " own image with the account number masked",
    )
    parser.add_argument(
        "--released-at",
        help="versions.released_at for a new row, as 'YYYY-MM-DD HH:MM:SS'"
             " (default: now). A row already there keeps the date it has",
    )
    parser.add_argument(
        "--description",
        help="pipelines.description, used only when the pipeline row is made",
    )
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.parameters_file:
            details = job_definition_from_file(
                args.parameters_file, parse_job_definition(args.job_definition)
            )
        else:
            details = job_definition_from_aws(
                parse_job_definition(args.job_definition), args.profile
            )
        result = register(args, details)
    except LoaderError as exc:
        print(f"register failed: {exc}", file=sys.stderr)
        return 1

    what = "Registered" if result["new_version"] else "Updated"
    print(
        f"{what} {args.pipeline} {result['tag']} "
        f"(version_id {result['version_id']}) at {result['job_definition']}"
    )
    print(f"  image  {result['image_uri']}")
    width = max(len(name) for name, _ in result["settings"])
    for name, default in result["settings"]:
        print(f"  {name.ljust(width)}  {default}")
    counts = result["counts"]
    print(
        "  settings: {inserted} inserted, {updated} updated, "
        "{unchanged} unchanged, {removed} removed".format(**counts)
    )
    print("foreign_key_check: clean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
