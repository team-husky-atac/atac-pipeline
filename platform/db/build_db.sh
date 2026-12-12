#!/usr/bin/env bash
#
# ATAC-62: build the platform demo database in one command.
#
# Creates the database from schema.sql, registers the released versions from
# their Batch job definitions, then loads every finished run from its published
# results. Run times and run settings come from Batch itself, so nothing in
# here is typed in by hand except which runs to load.
#
# Usage:
#   platform/db/build_db.sh [--force] [DB_PATH]
#
#   DB_PATH   where to write the database. Defaults to the path
#             platform/app/db.py reads, so the app picks it up with no config.
#   --force   overwrite DB_PATH if it is already there.
#
# Needs the AWS profile below and boto3. Set PYTHON to pick the interpreter,
# for example PYTHON=~/.venvs/atac-platform/bin/python platform/db/build_db.sh
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCHEMA="$HERE/schema.sql"
REGISTER="$HERE/register_version.py"
LOADER="$HERE/load_run.py"
VARIANT_LOADER="$HERE/load_variants.py"

# platform/app/db.py resolves DB_PATH to platform/db/atac_platform.db.
DEFAULT_DB="$HERE/atac_platform.db"

PYTHON="${PYTHON:-python3}"
PROFILE="atac"
BUCKET="s3://atac-platform-husky"
PIPELINE="atac-seq"
VERSION="v1.1.2"
JOB_DEFINITION="atac-pipeline:10"

# v1.2.0 is released as atac-pipeline:11, but no run has been loaded from it
# yet, so it is registered on its own and every run in RUNS stays on VERSION.
LATEST_VERSION="v1.2.0"
LATEST_JOB_DEFINITION="atac-pipeline:11"

# v1.0.4 is the fix release of the 1.0 line, on atac-pipeline:12. It is here
# because 1.0 is the version the report describes, and until this release it
# could not be run from the job definition's own defaults.
#
# Its run is loaded on its own rather than in the RUNS loop below, because
# that loop puts every run on VERSION and atac-pipeline:10. This one is a
# different version on a different revision.
#
# Two differences from the 1.1 and 1.2 revisions, both expected:
# the revision takes no min_samples, so the version has no min_samples
# setting; and the run publishes no consensus_summary.tsv, which the loader
# does not need and nothing else reads.
V104_VERSION="v1.0.4"
V104_JOB_DEFINITION="atac-pipeline:12"
V104_RUN_ID="8"
V104_PREFIX="runs/v104-smoke-20261212/results"
V104_JOB_ID="ccf5988e-98b3-4ffe-8da9-92e879d881c6"

# run_id | label | results prefix under $BUCKET | Batch job id
#
# atac-run-6 is deliberately not here: atac-run-7 ran with the same settings
# and published to the same prefix, so it overwrote atac-run-6's outputs and
# loading both would file one set of results under two runs.
#
# atac-run-5 sits under a folder named test-min-samples-3 but actually ran with
# min_samples 2. The folder name is wrong, the results are not, and the value
# shown for the run comes from the job's own parameters rather than the path.
RUNS=(
  "1|full dataset|runs/full-20261211/results|420b17c9-96e4-44ee-9004-25ad83b657fa"
  "2|smoke, rev 10|runs/smoke-rev10-20261211/results|4af285a6-3d46-45ea-b29a-44d1b9e4bae6"
  "3|atac-run-5|runs/test-min-samples-3/result|53de92d9-b66d-4127-8025-a4486699cb06"
  "4|atac-run-7|runs/test-min-samples-3/results|d0bd7945-4543-429f-80ae-47cb96effda5"
  "5|atac-run-8|runs/test-min-samples-4/results|3d1e8b5e-c40d-4cd9-ba97-88cd9b0a3f88"
  "6|atac-run-9|runs/test-min-samples-2_1/results|c33a93c2-4415-42da-9797-bb50336fea6d"
)

# The variant-call smoke run, loaded by load_variants.py rather than the
# loop above, because its results are a VCF and a manifest rather than the
# ATAC-seq tables.
#
# It reads a pinned copy of the results, not variant-call/runs/default.
# Every variant-call revision publishes to that same default prefix, so each
# run overwrites the one before it, which already happened once on
# 2026-12-12. The copy under smoke-v1.1.1 was taken that day from the output
# of job 3c2a4ae0 on variant-call:5, so a rebuild loads the same files every
# time. Its VCF is sha256
# 7603deaf5cafdb368c922d98b042b54a507d1d746bb603cce0d39ec71f85dad4, which is
# the checksum the manifest next to it records.
#
# One oddity that follows from the pinning: the Batch job's own outdir
# parameter still reads runs/default/results, because that is where the job
# actually wrote. So this run's s3_output_path is the pinned prefix while its
# outdir run_setting is the original one. Both are true, and the run settings
# are meant to be the values the job ran with rather than where the files
# were put afterwards.
VC_PIPELINE="variant-call"
VC_VERSION="v1.1.1"
VC_JOB_DEFINITION="variant-call:5"
VC_RUN_ID="7"
VC_PREFIX="variant-call/runs/smoke-v1.1.1/results"
VC_JOB_ID="3c2a4ae0-087e-40e3-b93c-482c6435e5d4"

STEP="starting up"
trap 'printf "\nbuild_db.sh failed during: %s\n" "$STEP" >&2' ERR

step() {
  STEP="$1"
  printf '\n==> %s\n' "$1"
}

die() {
  printf 'build_db.sh: %s\n' "$1" >&2
  exit 2
}

# --- arguments ------------------------------------------------------------

FORCE=0
DB=""
while [ $# -gt 0 ]; do
  case "$1" in
    --force) FORCE=1 ;;
    -h|--help)
      sed -n '3,19p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    -*) die "unknown option $1. Try --help" ;;
    *)
      [ -n "$DB" ] && die "give the database path once, not twice"
      DB="$1"
      ;;
  esac
  shift
done
DB="${DB:-$DEFAULT_DB}"

# --- checks before anything is written ------------------------------------

step "Checking what we need"

for f in "$SCHEMA" "$REGISTER" "$LOADER" "$VARIANT_LOADER"; do
  [ -f "$f" ] || die "missing $f"
done

if [ -e "$DB" ] && [ "$FORCE" -ne 1 ]; then
  die "$DB is already there. Pass --force to overwrite it, or give another path."
fi

command -v "$PYTHON" >/dev/null 2>&1 || die "no interpreter at $PYTHON. Set PYTHON."
"$PYTHON" -c 'import boto3' 2>/dev/null \
  || die "$PYTHON has no boto3, which the Batch lookups need.
       pip install -r platform/app/requirements.txt, or set PYTHON to an
       interpreter that has it."
command -v aws >/dev/null 2>&1 || die "the aws CLI is not on PATH"
aws --profile "$PROFILE" sts get-caller-identity >/dev/null 2>&1 \
  || die "AWS profile '$PROFILE' is not usable. Check your credentials."

echo "    interpreter  $PYTHON"
echo "    database     $DB"
echo "    profile      $PROFILE"

# --- build ----------------------------------------------------------------

step "Creating the database from schema.sql"
rm -f "$DB"
mkdir -p "$(dirname "$DB")"
sqlite3 "$DB" < "$SCHEMA"
echo "    $(basename "$DB") created"

step "Registering $PIPELINE $VERSION from $JOB_DEFINITION"
"$PYTHON" "$REGISTER" \
  --db "$DB" \
  --pipeline "$PIPELINE" \
  --version "$VERSION" \
  --job-definition "$JOB_DEFINITION" \
  --profile "$PROFILE"

step "Registering $PIPELINE $LATEST_VERSION from $LATEST_JOB_DEFINITION"
"$PYTHON" "$REGISTER" \
  --db "$DB" \
  --pipeline "$PIPELINE" \
  --version "$LATEST_VERSION" \
  --job-definition "$LATEST_JOB_DEFINITION" \
  --profile "$PROFILE"

step "Registering $PIPELINE $V104_VERSION from $V104_JOB_DEFINITION"
"$PYTHON" "$REGISTER" \
  --db "$DB" \
  --pipeline "$PIPELINE" \
  --version "$V104_VERSION" \
  --job-definition "$V104_JOB_DEFINITION" \
  --profile "$PROFILE"

step "Registering $VC_PIPELINE $VC_VERSION from $VC_JOB_DEFINITION"
"$PYTHON" "$REGISTER" \
  --db "$DB" \
  --pipeline "$VC_PIPELINE" \
  --version "$VC_VERSION" \
  --job-definition "$VC_JOB_DEFINITION" \
  --profile "$PROFILE"

for entry in "${RUNS[@]}"; do
  IFS='|' read -r run_id label prefix job_id <<<"$entry"
  step "Loading run $run_id ($label) from $prefix"
  "$PYTHON" "$LOADER" \
    --db "$DB" \
    --results "$BUCKET/$prefix" \
    --run-id "$run_id" \
    --create-run \
    --version "$VERSION" \
    --pipeline "$PIPELINE" \
    --job-definition "$JOB_DEFINITION" \
    --batch-job-id "$job_id" \
    --status SUCCEEDED \
    --submitted-by "build_db.sh" \
    --profile "$PROFILE"
done

step "Loading run $VC_RUN_ID (variant-call smoke) from $VC_PREFIX"
"$PYTHON" "$VARIANT_LOADER" \
  --db "$DB" \
  --results "$BUCKET/$VC_PREFIX" \
  --run-id "$VC_RUN_ID" \
  --create-run \
  --version "$VC_VERSION" \
  --pipeline "$VC_PIPELINE" \
  --job-definition "$VC_JOB_DEFINITION" \
  --batch-job-id "$VC_JOB_ID" \
  --status SUCCEEDED \
  --submitted-by "build_db.sh" \
  --profile "$PROFILE"

step "Loading run $V104_RUN_ID ($V104_VERSION smoke) from $V104_PREFIX"
"$PYTHON" "$LOADER" \
  --db "$DB" \
  --results "$BUCKET/$V104_PREFIX" \
  --run-id "$V104_RUN_ID" \
  --create-run \
  --version "$V104_VERSION" \
  --pipeline "$PIPELINE" \
  --job-definition "$V104_JOB_DEFINITION" \
  --batch-job-id "$V104_JOB_ID" \
  --status SUCCEEDED \
  --submitted-by "build_db.sh" \
  --profile "$PROFILE"

# --- summary --------------------------------------------------------------

step "Summary"
"$PYTHON" - "$DB" <<'PY'
import sqlite3
import sys

conn = sqlite3.connect(sys.argv[1])
conn.row_factory = sqlite3.Row
conn.execute("PRAGMA foreign_keys = ON")

print()
print("Versions")
versions = conn.execute(
    """SELECT p.name AS pipeline, v.version_id, v.tag, v.job_definition_arn,
              v.image_uri,
              (SELECT COUNT(*) FROM version_settings s
                WHERE s.version_id = v.version_id) AS settings
         FROM versions v JOIN pipelines p ON p.pipeline_id = v.pipeline_id
        ORDER BY v.version_id"""
).fetchall()
for v in versions:
    print(f"  {v['pipeline']} {v['tag']}  {v['job_definition_arn']}"
          f"  {v['settings']} settings")
    print(f"    image  {v['image_uri']}")

print()
print("Runs")
runs = conn.execute(
    """SELECT r.run_id, v.tag, r.status, r.started_at, r.finished_at,
              r.s3_output_path,
              (SELECT value FROM run_settings s
                WHERE s.run_id = r.run_id AND s.name = 'min_samples')
                AS min_samples,
              (SELECT value FROM run_settings s
                WHERE s.run_id = r.run_id AND s.name = 'samplesheet')
                AS samplesheet,
              (SELECT COUNT(*) FROM run_settings s
                WHERE s.run_id = r.run_id) AS settings,
              (SELECT COUNT(*) FROM samples s WHERE s.run_id = r.run_id)
                AS samples,
              (SELECT COUNT(*) FROM atac_regions a WHERE a.run_id = r.run_id)
                AS regions
         FROM runs r JOIN versions v ON v.version_id = r.version_id
        ORDER BY r.run_id"""
).fetchall()
def data_note(row):
    """Runs off the smoke samplesheet are test data, not findings."""
    sheet = row["samplesheet"] or ""
    return "(test data)" if "/smoke/" in sheet else ""


head = (f"  {'run':>3}  {'tag':8}  {'min_samples':>11}  {'samples':>7}"
        f"  {'regions':>8}  {'started':19}  {'finished':19}  {'data':11}")
print(head)
print("  " + "-" * (len(head) - 2))
for r in runs:
    print(f"  {r['run_id']:>3}  {r['tag']:8}  {str(r['min_samples'] or '-'):>11}"
          f"  {r['samples']:>7}  {r['regions']:>8,}"
          f"  {r['started_at'] or '-':19}  {r['finished_at'] or '-':19}"
          f"  {data_note(r):11}")
for r in runs:
    note = f"  {data_note(r)}" if data_note(r) else ""
    print(f"  run {r['run_id']}  {r['status']}  {r['settings']} settings"
          f"  {r['s3_output_path']}{note}")
    print(f"         samplesheet  {r['samplesheet'] or '-'}")

print()
print("Rows per table")
tables = [
    row[0] for row in conn.execute(
        "SELECT name FROM sqlite_master WHERE type = 'table'"
        " AND name NOT LIKE 'sqlite_%' ORDER BY name"
    )
]
width = max(len(t) for t in tables)
total = 0
for table in tables:
    n = conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
    total += n
    print(f"  {table.ljust(width)}  {n:>9,}")
print(f"  {'TOTAL'.ljust(width)}  {total:>9,}")

problems = conn.execute("PRAGMA foreign_key_check").fetchall()
print()
print(f"foreign_key_check: {'clean' if not problems else str(len(problems)) + ' bad rows'}")
conn.close()
if problems:
    sys.exit(1)
PY

printf '\nDone. %s is ready.\n' "$DB"
