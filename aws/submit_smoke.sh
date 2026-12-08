#!/usr/bin/env bash
# Run the released pipeline on the smoke set as an AWS Batch job (ATAC-17)
# Needs AWS credentials for the project account
# Usage: aws/submit_smoke.sh [job-definition] (default: atac-pipeline = latest active revision)
set -euo pipefail

BUCKET="s3://atac-platform-husky"
JOB_DEF="${1:-atac-pipeline}"
RUN_ID="smoke-$(date +%Y%m%d-%H%M%S)"

# Upload the smoke set (safe to rerun: copes only missing or changed files)
aws s3 sync tests/data "${BUCKET}/smoke/"
aws batch submit-job \
  --job-name "atac-${RUN_ID}" \
  --job-queue atac-queue \
  --job-definition "${JOB_DEF}" \
  --parameters "samplesheet=${BUCKET}/smoke/samplesheet.csv,outdir=${BUCKET}/results/${RUN_ID},workdir=/tmp/work"

echo "Submitted ${RUN_ID}"
echo "Check status: aws batch describe-jobs --jobs <jobID printed above>"
echo "Check output: aws s3 ls ${BUCKET}/results/${RUN_ID}/samplesheet/"
