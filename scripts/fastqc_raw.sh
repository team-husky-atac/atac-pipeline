#!/usr/bin/env bash
# fastqc_raw.sh - ATAC-seq request step 2: FastQC on the raw reads, before trimming.
#
#   bash fastqc_raw.sh <sample_id> <fastq_1> <fastq_2> <outdir> [threads]
#
# Produces, under <outdir>/qc_raw/:
#   <sample_id>_1_fastqc.html / .zip
#   <sample_id>_2_fastqc.html / .zip
#
# These feed into the final MultiQC report alongside the trimmed-read and
# alignment QC from the other stages.
set -euo pipefail

usage() {
    echo "usage: $0 <sample_id> <fastq_1> <fastq_2> <outdir> [threads]" >&2
    exit 1
}
[[ $# -ge 4 ]] || usage

sample_id="$1"; fq1="$2"; fq2="$3"; outdir="$4"; threads="${5:-2}"

for f in "$fq1" "$fq2"; do
    [[ -f "$f" ]] || { echo "error: file not found: $f" >&2; exit 1; }
done

qc_dir="$outdir/qc_raw"
mkdir -p "$qc_dir"

echo "[$sample_id] FastQC on raw reads (before trimming)"
fastqc -t "$threads" --outdir "$qc_dir" "$fq1" "$fq2"

echo "[$sample_id] done -> $qc_dir/"
