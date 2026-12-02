#!/usr/bin/env bash

# ATAC-20: quantify paired-end fragments in consensus peaks.
#
# Usage:
# count_fragments.sh <consensus.saf> <outdir> <threads> <bam1> [bam2 ...]

set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: $0 <consensus.saf> <outdir> <threads> <bam1> [bam2 ...]" >&2
    exit 1
fi

saf="$1"
outdir="$2"
threads="$3"
shift 3

bams=("$@")

if [[ ! -s "$saf" ]]; then
    echo "Error: missing or empty SAF file: $saf" >&2
    exit 1
fi

for bam in "${bams[@]}"; do
    if [[ ! -s "$bam" ]]; then
        echo "Error: missing or empty BAM file: $bam" >&2
        exit 1
    fi
done

mkdir -p "$outdir"

featureCounts \
    -T "$threads" \
    -F SAF \
    -a "$saf" \
    -o "$outdir/featurecounts.tsv" \
    -p \
    --countReadPairs \
    -B \
    -C \
    -s 0 \
    "${bams[@]}"

echo "Fragment quantification completed."
echo "Counts: $outdir/featurecounts.tsv"
echo "Summary: $outdir/featurecounts.tsv.summary"
