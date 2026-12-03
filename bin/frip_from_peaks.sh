#!/usr/bin/env bash
# Peak count and FRiP for one sample.
# Usage: frip_from_peaks.sh <sample_id> <final.bam> <narrowPeak> [threads]
set -euo pipefail
sample=$1; bam=$2; peaks=$3; threads=${4:-1}

n_peaks=$(wc -l < "$peaks" | tr -d ' ')

# One fragment = read 1 of a proper pair (flags 1+2+64 = 67).
# Exclude unmapped, mate unmapped, secondary, duplicate, supplementary (3340).
total=$(samtools view -c -f 67 -F 3340 "$bam")

if [[ "$n_peaks" -eq 0 ]]; then
    in_peaks=0
else
    # narrowPeak is 0-based BED; SAF is 1-based, so start + 1
    awk 'BEGIN{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}
         {print $4, $1, $2+1, $3, "."}' "$peaks" > peaks.saf
    # -p --countReadPairs counts fragments; -O keeps fragments touching two peaks
    featureCounts -p --countReadPairs -O -F SAF -a peaks.saf \
        -o peaks.counts -T "$threads" "$bam" 2> featurecounts.log
    in_peaks=$(awk '$1=="Assigned"{print $2}' peaks.counts.summary)
fi

frip=$(awk -v a="$in_peaks" -v t="$total" \
    'BEGIN{ if (t > 0) printf "%.4f", a/t; else print "NA" }')

printf "sample_id\tn_peaks\ttotal_fragments\tfragments_in_peaks\tfrip\n"
printf "%s\t%s\t%s\t%s\t%s\n" "$sample" "$n_peaks" "$total" "$in_peaks" "$frip"
