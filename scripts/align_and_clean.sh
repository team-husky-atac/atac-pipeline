#!/usr/bin/env bash
# align_and_clean.sh - ATAC-seq request steps 2 and 3: trim, align, clean, and filter one sample.
#
#   bash align_and_clean.sh <sample_id> <fastq_1> <fastq_2> \
#                           <bowtie2_index_prefix> <outdir> [threads]
#
# <fastq_1>/<fastq_2> are the RAW reads; this script trims them with fastp first.
#
# Produces, under <outdir>:
#   trim/<sample_id>_1.trim.fastq.gz, trim/<sample_id>_2.trim.fastq.gz - trimmed reads
#   trim/<sample_id>.fastp.json, trim/<sample_id>.fastp.html           - fastp's own report
#   align/<sample_id>.bowtie2.log         - bowtie2's own alignment summary
#   align/<sample_id>.qc.tsv              - QC metrics, see below
#   filtered/<sample_id>.filtered.bam(.bai) - proper pairs, MAPQ>=30, no duplicates,
#                                              standard chromosomes only, complete
#                                              pairs only (see note on MAPQ below)
#
# Follows the request's order: trim -> align -> fixmate -> sort -> markdup -> chrM% -> filter.
# fixmate needs name-sorted input, so bowtie2's output is name-sorted first, then
# coordinate-sorted again after fixmate, before markdup.
#
# QC columns:
#   total_reads       - every alignment record in the markdup BAM (mapped + unmapped)
#   mapped_reads       - records with the unmapped flag (0x4) not set
#   alignment_rate_pct - mapped_reads / total_reads * 100
#   duplicate_reads    - records flagged as a duplicate (0x400) by samtools markdup
#   duplicate_pct      - duplicate_reads / mapped_reads * 100
#   chrM_reads          - MAPPED reads on chrM (samtools idxstats column 3; column 4
#                         is unmapped reads whose mate maps there, not reads on chrM)
#   chrM_pct            - chrM_reads / mapped_reads * 100
#   reads_kept          - reads in the final filtered BAM
#   fragment_pairs_kept - reads_kept / 2 (every read in the filtered BAM has its mate,
#                         see the orphan-pair note below)
#
# A note on MAPQ and pairs: samtools view's -q filters each read record on its own
# MAPQ, but MAPQ is assigned per read, not per pair - a read and its mate can have
# different MAPQ when the aligner reports multi-mapping asymmetrically. Filtering
# by -q 30 alone can therefore strand one mate of a pair whose partner did not meet
# the threshold, which would break a downstream step (such as featureCounts) that
# expects complete fragments. This script removes any such orphaned mate after
# filtering, keeping only read names that still have both mates present.
set -euo pipefail

usage() {
    echo "usage: $0 <sample_id> <fastq_1> <fastq_2> <bowtie2_index_prefix> <outdir> [threads]" >&2
    exit 1
}
[[ $# -ge 5 ]] || usage

sample_id="$1"; fq1="$2"; fq2="$3"; index="$4"; outdir="$5"; threads="${6:-4}"

for f in "$fq1" "$fq2"; do
    [[ -f "$f" ]] || { echo "error: file not found: $f" >&2; exit 1; }
done

trim_dir="$outdir/trim"
align_dir="$outdir/align"
clean_dir="$outdir/clean"
filtered_dir="$outdir/filtered"
mkdir -p "$trim_dir" "$align_dir" "$clean_dir" "$filtered_dir"

echo "[$sample_id] trimming with fastp (Nextera adapter, low-quality ends)"
fastp \
    -i "$fq1" -I "$fq2" \
    -o "$trim_dir/${sample_id}_1.trim.fastq.gz" -O "$trim_dir/${sample_id}_2.trim.fastq.gz" \
    --adapter_sequence CTGTCTCTTATACACATCT --adapter_sequence_r2 CTGTCTCTTATACACATCT \
    -j "$trim_dir/${sample_id}.fastp.json" -h "$trim_dir/${sample_id}.fastp.html" \
    2> "$trim_dir/${sample_id}.fastp.log"

echo "[$sample_id] aligning with bowtie2 --very-sensitive -X 2000"
bowtie2 --very-sensitive -X 2000 -p "$threads" \
    -x "$index" \
    -1 "$trim_dir/${sample_id}_1.trim.fastq.gz" -2 "$trim_dir/${sample_id}_2.trim.fastq.gz" \
    2> "$align_dir/${sample_id}.bowtie2.log" \
    | samtools sort -n -@ "$threads" -o "$align_dir/${sample_id}.namesorted.bam" -

echo "[$sample_id] fixmate, sort, markdup"
samtools fixmate -m "$align_dir/${sample_id}.namesorted.bam" "$align_dir/${sample_id}.fixmate.bam"
samtools sort -@ "$threads" -o "$align_dir/${sample_id}.possorted.bam" "$align_dir/${sample_id}.fixmate.bam"
samtools markdup "$align_dir/${sample_id}.possorted.bam" "$clean_dir/${sample_id}.markdup.bam"
samtools index "$clean_dir/${sample_id}.markdup.bam"

echo "[$sample_id] QC: alignment rate, duplicates, chrM share"
total=$(samtools view -c "$clean_dir/${sample_id}.markdup.bam")
mapped=$(samtools view -c -F 4 "$clean_dir/${sample_id}.markdup.bam")
dup=$(samtools view -c -f 1024 "$clean_dir/${sample_id}.markdup.bam")
chrm=$(samtools idxstats "$clean_dir/${sample_id}.markdup.bam" \
       | awk '$1 == "chrM" {print $3; found=1} END {if (!found) print 0}')

pct() { awk -v n="$1" -v d="$2" 'BEGIN { printf "%.4f", (d > 0 ? 100.0 * n / d : 0) }'; }
alignment_rate=$(pct "$mapped" "$total")
dup_pct=$(pct "$dup" "$mapped")
chrm_pct=$(pct "$chrm" "$mapped")

mapfile -t ref_chroms < <(samtools view -H "$clean_dir/${sample_id}.markdup.bam" \
    | awk -F'\t' '$1 == "@SQ" { for (i = 1; i <= NF; i++) if ($i ~ /^SN:/) print substr($i, 4) }')
std_chroms=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 \
            chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
filter_chroms=()
for c in "${std_chroms[@]}"; do
    for r in "${ref_chroms[@]}"; do
        [[ "$c" == "$r" ]] && filter_chroms+=("$c") && break
    done
done
[[ ${#filter_chroms[@]} -gt 0 ]] || { echo "error: none of the standard chromosomes are in this reference" >&2; exit 1; }

echo "[$sample_id] filtering: proper pairs, MAPQ>=30, no duplicates, on: ${filter_chroms[*]}"
samtools view -@ "$threads" -b -f 2 -F 1024 -q 30 \
    "$clean_dir/${sample_id}.markdup.bam" "${filter_chroms[@]}" \
    -o "$filtered_dir/${sample_id}.prefilter.bam"

echo "[$sample_id] checking for a mate stranded by the MAPQ filter"
singleton_count=$(samtools view "$filtered_dir/${sample_id}.prefilter.bam" | cut -f1 | sort | uniq -c | awk '$1 != 2' | wc -l)
if [[ "$singleton_count" -gt 0 ]]; then
    echo "[$sample_id] $singleton_count read(s) had only one mate pass the MAPQ filter; removing them so every kept fragment is a complete pair"
fi
samtools view "$filtered_dir/${sample_id}.prefilter.bam" | cut -f1 | sort | uniq -c | awk '$1 == 2 {print $2}' \
    > "$filtered_dir/${sample_id}.complete_pairs.txt"
samtools view -@ "$threads" -b -N "$filtered_dir/${sample_id}.complete_pairs.txt" \
    "$filtered_dir/${sample_id}.prefilter.bam" -o "$filtered_dir/${sample_id}.filtered.bam"
samtools index "$filtered_dir/${sample_id}.filtered.bam"
rm -f "$filtered_dir/${sample_id}.prefilter.bam" "$filtered_dir/${sample_id}.complete_pairs.txt"

kept=$(samtools view -c "$filtered_dir/${sample_id}.filtered.bam")
fragment_pairs=$((kept / 2))

{
    printf "sample_id\ttotal_reads\tmapped_reads\talignment_rate_pct\tduplicate_reads\tduplicate_pct\tchrM_reads\tchrM_pct\treads_kept\tfragment_pairs_kept\n"
    printf "%s\t%d\t%d\t%s\t%d\t%s\t%d\t%s\t%d\t%d\n" \
        "$sample_id" "$total" "$mapped" "$alignment_rate" "$dup" "$dup_pct" "$chrm" "$chrm_pct" "$kept" "$fragment_pairs"
} > "$align_dir/${sample_id}.qc.tsv"

echo "[$sample_id] done - $fragment_pairs fragment pairs kept of $total total reads -> $filtered_dir/${sample_id}.filtered.bam"
