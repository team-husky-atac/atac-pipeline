#!/usr/bin/env bash
# align_and_clean.sh - ATAC-seq request step 3: align, clean, and filter one sample.
#
#   bash align_and_clean.sh <sample_id> <fastq_1.trim.fastq.gz> <fastq_2.trim.fastq.gz> \
#                           <bowtie2_index_prefix> <outdir> [threads]
#
# Produces, under <outdir>:
#   align/<sample_id>.bowtie2.log        - bowtie2's own alignment summary
#   align/<sample_id>.qc.tsv             - total reads, chrM reads, chrM %, reads kept after filtering
#   filtered/<sample_id>.filtered.bam(.bai) - proper pairs, MAPQ>=30, no duplicates, chr1-22/X/Y only
#
# Follows the request's order: align -> fixmate -> sort -> markdup -> chrM% -> filter.
# fixmate needs name-sorted input, so bowtie2's output is name-sorted first, then
# coordinate-sorted again after fixmate, before markdup.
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

align_dir="$outdir/align"
clean_dir="$outdir/clean"
filtered_dir="$outdir/filtered"
mkdir -p "$align_dir" "$clean_dir" "$filtered_dir"

# The reference's own standard chromosomes: chr1-22, X and Y. Listed explicitly so
# a read on an unplaced contig or decoy is never kept, matching the request's rule.
STD_CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 \
            chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

echo "[$sample_id] aligning with bowtie2 --very-sensitive -X 2000"
bowtie2 --very-sensitive -X 2000 -p "$threads" \
    -x "$index" -1 "$fq1" -2 "$fq2" \
    2> "$align_dir/${sample_id}.bowtie2.log" \
    | samtools sort -n -@ "$threads" -o "$align_dir/${sample_id}.namesorted.bam" -

echo "[$sample_id] fixmate, sort, markdup"
samtools fixmate -m "$align_dir/${sample_id}.namesorted.bam" "$align_dir/${sample_id}.fixmate.bam"
samtools sort -@ "$threads" -o "$align_dir/${sample_id}.possorted.bam" "$align_dir/${sample_id}.fixmate.bam"
samtools markdup "$align_dir/${sample_id}.possorted.bam" "$clean_dir/${sample_id}.markdup.bam"
samtools index "$clean_dir/${sample_id}.markdup.bam"

echo "[$sample_id] QC: chrM share"
total=$(samtools view -c "$clean_dir/${sample_id}.markdup.bam")
chrm=$(samtools idxstats "$clean_dir/${sample_id}.markdup.bam" | awk '$1 == "chrM" {print $3 + $4; found=1} END {if (!found) print 0}')
chrm_pct=$(awk -v c="$chrm" -v t="$total" 'BEGIN { printf "%.4f", (t > 0 ? 100.0 * c / t : 0) }')

echo "[$sample_id] filtering: proper pairs, MAPQ>=30, no duplicates, standard chromosomes"
samtools view -@ "$threads" -b -f 2 -F 1024 -q 30 \
    "$clean_dir/${sample_id}.markdup.bam" "${STD_CHROMS[@]}" \
    2>/dev/null \
    -o "$filtered_dir/${sample_id}.filtered.bam"
samtools index "$filtered_dir/${sample_id}.filtered.bam"
kept=$(samtools view -c "$filtered_dir/${sample_id}.filtered.bam")

printf "sample_id\ttotal_reads\tchrM_reads\tchrM_pct\treads_kept\n" > "$align_dir/${sample_id}.qc.tsv"
printf "%s\t%d\t%d\t%s\t%d\n" "$sample_id" "$total" "$chrm" "$chrm_pct" "$kept" >> "$align_dir/${sample_id}.qc.tsv"

echo "[$sample_id] done - total $total, chrM $chrm ($chrm_pct%), kept $kept -> $filtered_dir/${sample_id}.filtered.bam"
