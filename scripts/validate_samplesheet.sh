#!/usr/bin/env bash
# validate_samplesheet.sh - checks an ATAC-seq samplesheet before any analysis runs.
#
#   bash validate_samplesheet.sh <samplesheet.csv>
#
# The samplesheet's paths (fastq_1, fastq_2) are read relative to the samplesheet's
# own directory, matching how the course's data is laid out (e.g. smoke/samplesheet.csv
# with fastq/ beside it).
set -euo pipefail

REQUIRED_COLUMNS=(sample_id run fastq_1 fastq_2 condition replicate)

usage() { echo "usage: $0 <samplesheet.csv>" >&2; exit 1; }
[[ $# -eq 1 ]] || usage

sheet="$1"
[[ -f "$sheet" ]] || { echo "error: samplesheet not found: $sheet" >&2; exit 1; }

sheet_dir=$(dirname -- "$sheet")

header=$(head -n1 -- "$sheet" | tr -d '\r')
IFS=',' read -r -a cols <<< "$header"

# Every required column must be present, in any order.
declare -A col_index
for i in "${!cols[@]}"; do
    col_index["${cols[$i]}"]=$i
done

missing=()
for req in "${REQUIRED_COLUMNS[@]}"; do
    [[ -v col_index[$req] ]] || missing+=("$req")
done
if [[ ${#missing[@]} -gt 0 ]]; then
    echo "error: samplesheet is missing column(s): ${missing[*]}" >&2
    exit 1
fi

n_rows=0
n_vehicle=0
n_e2=0
declare -A seen_sample_ids

while IFS=',' read -r -a row; do
    [[ -z "${row[0]:-}" ]] && continue   # skip a trailing blank line
    n_rows=$((n_rows + 1))

    sample_id=$(tr -d '\r' <<< "${row[${col_index[sample_id]}]}")
    fastq_1=$(tr -d '\r' <<< "${row[${col_index[fastq_1]}]}")
    fastq_2=$(tr -d '\r' <<< "${row[${col_index[fastq_2]}]}")
    condition=$(tr -d '\r' <<< "${row[${col_index[condition]}]}")

    # Every row has all its columns (no column empty).
    for req in "${REQUIRED_COLUMNS[@]}"; do
        value=$(tr -d '\r' <<< "${row[${col_index[$req]}]}")
        if [[ -z "$value" ]]; then
            echo "error: row for sample '$sample_id' has an empty '$req'" >&2
            exit 1
        fi
    done

    # sample_id must be unique.
    if [[ -v seen_sample_ids[$sample_id] ]]; then
        echo "error: duplicate sample_id: $sample_id" >&2
        exit 1
    fi
    seen_sample_ids["$sample_id"]=1

    # Every file referenced must exist, resolved relative to the samplesheet's folder.
    for f in "$fastq_1" "$fastq_2"; do
        if [[ ! -f "$sheet_dir/$f" ]]; then
            echo "error: sample '$sample_id': file not found: $sheet_dir/$f" >&2
            exit 1
        fi
    done

    case "$condition" in
        vehicle) n_vehicle=$((n_vehicle + 1)) ;;
        E2)      n_e2=$((n_e2 + 1)) ;;
        *)
            echo "error: sample '$sample_id' has an unrecognised condition: '$condition' (expected 'vehicle' or 'E2')" >&2
            exit 1
            ;;
    esac
done < <(tail -n +2 -- "$sheet")

# Both conditions must hold at least one sample.
if [[ $n_vehicle -eq 0 ]]; then
    echo "error: samplesheet has no vehicle samples" >&2
    exit 1
fi
if [[ $n_e2 -eq 0 ]]; then
    echo "error: samplesheet has no E2 samples" >&2
    exit 1
fi

echo "ok: $sheet - $n_rows samples ($n_vehicle vehicle, $n_e2 E2), every file found"
