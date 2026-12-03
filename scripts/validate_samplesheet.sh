#!/usr/bin/env bash
# validate_samplesheet.sh - checks an ATAC-seq samplesheet before any analysis runs.
#
#   bash validate_samplesheet.sh <samplesheet.csv>
#
# File existence is NOT checked here: Nextflow's own file(..., checkIfExists: true)
# already does that when it builds the reads channel, in a way that works for local
# paths and S3 alike, which a plain [[ -f ... ]] test in bash does not.
set -euo pipefail

REQUIRED_COLUMNS=(sample_id run fastq_1 fastq_2 condition replicate)
MIN_PER_CONDITION=2   # PyDESeq2 needs at least 2 replicates per condition to estimate variance

usage() { echo "usage: $0 <samplesheet.csv>" >&2; exit 1; }
[[ $# -eq 1 ]] || usage

sheet="$1"
[[ -f "$sheet" ]] || { echo "error: samplesheet not found: $sheet" >&2; exit 1; }

header=$(head -n1 -- "$sheet" | tr -d '\r')
IFS=',' read -r -a cols <<< "$header"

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
    [[ -z "${row[0]:-}" ]] && continue
    n_rows=$((n_rows + 1))

    sample_id=$(tr -d '\r' <<< "${row[${col_index[sample_id]}]}")
    condition=$(tr -d '\r' <<< "${row[${col_index[condition]}]}")

    for req in "${REQUIRED_COLUMNS[@]}"; do
        value=$(tr -d '\r' <<< "${row[${col_index[$req]}]}")
        if [[ -z "$value" ]]; then
            echo "error: row for sample '$sample_id' has an empty '$req'" >&2
            exit 1
        fi
    done

    if [[ -v seen_sample_ids[$sample_id] ]]; then
        echo "error: duplicate sample_id: $sample_id" >&2
        exit 1
    fi
    seen_sample_ids["$sample_id"]=1

    case "$condition" in
        vehicle) n_vehicle=$((n_vehicle + 1)) ;;
        E2)      n_e2=$((n_e2 + 1)) ;;
        *)
            echo "error: sample '$sample_id' has an unrecognised condition: '$condition' (expected 'vehicle' or 'E2')" >&2
            exit 1
            ;;
    esac
done < <(tail -n +2 -- "$sheet")

if [[ $n_vehicle -lt $MIN_PER_CONDITION ]]; then
    echo "error: samplesheet has $n_vehicle vehicle sample(s); at least $MIN_PER_CONDITION are needed for PyDESeq2 to estimate variance" >&2
    exit 1
fi
if [[ $n_e2 -lt $MIN_PER_CONDITION ]]; then
    echo "error: samplesheet has $n_e2 E2 sample(s); at least $MIN_PER_CONDITION are needed for PyDESeq2 to estimate variance" >&2
    exit 1
fi

echo "ok: $sheet - $n_rows samples ($n_vehicle vehicle, $n_e2 E2), columns and conditions valid"
