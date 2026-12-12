#!/usr/bin/env bash
# Check qc/qc_summary.tsv matches the loader's atac_sample_qc contract:
# exact header (19 columns, in order) and one row per samplesheet sample.
# Usage: tests/scripts/check_qc_summary.sh [results_dir] [samplesheet]
#        (defaults: results, tests/data/samplesheet.csv)
set -uo pipefail

RESULTS="${1:-results}"
SHEET="${2:-tests/data/samplesheet.csv}"
TABLE="$RESULTS/qc/qc_summary.tsv"

EXPECTED_HEADER=$'sample_id\ttotal_reads\tmapped_reads\talignment_rate_pct\tduplicate_reads\tduplicate_pct\tchrm_reads\tchrm_pct\treads_kept\tfragment_pairs_kept\tn_peaks\ttotal_fragments\tfragments_in_peaks\tfrip\tn_tss\ttss_enrichment\tmean_fragment_length\tmedian_fragment_length\tpercent_below_100bp'

failed=0

# 1. The table must exist
if [[ ! -f "$TABLE" ]]; then
    echo "FAIL missing: $TABLE"
    exit 1
fi

# 2. The header must match exactly
header=$(head -1 "$TABLE")
if [[ "$header" == "$EXPECTED_HEADER" ]]; then
    echo "OK   header (19 columns, in order)"
else
    echo "FAIL header differs from the atac_sample_qc contract"
    echo "     got: $header"
    failed=1
fi

# 3. Every sample in the samplesheet must have a row
table_ids=$(tail -n +2 "$TABLE" | cut -f1)
while read -r id; do
    if grep -qxF "$id" <<< "$table_ids"; then
        echo "OK   $id"
    else
        echo "FAIL $id has no row in qc_summary.tsv"
        failed=1
    fi
done < <(tail -n +2 "$SHEET" | cut -d, -f1)

# 4. And no extra rows
n_rows=$(tail -n +2 "$TABLE" | wc -l | tr -d ' ')
n_samples=$(tail -n +2 "$SHEET" | wc -l | tr -d ' ')
if [[ "$n_rows" -ne "$n_samples" ]]; then
    echo "FAIL $n_rows rows, expected $n_samples"
    failed=1
fi

exit "$failed"