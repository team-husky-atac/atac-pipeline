#!/usr/bin/env bash
# Check MultiQC output

set -uo pipefail

RESULTS="${1:-results}"
SHEET="${2:-tests/data/samplesheet.csv}"
REPORT="$RESULTS/multiqc/multiqc_report.html"
FASTQC_TABLE="$RESULTS/multiqc/multiqc_data/multiqc_fastqc.txt"

failed=0

# check that the report and its FastQC table exist
for f in "$REPORT" "$FASTQC_TABLE"; do
    if [[ ! -f "$f" ]]; then
        echo "FAIL missing: $f"
        failed=1
    fi
done

# Check that every sample in the samplesheet appears in the FastQC table
if [[ -f "$FASTQC_TABLE" ]]; then
    while read -r id; do
        if grep -q "$id" "$FASTQC_TABLE"; then
            echo "OK    $id"
        else
            echo "FAIL $id not in MultiQC report"
            failed=1
        fi
    done < <(tail -n +2 "$SHEET" | cut -d, -f1)
fi

exit "$failed"