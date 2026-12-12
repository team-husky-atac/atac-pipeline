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

# Check that both reads of every sample appear in the FastQC table.
# Expected names come from the fastq_1/fastq_2 columns (e.g. e2_r1_1, e2_r1_2),
# which is how MultiQC names its rows, so this works for any file naming.
if [[ -f "$FASTQC_TABLE" ]]; then
    names=$(cut -f1 "$FASTQC_TABLE")          # the table's sample-name column

    while IFS=, read -r fq1 fq2; do
        for fq in "$fq1" "$fq2"; do
            expected=$(basename "$fq" .fastq.gz)
            if grep -qxF "$expected" <<< "$names"; then
                echo "OK   $expected"
            else
                echo "FAIL $expected not in MultiQC report"
                failed=1
            fi
        done
    done < <(tail -n +2 "$SHEET" | cut -d, -f3,4)
fi

# Check that every expected tool's output was parsed by MultiQC
SOURCES="$RESULTS/multiqc/multiqc_data/multiqc_sources.txt"
EXPECTED_TOOLS=(
    "Bowtie 2 / HiSAT2"
    "deepTools"
    "fastp"
    "FastQC"
    "featureCounts"
)

if [[ ! -f "$SOURCES" ]]; then
    echo "FAIL missing: $SOURCES"
    failed=1
else
    tools=$(cut -f1 "$SOURCES")
    for tool in "${EXPECTED_TOOLS[@]}"; do
        if grep -qxF "$tool" <<< "$tools"; then
            echo "OK   tool: $tool"
        else
            echo "FAIL tool missing from MultiQC: $tool"
            failed=1
        fi
    done
fi

exit "$failed"