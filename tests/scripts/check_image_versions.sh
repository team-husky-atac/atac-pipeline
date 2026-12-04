#!/usr/bin/env bash
# Check that each tool in the Docker image reports its pinned version
# Usage: tests/scripts/check_dockerfile.sh [image] (default: atac-pipeline:dev)
set -uo pipefail # no -e so one failing check doesn't stop the others from running

IMAGE="${1:-atac-pipeline:dev}"

# Each line: tool | command run inside the image | expected verson
CHECKS=(
    "fastqc|fastqc --version|0.13.0"
    "fastp|fastp --version|1.4.0"
    "bowtie2|bowtie2 --version|2.5.5"
    "samtools|samtools --version|1.23"
    "deeptools|deeptools --version|3.5.6"
    "macs3|macs3 --version|3.1.0"
    "featureCounts|featureCounts -v|2.1.1"
    "bedtools|bedtools --version|2.31.1"
    "pydeseq2|python -c 'import pydeseq2; print(pydeseq2.__version__)'|0.5.4"
    "meme|meme -version|5.5.9"
    "multiqc|multiqc --version|1.35"
    "python|python --version|3.12"
    "pandas|python -c 'import pandas; print(pandas.__version__)'|3.1.0"
)

failed=0
for check in "${CHECKS[@]}"; do
    IFS='|' read -r tool cmd expected <<< "$check"
    output=$(docker run --rm --platform linux/amd64 "$IMAGE" sh -c "$cmd" 2>&1)
    if ! grep -qF "$expected" <<< "$output"; then
        echo "${tool} version is incorrect. Expected version ${expected}"
        failed=1
    else
        echo "OK ${tool} ${expected}"
    fi
done

exit "$failed"
