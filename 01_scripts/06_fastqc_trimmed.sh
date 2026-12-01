#!/bin/bash
# Step 6: quality report (FastQC) for the trimmed reads, to check the trimming worked
# (e.g. the "Adapter Content" plot should now be flat at zero).
#
# Run from the analysis folder:   bash 01_scripts/06_fastqc_trimmed.sh
#
# Input : 05_trimmed/*.fastq.gz
# Output: 06_fastqc_trimmed/   one .html and one .zip per file
# Log   : 00_archive/06_fastqc_trimmed.log

set -euo pipefail

INPUT_DIR="05_trimmed"
OUTPUT_DIR="06_fastqc_trimmed"
THREADS=8

mkdir -p "$OUTPUT_DIR" 00_archive

fastqc --threads "$THREADS" --outdir "$OUTPUT_DIR" "$INPUT_DIR"/*.fastq.gz \
    > 00_archive/06_fastqc_trimmed.log 2>&1

echo "Done. Reports are in $OUTPUT_DIR"
