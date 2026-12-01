#!/bin/bash
# Step 4: quality report (FastQC) for every raw FASTQ file.
#
# Run from the analysis folder:   bash 01_scripts/04_fastqc_raw.sh
#
# Input : 02_raw_data/*.fastq.gz
# Output: 04_fastqc_raw/   one .html report (open it in a browser) and one .zip per file
# Log   : 00_archive/04_fastqc_raw.log

set -euo pipefail    # stop at the first error (explained in the README)

INPUT_DIR="02_raw_data"
OUTPUT_DIR="04_fastqc_raw"
THREADS=8            # number of CPU cores to use

mkdir -p "$OUTPUT_DIR" 00_archive

# FastQC takes all the files at once and processes several of them in parallel.
fastqc --threads "$THREADS" --outdir "$OUTPUT_DIR" "$INPUT_DIR"/*.fastq.gz \
    > 00_archive/04_fastqc_raw.log 2>&1

echo "Done. Reports are in $OUTPUT_DIR"
