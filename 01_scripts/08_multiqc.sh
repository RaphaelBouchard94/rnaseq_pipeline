#!/bin/bash
# Step 8: gather every report (FastQC raw, fastp, FastQC trimmed, salmon) into one
# MultiQC report, so all samples can be compared at once.
#
# Run from the analysis folder:   bash 01_scripts/08_multiqc.sh
# It reports whatever has been done so far, so you can also run it right after
# step 6 to check the QC before running salmon, then again at the end.
#
# Input : 04_fastqc_raw, 05_trimmed, 06_fastqc_trimmed, 07_salmon
# Output: 08_multiqc/multiqc_report.html   (open in a browser)
#
# Sample names in the report:
#   SAMPLE_R1, SAMPLE_R2                  FastQC on the raw reads
#   SAMPLE_trimmed_R1, SAMPLE_trimmed_R2  FastQC on the trimmed reads
#   SAMPLE                                fastp and salmon

set -euo pipefail

OUTPUT_DIR="08_multiqc"

mkdir -p "$OUTPUT_DIR"

# MultiQC stops with an error if a folder it is given doesn't exist, so create the
# salmon folder (empty until step 7 has run).
mkdir -p 07_salmon

# --force overwrites the previous report.
multiqc --force --outdir "$OUTPUT_DIR" \
    04_fastqc_raw \
    05_trimmed \
    06_fastqc_trimmed \
    07_salmon

echo "Done. Open $OUTPUT_DIR/multiqc_report.html"
