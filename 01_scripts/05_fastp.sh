#!/bin/bash
# Step 5: trim adapters and remove poor-quality reads with fastp.
#
# Run from the analysis folder:   bash 01_scripts/05_fastp.sh
#
# Input : 02_raw_data/SAMPLE_R1.fastq.gz  (plus SAMPLE_R2.fastq.gz if paired-end)
# Output: 05_trimmed/SAMPLE_trimmed_R1.fastq.gz  (plus _R2 if paired-end)
#         05_trimmed/SAMPLE_fastp.html           report to open in a browser
#         05_trimmed/SAMPLE_fastp.json           same numbers, read by MultiQC
# Logs  : 00_archive/05_fastp_SAMPLE.log
#
# What fastp does with these settings:
#   - finds the adapter sequence by itself and cuts it off the reads
#   - removes reads where more than 40% of bases are low quality (below Q15),
#     or that have more than 5 unknown bases (N) (fastp's defaults)
#   - removes reads shorter than 31 bp after trimming: salmon looks reads up
#     with 31-letter words (k-mers), so it can't place anything shorter
#   - cuts poly-G tails (an artefact of NovaSeq/NextSeq machines) automatically
# It does NOT cut low-quality bases off the read ends: aggressive quality
# trimming can bias expression estimates, and salmon copes with a few bad bases.

set -euo pipefail

INPUT_DIR="02_raw_data"
OUTPUT_DIR="05_trimmed"
THREADS=8
MIN_LENGTH=31

mkdir -p "$OUTPUT_DIR" 00_archive

if ! ls "$INPUT_DIR"/*_R1.fastq.gz > /dev/null 2>&1; then
    echo "No files named *_R1.fastq.gz in $INPUT_DIR"
    exit 1
fi

# One loop turn per sample. The sample name is the file name minus "_R1.fastq.gz",
# e.g. 02_raw_data/WCT01_R1.fastq.gz  ->  WCT01
for R1 in "$INPUT_DIR"/*_R1.fastq.gz; do
    SAMPLE=$(basename "$R1" _R1.fastq.gz)
    R2="$INPUT_DIR/${SAMPLE}_R2.fastq.gz"

    if [ -f "$R2" ]; then
        # Paired-end: an R2 file exists for this sample.
        # --detect_adapter_for_pe: also look for the adapter sequence, on top of
        # finding where read 1 and read 2 overlap (fastp does that by default).
        echo "Trimming $SAMPLE (paired-end)"
        fastp \
            --in1 "$R1" \
            --in2 "$R2" \
            --out1 "$OUTPUT_DIR/${SAMPLE}_trimmed_R1.fastq.gz" \
            --out2 "$OUTPUT_DIR/${SAMPLE}_trimmed_R2.fastq.gz" \
            --detect_adapter_for_pe \
            --length_required "$MIN_LENGTH" \
            --thread "$THREADS" \
            --report_title "$SAMPLE" \
            --html "$OUTPUT_DIR/${SAMPLE}_fastp.html" \
            --json "$OUTPUT_DIR/${SAMPLE}_fastp.json" \
            2> "00_archive/05_fastp_${SAMPLE}.log"
    else
        # Single-end: only an R1 file.
        echo "Trimming $SAMPLE (single-end)"
        fastp \
            --in1 "$R1" \
            --out1 "$OUTPUT_DIR/${SAMPLE}_trimmed_R1.fastq.gz" \
            --length_required "$MIN_LENGTH" \
            --thread "$THREADS" \
            --report_title "$SAMPLE" \
            --html "$OUTPUT_DIR/${SAMPLE}_fastp.html" \
            --json "$OUTPUT_DIR/${SAMPLE}_fastp.json" \
            2> "00_archive/05_fastp_${SAMPLE}.log"
    fi
done

echo "Done. Trimmed reads and fastp reports are in $OUTPUT_DIR"
